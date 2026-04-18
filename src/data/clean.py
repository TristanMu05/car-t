from __future__ import annotations

import gzip
import pickle
import re
from pathlib import Path
from typing import Iterable, Optional

import numpy as np
import pandas as pd
import polars as pl


def load_gene_map(
    gtf_path: str | Path = "data/raw/gencode.v48.chr_patch_hapl_scaff.annotation.gtf.gz",
    cache_path: str | Path = "data/processed/gene_map.pkl",
) -> dict[str, str]:
    """Parse GENCODE GTF → {ensembl_id (no version) : hgnc_symbol} for protein-coding genes.

    Caches the parsed map as a pickle so the 1.5 GB GTF is only read once.
    """
    cache_path = Path(cache_path)
    if cache_path.exists():
        return pickle.loads(cache_path.read_bytes())

    gtf_path = Path(gtf_path)
    if not gtf_path.exists():
        raise FileNotFoundError(
            f"GENCODE GTF not found: {gtf_path}. See data/raw/downloadsREADME.md."
        )

    gene_map: dict[str, str] = {}
    with gzip.open(gtf_path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.split("\t")
            if parts[2] != "gene":
                continue
            attr = parts[8]
            ens_id = re.search(r'gene_id "([^"]+)"', attr).group(1).split(".")[0]
            symbol = re.search(r'gene_name "([^"]+)"', attr).group(1)
            gene_type = re.search(r'gene_type "([^"]+)"', attr).group(1)
            if gene_type == "protein_coding":
                gene_map[ens_id] = symbol

    cache_path.parent.mkdir(parents=True, exist_ok=True)
    cache_path.write_bytes(pickle.dumps(gene_map))
    return gene_map


def _load_cached_matrix(path: Path) -> pd.DataFrame:
    """Load a previously-cached expression matrix (parquet or csv)."""
    if path.suffix == ".parquet":
        cached = pl.read_parquet(path)
        index_col = cached.columns[0]
        values = cached.select(pl.exclude(index_col)).to_numpy()
        df = pd.DataFrame(
            values,
            index=cached.get_column(index_col).to_numpy(),
            columns=cached.columns[1:],
        )
        df.index.name = index_col
    else:
        df = pd.read_csv(path, index_col=0, low_memory=False)
    return df[df.index.notna()]


def clean_tcga_expression(
    raw_path: str | Path,
    gene_map: dict[str, str],
    cache_path: Optional[str | Path] = None,
) -> pd.DataFrame:
    """Load a raw TCGA STAR-TPM matrix, map Ensembl → HGNC, deduplicate.

    Parameters
    ----------
    raw_path : path to the Xena .tsv.gz (rows = Ensembl ID, cols = sample barcodes)
    gene_map : {ensembl_id : symbol} (version-stripped IDs) from ``load_gene_map``
    cache_path : optional cache location; if present and exists, skip cleaning

    Returns a DataFrame indexed by HGNC symbol, columns = sample barcodes.
    """
    raw_path = Path(raw_path)
    if cache_path is not None:
        cache_path = Path(cache_path)
        if cache_path.exists():
            return _load_cached_matrix(cache_path)

    if not raw_path.exists():
        raise FileNotFoundError(f"TCGA raw matrix not found: {raw_path}")

    df = pd.read_csv(raw_path, sep="\t", index_col=0, compression="gzip")
    df.index = df.index.str.split(".").str[0]
    df = df[df.index.isin(gene_map.keys())]
    df.index = df.index.map(gene_map)
    df = df[df.index.notna()]
    df = df[~df.index.duplicated(keep="first")]

    if cache_path is not None:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(cache_path)
    return df


def clean_gtex_expression(
    raw_path: str | Path = "data/raw/GTEx_gene_tpm_v10.gct.gz",
    gene_map: Optional[dict[str, str]] = None,
    cache_path: str | Path = "data/processed/gtex_expression_cleaned.parquet",
    chunk_size: int = 5000,
) -> pd.DataFrame:
    """Stream-load GTEx v10 TPM matrix, restrict to protein-coding, map to HGNC.

    Caches to parquet. Subsequent calls reuse the cache.
    """
    cache_path = Path(cache_path)
    if cache_path.exists():
        df = _load_cached_matrix(cache_path)
        if df.shape[0] >= 10_000:
            return df
        cache_path.unlink()

    if gene_map is None:
        gene_map = load_gene_map()
    protein_coding = set(gene_map.keys())

    raw_path = Path(raw_path)
    if not raw_path.exists():
        raise FileNotFoundError(f"GTEx raw matrix not found: {raw_path}")

    with gzip.open(raw_path, "rt") as fh:
        next(fh)
        next(fh)
        sample_cols = fh.readline().rstrip("\n").split("\t")[2:]
    sample_dtypes = {col: "float32" for col in sample_cols}

    chunks = []
    reader = pd.read_csv(
        raw_path,
        sep="\t",
        skiprows=2,
        index_col=0,
        usecols=lambda c: c != "Description",
        compression="gzip",
        chunksize=chunk_size,
        dtype=sample_dtypes,
    )
    for chunk in reader:
        chunk = chunk.drop(columns=["Description"], errors="ignore")
        chunk.index = chunk.index.str.split(".").str[0]
        keep = chunk.index.isin(protein_coding)
        if keep.any():
            chunks.append(chunk.loc[keep])

    df = pd.concat(chunks)
    df.index = df.index.map(gene_map)
    df = df[df.index.notna()]
    df = df[~df.index.duplicated(keep="first")]

    cache_path.parent.mkdir(parents=True, exist_ok=True)
    pq = pl.from_numpy(df.to_numpy(copy=False), schema=df.columns.tolist(), orient="row")
    pq.insert_column(0, pl.Series("gene", df.index.astype(str).to_numpy()))
    pq.write_parquet(cache_path)
    return df


def load_gtex_sample_tissue_map(
    raw_dir: str | Path = "data/raw",
) -> pd.Series:
    """Return {sample_id : tissue_name (SMTSD)} from the GTEx v10 sample attributes."""
    raw_dir = Path(raw_dir)
    candidates = [
        raw_dir / "GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt",
        raw_dir / "GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt.gz",
        *sorted(raw_dir.glob("*v10*SampleAttributes*.txt")),
        *sorted(raw_dir.glob("*v10*SampleAttributes*.txt.gz")),
    ]
    path = next((p for p in candidates if p.exists()), None)
    if path is None:
        raise FileNotFoundError(
            "GTEx v10 sample attributes not found in data/raw/. "
            "Download GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt from "
            "https://gtexportal.org/home/downloads"
        )

    attrs = pd.read_csv(path, sep="\t", low_memory=False)
    sample_col = next(c for c in attrs.columns if str(c).upper() == "SAMPID")
    tissue_col = next(c for c in attrs.columns if str(c).upper() == "SMTSD")
    return attrs.set_index(sample_col)[tissue_col].astype(str)


def build_surfaceome(
    hpa_path: str | Path = "data/raw/hpa_subcellular_location.tsv",
    cspa_path: str | Path = "data/raw/S2_File.xlsx",
    curated_additions: Optional[Iterable[str]] = None,
) -> dict[str, set[str]]:
    """Build the surfaceome reference set.

    Returns a dict with three uppercase-gene-symbol sets:
      - ``union``: HPA ∪ CSPA ∪ curated (used as the primary surface annotation)
      - ``cspa_highconf``: CSPA tier 1–2 genes (strongest MS evidence)
      - ``curated``: the supplied curated additions (uppercased)
    """
    hpa_path = Path(hpa_path)
    cspa_path = Path(cspa_path)

    hpa = pd.read_csv(hpa_path, sep="\t")
    loc_cols = ["Main location", "Enhanced", "Supported", "Approved", "Uncertain"]
    present_cols = [c for c in loc_cols if c in hpa.columns]
    hpa_mask = hpa[present_cols].apply(
        lambda row: row.astype(str).str.contains("Plasma membrane", na=False).any(),
        axis=1,
    )
    hpa_genes = set(hpa.loc[hpa_mask, "Gene name"].astype(str).str.upper())

    cspa = pd.read_excel(cspa_path, sheet_name=0)
    symbol_candidates = [c for c in cspa.columns if "entrez gene symbol" in str(c).lower()]
    if not symbol_candidates:
        raise ValueError("Could not locate gene symbol column in CSPA workbook.")
    symbol_col = next(c for c in symbol_candidates if cspa[c].notna().sum() > 0)
    cspa_genes = set(cspa[symbol_col].dropna().astype(str).str.upper())

    category_col = next(
        (c for c in cspa.columns if "cspa category" in str(c).strip().lower()), None
    )
    if category_col is not None:
        tier = cspa[category_col].astype(str).str.extract(r"^\s*(\d+)", expand=False)
        cspa_highconf = set(
            cspa.loc[tier.isin(["1", "2"]), symbol_col].dropna().astype(str).str.upper()
        )
    else:
        cspa_highconf = cspa_genes

    curated = {g.upper() for g in (curated_additions or [])}
    union = hpa_genes | cspa_genes | curated

    return {
        "union": union,
        "cspa_highconf": cspa_highconf,
        "curated": curated,
        "hpa": hpa_genes,
        "cspa": cspa_genes,
    }


def compute_base_expression_matrix(
    tcga: pd.DataFrame,
    gtex: pd.DataFrame,
    surfaceome: dict[str, set[str]],
    reference_tissues: list[str],
    sample_to_tissue: pd.Series,
    tcga_expression_threshold: float = 5.0,
) -> pd.DataFrame:
    """Assemble the base merged expression DataFrame.

    Computes: TCGA mean TPM, GTEx mean TPM (global + reference-tissue), log2FC,
    log2FC_repro, pct_patients_expressed, and surface annotation flags.
    Does NOT compute advanced features (tissue-specific safety, DepMap, CV) —
    those are added in ``src/data/features.py``.
    """
    common = pd.Index(sorted(set(tcga.index) & set(gtex.index)))
    if len(common) == 0:
        raise RuntimeError("No common genes between TCGA and GTEx matrices.")

    tcga_common = tcga.reindex(common)
    gtex_common = gtex.reindex(common)

    sample_to_tissue = sample_to_tissue.reindex(gtex.columns.astype(str)).dropna()
    repro_samples = sample_to_tissue[sample_to_tissue.isin(reference_tissues)].index
    repro_cols = gtex.columns.intersection(repro_samples)
    if len(repro_cols) == 0:
        raise ValueError(
            f"No GTEx samples matched reference tissues {reference_tissues}. "
            f"Check tissue names match the v10 annotations."
        )

    merged = pd.DataFrame(
        {
            "TCGA_TPM": tcga_common.mean(axis=1),
            "GTEx_TPM": gtex_common.mean(axis=1),
            "GTEx_repro_TPM": gtex_common[repro_cols].mean(axis=1),
        }
    )
    merged["log2FC"] = np.log2(merged["TCGA_TPM"] + 1) - np.log2(merged["GTEx_TPM"] + 1)
    merged["log2FC_repro"] = np.log2(merged["TCGA_TPM"] + 1) - np.log2(
        merged["GTEx_repro_TPM"] + 1
    )
    merged["pct_patients_expressed"] = (tcga_common > tcga_expression_threshold).mean(axis=1)

    upper_index = merged.index.str.upper()
    merged["is_surface"] = upper_index.isin(surfaceome["union"])
    merged["is_cspa_highconf"] = upper_index.isin(surfaceome["cspa_highconf"])
    merged["is_curated"] = upper_index.isin(surfaceome["curated"])

    return merged
