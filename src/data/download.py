from __future__ import annotations

import shutil
from pathlib import Path
from typing import Optional

import requests

from .config import CancerConfig

XENA_GDC_HUB_URL = "https://gdc-hub.s3.us-east-1.amazonaws.com/download"


def _stream_download(url: str, dest: Path, chunk_size: int = 1 << 20) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    with requests.get(url, stream=True, timeout=60) as r:
        r.raise_for_status()
        with open(tmp, "wb") as fh:
            for chunk in r.iter_content(chunk_size=chunk_size):
                if chunk:
                    fh.write(chunk)
    shutil.move(tmp, dest)


def download_tcga_expression(
    config: CancerConfig,
    raw_dir: str | Path = "data/raw",
    overwrite: bool = False,
) -> Path:
    """Download the TCGA STAR-TPM expression matrix for a cancer cohort from UCSC Xena.

    Skips the download if the file already exists (unless ``overwrite=True``).
    Returns the local path to the .tsv.gz file.
    """
    raw_dir = Path(raw_dir)
    dest = raw_dir / config.xena_raw_filename

    if dest.exists() and not overwrite:
        return dest

    url = f"{XENA_GDC_HUB_URL}/{config.xena_dataset}.gz"
    print(f"Downloading {config.tcga_cohort}: {url}")
    _stream_download(url, dest)
    print(f"Saved: {dest} ({dest.stat().st_size / 1e6:.1f} MB)")
    return dest


def ensure_shared_assets(raw_dir: str | Path = "data/raw") -> dict[str, Optional[Path]]:
    """Check for presence of cancer-agnostic shared reference files.

    These are expected to exist from Notebook 01 or manual download; this function
    reports status rather than downloading, since several require portal logins
    (GTEx) or have licensing constraints (DepMap).
    """
    raw_dir = Path(raw_dir)
    expected = {
        "gtex_expression": "GTEx_gene_tpm_v10.gct.gz",
        "gtex_sample_attrs": "GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt",
        "gencode_gtf": "gencode.v48.chr_patch_hapl_scaff.annotation.gtf.gz",
        "hpa_subcellular": "hpa_subcellular_location.tsv",
        "cspa_surfaceome": "S2_File.xlsx",
        "depmap_crispr": "CRISPRGeneEffect.csv",
    }
    status: dict[str, Optional[Path]] = {}
    for key, fname in expected.items():
        p = raw_dir / fname
        status[key] = p if p.exists() else None
    return status
