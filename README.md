# SynTact: Computational Target Discovery for CAR-T Cell Therapy in Ovarian Cancer

**Status:** Active development — data pipeline complete, ML modeling in progress
**Collaboration:** USC CAR-T Research Laboratory
**Focus:** Ovarian serous cystadenocarcinoma (TCGA-OV)

---

## Overview

SynTact is a computational pipeline for the systematic identification and prioritization of surface antigen targets for CAR-T cell therapy. The platform integrates bulk RNA-seq expression data from tumor and normal tissue with surfaceome annotations, cancer dependency screens, and structural accessibility data to produce a ranked, explainable candidate list suitable for wet-lab validation.

The central problem this addresses: differential expression analysis alone produces hundreds of candidate genes, with no principled way to prioritize which are clinically actionable, safe, or resistant to antigen escape. SynTact applies a machine learning ranking model on top of classical statistical outputs to compress candidate lists to a shortlist of 10–20 biologically motivated targets with transparent, feature-level justification for each ranking.

Initial focus is ovarian cancer, with the pipeline designed for straightforward extension to other solid and hematologic malignancies.

---

## Biological Rationale

CAR-T therapy requires a surface antigen that is:

1. **Highly expressed** in tumor tissue — sufficient density for CAR-T engagement
2. **Minimally expressed** in critical healthy tissues — acceptable on-target/off-tumor toxicity profile
3. **Consistently expressed** across tumor samples — resistance to antigen escape-driven treatment failure
4. **Localized to the plasma membrane** — physically accessible to CAR constructs
5. **Essential to tumor survival** (where possible) — reduces selective pressure for antigen loss

These five criteria map directly to the feature set constructed in this pipeline. The ranking model learns the relative weight of each criterion from labeled examples of validated and failed clinical targets, rather than applying a fixed hand-tuned scoring rubric.

---

## Data Sources

| Dataset | Source | Description | n |
|---|---|---|---|
| TCGA-OV STAR-TPM | UCSC Xena / GDC Hub | Tumor RNA-seq expression (TPM) | 429 samples |
| GTEx v10 | GTEx Portal | Normal tissue RNA-seq expression (TPM) | 17,382 samples |
| GENCODE v48 | GENCODE | Ensembl → HGNC gene symbol mapping | 23,262 protein-coding genes |
| Human Protein Atlas v24 | proteinatlas.org | Subcellular localization annotations | — |
| Cell Surface Protein Atlas | CSPA (S2_File.xlsx) | Experimentally validated surfaceome | 1,443 genes |
| DepMap CRISPRko | depmap.org | Gene essentiality scores in OV cell lines | — |

The surfaceome reference is constructed as the union of HPA plasma membrane annotations and CSPA-validated surface proteins, supplemented with 17 curated additions specific to ovarian cancer biology (claudins, hormone receptors, cell adhesion molecules with known ovarian expression).

---

## Pipeline Architecture

```
data/raw/
  ├── tcga_ov_expression.tsv.gz
  ├── GTEx_gene_tpm_v10.gct.gz
  ├── gencode.v48.*.gtf.gz
  ├── hpa_subcellular_location.tsv
  ├── S2_File.xlsx
  └── CRISPRGeneEffect.csv

notebooks/
  ├── 01_download_and_clean.ipynb     ✅ complete
  ├── 02_feature_engineering.ipynb    🔄 in progress
  ├── 03_model_training.ipynb         🔄 in progress
  └── 04_validation.ipynb             ⬜ planned

data/processed/
  ├── gene_map.pkl                    ✅ Ensembl → HGNC cache
  ├── tcga_ov_expression_cleaned.csv.gz    ✅ (19,927 genes × 429 samples)
  ├── gtex_expression_cleaned.parquet      ✅ (19,211 genes × 17,382 samples)
  ├── features_matrix.csv                  ✅ base feature matrix
  └── expanded_features_matrix.csv         🔄 in progress

src/
  ├── data/                           ⬜ modular pipeline code
  ├── model/                          ⬜ training + inference
  └── scoring/                        ⬜ ranking utilities

app/                                  ⬜ Streamlit interface (planned)

syntact-serve/                        ⬜ Rust/Axum serving layer (planned)
```

---

## Notebook 01 — Data Preparation (Complete)

**Input:** Raw TCGA-OV and GTEx TPM matrices, GENCODE GTF annotation

**Processing:**
- Ensembl gene ID versioning stripped and mapped to HGNC symbols via GENCODE v48 GTF (23,262 protein-coding genes retained)
- TCGA-OV: 429 tumor samples, 19,927 → 19,927 protein-coding genes after mapping and deduplication
- GTEx: 17,382 samples across 54 tissue types parsed via Polars for performance, 19,211 protein-coding genes retained
- Surfaceome annotation: HPA (2,196 genes) ∪ CSPA (1,443 genes) ∪ curated additions (17 genes) = 3,320 total surface genes; 3,164 matched in expression data
- log₂FC computed as `log₂(TCGA_OV_TPM + 1) − log₂(GTEx_TPM + 1)` across all protein-coding genes

**Output:** `features_matrix.csv` — 19,211 genes × 4 features (TCGA_OV_TPM, GTEx_TPM, log₂FC, is_surface)

**Sanity check — known targets recovered:**

| Gene | TCGA_OV_TPM | GTEx_TPM | log₂FC | Surface |
|---|---|---|---|---|
| CLDN6 | 5.81 | 0.17 | 2.54 | ✅ |
| MUC16 | 5.34 | 0.29 | 2.30 | ✅ |
| FOLR1 | 8.84 | 7.57 | 0.20 | ✅ |
| MSLN | 9.55 | 9.80 | −0.03 | ✅ |

Note: FOLR1 and MSLN show near-zero global log₂FC because GTEx averages across all tissues including those with naturally high expression. Tissue-specific filtering (notebook 02) resolves this — both are well-established ovarian CAR-T targets and are expected to recover as strong candidates after ovary-matched normal comparison.

---

## Notebook 02 — Feature Engineering (In Progress)

Extends the base feature matrix with clinically motivated signals:

**Tissue-specific log₂FC**
GTEx samples are split by tissue type using `SampleAttributesDS` metadata. Two fold-change values are computed per gene:
- `log2fc_global` — tumor vs. all GTEx tissue (broad safety signal)
- `log2fc_ovary` — tumor vs. GTEx ovary + fallopian tube samples only (cancer specificity signal)

This resolves the FOLR1/MSLN suppression in the global comparison.

**Expression consistency**
The fraction of TCGA-OV samples expressing a gene above 1 TPM. A target expressed in 90% of tumors is fundamentally different from one expressed at high levels in 15% — identical means, entirely different antigen escape risk profiles.

**Expression coefficient of variation**
Stability of expression across the tumor cohort. High CV combined with moderate mean flags candidates likely to show heterogeneous expression at the single-cell level.

**DepMap essentiality**
Mean CRISPR knockout gene effect score across ovarian cancer cell lines. More negative values indicate higher cancer dependency, reducing selective pressure for antigen escape.

**GTEx max tissue expression**
The highest mean expression of each gene across any individual GTEx tissue type. This is the worst-case safety signal — a gene expressed at high levels in cardiac or hepatic tissue represents a toxicity risk regardless of its global mean.

---

## Notebook 03 — ML Model (In Progress)

**Model:** LightGBM classifier with calibrated probability output (Platt scaling via `CalibratedClassifierCV`)

**Feature set:** tcga_tpm, log2fc_global, log2fc_ovary, expression_consistency, expression_cv, gtex_max_tissue, depmap_essentiality, is_surface

**Training labels:**
- Positive (validated ovarian CAR-T targets): MUC16, FOLR1, MSLN, TACSTD2, CLDN6, CLDN3, L1CAM, B7-H3
- Negative (known failures or excessive healthy tissue expression): EPCAM, CD44, CD47

**Explainability:** SHAP TreeExplainer applied to all surface-positive candidates. Each ranked output includes per-gene feature attribution showing exactly which signals drove the score. This is a deliberate design choice for researcher trust — a score without justification is not actionable in a wet-lab context.

**Evaluation:** Given the small labeled set, evaluation is retrospective: does the trained model recover known validated targets in the top 20 ranked candidates? This serves as a proof-of-concept for the feature set and ranking approach before adaptation to lab-specific data.

---

## Preliminary Candidate List (Rule-Based Baseline)

From notebook 01, applying hard filters (TCGA_OV_TPM > 2, GTEx_TPM < 1, log₂FC > 0.5, is_surface = True):

| Rank | Gene | TCGA_OV_TPM | GTEx_TPM | log₂FC |
|---|---|---|---|---|
| 1 | CLDN6 | 5.81 | 0.17 | 2.54 |
| 2 | MUC16 | 5.34 | 0.29 | 2.30 |
| 3 | CLDN16 | 5.35 | 0.37 | 2.21 |
| 4 | ALPG | 2.35 | 0.05 | 1.67 |
| 5 | XAGE2 | 2.10 | 0.26 | 1.30 |
| 6 | DNAJB13 | 2.25 | 0.39 | 1.22 |
| 7 | ALPP | 2.08 | 0.35 | 1.19 |
| 8 | OXGR1 | 2.40 | 0.81 | 0.91 |
| 9 | PLD4 | 2.58 | 0.98 | 0.86 |
| 10 | KIF14 | 2.11 | 0.84 | 0.76 |
| 11 | ULBP3 | 2.14 | 0.91 | 0.71 |

This rule-based output is the baseline the ML ranking model is designed to improve on — incorporating essentiality, expression consistency, and tissue-specific safety signals that a simple fold-change filter cannot capture.

---

## Planned: Streamlit Interface

A researcher-facing web interface for exploring pipeline outputs:
- Select cancer type or upload custom expression matrix
- View ranked target candidates with SHAP waterfall plots per gene
- Gene detail view: expression distributions, GTEx tissue breakdown, DepMap profile, known clinical trial status

---

## Planned: Rust Serving Layer

Once the model is validated, a standalone Axum-based REST API (`syntact-serve`) will handle inference serving:
- Loads serialized model via ONNX runtime
- Polars-based feature computation for uploaded datasets
- Replaces Python serving layer entirely for production deployment

Training remains in Python. The language boundary is a deliberate architectural choice: Python owns the ML ecosystem, Rust owns the systems layer.

---

## Immediate Roadmap

| Milestone | Status |
|---|---|
| TCGA-OV + GTEx ingestion and normalization | ✅ Complete |
| Surfaceome annotation (HPA ∪ CSPA) | ✅ Complete |
| Base feature matrix with log₂FC | ✅ Complete |
| Tissue-specific GTEx filtering | 🔄 In progress |
| DepMap essentiality integration | 🔄 In progress |
| LightGBM ranking model + SHAP | 🔄 In progress |
| Retrospective validation against known targets | ⬜ Planned |
| Streamlit MVP | ⬜ Planned |
| Adaptation to lab-specific data pipeline | ⬜ Pending lab onboarding |
| Preprint (bioRxiv) | ⬜ Pending validation results |

---

## Repository Structure

```
SynTact/
├── data/
│   ├── raw/                # Source datasets (not tracked in git — see downloadsREADME.md)
│   └── processed/          # Cached intermediate outputs
├── notebooks/              # Analysis notebooks (numbered, sequential)
├── src/                    # Modular pipeline source (in development)
├── app/                    # Streamlit interface (planned)
├── syntact-serve/          # Rust API serving layer (planned)
├── reports/                # Results, figures, preprint drafts
├── requirements.txt
└── README.md
```

---

## Dependencies

```
pandas >= 2.0
polars >= 0.40
numpy
lightgbm
scikit-learn
shap
pyarrow
scanpy
lifelines
jupyter
```

---

## Citation and Data Acknowledgements

This project uses publicly available data from TCGA (via UCSC Xena/GDC), GTEx v10, GENCODE v48, the Human Protein Atlas v24, the Cell Surface Protein Atlas, and the Cancer Dependency Map (DepMap). No patient-identifiable data is used or stored.
