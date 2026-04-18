from __future__ import annotations

from pathlib import Path
from typing import List, Optional

import yaml
from pydantic import BaseModel, Field, field_validator


class CancerConfig(BaseModel):
    cancer_type: str
    display_name: str
    tcga_cohort: str
    xena_dataset: str
    xena_raw_filename: str

    gtex_reference_tissues: List[str] = Field(min_length=1)
    danger_tissues: List[str] = Field(min_length=1)
    danger_tpm_threshold: float = 10.0

    positive_targets: List[str] = Field(min_length=1)
    negative_targets: List[str] = Field(default_factory=list)
    curated_surface_additions: List[str] = Field(default_factory=list)

    depmap_lineage: Optional[str] = None

    @field_validator("cancer_type")
    @classmethod
    def _upper_cancer_type(cls, v: str) -> str:
        return v.upper()

    @field_validator(
        "positive_targets",
        "negative_targets",
        "curated_surface_additions",
    )
    @classmethod
    def _upper_gene_lists(cls, v: List[str]) -> List[str]:
        return [g.upper() for g in v]


def load_config(path_or_name: str | Path, configs_dir: str | Path = "configs") -> CancerConfig:
    """Load a cancer-type config from a YAML file.

    Accepts either an explicit path or a short name like "tcga_coad" / "coad",
    which is resolved against ``configs_dir``.
    """
    p = Path(path_or_name)
    if not p.exists():
        stem = str(path_or_name).lower().removesuffix(".yaml").removesuffix(".yml")
        if not stem.startswith("tcga_"):
            stem = f"tcga_{stem}"
        p = Path(configs_dir) / f"{stem}.yaml"
        if not p.exists():
            raise FileNotFoundError(f"Could not resolve config: {path_or_name!r} (tried {p})")

    with open(p, "r", encoding="utf-8") as fh:
        raw = yaml.safe_load(fh)
    return CancerConfig(**raw)
