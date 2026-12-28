"""Configuration and automatic data-path discovery for hormone2phenotype (zero-cache)."""

from __future__ import annotations

import os
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional


def _default_data_root() -> Optional[Path]:
    """Locate bundled repository `data/` directory or H2P_DATA_DIR."""
    env_dir = os.environ.get("H2P_DATA_DIR", "").strip()
    if env_dir:
        p = Path(env_dir).expanduser().resolve()
        if p.exists():
            return p

    # 1. Bundled standalone repository `<repo>/data/`
    repo_root = Path(__file__).resolve().parents[1]
    bundled = repo_root / "data"
    if bundled.exists():
        return bundled

    # 2. Legacy parent workspace layout (`HTC/` + `remade_figures/data_cache/`)
    pkg_parent = Path(__file__).resolve().parents[2]
    if (pkg_parent / "HTC").exists():
        return pkg_parent
    return None


@dataclass
class DataPaths:
    """Resolved paths to cleaned input datasets (`.h5ad`, MR SNPs, HCA reference, GWAS)."""

    project_root: Optional[Path] = None
    data_dir: Optional[Path] = None
    mr_snps_dir: Optional[Path] = None
    ageing_h5ad_path: Optional[Path] = None
    htc_csv: Optional[Path] = None
    hpc_tissue_csv: Optional[Path] = None
    hpc_broad_csv: Optional[Path] = None
    ag2_dir: Optional[Path] = None
    exposure_gwas_path: Optional[Path] = None
    outcome_gwas_path: Optional[Path] = None
    h5ad_path: Optional[Path] = None

    @classmethod
    def discover(
        cls,
        data_dir: Optional[str | Path] = None,
        htc_csv: Optional[str | Path] = None,
        hpc_tissue_csv: Optional[str | Path] = None,
        ag2_dir: Optional[str | Path] = None,
        mr_snps_dir: Optional[str | Path] = None,
        ageing_h5ad: Optional[str | Path] = None,
        exposure_gwas: Optional[str | Path] = None,
        outcome_gwas: Optional[str | Path] = None,
        h5ad: Optional[str | Path] = None,
        auto_download_reference: bool = False,
    ) -> "DataPaths":
        root = Path(data_dir).expanduser().resolve() if data_dir else _default_data_root()
        if root is None and auto_download_reference:
            from .datasets import ensure_reference_data
            root = ensure_reference_data(verbose=True)

        def _pick_first(explicit, rel_candidates: tuple[str, ...]) -> Optional[Path]:
            if explicit:
                p = Path(explicit).expanduser().resolve()
                return p if p.exists() else None
            if root:
                for rel in rel_candidates:
                    p = root / rel
                    if p.exists():
                        return p
            return None

        htc_p = _pick_first(
            htc_csv,
            (
                "reference/hca_female_htc.csv.gz",
                "hca_female_htc.csv.gz",
                "hca/hca_female_htc.csv.gz",
                "HTC/HTC_female_final_thresh_included_initiald005thresh_excluded015.csv",
            ),
        )
        hpc_t = _pick_first(
            hpc_tissue_csv,
            (
                "reference/hca_female_hpc_tissue.csv",
                "hca_female_hpc_tissue.csv",
                "hca/hca_female_hpc_tissue.csv",
                "HPC/HPC_female_final_androgen_testo_proges_only_Tissue.csv",
            ),
        )
        hpc_b = _pick_first(
            None,
            (
                "reference/hca_female_hpc_broadct.csv",
                "hca_female_hpc_broadct.csv",
                "hca/hca_female_hpc_broadct.csv",
                "HPC/HPC_female_final_androgen_testo_proges_only_broadCT.csv",
            ),
        )
        mr_snps_p = _pick_first(
            mr_snps_dir,
            ("mr_snps", "data/mr_snps"),
        )
        ageing_h5 = _pick_first(
            ageing_h5ad,
            (
                "h5ad/female_ovary_adrenal_ageing.h5ad",
                "female_ovary_adrenal_ageing.h5ad",
                "data/h5ad/female_ovary_adrenal_ageing.h5ad",
            ),
        )
        ag2_p = _pick_first(
            ag2_dir,
            (
                "reference/ag2_multidonor",
                "ag2_multidonor",
                "alphagenome",
                "alphagenome_variant_gene_celltype",
            ),
        )

        h5ad_p: Optional[Path] = None
        if h5ad:
            cand = Path(h5ad).expanduser()
            if cand.exists():
                h5ad_p = cand.resolve()
            else:
                from .datasets import PUBLIC_H5AD_CATALOG, get_demo_h5ad_path
                if str(h5ad).strip().lower() in PUBLIC_H5AD_CATALOG:
                    h5ad_p = get_demo_h5ad_path(str(h5ad).strip().lower())

        return cls(
            project_root=root,
            data_dir=root,
            mr_snps_dir=mr_snps_p,
            ageing_h5ad_path=ageing_h5,
            htc_csv=htc_p,
            hpc_tissue_csv=hpc_t,
            hpc_broad_csv=hpc_b,
            ag2_dir=ag2_p,
            exposure_gwas_path=Path(exposure_gwas).expanduser().resolve() if exposure_gwas else None,
            outcome_gwas_path=Path(outcome_gwas).expanduser().resolve() if outcome_gwas else None,
            h5ad_path=h5ad_p,
        )


@dataclass
class RunConfig:
    """Complete specification for one zero-cache hormone2phenotype pipeline execution."""

    hormone: str
    phenotype: str
    sex: str = "female"
    out_dir: Path = field(default_factory=lambda: Path("h2p_output"))
    paths: DataPaths = field(default_factory=DataPaths.discover)

    # Optional in-memory AnnData for live `hormone2cell` scoring
    h5ad_adata: Any = None
    h2c_tissue_col: Optional[str] = None
    h2c_celltype_col: Optional[str] = None
    h2c_assay_col: Optional[str] = None
    h2c_use_precomputed: bool = True

    # MR parameters (1000G EUR standard; default r2 < 0.01 matching manuscript)
    skip_mr: bool = False
    pval_threshold: float = 5e-8
    clump_kb: int = 10_000
    clump_r2: float = 0.01
    run_reverse_mr: bool = True

    # Single-cell & AlphaGenome parameters
    top_n_tissues: int = 12
    top_n_target_celltypes: int = 12
    include_offtarget_breast: bool = False
    run_ag2_live: bool = False

    # Figure output formats
    formats: tuple[str, ...] = ("pdf", "png", "svg")
    dpi: int = 300

    def __post_init__(self) -> None:
        self.out_dir = Path(self.out_dir).expanduser().resolve()
