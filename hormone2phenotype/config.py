"""Configuration and automatic data-path discovery for hormone2phenotype."""

from __future__ import annotations

import os
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional


def _default_reference_root() -> Optional[Path]:
    """Locate reference data from H2P_DATA_DIR, bundled repo data/reference/, user cache, or legacy parent."""
    env_dir = os.environ.get("H2P_DATA_DIR", "").strip()
    if env_dir:
        p = Path(env_dir).expanduser().resolve()
        if p.exists():
            return p

    # 1. Bundled standalone repository `<repo>/data/reference/`
    repo_root = Path(__file__).resolve().parents[1]
    bundled = repo_root / "data" / "reference"
    if bundled.exists():
        return bundled

    # 2. Cached reference bundle downloaded via `ensure_reference_data()`
    cache_ref = Path.home() / ".cache" / "hormone2phenotype" / "reference"
    if (cache_ref / "hca_female_htc.csv.gz").exists():
        return cache_ref

    # 3. Legacy parent workspace layout (`HTC/` + `remade_figures/data_cache/`)
    pkg_parent = Path(__file__).resolve().parents[2]
    if (pkg_parent / "HTC").exists() or (pkg_parent / "remade_figures" / "data_cache").exists():
        return pkg_parent
    return None


@dataclass
class DataPaths:
    """Resolved paths to local reference datasets, caches, `.h5ad`, and GWAS files."""

    project_root: Optional[Path] = None
    data_cache_dir: Optional[Path] = None
    htc_csv: Optional[Path] = None
    hpc_tissue_csv: Optional[Path] = None
    hpc_broad_csv: Optional[Path] = None
    ag2_dir: Optional[Path] = None
    mr_r13_cache_dir: Optional[Path] = None
    mr_val_cache_dir: Optional[Path] = None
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
        exposure_gwas: Optional[str | Path] = None,
        outcome_gwas: Optional[str | Path] = None,
        h5ad: Optional[str | Path] = None,
        auto_download_reference: bool = False,
    ) -> "DataPaths":
        root = Path(data_dir).expanduser().resolve() if data_dir else _default_reference_root()
        if root is None and auto_download_reference:
            from .datasets import ensure_reference_data
            root = ensure_reference_data(verbose=True)

        # Determine data_cache_dir (either `root/remade_figures/data_cache` or `root` itself when flat bundle)
        cache: Optional[Path] = None
        if root:
            if (root / "remade_figures" / "data_cache").exists():
                cache = root / "remade_figures" / "data_cache"
            elif (root / "mr_r13_forward.tsv").exists() or (root / "hca_female_htc.csv.gz").exists():
                cache = root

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
                "hca_female_htc.csv.gz",
                "hca_female_htc.csv",
                "data/reference/hca_female_htc.csv.gz",
                "HTC/HTC_female_final_thresh_included_initiald005thresh_excluded015.csv",
            ),
        )
        hpc_t = _pick_first(
            hpc_tissue_csv,
            (
                "hca_female_hpc_tissue.csv",
                "data/reference/hca_female_hpc_tissue.csv",
                "HPC/HPC_female_final_androgen_testo_proges_only_Tissue.csv",
            ),
        )
        hpc_b = _pick_first(
            None,
            (
                "hca_female_hpc_broadct.csv",
                "data/reference/hca_female_hpc_broadct.csv",
                "HPC/HPC_female_final_androgen_testo_proges_only_broadCT.csv",
            ),
        )

        ag2_p: Optional[Path] = None
        if ag2_dir:
            p = Path(ag2_dir).expanduser().resolve()
            ag2_p = p if p.exists() else None
        elif cache and (cache / "ag2_multidonor").exists():
            ag2_p = cache / "ag2_multidonor"
        elif root and (root / "ag2_multidonor").exists():
            ag2_p = root / "ag2_multidonor"
        elif root and (root / "alphagenome_variant_gene_celltype").exists():
            ag2_p = root / "alphagenome_variant_gene_celltype"

        mr_r13 = None
        mr_val = None
        for env_k, attr in [("H2P_MR_R13_CACHE", "r13"), ("H2P_MR_VAL_CACHE", "val")]:
            v = os.environ.get(env_k, "").strip()
            if v and Path(v).exists():
                if attr == "r13":
                    mr_r13 = Path(v)
                else:
                    mr_val = Path(v)

        if mr_r13 is None and cache and (cache / "mr_r13_cache").exists():
            mr_r13 = cache / "mr_r13_cache"
        if mr_val is None and cache and (cache / "mr_validation_cache").exists():
            mr_val = cache / "mr_validation_cache"

        h5ad_p: Optional[Path] = None
        if h5ad:
            cand = Path(h5ad).expanduser()
            if cand.exists():
                h5ad_p = cand.resolve()
            else:
                # Allow preset keys like "female_endocrine_axis"
                from .datasets import PUBLIC_H5AD_CATALOG, get_demo_h5ad_path
                if str(h5ad).strip().lower() in PUBLIC_H5AD_CATALOG:
                    h5ad_p = get_demo_h5ad_path(str(h5ad).strip().lower())

        return cls(
            project_root=root,
            data_cache_dir=cache,
            htc_csv=htc_p,
            hpc_tissue_csv=hpc_t,
            hpc_broad_csv=hpc_b,
            ag2_dir=ag2_p,
            mr_r13_cache_dir=mr_r13,
            mr_val_cache_dir=mr_val,
            exposure_gwas_path=Path(exposure_gwas).expanduser().resolve() if exposure_gwas else None,
            outcome_gwas_path=Path(outcome_gwas).expanduser().resolve() if outcome_gwas else None,
            h5ad_path=h5ad_p,
        )


@dataclass
class RunConfig:
    """Complete specification for one hormone2phenotype pipeline execution."""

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

    # MR parameters (default: 1000G EUR standard)
    skip_mr: bool = False
    pval_threshold: float = 5e-8
    clump_kb: int = 10_000
    clump_r2: float = 0.001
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
