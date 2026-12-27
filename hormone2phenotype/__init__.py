"""
hormone2phenotype
=================
End-to-end framework mapping a clinical (hormone, phenotype, sex) hypothesis
to a causal multi-organ endocrine circuit:

  1. Causal human genetics      (sex-stratified two-sample Mendelian randomisation)
  2. Multi-organ single-cell    (Hormone Cell Atlas + ageing lmer + optional .h5ad scoring via hormone2cell)
  3. Regulatory genomics        (cell-conditioned AlphaGenome 2 variant-to-gene mapping)
  4. Publication-grade figures  (MR forest/scatter, scRNA-seq axis, optional .h5ad scoring, AG2 circuit, HTML report)

Independent open-source package accompanying the `sleepMenopause` study;
optionally uses the independent `Teichlab/hormone2cell` package for single-cell scoring.
"""

__version__ = "0.2.0"

from .config import RunConfig, DataPaths
from .datasets import (
    DEMO_GWAS_PRESETS,
    PUBLIC_GWAS_CATALOG,
    PUBLIC_H5AD_CATALOG,
    download_file,
    download_gwas,
    ensure_reference_data,
    get_demo_gwas_pair,
    get_demo_h5ad_path,
    list_available_datasets,
    list_demo_gwas_presets,
    load_demo_h5ad,
)
from .h2c_bridge import (
    Hormone2CellResult,
    is_hormone2cell_available,
    prepare_anndata_for_hormone2cell,
    run_hormone2cell,
)
from .pipeline import PipelineResult, run_pipeline
from .registry import (
    resolve_hormone,
    resolve_phenotype,
    resolve_sex,
    list_supported_hormones,
    list_supported_phenotypes,
)

__all__ = [
    "__version__",
    "RunConfig",
    "DataPaths",
    "PipelineResult",
    "run_pipeline",
    "Hormone2CellResult",
    "is_hormone2cell_available",
    "prepare_anndata_for_hormone2cell",
    "run_hormone2cell",
    "DEMO_GWAS_PRESETS",
    "PUBLIC_GWAS_CATALOG",
    "PUBLIC_H5AD_CATALOG",
    "list_available_datasets",
    "list_demo_gwas_presets",
    "get_demo_gwas_pair",
    "download_file",
    "download_gwas",
    "get_demo_h5ad_path",
    "load_demo_h5ad",
    "ensure_reference_data",
    "resolve_hormone",
    "resolve_phenotype",
    "resolve_sex",
    "list_supported_hormones",
    "list_supported_phenotypes",
]
