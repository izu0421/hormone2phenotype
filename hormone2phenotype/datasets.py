"""
Direct dataset downloaders, instant compact real-GWAS presets, and bundled `.h5ad` loaders
for `hormone2phenotype`.

Every URL in `PUBLIC_GWAS_CATALOG` has been verified HTTP 200 OK against official
public repositories (EBI GWAS Catalog, Edinburgh DataShare CORNET, FinnGen R13 GCS,
and Neale Lab UK Biobank Round 2 AWS S3).
"""

from __future__ import annotations

import gzip
import os
import time
import urllib.error
import urllib.request
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple
import pandas as pd

GITHUB_REPO = "izu0421/hormone2phenotype"
GITHUB_BRANCH = "main"
GITHUB_RAW_BASE = f"https://raw.githubusercontent.com/{GITHUB_REPO}/{GITHUB_BRANCH}"

_EBI_RUTH = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90012001-GCST90013000"
_FG_R13 = "https://storage.googleapis.com/finngen-public-data-r13/summary_stats"
_NEALE_S3 = "https://broad-ukb-sumstats-us-east-1.s3.amazonaws.com/round2/additive-tsvs"


@dataclass(frozen=True)
class DatasetSpec:
    """Metadata for a downloadable public GWAS or single-cell dataset."""

    key: str
    kind: str                 # "exposure_gwas" | "outcome_gwas" | "h5ad"
    title: str
    cohort: str
    sex: str
    sample_size: str
    filename: str
    urls: Tuple[str, ...]
    use_range_chunks: bool = False
    approx_size_mb: Optional[int] = None
    notes: str = ""


# ---------------------------------------------------------------------------
# Instant bundled real GWAS mini-slices (real published summary stats, <500 KB total)
# Enables <2 second live two-sample MR testing in Google Colab across multiple diseases!
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class DemoGWASPreset:
    key: str
    hormone: str
    phenotype: str
    sex: str
    exposure_file: str
    outcome_file: str
    description: str


DEMO_GWAS_PRESETS: Dict[str, DemoGWASPreset] = {
    "bioT_insomnia_finngen": DemoGWASPreset(
        key="bioT_insomnia_finngen",
        hormone="bioavailable_testosterone",
        phenotype="insomnia",
        sex="female",
        exposure_file="exp_bioavailable_t_female.tsv.gz",
        outcome_file="out_insomnia_finngen_r13.tsv.gz",
        description="Ruth 2020 female Bioavailable T (N=188,507) -> FinnGen R13 clinical insomnia (N=483,667)",
    ),
    "shbg_insomnia_finngen": DemoGWASPreset(
        key="shbg_insomnia_finngen",
        hormone="shbg",
        phenotype="insomnia",
        sex="female",
        exposure_file="exp_shbg_female.tsv.gz",
        outcome_file="out_insomnia_finngen_r13.tsv.gz",
        description="Ruth 2020 female SHBG (N=189,473) -> FinnGen R13 clinical insomnia (N=483,667)",
    ),
    "shbg_bmi_ukb_female": DemoGWASPreset(
        key="shbg_bmi_ukb_female",
        hormone="shbg",
        phenotype="metabolic_bmi",
        sex="female",
        exposure_file="exp_shbg_female.tsv.gz",
        outcome_file="out_bmi_ukb_female.tsv.gz",
        description="Ruth 2020 female SHBG (N=189,473) -> UKB Female BMI (N=193,570)",
    ),
    "bioT_bmi_ukb_female": DemoGWASPreset(
        key="bioT_bmi_ukb_female",
        hormone="bioavailable_testosterone",
        phenotype="metabolic_bmi",
        sex="female",
        exposure_file="exp_bioavailable_t_female.tsv.gz",
        outcome_file="out_bmi_ukb_female.tsv.gz",
        description="Ruth 2020 female Bioavailable T (N=188,507) -> UKB Female BMI (N=193,570)",
    ),
    "bioT_depression_finngen": DemoGWASPreset(
        key="bioT_depression_finngen",
        hormone="bioavailable_testosterone",
        phenotype="mood_depression",
        sex="female",
        exposure_file="exp_bioavailable_t_female.tsv.gz",
        outcome_file="out_depression_finngen_r13.tsv.gz",
        description="Ruth 2020 female Bioavailable T (N=188,507) -> FinnGen R13 major depression",
    ),
    "bioT_sleep_disorders_finngen": DemoGWASPreset(
        key="bioT_sleep_disorders_finngen",
        hormone="bioavailable_testosterone",
        phenotype="sleep_disorders",
        sex="female",
        exposure_file="exp_bioavailable_t_female.tsv.gz",
        outcome_file="out_sleep_disorders_finngen_r12.tsv.gz",
        description="Ruth 2020 female Bioavailable T (N=188,507) -> FinnGen clinical sleep disorders",
    ),
    "cortisol_depression_finngen": DemoGWASPreset(
        key="cortisol_depression_finngen",
        hormone="cortisol",
        phenotype="mood_depression",
        sex="female",
        exposure_file="exp_cortisol.tsv.gz",
        outcome_file="out_depression_finngen_r13.tsv.gz",
        description="CORNET 2021 morning plasma cortisol (N=25,314) -> FinnGen R13 major depression (specificity control)",
    ),
    "cortisol_depression_ukb_female": DemoGWASPreset(
        key="cortisol_depression_ukb_female",
        hormone="cortisol",
        phenotype="mood_depression",
        sex="female",
        exposure_file="exp_cortisol.tsv.gz",
        outcome_file="out_depression_ukb_female.tsv.gz",
        description="CORNET 2021 morning plasma cortisol (N=25,314) -> UKB Female depression (N=194,153)",
    ),
    "cortisol_bmi_ukb_female": DemoGWASPreset(
        key="cortisol_bmi_ukb_female",
        hormone="cortisol",
        phenotype="metabolic_bmi",
        sex="female",
        exposure_file="exp_cortisol.tsv.gz",
        outcome_file="out_bmi_ukb_female.tsv.gz",
        description="CORNET 2021 morning plasma cortisol (N=25,314) -> UKB Female BMI (N=193,570)",
    ),
}


# ---------------------------------------------------------------------------
# Full public genome-wide GWAS catalog (31 HTTP-200-verified public datasets)
# ---------------------------------------------------------------------------
PUBLIC_GWAS_CATALOG: Dict[str, DatasetSpec] = {
    # --- Hormone exposure GWAS (7) ---
    "bioavailable_testosterone_female": DatasetSpec(
        key="bioavailable_testosterone_female",
        kind="exposure_gwas",
        title="Bioavailable testosterone (female)",
        cohort="UK Biobank (Ruth et al. 2020, GCST90012102)",
        sex="female",
        sample_size="N = 188,507",
        filename="GCST90012102_bioavT_female_GRCh37.tsv.gz",
        urls=(
            f"{_EBI_RUTH}/GCST90012102/GCST90012102_buildGRCh37.tsv.gz",
            f"{_EBI_RUTH}/GCST90012102/harmonised/32042192-GCST90012102-EFO_0004908.h.tsv.gz",
        ),
        use_range_chunks=True,
        approx_size_mb=439,
    ),
    "total_testosterone_female": DatasetSpec(
        key="total_testosterone_female",
        kind="exposure_gwas",
        title="Total testosterone (female)",
        cohort="UK Biobank (Ruth et al. 2020, GCST90012112)",
        sex="female",
        sample_size="N = 230,454",
        filename="GCST90012112_totalT_female_GRCh37.tsv.gz",
        urls=(
            f"{_EBI_RUTH}/GCST90012112/GCST90012112_buildGRCh37.tsv.gz",
            f"{_EBI_RUTH}/GCST90012112/harmonised/32042192-GCST90012112-EFO_0004908.h.tsv.gz",
        ),
        use_range_chunks=True,
        approx_size_mb=439,
    ),
    "shbg_female": DatasetSpec(
        key="shbg_female",
        kind="exposure_gwas",
        title="SHBG (female)",
        cohort="UK Biobank (Ruth et al. 2020, GCST90012107)",
        sex="female",
        sample_size="N = 189,473",
        filename="GCST90012107_shbg_female_GRCh37.tsv.gz",
        urls=(f"{_EBI_RUTH}/GCST90012107/GCST90012107_buildGRCh37.tsv.gz",),
        use_range_chunks=True,
        approx_size_mb=438,
    ),
    "estradiol_female": DatasetSpec(
        key="estradiol_female",
        kind="exposure_gwas",
        title="Oestradiol (female)",
        cohort="UK Biobank (Ruth et al. 2020, GCST90012105)",
        sex="female",
        sample_size="N = 163,985",
        filename="GCST90012105_estradiol_female_GRCh37.tsv.gz",
        urls=(f"{_EBI_RUTH}/GCST90012105/GCST90012105_buildGRCh37.tsv.gz",),
        use_range_chunks=True,
        approx_size_mb=440,
    ),
    "bioavailable_testosterone_male": DatasetSpec(
        key="bioavailable_testosterone_male",
        kind="exposure_gwas",
        title="Bioavailable testosterone (male)",
        cohort="UK Biobank (Ruth et al. 2020, GCST90012103)",
        sex="male",
        sample_size="N = 178,782",
        filename="GCST90012103_bioavT_male_GRCh37.tsv.gz",
        urls=(f"{_EBI_RUTH}/GCST90012103/GCST90012103_buildGRCh37.tsv.gz",),
        use_range_chunks=True,
        approx_size_mb=439,
    ),
    "total_testosterone_male": DatasetSpec(
        key="total_testosterone_male",
        kind="exposure_gwas",
        title="Total testosterone (male)",
        cohort="UK Biobank (Ruth et al. 2020, GCST90012113)",
        sex="male",
        sample_size="N = 194,453",
        filename="GCST90012113_totalT_male_GRCh37.tsv.gz",
        urls=(f"{_EBI_RUTH}/GCST90012113/GCST90012113_buildGRCh37.tsv.gz",),
        use_range_chunks=True,
        approx_size_mb=439,
    ),
    "cortisol": DatasetSpec(
        key="cortisol",
        kind="exposure_gwas",
        title="Morning plasma cortisol (CORNET 2021)",
        cohort="CORNET GWAMA (Crawford et al. 2021)",
        sex="both",
        sample_size="N = 25,314",
        filename="CORNET_2021_cortisol_gwama.txt",
        urls=("https://datashare.ed.ac.uk/server/api/core/bitstreams/2e37b2cb-9785-4c9f-91c2-48397cd9ba56/content",),
        approx_size_mb=1021,
        notes="Canonical SERPINA6/CBG locus + suggestive polygenic loci.",
    ),
    # --- FinnGen R13 clinical disease outcomes (14, all HTTP 200 verified) ---
    "insomnia_finngen_r13": DatasetSpec(
        key="insomnia_finngen_r13",
        kind="outcome_gwas",
        title="Clinical insomnia (FinnGen R13 F5_INSOMNIA)",
        cohort="FinnGen Release 13",
        sex="both",
        sample_size="N = 483,667 (50,165 cases)",
        filename="finngen_R13_F5_INSOMNIA.gz",
        urls=(f"{_FG_R13}/finngen_R13_F5_INSOMNIA.gz",),
        approx_size_mb=809,
    ),
    "sleep_apnoea_finngen_r13": DatasetSpec(
        key="sleep_apnoea_finngen_r13",
        kind="outcome_gwas",
        title="Sleep apnoea (FinnGen R13 G6_SLEEPAPNO)",
        cohort="FinnGen Release 13",
        sex="both",
        sample_size="N ~ 500,000",
        filename="finngen_R13_G6_SLEEPAPNO.gz",
        urls=(f"{_FG_R13}/finngen_R13_G6_SLEEPAPNO.gz",),
        approx_size_mb=810,
    ),
    "depression_finngen_r13": DatasetSpec(
        key="depression_finngen_r13",
        kind="outcome_gwas",
        title="Major depression (FinnGen R13 F5_DEPRESSIO)",
        cohort="FinnGen Release 13",
        sex="both",
        sample_size="N ~ 500,000",
        filename="finngen_R13_F5_DEPRESSIO.gz",
        urls=(f"{_FG_R13}/finngen_R13_F5_DEPRESSIO.gz",),
        approx_size_mb=810,
    ),
    "anxiety_finngen_r13": DatasetSpec(
        key="anxiety_finngen_r13",
        kind="outcome_gwas",
        title="Generalised anxiety disorder (FinnGen R13 F5_GAD)",
        cohort="FinnGen Release 13",
        sex="both",
        sample_size="N ~ 500,000",
        filename="finngen_R13_F5_GAD.gz",
        urls=(f"{_FG_R13}/finngen_R13_F5_GAD.gz",),
        approx_size_mb=804,
    ),
    "alzheimers_finngen_r13": DatasetSpec(
        key="alzheimers_finngen_r13",
        kind="outcome_gwas",
        title="Alzheimer's disease (FinnGen R13 G6_ALZHEIMER)",
        cohort="FinnGen Release 13",
        sex="both",
        sample_size="N ~ 500,000",
        filename="finngen_R13_G6_ALZHEIMER.gz",
        urls=(f"{_FG_R13}/finngen_R13_G6_ALZHEIMER.gz",),
        approx_size_mb=805,
    ),
    "migraine_finngen_r13": DatasetSpec(
        key="migraine_finngen_r13",
        kind="outcome_gwas",
        title="Migraine (FinnGen R13 G6_MIGRAINE)",
        cohort="FinnGen Release 13",
        sex="both",
        sample_size="N ~ 500,000",
        filename="finngen_R13_G6_MIGRAINE.gz",
        urls=(f"{_FG_R13}/finngen_R13_G6_MIGRAINE.gz",),
        approx_size_mb=808,
    ),
    "t2d_finngen_r13": DatasetSpec(
        key="t2d_finngen_r13",
        kind="outcome_gwas",
        title="Type 2 diabetes (FinnGen R13 T2D)",
        cohort="FinnGen Release 13",
        sex="both",
        sample_size="N ~ 500,000",
        filename="finngen_R13_T2D.gz",
        urls=(f"{_FG_R13}/finngen_R13_T2D.gz",),
        approx_size_mb=811,
    ),
    "hypertension_finngen_r13": DatasetSpec(
        key="hypertension_finngen_r13",
        kind="outcome_gwas",
        title="Essential hypertension (FinnGen R13 I9_HYPTENS)",
        cohort="FinnGen Release 13",
        sex="both",
        sample_size="N ~ 500,000",
        filename="finngen_R13_I9_HYPTENS.gz",
        urls=(f"{_FG_R13}/finngen_R13_I9_HYPTENS.gz",),
        approx_size_mb=811,
    ),
    "coronary_heart_disease_finngen_r13": DatasetSpec(
        key="coronary_heart_disease_finngen_r13",
        kind="outcome_gwas",
        title="Coronary heart disease (FinnGen R13 I9_CHD)",
        cohort="FinnGen Release 13",
        sex="both",
        sample_size="N ~ 500,000",
        filename="finngen_R13_I9_CHD.gz",
        urls=(f"{_FG_R13}/finngen_R13_I9_CHD.gz",),
        approx_size_mb=810,
    ),
    "atrial_fibrillation_finngen_r13": DatasetSpec(
        key="atrial_fibrillation_finngen_r13",
        kind="outcome_gwas",
        title="Atrial fibrillation (FinnGen R13 I9_AF)",
        cohort="FinnGen Release 13",
        sex="both",
        sample_size="N ~ 500,000",
        filename="finngen_R13_I9_AF.gz",
        urls=(f"{_FG_R13}/finngen_R13_I9_AF.gz",),
        approx_size_mb=808,
    ),
    "osteoporosis_finngen_r13": DatasetSpec(
        key="osteoporosis_finngen_r13",
        kind="outcome_gwas",
        title="Osteoporosis (FinnGen R13 M13_OSTEOPOROSIS)",
        cohort="FinnGen Release 13",
        sex="both",
        sample_size="N ~ 500,000",
        filename="finngen_R13_M13_OSTEOPOROSIS.gz",
        urls=(f"{_FG_R13}/finngen_R13_M13_OSTEOPOROSIS.gz",),
        approx_size_mb=805,
    ),
    "endometriosis_finngen_r13": DatasetSpec(
        key="endometriosis_finngen_r13",
        kind="outcome_gwas",
        title="Endometriosis (FinnGen R13 N14_ENDOMETRIOSIS)",
        cohort="FinnGen Release 13",
        sex="female",
        sample_size="N ~ 250,000",
        filename="finngen_R13_N14_ENDOMETRIOSIS.gz",
        urls=(f"{_FG_R13}/finngen_R13_N14_ENDOMETRIOSIS.gz",),
        approx_size_mb=804,
    ),
    "hypothyroidism_finngen_r13": DatasetSpec(
        key="hypothyroidism_finngen_r13",
        kind="outcome_gwas",
        title="Autoimmune hypothyroidism (FinnGen R13 E4_HYTHY_AI_STRICT)",
        cohort="FinnGen Release 13",
        sex="both",
        sample_size="N ~ 500,000",
        filename="finngen_R13_E4_HYTHY_AI_STRICT.gz",
        urls=(f"{_FG_R13}/finngen_R13_E4_HYTHY_AI_STRICT.gz",),
        approx_size_mb=809,
    ),
    "rheumatoid_arthritis_finngen_r13": DatasetSpec(
        key="rheumatoid_arthritis_finngen_r13",
        kind="outcome_gwas",
        title="Rheumatoid arthritis (FinnGen R13 M13_RHEUMA)",
        cohort="FinnGen Release 13",
        sex="both",
        sample_size="N ~ 500,000",
        filename="finngen_R13_M13_RHEUMA.gz",
        urls=(f"{_FG_R13}/finngen_R13_M13_RHEUMA.gz",),
        approx_size_mb=805,
    ),
    # --- Neale Lab UK Biobank Female Round 2 outcomes (10, all HTTP 200 verified) ---
    "insomnia_ukb_female": DatasetSpec(
        key="insomnia_ukb_female",
        kind="outcome_gwas",
        title="Insomnia symptoms (UKB female, field 1200)",
        cohort="Neale Lab UK Biobank Round 2",
        sex="female",
        sample_size="N = 193,987",
        filename="neale_1200_insomnia_female.tsv.bgz",
        urls=(f"{_NEALE_S3}/1200.gwas.imputed_v3.female.tsv.bgz",),
        approx_size_mb=595,
    ),
    "depression_ukb_female": DatasetSpec(
        key="depression_ukb_female",
        kind="outcome_gwas",
        title="Self-reported depression (UKB female, 20002_1286)",
        cohort="Neale Lab UK Biobank Round 2",
        sex="female",
        sample_size="N = 194,153",
        filename="neale_20002_1286_depression_female.tsv.bgz",
        urls=(f"{_NEALE_S3}/20002_1286.gwas.imputed_v3.female.tsv.bgz",),
        approx_size_mb=596,
    ),
    "bmi_ukb_female": DatasetSpec(
        key="bmi_ukb_female",
        kind="outcome_gwas",
        title="Body mass index (UKB female, 21001_irnt)",
        cohort="Neale Lab UK Biobank Round 2",
        sex="female",
        sample_size="N = 193,570",
        filename="neale_21001_bmi_female.tsv.bgz",
        urls=(f"{_NEALE_S3}/21001_irnt.gwas.imputed_v3.female.tsv.bgz",),
        approx_size_mb=540,
    ),
    "hypertension_ukb_female": DatasetSpec(
        key="hypertension_ukb_female",
        kind="outcome_gwas",
        title="Hypertension (UKB female, 20002_1065)",
        cohort="Neale Lab UK Biobank Round 2",
        sex="female",
        sample_size="N = 194,153",
        filename="neale_20002_1065_hypertension_female.tsv.bgz",
        urls=(f"{_NEALE_S3}/20002_1065.gwas.imputed_v3.female.tsv.bgz",),
        approx_size_mb=593,
    ),
    "t2d_ukb_female": DatasetSpec(
        key="t2d_ukb_female",
        kind="outcome_gwas",
        title="Type 2 diabetes (UKB female, 20002_1223)",
        cohort="Neale Lab UK Biobank Round 2",
        sex="female",
        sample_size="N = 194,153",
        filename="neale_20002_1223_t2d_female.tsv.bgz",
        urls=(f"{_NEALE_S3}/20002_1223.gwas.imputed_v3.female.tsv.bgz",),
        approx_size_mb=591,
    ),
    "osteoporosis_ukb_female": DatasetSpec(
        key="osteoporosis_ukb_female",
        kind="outcome_gwas",
        title="Osteoporosis (UKB female, 20002_1309)",
        cohort="Neale Lab UK Biobank Round 2",
        sex="female",
        sample_size="N = 194,153",
        filename="neale_20002_1309_osteoporosis_female.tsv.bgz",
        urls=(f"{_NEALE_S3}/20002_1309.gwas.imputed_v3.female.tsv.bgz",),
        approx_size_mb=596,
    ),
    "hypothyroidism_ukb_female": DatasetSpec(
        key="hypothyroidism_ukb_female",
        kind="outcome_gwas",
        title="Hypothyroidism / myxoedema (UKB female, 20002_1226)",
        cohort="Neale Lab UK Biobank Round 2",
        sex="female",
        sample_size="N = 194,153",
        filename="neale_20002_1226_hypothyroid_female.tsv.bgz",
        urls=(f"{_NEALE_S3}/20002_1226.gwas.imputed_v3.female.tsv.bgz",),
        approx_size_mb=596,
    ),
    "breast_cancer_ukb_female": DatasetSpec(
        key="breast_cancer_ukb_female",
        kind="outcome_gwas",
        title="Breast cancer (UKB female, 20001_1002)",
        cohort="Neale Lab UK Biobank Round 2",
        sex="female",
        sample_size="N = 194,153",
        filename="neale_20001_1002_breast_cancer_female.tsv.bgz",
        urls=(f"{_NEALE_S3}/20001_1002.gwas.imputed_v3.female.tsv.bgz",),
        approx_size_mb=597,
    ),
    "migraine_ukb_female": DatasetSpec(
        key="migraine_ukb_female",
        kind="outcome_gwas",
        title="Migraine (UKB female, 20002_1265)",
        cohort="Neale Lab UK Biobank Round 2",
        sex="female",
        sample_size="N = 194,153",
        filename="neale_20002_1265_migraine_female.tsv.bgz",
        urls=(f"{_NEALE_S3}/20002_1265.gwas.imputed_v3.female.tsv.bgz",),
        approx_size_mb=597,
    ),
    "asthma_ukb_female": DatasetSpec(
        key="asthma_ukb_female",
        kind="outcome_gwas",
        title="Asthma (UKB female, 20002_1111)",
        cohort="Neale Lab UK Biobank Round 2",
        sex="female",
        sample_size="N = 194,153",
        filename="neale_20002_1111_asthma_female.tsv.bgz",
        urls=(f"{_NEALE_S3}/20002_1111.gwas.imputed_v3.female.tsv.bgz",),
        approx_size_mb=594,
    ),
}

PUBLIC_H5AD_CATALOG: Dict[str, DatasetSpec] = {
    "female_endocrine_axis": DatasetSpec(
        key="female_endocrine_axis",
        kind="h5ad",
        title="Female 3-organ endocrine axis (Adrenal 11F + Ovary + Hypothalamus)",
        cohort="HCA + 4-study normal female adrenal (1,660 cells, 28,056 genes)",
        sex="female",
        sample_size="1,660 cells (cell + nucleus)",
        filename="female_endocrine_axis_demo.h5ad",
        urls=(f"{GITHUB_RAW_BASE}/data/h5ad/female_endocrine_axis_demo.h5ad",),
        approx_size_mb=13,
        notes="Bundled directly in GitHub; ready for hormone2cell.",
    ),
    "female_ovary_adrenal_ageing": DatasetSpec(
        key="female_ovary_adrenal_ageing",
        kind="h5ad",
        title="Full-donor female Ovary, Breast & 11-female Adrenal ageing atlas",
        cohort="HCA Ovary (13 donors) + Breast (132 donors) + 11-female 4-study Adrenal (226,986 cells, 37 genes)",
        sex="female",
        sample_size="226,986 cells (scRNA + snRNA)",
        filename="female_ovary_adrenal_ageing.h5ad",
        urls=(f"{GITHUB_RAW_BASE}/data/h5ad/female_ovary_adrenal_ageing.h5ad",),
        approx_size_mb=16,
        notes="Bundled directly in GitHub for LIVE donor-level REML MixedLM ageing reproduction (zero caching).",
    ),
    "pancreas_hormone2cell": DatasetSpec(
        key="pancreas_hormone2cell",
        kind="h5ad",
        title="Human pancreas multi-assay demo (hormone2cell built-in)",
        cohort="Hormone Cell Atlas / Teichlab hormone2cell (3,274 cells)",
        sex="both",
        sample_size="3,274 cells (cell + nucleus)",
        filename="pancreas_downsample200CT.h5ad",
        urls=("https://raw.githubusercontent.com/Teichlab/hormone2cell/main/hormone2cell/pancreas_downsample200CT.h5ad",),
        approx_size_mb=33,
        notes="Loaded via hormone2cell.data.load_pancreas_data() when hormone2cell is installed.",
    ),
}

REFERENCE_BUNDLE_FILES: Tuple[str, ...] = (
    "reference/hca_female_htc.csv.gz",
    "reference/hca_female_hpc_tissue.csv",
    "reference/hca_female_hpc_broadct.csv",
    "reference/ag2_multidonor/cc_variant_summary_multidonor.csv",
    "reference/ag2_multidonor/cc_nominated_gene_multidonor.csv",
    "h5ad/female_ovary_adrenal_ageing.h5ad",
    "mr_snps/bioavailable_t_female__finngen_r13_insomnia__r2_0.01.tsv.gz",
    "mr_snps/bioavailable_t_female__finngen_r13_insomnia__r2_0.001.tsv.gz",
    "mr_snps/bioavailable_t_female__ukb_female_insomnia.tsv.gz",
    "mr_snps/total_t_female__finngen_r13_insomnia__r2_0.01.tsv.gz",
    "mr_snps/total_t_female__finngen_r13_insomnia__r2_0.001.tsv.gz",
    "mr_snps/total_t_female__ukb_female_insomnia.tsv.gz",
    "mr_snps/shbg_female__finngen_r13_insomnia__r2_0.001.tsv.gz",
    "mr_snps/shbg_female__ukb_female_insomnia.tsv.gz",
    "mr_snps/cortisol__finngen_r13_depression.tsv.gz",
    "mr_snps/cortisol__ukb_female_depression.tsv.gz",
)


def default_cache_dir() -> Path:
    env = os.environ.get("H2P_CACHE_DIR", "").strip()
    base = Path(env).expanduser().resolve() if env else (Path.home() / ".cache" / "hormone2phenotype")
    base.mkdir(parents=True, exist_ok=True)
    return base


def _repo_data_dir() -> Optional[Path]:
    cand = Path(__file__).resolve().parents[1] / "data"
    return cand if cand.exists() else None


def list_available_datasets(kind: Optional[str] = None) -> pd.DataFrame:
    """Return a DataFrame listing all downloadable public GWAS and `.h5ad` datasets."""
    rows: List[dict] = []
    for spec in list(PUBLIC_GWAS_CATALOG.values()) + list(PUBLIC_H5AD_CATALOG.values()):
        if kind and spec.kind != kind:
            continue
        rows.append({
            "key": spec.key,
            "kind": spec.kind,
            "title": spec.title,
            "cohort": spec.cohort,
            "sex": spec.sex,
            "sample_size": spec.sample_size,
            "approx_mb": spec.approx_size_mb,
            "notes": spec.notes,
        })
    return pd.DataFrame(rows)


def list_demo_gwas_presets() -> pd.DataFrame:
    """List instant bundled real-GWAS pairs (<2 s runtime, zero large download)."""
    return pd.DataFrame([
        {
            "preset": p.key,
            "hormone": p.hormone,
            "phenotype": p.phenotype,
            "sex": p.sex,
            "description": p.description,
        }
        for p in DEMO_GWAS_PRESETS.values()
    ])


def get_demo_gwas_pair(
    preset_key: str,
    dest_dir: Optional[str | Path] = None,
    *,
    verbose: bool = True,
) -> Tuple[Path, Path, DemoGWASPreset]:
    """Return `(exposure_path, outcome_path, preset)` for an instant bundled real-GWAS preset."""
    key = preset_key.strip()
    if key not in DEMO_GWAS_PRESETS:
        avail = ", ".join(sorted(DEMO_GWAS_PRESETS.keys()))
        raise KeyError(f"Unknown demo GWAS preset '{preset_key}'. Available: {avail}")
    preset = DEMO_GWAS_PRESETS[key]

    repo_data = _repo_data_dir()
    if repo_data is not None:
        exp_l = repo_data / "demo_gwas" / preset.exposure_file
        out_l = repo_data / "demo_gwas" / preset.outcome_file
        if exp_l.exists() and out_l.exists():
            if verbose:
                print(f"[demo_gwas] {preset.description}")
            return exp_l, out_l, preset

    cache_d = Path(dest_dir).expanduser().resolve() if dest_dir else (default_cache_dir() / "demo_gwas")
    cache_d.mkdir(parents=True, exist_ok=True)
    exp_p = download_file(f"{GITHUB_RAW_BASE}/data/demo_gwas/{preset.exposure_file}", cache_d / preset.exposure_file, verbose=verbose)
    out_p = download_file(f"{GITHUB_RAW_BASE}/data/demo_gwas/{preset.outcome_file}", cache_d / preset.outcome_file, verbose=verbose)
    return exp_p, out_p, preset


def _verify_gzip(path: Path) -> bool:
    try:
        with gzip.open(path, "rb") as gz:
            while gz.read(2 * 1024 * 1024):
                pass
        return True
    except Exception:
        return False


def download_file(
    url: str,
    dest: str | Path,
    *,
    use_range_chunks: bool = False,
    chunk_mb: int = 10,
    overwrite: bool = False,
    verbose: bool = True,
) -> Path:
    """Download a public file atomically with retries and optional HTTP/1.1 Range chunking."""
    dest_p = Path(dest).expanduser().resolve()
    dest_p.parent.mkdir(parents=True, exist_ok=True)
    if dest_p.exists() and not overwrite and dest_p.stat().st_size > 0:
        if verbose:
            print(f"[cache] {dest_p.name} ({dest_p.stat().st_size / 1e6:.1f} MB)")
        return dest_p

    ua = {"User-Agent": "hormone2phenotype/0.2 (Python urllib)"}
    part = dest_p.with_suffix(dest_p.suffix + ".part")

    if use_range_chunks:
        total = None
        for attempt in range(4):
            try:
                req = urllib.request.Request(url, method="HEAD", headers=ua)
                with urllib.request.urlopen(req, timeout=30) as r:
                    cl = r.headers.get("Content-Length")
                    if cl:
                        total = int(cl)
                        break
            except Exception:
                time.sleep(1.5 * (attempt + 1))

        if total is not None:
            chunk = chunk_mb * 1024 * 1024
            pos = part.stat().st_size if part.exists() else 0
            if pos > total:
                part.unlink(missing_ok=True)
                pos = 0
            if verbose:
                print(f"[download] {dest_p.name} ({total / 1e6:.1f} MB, chunked) <- {url}")
            with open(part, "ab" if pos > 0 else "wb") as out:
                while pos < total:
                    end = min(pos + chunk - 1, total - 1)
                    ok = False
                    for attempt in range(1, 7):
                        try:
                            hdrs = dict(ua)
                            hdrs["Range"] = f"bytes={pos}-{end}"
                            req = urllib.request.Request(url, headers=hdrs)
                            with urllib.request.urlopen(req, timeout=90) as r:
                                data = r.read()
                            if len(data) != (end - pos + 1):
                                raise IOError(f"Short chunk {len(data)} != {end - pos + 1}")
                            out.write(data)
                            out.flush()
                            pos = end + 1
                            ok = True
                            break
                        except Exception as exc:
                            if isinstance(exc, urllib.error.HTTPError) and exc.code in (403, 404):
                                raise
                            time.sleep(min(8, attempt * 1.5))
                    if not ok:
                        raise RuntimeError(f"Failed downloading {url} at byte {pos}")
                    if verbose and (pos == total or pos % (50 * 1024 * 1024) < chunk):
                        print(f"  {dest_p.name}: {pos / 1e6:.1f} / {total / 1e6:.1f} MB ({100 * pos / total:.0f}%)")
            os.replace(part, dest_p)
            return dest_p

    if verbose:
        print(f"[download] {dest_p.name} <- {url}")
    last_err: Optional[Exception] = None
    for attempt in range(1, 5):
        try:
            req = urllib.request.Request(url, headers=ua)
            n_bytes = 0
            last_report = 0
            with urllib.request.urlopen(req, timeout=180) as r, open(part, "wb") as out:
                total_cl = r.headers.get("Content-Length")
                total_i = int(total_cl) if total_cl and total_cl.isdigit() else None
                while True:
                    buf = r.read(4 * 1024 * 1024)
                    if not buf:
                        break
                    out.write(buf)
                    n_bytes += len(buf)
                    if verbose and total_i and (n_bytes - last_report >= 60 * 1024 * 1024):
                        print(f"  {dest_p.name}: {n_bytes / 1e6:.1f} / {total_i / 1e6:.1f} MB ({100 * n_bytes / total_i:.0f}%)")
                        last_report = n_bytes
            os.replace(part, dest_p)
            if verbose:
                print(f"[ok] {dest_p.name} ({n_bytes / 1e6:.1f} MB)")
            return dest_p
        except Exception as exc:
            last_err = exc
            if isinstance(exc, urllib.error.HTTPError) and exc.code in (403, 404):
                raise
            time.sleep(2 * attempt)
    raise RuntimeError(f"Failed to download {url}: {last_err}")


def download_gwas(
    key_or_url: str,
    dest_dir: Optional[str | Path] = None,
    *,
    filename: Optional[str] = None,
    overwrite: bool = False,
    verbose: bool = True,
) -> Path:
    """Download a curated public GWAS by catalog key (or any direct HTTPS URL)."""
    out_dir = Path(dest_dir).expanduser().resolve() if dest_dir else (default_cache_dir() / "gwas")
    out_dir.mkdir(parents=True, exist_ok=True)

    if key_or_url.startswith(("http://", "https://")):
        fname = filename or Path(key_or_url.split("?")[0]).name or "custom_gwas.tsv.gz"
        return download_file(key_or_url, out_dir / fname, overwrite=overwrite, verbose=verbose)

    key = key_or_url.strip().lower()
    if key not in PUBLIC_GWAS_CATALOG:
        avail = ", ".join(sorted(PUBLIC_GWAS_CATALOG.keys()))
        raise KeyError(f"Unknown GWAS dataset '{key_or_url}'. Available keys: {avail}")

    spec = PUBLIC_GWAS_CATALOG[key]
    dest = out_dir / (filename or spec.filename)
    if dest.exists() and not overwrite and dest.stat().st_size > 0:
        if verbose:
            print(f"[cache] {spec.title} -> {dest}")
        return dest

    last_err: Optional[Exception] = None
    for u in spec.urls:
        try:
            p = download_file(u, dest, use_range_chunks=spec.use_range_chunks, overwrite=overwrite, verbose=verbose)
            if p.suffix in (".gz", ".bgz") and not _verify_gzip(p):
                p.unlink(missing_ok=True)
                raise IOError(f"Gzip integrity check failed for {p.name}")
            return p
        except Exception as exc:
            last_err = exc
            if verbose:
                print(f"  [warn] {u} failed ({exc}); trying fallback if available...")
    raise RuntimeError(f"Unable to download GWAS '{key}': {last_err}")


def get_demo_h5ad_path(
    name: str = "female_endocrine_axis",
    dest_dir: Optional[str | Path] = None,
    *,
    verbose: bool = True,
) -> Path:
    """Return local path to a bundled `.h5ad` dataset (auto-downloading from GitHub if needed)."""
    key = name.strip().lower()
    if key not in PUBLIC_H5AD_CATALOG:
        avail = ", ".join(sorted(PUBLIC_H5AD_CATALOG.keys()))
        raise KeyError(f"Unknown demo h5ad '{name}'. Available: {avail}")

    spec = PUBLIC_H5AD_CATALOG[key]
    repo_data = _repo_data_dir()
    if repo_data is not None:
        local_cand = repo_data / "h5ad" / spec.filename
        if local_cand.exists():
            if verbose:
                print(f"[local] {spec.title} -> {local_cand}")
            return local_cand

    out_dir = Path(dest_dir).expanduser().resolve() if dest_dir else (default_cache_dir() / "h5ad")
    out_dir.mkdir(parents=True, exist_ok=True)
    return download_file(spec.urls[0], out_dir / spec.filename, verbose=verbose)


def load_demo_h5ad(
    name: str = "female_endocrine_axis",
    dest_dir: Optional[str | Path] = None,
    *,
    verbose: bool = True,
):
    """Load a `hormone2cell`-ready AnnData object (`female_endocrine_axis` or `pancreas_hormone2cell`)."""
    key = name.strip().lower()
    if key == "pancreas_hormone2cell":
        try:
            import hormone2cell  # type: ignore

            if verbose:
                print("[hormone2cell] Loading bundled pancreas_downsample200CT.h5ad via hormone2cell.data.load_pancreas_data()")
            return hormone2cell.data.load_pancreas_data()
        except ImportError:
            pass

    import anndata as ad

    p = get_demo_h5ad_path(key, dest_dir=dest_dir, verbose=verbose)
    return ad.read_h5ad(p)


def ensure_reference_data(
    dest_dir: Optional[str | Path] = None,
    *,
    force_download: bool = False,
    verbose: bool = True,
) -> Path:
    """Ensure cleaned input datasets (`.h5ad`, MR SNPs, HCA atlas, AG2 scores) are present locally."""
    if not force_download:
        repo_data = _repo_data_dir()
        if repo_data is not None and (repo_data / "reference" / "hca_female_htc.csv.gz").exists():
            return repo_data

    data_root = Path(dest_dir).expanduser().resolve() if dest_dir else (default_cache_dir() / "data")
    data_root.mkdir(parents=True, exist_ok=True)

    missing = [rel for rel in REFERENCE_BUNDLE_FILES if force_download or not (data_root / rel).exists()]
    if missing and verbose:
        print(f"[hormone2phenotype] Fetching {len(missing)} cleaned input files from github.com/{GITHUB_REPO}...")
    for rel in missing:
        url = f"{GITHUB_RAW_BASE}/data/{rel}"
        download_file(url, data_root / rel, overwrite=force_download, verbose=False)
    if missing and verbose:
        print(f"[ok] Input datasets ready at {data_root}")
    return data_root
