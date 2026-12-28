# hormone2phenotype

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/izu0421/hormone2phenotype/blob/main/colab/hormone2phenotype_colab_app.ipynb)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://www.python.org/downloads/)
[![License: Academic Free / Paid Commercial](https://img.shields.io/badge/License-Academic%20Free%20%7C%20Paid%20Commercial-amber.svg)](LICENSE)

**From clinical hormone–phenotype observations to causal multi-organ endocrine circuits.**

**`hormone2phenotype`** is an independent open-source framework accompanying our menopausal sleep study ([`izu0421/sleepMenopause`](https://github.com/izu0421/sleepMenopause)). Given a simple biological query — **`(hormone, phenotype, sex)`** — it integrates four analytical layers into publication-ready figures, machine-readable tables, and an HTML summary report:

1. **Causal human genetics (Mendelian randomisation)** — Two-sample MR across FinnGen R13 and UK Biobank, plus a self-contained pure-Python MR engine with direct public GWAS downloaders (GWAS Catalog, CORNET, FinnGen R13, Neale Lab UKB) and custom GWAS file support.
2. **Multi-organ single-cell axis** — Queries **153 hormones across 37 human tissues** using the public Human Hormone Cell Atlas reference (Fei et al., 2026), evaluates donor-level linear mixed-effects (`lmer`) ageing trajectories in ovary and 11-female adrenal cortex, and optionally scores bundled or user-uploaded `.h5ad` datasets using the independent [`hormone2cell`](https://github.com/Teichlab/hormone2cell) package.
3. **Regulatory variant-to-gene circuit (AlphaGenome 2)** — Cell-type-conditioned variant-to-gene scoring across multi-donor female HCA cell pools with unbiased organ-enrichment testing and druggable target nomination (e.g. *VDR*, *CYB5A*, *SOAT1*, *CHRM1*).
4. **Publication-grade figures & report** — Automatically renders editable vector PDF/SVG + 300-DPI PNG figures (`fig1_mr_causality`, `fig2_single_cell_axis`, `fig_h2c_live`, `fig3_alphagenome_circuit`, `fig4_circuit_summary`), `tables/*.tsv`, `circuit_summary.json`, and a self-contained `report.html` dashboard.

---

## Launch in Google Colab (zero local setup)

Click the badge below to open the interactive **4-step Colab App** ([`colab/hormone2phenotype_colab_app.ipynb`](colab/hormone2phenotype_colab_app.ipynb)):

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/izu0421/hormone2phenotype/blob/main/colab/hormone2phenotype_colab_app.ipynb)

In Colab you can:
1. Install and load **`hormone2phenotype`** along with its optional single-cell dependencies (`anndata`, `scanpy`, and third-party `hormone2cell`) in one cell.
2. Choose any **(hormone, phenotype, sex)** from interactive dropdowns, download public GWAS summary statistics directly (or upload your own), and optionally load our bundled **3-organ female endocrine `.h5ad`** (`data/h5ad/female_endocrine_axis_demo.h5ad`), the `hormone2cell` pancreas demo `.h5ad`, or upload your own `.h5ad`.
3. Run Mendelian randomisation, multi-organ single-cell mapping (with optional `.h5ad` HPC/HRC scoring via `hormone2cell`), and AlphaGenome 2 regulatory circuit analysis.
4. Inspect all generated figures inline, preview `report.html`, and download a single `.zip` bundle with all vector PDFs/SVGs, tables, and the report.

---

## Bundled datasets & direct downloaders

This repository ships **cleaned, non-cached input datasets** right inside `data/` (~31 MB total) — **zero pre-computed MR or `lmer` result caches**; every statistical test is computed live from scratch on each run:

| Path | Size | Contents |
|------|------|----------|
| [`data/h5ad/female_ovary_adrenal_ageing.h5ad`](data/h5ad/female_ovary_adrenal_ageing.h5ad) | 16.3 MB | **226,986 cleaned female single cells/nuclei** across HCA Ovary (13 donors), Breast (132 donors), and 11-female 4-study normal Adrenal Cortex (ZG/ZF/ZR) × 37 steroidogenic/receptor/marker genes — used to fit **LIVE REML donor-level mixed-effects ageing models (`MixedLM`)** on every run. |
| [`data/h5ad/female_endocrine_axis_demo.h5ad`](data/h5ad/female_endocrine_axis_demo.h5ad) | 12.7 MB | **1,660 real female single cells/nuclei** × 28,056 HGNC genes (raw UMI counts) spanning **AdrenalGland**, **Ovary**, and **Hypothalamus** — formatted for optional whole-transcriptome single-cell scoring via `hormone2cell`. |
| `data/mr_snps/` | 0.14 MB | **10 cleaned, harmonised 1000G-EUR (`r² < 0.01`, 10 Mb) MR SNP tables** (UKB female `Bioavailable T` [170 SNPs] & `Total T` [271 SNPs] → FinnGen R13 `F5_INSOMNIA`, 5 FinnGen R13 MVMR matrices, Reverse MR, and external CORNET `Cortisol` → Depression benchmark) — IVW, Weighted Median, MR-Egger, MVMR, and Leave-One-Out are computed **100% live** from these SNPs. |
| `data/demo_gwas/` | 0.18 MB | **9 instant bundled real-GWAS hormone × disease SNP panels** (`Bioavailable T`, `SHBG`, `Cortisol` × `Insomnia`, `Sleep Disorders`, `Major Depression`, `BMI/Metabolic`) for <2 s live clumping, harmonisation, and MR in Colab. |
| `data/reference/hca_female_htc.csv.gz` | 2.1 MB | Human Hormone Cell Atlas receiving strengths across **153 hormones × 37 female tissues** (2,083 cell types) mapped to **19 curated disease & clinical phenotypes**. |
| `data/reference/ag2_multidonor/` | 0.3 MB | Raw per-variant AlphaGenome 2 API scores (45 variants × 33–50 female cell pools) for live Fisher enrichment and target nomination. |

For any other hormone or disease (31 verified full public GWAS including FinnGen R13 Alzheimer's, Type 2 Diabetes, Hypertension, Coronary Heart Disease, Atrial Fibrillation, Osteoporosis, Endometriosis, Autoimmune Hypothyroidism, Rheumatoid Arthritis, Migraine, Anxiety, Sleep Apnoea, Depression, Insomnia; Neale Lab UKB Female Breast Cancer, Asthma, BMI; Ruth et al. 2020; CORNET 2021), `hormone2phenotype.datasets` downloads summary statistics directly:

```python
import hormone2phenotype as h2p

# Inspect built-in public GWAS & single-cell .h5ad catalog
print(h2p.list_available_datasets())

# Download public GWAS summary stats on demand (resumable & cached)
exp_gwas = h2p.download_gwas("cortisol")
out_gwas = h2p.download_gwas("depression_ukb_female")

# Load bundled female 3-organ .h5ad ready for hormone2cell
adata = h2p.load_demo_h5ad("female_endocrine_axis")
```

---

## Local installation

```bash
git clone https://github.com/izu0421/hormone2phenotype.git
cd hormone2phenotype
pip install -e ".[singlecell]"
```

Or install directly from GitHub (the compact reference bundle and demo `.h5ad` auto-download on first use):

```bash
pip install "git+https://github.com/izu0421/hormone2phenotype.git#egg=hormone2phenotype[singlecell]"
```

---

## CLI quickstart

```bash
# 1. Flagship menopausal testosterone -> insomnia circuit + live hormone2cell on bundled 3-organ .h5ad
hormone2phenotype run \
  --hormone bioavailable_testosterone \
  --phenotype insomnia \
  --sex female \
  --h5ad female_endocrine_axis \
  --out outputs/bioT_insomnia_female

# 2. Download public GWAS on the fly (CORNET cortisol -> UKB female depression) and run end-to-end
hormone2phenotype run \
  --hormone cortisol \
  --phenotype mood_depression \
  --sex female \
  --download-exposure cortisol \
  --download-outcome depression_ukb_female \
  --h5ad female_endocrine_axis \
  --out outputs/cortisol_depression_female

# 3. Supply your own GWAS summary statistics and/or custom .h5ad file
hormone2phenotype run \
  --hormone cortisol \
  --phenotype mood_depression \
  --sex female \
  --exposure-gwas cortisol_gwas.tsv.gz \
  --outcome-gwas depression_gwas.tsv.gz \
  --h5ad my_tissue.h5ad \
  --out outputs/custom_run

# 4. Explore available hormones, phenotypes, datasets, and environment
hormone2phenotype check-env
hormone2phenotype list-hormones
hormone2phenotype list-phenotypes
hormone2phenotype list-datasets
```

---

## Python API

```python
import hormone2phenotype as h2p

paths = h2p.DataPaths.discover(h5ad="female_endocrine_axis")
res = h2p.run_pipeline(h2p.RunConfig(
    hormone="bioavailable_testosterone",
    phenotype="insomnia",
    sex="female",
    out_dir="outputs/demo",
    paths=paths,
))
print(res.summary_json, res.report_html)
```

---

## Outputs

```text
<out_dir>/
├── fig1_mr_causality.{pdf,png,svg}        # MR forest plot + table + SNP scatter
├── fig2_single_cell_axis.{pdf,png,svg}    # HCA pan-tissue + donor lmer ageing + target cell types
├── fig_h2c_live.{pdf,png,svg}             # Live hormone2cell HPC & HRC scores on .h5ad (when supplied)
├── fig3_alphagenome_circuit.{pdf,png,svg} # Unbiased organ enrichment + lollipops + cell-type heatmap
├── fig4_circuit_summary.{pdf,png,svg}     # Automated graphical abstract
├── report.html                            # Self-contained visual summary dashboard
├── circuit_summary.json                   # Machine-readable circuit statistics
└── tables/
    ├── mr_summary.tsv
    ├── mr_harmonised_snps.tsv
    ├── hca_tissue_summary.tsv
    ├── hca_target_celltypes.tsv
    ├── h2c_hpc_all.tsv
    ├── h2c_hrc_all.tsv
    └── ag2_curated_loci.tsv
```

---

## Accompanying study

- **Menopausal sleep study analysis code:** [`izu0421/sleepMenopause`](https://github.com/izu0421/sleepMenopause)

## Third-party tools and public resources used

`hormone2phenotype` is an independent software package and study. It integrates several independent third-party packages and public datasets — please cite them directly if used in your work:

- **Single-cell hormone scoring and reference atlas:** [`Teichlab/hormone2cell`](https://github.com/Teichlab/hormone2cell) and the Human Hormone Cell Atlas (Fei et al., 2026)
- **Regulatory variant-to-gene prediction:** AlphaGenome 2
- **Public GWAS summary statistics:** FinnGen R13, UK Biobank (Neale Lab), Ruth et al. (2020), and CORNET (Crawford et al., 2021)

## License

Free for academic and non-commercial use with attribution. **Commercial use requires a paid commercial license** from the authors — see [`LICENSE`](LICENSE).
