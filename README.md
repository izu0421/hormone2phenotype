# hormone2phenotype

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/izu0421/hormone2phenotype/blob/main/colab/hormone2phenotype_colab_app.ipynb)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://www.python.org/downloads/)
[![License: Academic Free / Paid Commercial](https://img.shields.io/badge/License-Academic%20Free%20%7C%20Paid%20Commercial-amber.svg)](LICENSE)

Map any **`(hormone, phenotype, sex)`** hypothesis to a causal multi-organ endocrine circuit — from genetics to single cells to regulatory targets.

1. **Causal genetics (MR)** — Live two-sample MR (IVW, weighted median, MR-Egger, MVMR, leave-one-out) on bundled 1000G-EUR SNPs, direct FinnGen R13 / UKB / GWAS Catalog downloads, or custom GWAS files.
2. **Single-cell axis** — Pan-tissue reception across **153 hormones × 37 tissues** (Human Hormone Cell Atlas), live donor-level REML mixed-effects (`MixedLM`) ageing from cleaned `.h5ad`, and optional `.h5ad` HPC/HRC scoring via [`hormone2cell`](https://github.com/Teichlab/hormone2cell).
3. **Regulatory circuit (AlphaGenome 2)** — Cell-type-conditioned variant-to-gene enrichment and target nomination.
4. **Outputs** — Vector figures (`PDF`/`SVG`/`PNG`), `tables/*.tsv`, `circuit_summary.json`, and `report.html`.

---

## Launch in Google Colab

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/izu0421/hormone2phenotype/blob/main/colab/hormone2phenotype_colab_app.ipynb)

Open [`colab/hormone2phenotype_colab_app.ipynb`](colab/hormone2phenotype_colab_app.ipynb) and run **Setup → Query & Run → Figures → Download ZIP** (zero local install).

---

## Local Install & Quickstart

```bash
git clone https://github.com/izu0421/hormone2phenotype.git
cd hormone2phenotype
pip install -e ".[singlecell]"
```

**CLI**

```bash
# Flagship testosterone -> insomnia circuit + optional hormone2cell scoring
hormone2phenotype run \
  --hormone bioavailable_testosterone \
  --phenotype insomnia \
  --sex female \
  --h5ad female_endocrine_axis \
  --out outputs/bioT_insomnia_female

# Download public GWAS on the fly (or pass --exposure-gwas / --outcome-gwas)
hormone2phenotype run \
  --hormone cortisol \
  --phenotype mood_depression \
  --sex female \
  --download-exposure cortisol \
  --download-outcome depression_ukb_female \
  --out outputs/cortisol_depression_female

# Explore available hormones, phenotypes, and downloadable GWAS
hormone2phenotype list-hormones
hormone2phenotype list-phenotypes
hormone2phenotype list-datasets
```

**Python**

```python
import hormone2phenotype as h2p

res = h2p.run_pipeline(h2p.RunConfig(
    hormone="bioavailable_testosterone",
    phenotype="insomnia",
    sex="female",
    out_dir="outputs/demo",
    paths=h2p.DataPaths.discover(h5ad="female_endocrine_axis"),
))
print(res.report_html)
```

---

## Bundled Data (Zero Cached Results)

All MR estimators, mixed-effects ageing models, and enrichment tests run live from cleaned inputs in `data/` (~31 MB):

| Path | Size | Contents |
|------|------|----------|
| `data/h5ad/female_ovary_adrenal_ageing.h5ad` | 16.3 MB | 226,986 female cells (Ovary, Breast, 11-female Adrenal Cortex) × 37 genes for live donor `MixedLM`. |
| `data/h5ad/female_endocrine_axis_demo.h5ad` | 12.7 MB | 1,660 female cells × 28,056 genes (Adrenal, Ovary, Hypothalamus) for optional `hormone2cell` scoring. |
| `data/mr_snps/` | 0.14 MB | 10 harmonised 1000G-EUR (`r² < 0.01`) MR SNP tables (UKB female hormones → FinnGen R13 insomnia, MVMR, reverse MR, cortisol benchmark). |
| `data/demo_gwas/` | 0.18 MB | 9 instant real-GWAS hormone × disease SNP panels for fast Colab runs. |
| `data/reference/hca_female_htc.csv.gz` | 2.1 MB | Hormone Cell Atlas strengths (153 hormones × 37 female tissues, 19 phenotypes). |
| `data/reference/ag2_multidonor/` | 0.3 MB | AlphaGenome 2 per-variant cell-conditioned scores (45 variants × 33–50 female pools). |

An additional **31 verified public GWAS** (FinnGen R13, UK Biobank, Ruth et al. 2020, CORNET) can be downloaded on demand via `h2p.download_gwas(key)` or `--download-exposure` / `--download-outcome`.

---

## Accompanying Study & Credits

- **Menopausal sleep study:** [`izu0421/sleepMenopause`](https://github.com/izu0421/sleepMenopause)
- **Independent third-party tools & public data** (please cite directly if used): [`Teichlab/hormone2cell`](https://github.com/Teichlab/hormone2cell) and the Human Hormone Cell Atlas (Fei et al., 2026); AlphaGenome 2; FinnGen R13, Neale Lab UK Biobank, Ruth et al. (2020), and CORNET (Crawford et al., 2021).

## License

Free for academic and non-commercial use with attribution. **Commercial use requires a paid commercial license** — see [`LICENSE`](LICENSE).
