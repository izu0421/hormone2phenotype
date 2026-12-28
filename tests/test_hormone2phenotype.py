"""Automated unit and integration tests for hormone2phenotype."""

from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import pandas as pd

from hormone2phenotype import (
    DataPaths,
    RunConfig,
    get_demo_h5ad_path,
    is_hormone2cell_available,
    list_available_datasets,
    resolve_hormone,
    resolve_phenotype,
    resolve_sex,
    run_hormone2cell,
    run_pipeline,
)
from hormone2phenotype.mr import ivw_mre, mr_egger, weighted_median_mr


def test_registry_resolution():
    assert resolve_sex("women") == "female"
    assert resolve_sex("M") == "male"
    assert resolve_sex("combined") == "both"
    assert resolve_hormone("BioT").key == "bioavailable_testosterone"
    assert resolve_hormone("oestradiol").htc_hormone == "estradiol_17beta"
    assert resolve_phenotype("sleep").key == "insomnia"


def test_dataset_catalog_and_bundled_reference():
    from hormone2phenotype import DEMO_GWAS_PRESETS, get_demo_gwas_pair, list_supported_phenotypes

    ds = list_available_datasets()
    assert len(ds) >= 30
    assert "cortisol" in set(ds["key"])
    assert "depression_ukb_female" in set(ds["key"])
    assert "alzheimers_finngen_r13" in set(ds["key"])
    assert "breast_cancer_ukb_female" in set(ds["key"])
    assert "female_endocrine_axis" in set(ds["key"])
    assert len(list_supported_phenotypes()) >= 19
    assert len(DEMO_GWAS_PRESETS) >= 9

    ep, op, pr = get_demo_gwas_pair("shbg_bmi_ukb_female", verbose=False)
    assert ep.exists() and op.exists() and pr.phenotype == "metabolic_bmi"

    paths = DataPaths.discover()
    assert paths.htc_csv is not None and paths.htc_csv.exists()
    assert paths.mr_snps_dir is not None and paths.mr_snps_dir.exists()
    assert paths.ageing_h5ad_path is not None and paths.ageing_h5ad_path.exists()
    h5 = get_demo_h5ad_path("female_endocrine_axis", verbose=False)
    assert h5.exists() and h5.stat().st_size > 1_000_000


def test_live_mr_estimators_synthetic(tmp_path: Path):
    """Verify pure-Python live MR engine recovers a known negative causal slope."""
    rng = np.random.default_rng(7)
    n = 30
    true_slope = -0.25
    bx = rng.uniform(0.05, 0.20, size=n)
    sx = rng.uniform(0.008, 0.015, size=n)
    sy = rng.uniform(0.010, 0.020, size=n)
    by = true_slope * bx + rng.normal(0.0, sy * 0.5)

    b_ivw, se_ivw, p_ivw, _, _ = ivw_mre(bx, by, sy)
    b_wm, _, p_wm = weighted_median_mr(bx, by, sx, sy, n_boot=100)
    b_eg, _, _, _, _, int_p = mr_egger(bx, by, sy)
    assert abs(b_ivw - true_slope) < 0.04
    assert p_ivw < 1e-6
    assert abs(b_wm - true_slope) < 0.06
    assert p_wm < 1e-4
    assert abs(b_eg - true_slope) < 0.12
    assert int_p > 0.05

    exp_df = pd.DataFrame({
        "SNP": [f"rs{i}" for i in range(n)],
        "chr": [1] * n,
        "pos": [i * 20_000_000 for i in range(n)],
        "ea": ["A"] * n,
        "oa": ["G"] * n,
        "beta": bx,
        "se": sx,
        "pval": [1e-12] * n,
    })
    out_df = pd.DataFrame({
        "SNP": [f"rs{i}" for i in range(n)],
        "ea": ["G" if i % 3 == 0 else "A" for i in range(n)],
        "oa": ["A" if i % 3 == 0 else "G" for i in range(n)],
        "beta": [-by[i] if i % 3 == 0 else by[i] for i in range(n)],
        "se": sy,
        "pval": [0.01] * n,
    })
    exp_p = tmp_path / "exp.tsv"
    out_p = tmp_path / "out.tsv"
    exp_df.to_csv(exp_p, sep="\t", index=False)
    out_df.to_csv(out_p, sep="\t", index=False)

    paths = DataPaths.discover(exposure_gwas=exp_p, outcome_gwas=out_p)
    res = run_pipeline(
        RunConfig(
            hormone="cortisol",
            phenotype="mood_depression",
            sex="female",
            out_dir=tmp_path / "live_run",
            paths=paths,
            formats=("png",),
        ),
        verbose=False,
    )
    assert res.mr.status == "completed_live"
    assert res.mr.primary_nsnp == n
    assert abs(res.mr.primary_beta - true_slope) < 0.04
    assert (tmp_path / "live_run" / "fig1_mr_causality.png").exists()
    assert (tmp_path / "live_run" / "fig4_circuit_summary.png").exists()
    assert (tmp_path / "live_run" / "report.html").exists()


def test_full_live_testosterone_insomnia_female(tmp_path: Path):
    """End-to-end ZERO-CACHE integration test computing MR & donor MixedLM live from SNPs & .h5ad."""
    paths = DataPaths.discover()
    assert paths.mr_snps_dir and paths.ageing_h5ad_path and paths.htc_csv

    res = run_pipeline(
        RunConfig(
            hormone="bioavailable_testosterone",
            phenotype="insomnia",
            sex="female",
            out_dir=tmp_path / "bioT_insomnia_F",
            paths=paths,
            formats=("png",),
        ),
        verbose=False,
    )
    assert res.mr.status == "completed_live"
    assert res.mr.primary_nsnp >= 137
    assert res.mr.primary_pval < 0.03
    assert res.atlas.status == "completed"
    assert res.atlas.ovary_lmer is not None and not res.atlas.ovary_lmer.empty
    assert res.atlas.adrenal_lmer is not None and not res.atlas.adrenal_lmer.empty
    sult_row = res.atlas.adrenal_lmer[res.atlas.adrenal_lmer["gene"] == "SULT2A1"].iloc[0]
    assert sult_row["p_value"] < 0.02 and sult_row["beta"] < -0.5
    assert "GLU-3" in (res.atlas.top_target_celltype or "")
    assert res.alphagenome.status == "computed_from_ag2_scores"
    assert "VDR" in res.alphagenome.top_regulatory_targets
    assert res.alphagenome.heatmap_matrix.index.is_unique
    for stem in ("fig1_mr_causality", "fig2_single_cell_axis", "fig3_alphagenome_circuit", "fig4_circuit_summary"):
        assert (tmp_path / "bioT_insomnia_F" / f"{stem}.png").exists()
    assert (tmp_path / "bioT_insomnia_F" / "tables" / "ovary_lmer_live.tsv").exists()
    assert (tmp_path / "bioT_insomnia_F" / "tables" / "adrenal_lmer_live.tsv").exists()
    assert (tmp_path / "bioT_insomnia_F" / "tables" / "mr_loo_live.tsv").exists()
    payload = json.loads((tmp_path / "bioT_insomnia_F" / "circuit_summary.json").read_text())
    assert payload["query"]["sex"] == "female"
    assert payload["mr"]["status"] == "completed_live"


def test_live_hormone2cell_demo_h5ad(tmp_path: Path):
    """Verify live Teichlab hormone2cell scoring (incl. pandas 3.0 read-only Arrow Index compatibility)."""
    if not is_hormone2cell_available():
        return
    # Regression test for pandas 3.0 read-only ArrowExtensionArray columns in reshape_hormone_wide
    from hormone2phenotype.h2c_bridge import _patch_hormone2cell_for_pandas3, _reshape_hormone_wide_pandas3_safe
    import hormone2cell
    import hormone2cell.utils as h2c_utils
    _patch_hormone2cell_for_pandas3()
    assert h2c_utils.reshape_hormone_wide is _reshape_hormone_wide_pandas3_safe
    assert hormone2cell.hormone_strength.__globals__["reshape_hormone_wide"] is _reshape_hormone_wide_pandas3_safe
    df_w = pd.DataFrame({"AdrenalGland____ZR": [1.5], "Ovary____theca": [2.8]}, index=["androgens"])
    long_df = h2c_utils.reshape_hormone_wide(df_w, celltype_column="Celltype_tissue", tissue_col="Tissue")
    assert list(long_df.columns) == ["Hormone", "Celltype_tissue", "Strength", "Tissue"]

    h5 = get_demo_h5ad_path("female_endocrine_axis", verbose=False)
    hspec = resolve_hormone("bioavailable_testosterone")
    h2c = run_hormone2cell(h5, hormone=hspec, verbose=False)
    assert h2c.status == "completed"
    assert h2c.n_cells == 1660
    assert set(h2c.tissues) == {"AdrenalGland", "Hypothalamus", "Ovary"}
    assert h2c.hpc_all is not None and len(h2c.hpc_all) > 10
    assert h2c.hrc_all is not None and len(h2c.hrc_all) > 10

    # End-to-end pipeline with --h5ad integrated
    paths = DataPaths.discover(h5ad=h5)
    res = run_pipeline(
        RunConfig(
            hormone="bioavailable_testosterone",
            phenotype="insomnia",
            sex="female",
            out_dir=tmp_path / "full_with_h2c",
            paths=paths,
            formats=("png",),
        ),
        verbose=False,
    )
    assert res.h2c is not None and res.h2c.status == "completed"
    assert (tmp_path / "full_with_h2c" / "fig_h2c_live.png").exists()
    assert (tmp_path / "full_with_h2c" / "tables" / "h2c_hpc_all.tsv").exists()
    assert (tmp_path / "full_with_h2c" / "tables" / "h2c_hrc_all.tsv").exists()
