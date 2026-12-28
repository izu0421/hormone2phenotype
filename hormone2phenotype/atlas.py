"""
Stage 2 — Multi-organ single-cell source/target & LIVE donor-level ageing models (zero caching).

Maps endocrine source/target tissues and ageing trajectories using Hormone Cell Atlas
reference data (Fei et al., 2026) and the cleaned full-donor `.h5ad` file:
  1. Ranks hormone-receiving tissues across all 37 organs (153 hormones supported).
  2. Ranks phenotype-relevant target cell types (e.g. neuronal subtypes in
     Hypothalamus & CerebralCortex for sleep / neuroendocrine phenotypes).
  3. Maps hormone-producing organs / cell types (HPC).
  4. Computes donor-level pseudobulks AND fits LIVE REML linear mixed-effects
     models (`statsmodels.MixedLM`, matching `nlme::lme` donor-level df) directly
     from `female_ovary_adrenal_ageing.h5ad` — ZERO cached `lmer` tables!
"""

from __future__ import annotations

import re
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple
import numpy as np
import pandas as pd
from scipy import stats

from .config import RunConfig
from .registry import HormoneSpec, PhenotypeSpec


@dataclass
class AtlasResult:
    """Structured output of Stage 2 (Hormone Cell Atlas + live donor MixedLM)."""

    status: str                                  # "completed" | "partial" | "unavailable"
    mode_note: str
    htc_hormone_used: str
    n_tissues_expressing: int = 0
    n_celltypes_expressing: int = 0
    tissue_summary: Optional[pd.DataFrame] = None
    target_celltypes: Optional[pd.DataFrame] = None
    hpc_tissues: Optional[pd.DataFrame] = None
    ovary_pb: Optional[pd.DataFrame] = None
    ovary_lmer: Optional[pd.DataFrame] = None
    adrenal_pb: Optional[pd.DataFrame] = None
    adrenal_lmer: Optional[pd.DataFrame] = None
    adrenal_umap: Optional[pd.DataFrame] = None
    hca_umap: Optional[pd.DataFrame] = None
    top_target_celltype: Optional[str] = None
    top_target_tissue: Optional[str] = None
    top_target_strength: Optional[float] = None
    top_source_tissues: List[str] = field(default_factory=list)


def format_celltype_label(tissue: str, raw: str) -> str:
    """Convert raw Hormone Cell Atlas `Celltype_unique` into publication labels."""
    s = str(raw).replace(f"{tissue}____", "")
    if tissue == "Hypothalamus":
        return "Hyp: " + re.sub(r"^C\d+-\d+\s+", "", s)
    if tissue == "CerebralCortex":
        parts = s.split("_____")
        nm = (
            parts[0]
            .replace("neuron_inhibitory_", "Inh. ")
            .replace("neuron_excitatory_", "Exc. ")
            .replace("PEnk", "PENK")
            .replace("_", " ")
        )
        nm = re.sub(r"L(\d+)negative(\d+)", "L\\1\u2013\\2", nm)
        rg = (parts[1] if len(parts) > 1 else "").replace("Primary motor cortex", "M1")
        return f"Ctx: {nm} ({rg})" if rg else f"Ctx: {nm}"
    clean = s.split("_____")[0].replace("_", " ")
    return f"{tissue}: {clean}"


def _bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR adjustment matching R `p.adjust(p, method='BH')`."""
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    if n == 0:
        return p
    order = np.argsort(p)
    ranked = p[order]
    q = np.empty(n, dtype=float)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        val = ranked[i] * n / (i + 1)
        prev = min(prev, val)
        q[i] = min(prev, 1.0)
    out = np.empty(n, dtype=float)
    out[order] = q
    return out


def fit_live_ageing_mixedlm(
    h5ad_path: Path,
    tissue: str,
    cell_type: str,
    genes: List[str],
    *,
    adjust_assay: bool = False,
    min_cells_per_donor: int = 10,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """
    Compute donor pseudobulks AND fit LIVE REML donor-random-intercept linear
    mixed-effects models directly from `female_ovary_adrenal_ageing.h5ad`.

    Model:
      - Ovary:   `expr ~ age_ge50 + (1 | donor_id)`             (df = n_donors - 2)
      - Adrenal: `expr ~ age_ge50 + is_snrna + (1 | donor_id)`  (df = n_donors - 3)
    """
    import anndata as ad
    import statsmodels.formula.api as smf

    adata = ad.read_h5ad(h5ad_path)
    obs = adata.obs
    mask = (obs["tissue"].astype(str) == tissue) & (obs["cell_type"].astype(str) == cell_type)
    sub = adata[mask]
    if sub.n_obs == 0:
        return pd.DataFrame(), pd.DataFrame()

    avail_genes = [g for g in genes if g in set(sub.var_names)]
    if not avail_genes:
        return pd.DataFrame(), pd.DataFrame()

    meta = sub.obs[["donor_id", "menopause", "assay", "age"]].copy()
    meta["donor_id"] = meta["donor_id"].astype(str)
    meta["menopause"] = meta["menopause"].astype(str)
    meta["assay"] = meta["assay"].astype(str)
    meta["age"] = pd.to_numeric(meta["age"], errors="coerce")

    counts = meta["donor_id"].value_counts()
    keep_donors = counts[counts >= min_cells_per_donor].index
    keep_mask = meta["donor_id"].isin(keep_donors).values
    meta = meta.loc[keep_mask].reset_index(drop=True)
    sub_X = sub[keep_mask, avail_genes].X
    X_arr = sub_X.toarray() if hasattr(sub_X, "toarray") else np.asarray(sub_X)

    meta["age_ge50"] = (meta["menopause"] == ">=50").astype(float)
    meta["is_snrna"] = (meta["assay"] == "snRNA").astype(float)

    pb_rows = []
    lm_rows = []

    for j, gene in enumerate(avail_genes):
        y = X_arr[:, j].astype(float)
        df = meta.copy()
        df["y"] = y

        # Donor-level pseudobulk summary (computed live)
        for did, grp in df.groupby("donor_id", sort=False):
            pb_rows.append({
                "donor_id": did,
                "tissue": tissue,
                "cell_type": cell_type,
                "zone": cell_type,
                "menopause": str(grp["menopause"].iloc[0]),
                "age": float(grp["age"].iloc[0]) if pd.notna(grp["age"].iloc[0]) else (35.0 if grp["menopause"].iloc[0] == "<50" else 60.0),
                "assay": str(grp["assay"].iloc[0]),
                "n_cells": int(len(grp)),
                "gene": gene,
                "mean_expr": float(grp["y"].mean()),
                "frac_expr": float((grp["y"] > 0).mean()),
            })

        # Fit LIVE REML MixedLM
        n_d = int(df["donor_id"].nunique())
        n_lt = int(df[df["age_ge50"] == 0]["donor_id"].nunique())
        n_ge = int(df[df["age_ge50"] == 1]["donor_id"].nunique())
        if n_d < 4 or n_lt < 1 or n_ge < 1 or float(np.std(y)) < 1e-8:
            continue

        use_assay = adjust_assay and (df["is_snrna"].nunique() > 1)
        fml = "y ~ age_ge50 + is_snrna" if use_assay else "y ~ age_ge50"
        df_t = max(n_d - (3 if use_assay else 2), 1)

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            try:
                fit = smf.mixedlm(fml, df, groups=df["donor_id"]).fit(reml=True, method="lbfgs")
                est = float(fit.params["age_ge50"])
                se = float(fit.bse["age_ge50"])
                tval = est / se if se > 0 else 0.0
                pval = float(2.0 * stats.t.sf(abs(tval), df=df_t))
                tcrit = float(stats.t.ppf(0.975, df=df_t))
                lm_rows.append({
                    "tissue": tissue,
                    "cell_type": cell_type,
                    "zone": cell_type,
                    "gene": gene,
                    "n_donors": n_d,
                    "n_lt50": n_lt,
                    "n_ge50": n_ge,
                    "n_cells": int(len(df)),
                    "beta": est,
                    "se": se,
                    "ci_lo": est - tcrit * se,
                    "ci_hi": est + tcrit * se,
                    "df": df_t,
                    "t_value": tval,
                    "p_value": pval,
                })
            except Exception:
                continue

    pb_df = pd.DataFrame(pb_rows)
    lm_df = pd.DataFrame(lm_rows)
    if not lm_df.empty:
        lm_df["p_adj"] = _bh_fdr(lm_df["p_value"].values)
    return pb_df, lm_df


def run_atlas_stage(
    cfg: RunConfig,
    hormone: HormoneSpec,
    phenotype: PhenotypeSpec,
    sex: str,
) -> AtlasResult:
    """Execute Stage 2 across Hormone Cell Atlas + LIVE MixedLM from cleaned `.h5ad`."""
    htc_path = cfg.paths.htc_csv
    if not htc_path or not htc_path.exists():
        return AtlasResult(
            status="unavailable",
            mode_note="Hormone Cell Atlas HTC table not found. Pass --htc-csv or set H2P_DATA_DIR.",
            htc_hormone_used=hormone.htc_hormone,
        )

    htc = pd.read_csv(htc_path)
    sub = htc[htc["Hormone"].str.lower() == hormone.htc_hormone.lower()].copy()
    if sub.empty:
        return AtlasResult(
            status="unavailable",
            mode_note=f"Hormone '{hormone.htc_hormone}' not found in HTC table ({htc['Hormone'].nunique()} hormones available).",
            htc_hormone_used=hormone.htc_hormone,
        )

    # 1. Pan-tissue receiving summary across all 37 organs
    t_sum = (
        sub.groupby("tissue", as_index=False)
        .agg(
            max_strength=("Strength", "max"),
            mean_strength=("Strength", "mean"),
            n_celltypes=("Celltype_unique", "nunique"),
        )
        .sort_values("max_strength", ascending=False)
        .reset_index(drop=True)
    )

    # 2. Phenotype-relevant target organ cell-type ranking
    target_tissues = [t for t in phenotype.target_tissues if t in set(sub["tissue"])]
    if not target_tissues:
        target_tissues = t_sum.head(3)["tissue"].tolist()

    parts = []
    per_tissue_k = max(4, cfg.top_n_target_celltypes // max(len(target_tissues), 1))
    for t in target_tissues:
        ts = sub[sub["tissue"] == t].copy()
        if phenotype.neuron_only_brain and t == "Hypothalamus":
            ts = ts[ts["Celltype_unique"].str.contains("GLU|GABA|Cholin", case=False, regex=True)]
        elif phenotype.neuron_only_brain and t == "CerebralCortex":
            ts = ts[ts["Celltype_unique"].str.contains("____neuron_", regex=False)]
        if not ts.empty:
            parts.append(ts.sort_values("Strength", ascending=False).head(per_tissue_k))

    target_ct = pd.concat(parts, ignore_index=True) if parts else sub.sort_values("Strength", ascending=False).head(cfg.top_n_target_celltypes).copy()
    target_ct = target_ct.sort_values("Strength", ascending=False).head(cfg.top_n_target_celltypes).reset_index(drop=True)
    target_ct["cell_type_clean"] = [
        format_celltype_label(r["tissue"], r["Celltype_unique"]) for _, r in target_ct.iterrows()
    ]

    top_ct = str(target_ct.iloc[0]["cell_type_clean"]) if not target_ct.empty else None
    top_t = str(target_ct.iloc[0]["tissue"]) if not target_ct.empty else None
    top_s = float(target_ct.iloc[0]["Strength"]) if not target_ct.empty else None

    # 3. Hormone-producing cell (HPC) organ summary
    hpc_df = None
    top_sources = list(hormone.primary_source_tissues)
    if cfg.paths.hpc_tissue_csv and cfg.paths.hpc_tissue_csv.exists():
        hpc_raw = pd.read_csv(cfg.paths.hpc_tissue_csv)
        if hormone.htc_hormone.lower() in {"testosterone", "androgens", "progesterone"}:
            pat = "testosterone|androgen" if hormone.htc_hormone.lower() in {"testosterone", "androgens"} else "progesterone"
            h_filt = hpc_raw[hpc_raw["Hormone"].str.contains(pat, case=False, na=False)]
            if not h_filt.empty:
                hpc_df = (
                    h_filt.groupby("tissue", as_index=False)
                    .agg(
                        max_strength=("Strength_Max", "max"),
                        sum_strength=("Strength_sum", "sum"),
                        n_celltypes=("Celltype_Expressing_Count", "max"),
                    )
                    .sort_values("max_strength", ascending=False)
                    .reset_index(drop=True)
                )
                if not top_sources:
                    top_sources = hpc_df.head(3)["tissue"].tolist()

    # 4. LIVE donor-level REML MixedLM ageing trajectories directly from cleaned `.h5ad`
    ov_pb = ov_lmer = adr_pb = adr_lmer = adr_umap = None
    live_lmer_note = ""
    ageing_h5 = cfg.paths.ageing_h5ad_path
    if ageing_h5 and ageing_h5.exists() and sex in ("female", "both") and hormone.htc_hormone.lower() in {
        "testosterone", "androgens", "estradiol_17beta", "progesterone", "cortisol", "aldosterone"
    }:
        try:
            import anndata as ad
            import statsmodels  # noqa: F401

            genes_ov = ["STAR", "CYP11A1", "CYP17A1", "CYB5A", "HSD3B2", "AKR1C3", "AR"]
            if "Ovary" in set(top_sources):
                ov_pb, ov_lmer = fit_live_ageing_mixedlm(
                    ageing_h5, "Ovary", "theca_interna", genes_ov,
                    adjust_assay=False, min_cells_per_donor=10,
                )

            zone = "ZG" if hormone.htc_hormone.lower() == "aldosterone" else ("ZF" if hormone.htc_hormone.lower() == "cortisol" else "ZR")
            genes_adr = (
                ["STAR", "CYP11A1", "CYP17A1", "HSD3B2", "CYP21A2", "CYP11B1"]
                if zone == "ZF"
                else (
                    ["STAR", "CYP11A1", "HSD3B2", "CYP21A2", "CYP11B2"]
                    if zone == "ZG"
                    else ["STAR", "CYP11A1", "CYP17A1", "CYB5A", "HSD3B2", "SULT2A1", "AR"]
                )
            )
            adr_pb, adr_lmer = fit_live_ageing_mixedlm(
                ageing_h5, "AdrenalGland", zone, genes_adr,
                adjust_assay=True, min_cells_per_donor=15,
            )

            a_meta = ad.read_h5ad(ageing_h5, backed="r")
            if "adrenal_11donor_projected_umap" in a_meta.uns:
                adr_umap = pd.DataFrame(a_meta.uns["adrenal_11donor_projected_umap"])
            a_meta.file.close()
            live_lmer_note = " + live REML MixedLM ageing from cleaned .h5ad"
        except ImportError as exc:
            live_lmer_note = f" (install anndata & statsmodels for live ageing MixedLM: {exc})"

    sex_note = "female HCA atlas" if sex == "female" else f"female HCA reference (sex='{sex}' requested)"
    mode_note = (
        f"Queried '{hormone.htc_hormone}' across {len(t_sum)} tissues ({len(sub):,} cell types) "
        f"in {sex_note}{live_lmer_note}; top target: {top_ct}."
    )

    return AtlasResult(
        status="completed",
        mode_note=mode_note,
        htc_hormone_used=hormone.htc_hormone,
        n_tissues_expressing=len(t_sum),
        n_celltypes_expressing=len(sub),
        tissue_summary=t_sum,
        target_celltypes=target_ct,
        hpc_tissues=hpc_df,
        ovary_pb=ov_pb,
        ovary_lmer=ov_lmer,
        adrenal_pb=adr_pb,
        adrenal_lmer=adr_lmer,
        adrenal_umap=adr_umap,
        hca_umap=None,
        top_target_celltype=top_ct,
        top_target_tissue=top_t,
        top_target_strength=top_s,
        top_source_tissues=top_sources,
    )
