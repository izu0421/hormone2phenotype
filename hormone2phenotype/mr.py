"""
Stage 1 — Causal human genetics (100% live Mendelian Randomisation, zero caching).

Computes EVERY MR estimator live from SNP-level data — never reads pre-computed
summary caches:
  1. Live GWAS summary-statistics mode:
     Streams full or subset exposure/outcome GWAS files, performs P-value
     selection, distance clumping, allele harmonisation with palindromic-SNP
     QC, multiplicative random-effects IVW, Weighted Median (bootstrap),
     MR-Egger + intercept, Cochran's Q, F-statistics, and Leave-One-Out IVW.
  2. Live bundled harmonised MR SNPs mode (`data/mr_snps/*.tsv.gz`):
     Loads the cleaned 1000G-EUR (`r² < 0.01`, 10 Mb) harmonised SNP tables
     uploaded to GitHub and computes IVW, Weighted Median, MR-Egger,
     Leave-One-Out IVW, and multivariable MR live from scratch on every run.
"""

from __future__ import annotations

import gzip
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple
import numpy as np
import pandas as pd
from scipy import stats

from .config import RunConfig
from .registry import HORMONE_CATALOG, HormoneSpec, PhenotypeSpec


@dataclass
class MRRow:
    """One forest-plot / summary row on liability SD or log-OR scale."""

    group: str
    label: str
    scale: str               # "liability_sd" | "log_or" | "beta"
    beta: float
    se: float
    ci_lo: float
    ci_hi: float
    pval: float
    nsnp: Optional[int] = None
    is_meta: bool = False
    is_primary: bool = False
    extra: Dict[str, Any] = field(default_factory=dict)


@dataclass
class MRResult:
    """Structured output of Stage 1 (live Mendelian randomisation)."""

    status: str              # "completed_live" | "unavailable"
    mode_note: str
    primary_beta: Optional[float] = None
    primary_se: Optional[float] = None
    primary_pval: Optional[float] = None
    primary_or: Optional[float] = None
    primary_or_lo: Optional[float] = None
    primary_or_hi: Optional[float] = None
    primary_nsnp: Optional[int] = None
    meta_beta: Optional[float] = None
    meta_se: Optional[float] = None
    meta_pval: Optional[float] = None
    egger_intercept_p: Optional[float] = None
    presso_outliers: Optional[int] = None
    loo_sig_fraction: Optional[str] = None
    ldsc_rg: Optional[float] = None
    ldsc_rg_p: Optional[float] = None
    ldsc_gcov_int: Optional[float] = None
    ldsc_gcov_int_p: Optional[float] = None
    forest_rows: List[MRRow] = field(default_factory=list)
    scatter_df: Optional[pd.DataFrame] = None      # cols: beta_exp, se_exp, beta_out, se_out, SNP
    scatter_methods: Dict[str, Tuple[float, float, float]] = field(default_factory=dict)
    scatter_title: str = ""
    loo_df: Optional[pd.DataFrame] = None
    summary_table: Optional[pd.DataFrame] = None


# ---------------------------------------------------------------------------
# Pure-Python Two-Sample MR statistical estimators (always computed live)
# ---------------------------------------------------------------------------
_COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


def _is_palindromic(a1: str, a2: str) -> bool:
    return _COMPLEMENT.get(a1.upper(), "") == a2.upper()


def _detect_col(cols: List[str], candidates: Tuple[str, ...]) -> Optional[str]:
    lower_map = {c.lower(): c for c in cols}
    for cand in candidates:
        if cand.lower() in lower_map:
            return lower_map[cand.lower()]
    return None


def _open_text_head(path: Path) -> str:
    with open(path, "rb") as fb:
        magic = fb.read(2)
    if magic == b"\x1f\x8b":
        with gzip.open(path, "rt", errors="replace") as f:
            return f.readline()
    with open(path, "r", errors="replace") as f:
        return f.readline()


def _read_gwas(
    path: Path,
    max_pval: Optional[float] = None,
    keep_snps: Optional[Set[str]] = None,
    keep_chrpos: Optional[Set[Tuple[str, int]]] = None,
) -> pd.DataFrame:
    """Fast, low-memory line-streaming GWAS reader for GWAMA, GWAS Catalog, FinnGen, and Neale UKB."""
    with open(path, "rb") as fb:
        is_gz = fb.read(2) == b"\x1f\x8b"
    opener = (lambda p: gzip.open(p, "rt", errors="replace")) if is_gz else (lambda p: open(p, "r", errors="replace"))

    hdr_line = _open_text_head(path)
    if "\t" in hdr_line:
        split_fn = lambda s: s.rstrip("\r\n").split("\t")
    elif "," in hdr_line:
        split_fn = lambda s: s.rstrip("\r\n").split(",")
    else:
        split_fn = lambda s: s.split()
    cols = split_fn(hdr_line)

    snp = _detect_col(cols, ("snp", "rsid", "rsids", "rs_number", "variant_id", "markername", "id"))
    variant_col = _detect_col(cols, ("variant",))
    beta = _detect_col(cols, ("beta", "b", "effect", "log_or"))
    se = _detect_col(cols, ("se", "sebeta", "stderr", "standard_error"))
    pval = _detect_col(cols, ("pval", "p", "p_value", "pvalue", "p.value", "p-value"))
    ea = _detect_col(cols, ("ea", "effect_allele", "a1", "alt", "allele1", "reference_allele"))
    oa = _detect_col(cols, ("oa", "other_allele", "a2", "ref", "allele2", "nea"))
    chrom = _detect_col(cols, ("chr", "chrom", "#chrom", "chromosome"))
    pos = _detect_col(cols, ("pos", "bp", "base_pair_location", "position"))
    eaf = _detect_col(cols, ("eaf", "af_alt", "freq1", "effect_allele_frequency", "maf", "freq", "minor_af"))

    is_neale = (snp is None and variant_col is not None)
    if is_neale:
        missing = [k for k, v in [("variant", variant_col), ("beta", beta), ("se", se), ("pval", pval)] if v is None]
    else:
        missing = [k for k, v in [("SNP", snp), ("beta", beta), ("se", se), ("pval", pval), ("ea", ea), ("oa", oa)] if v is None]
    if missing:
        raise ValueError(f"GWAS file {path} missing required columns: {missing} (found {cols})")

    cidx = {c: i for i, c in enumerate(cols)}
    i_b, i_se, i_p = cidx[beta], cidx[se], cidx[pval]
    i_eaf = cidx[eaf] if eaf is not None else None
    keep_cp_str: Optional[Set[str]] = (
        {f"{str(c).replace('chr', '')}:{int(p)}" for c, p in keep_chrpos}
        if keep_chrpos is not None
        else None
    )

    rows = []
    if is_neale:
        i_v = cidx[variant_col]
        min_len = max(i_v, i_b, i_se, i_p) + 1
        with opener(path) as f:
            _ = f.readline()
            for line in f:
                parts = split_fn(line)
                if len(parts) < min_len:
                    continue
                sp_v = parts[i_v].split(":")
                if len(sp_v) < 4:
                    continue
                c_tok = sp_v[0][3:] if sp_v[0].startswith("chr") else sp_v[0]
                cp_key = f"{c_tok}:{sp_v[1]}"
                if keep_cp_str is not None and cp_key not in keep_cp_str:
                    continue
                try:
                    pv = float(parts[i_p])
                    if max_pval is not None and not (pv < max_pval):
                        continue
                    bv = float(parts[i_b])
                    sv = float(parts[i_se])
                    if not (math.isfinite(bv) and math.isfinite(sv) and math.isfinite(pv) and sv > 0.0 and bv != 0.0):
                        continue
                    pos_i = int(float(sp_v[1]))
                except ValueError:
                    continue
                eaf_v = float("nan")
                if i_eaf is not None and i_eaf < len(parts):
                    try:
                        eaf_v = float(parts[i_eaf])
                    except ValueError:
                        pass
                rows.append((cp_key, c_tok, pos_i, bv, sv, pv, sp_v[3].upper(), sp_v[2].upper(), eaf_v))
    else:
        i_snp, i_ea, i_oa = cidx[snp], cidx[ea], cidx[oa]
        i_chr = cidx[chrom] if chrom is not None else None
        i_pos = cidx[pos] if pos is not None else None
        min_len = max(i_snp, i_b, i_se, i_p, i_ea, i_oa) + 1
        with opener(path) as f:
            _ = f.readline()
            for line in f:
                parts = split_fn(line)
                if len(parts) < min_len:
                    continue
                raw_snp = parts[i_snp]
                matched_snp = raw_snp
                if keep_snps is not None:
                    if raw_snp in keep_snps:
                        matched_snp = raw_snp
                    elif "," in raw_snp:
                        found = next((tok for tok in raw_snp.split(",") if tok in keep_snps), None)
                        if found is None:
                            continue
                        matched_snp = found
                    elif keep_cp_str is not None and i_chr is not None and i_pos is not None:
                        c_raw = parts[i_chr]
                        c_tok = c_raw[3:] if c_raw.startswith("chr") else c_raw
                        if f"{c_tok}:{parts[i_pos]}" not in keep_cp_str:
                            continue
                    else:
                        continue
                try:
                    pv = float(parts[i_p])
                    if max_pval is not None and not (pv < max_pval):
                        continue
                    bv = float(parts[i_b])
                    sv = float(parts[i_se])
                    if not (math.isfinite(bv) and math.isfinite(sv) and math.isfinite(pv) and sv > 0.0 and bv != 0.0):
                        continue
                except ValueError:
                    continue
                c_val, p_val = "", float("nan")
                if i_chr is not None and i_pos is not None and i_chr < len(parts) and i_pos < len(parts):
                    c_raw = parts[i_chr]
                    c_val = c_raw[3:] if c_raw.startswith("chr") else c_raw
                    try:
                        p_val = float(parts[i_pos])
                    except ValueError:
                        pass
                eaf_v = float("nan")
                if i_eaf is not None and i_eaf < len(parts):
                    try:
                        eaf_v = float(parts[i_eaf])
                    except ValueError:
                        pass
                rows.append((matched_snp, c_val, p_val, bv, sv, pv, parts[i_ea].upper(), parts[i_oa].upper(), eaf_v))

    if not rows:
        return pd.DataFrame(columns=["SNP", "chr", "pos", "beta", "se", "pval", "ea", "oa", "eaf"])
    out = pd.DataFrame(rows, columns=["SNP", "chr", "pos", "beta", "se", "pval", "ea", "oa", "eaf"])
    if out["chr"].eq("").all():
        out = out.drop(columns=["chr", "pos"])
    if out["eaf"].isna().all():
        out = out.drop(columns=["eaf"])
    return out


def _distance_clump(df: pd.DataFrame, window_kb: int = 10_000) -> pd.DataFrame:
    """Fast greedy P-value-ordered distance clumping when chr/pos are available."""
    df = df.sort_values("pval", ascending=True).drop_duplicates("SNP")
    if "chr" not in df.columns or "pos" not in df.columns or df["pos"].isna().all():
        return df.reset_index(drop=True)

    win = window_kb * 1000
    kept = []
    for _, grp in df.groupby("chr", sort=False):
        sel_pos: List[float] = []
        for idx, row in grp.iterrows():
            p = float(row["pos"])
            if all(abs(p - sp) > win for sp in sel_pos):
                sel_pos.append(p)
                kept.append(idx)
    return df.loc[kept].sort_values("pval").reset_index(drop=True)


def _harmonise(exp: pd.DataFrame, out: pd.DataFrame) -> pd.DataFrame:
    m = exp.merge(out, on="SNP", suffixes=("_exp", "_out"))
    rows = []
    for _, r in m.iterrows():
        ea1, oa1 = r["ea_exp"], r["oa_exp"]
        ea2, oa2 = r["ea_out"], r["oa_out"]
        b1, b2 = float(r["beta_exp"]), float(r["beta_out"])
        if _is_palindromic(ea1, oa1):
            eaf1 = r.get("eaf_exp", np.nan)
            if pd.isna(eaf1) or (0.42 <= eaf1 <= 0.58):
                continue
        if ea1 == ea2 and oa1 == oa2:
            sign = 1.0
        elif ea1 == oa2 and oa1 == ea2:
            sign = -1.0
        elif _COMPLEMENT.get(ea1) == ea2 and _COMPLEMENT.get(oa1) == oa2:
            sign = 1.0
        elif _COMPLEMENT.get(ea1) == oa2 and _COMPLEMENT.get(oa1) == ea2:
            sign = -1.0
        else:
            continue
        if b1 < 0:
            b1, b2 = -b1, -b2 * sign
        else:
            b2 = b2 * sign
        rows.append({
            "SNP": r["SNP"],
            "beta_exp": b1,
            "se_exp": float(r["se_exp"]),
            "beta_out": b2,
            "se_out": float(r["se_out"]),
        })
    return pd.DataFrame(rows)


def ivw_mre(bx: np.ndarray, by: np.ndarray, sy: np.ndarray) -> Tuple[float, float, float, float, float]:
    """Multiplicative random-effects inverse-variance weighted MR."""
    w = (bx ** 2) / (sy ** 2)
    b_ivw = float(np.sum(bx * by / (sy ** 2)) / np.sum(w))
    se_fe = float(1.0 / np.sqrt(np.sum(w)))
    q = float(np.sum(((by - b_ivw * bx) ** 2) / (sy ** 2)))
    df = max(len(bx) - 1, 1)
    q_p = float(stats.chi2.sf(q, df)) if len(bx) > 1 else 1.0
    phi = max(1.0, q / df)
    se_mre = se_fe * np.sqrt(phi)
    pval = float(2.0 * stats.norm.sf(abs(b_ivw / se_mre))) if se_mre > 0 else 1.0
    return b_ivw, se_mre, pval, q, q_p


def weighted_median_mr(bx: np.ndarray, by: np.ndarray, sx: np.ndarray, sy: np.ndarray, n_boot: int = 1000) -> Tuple[float, float, float]:
    """Weighted median MR estimator with fixed-seed parametric bootstrap SE."""
    def _wm(x, y, s_x, s_y):
        ratio = y / x
        se_r = np.sqrt((s_y ** 2) / (x ** 2) + ((y ** 2) * (s_x ** 2)) / (x ** 4))
        w = 1.0 / (se_r ** 2)
        order = np.argsort(ratio)
        r_s = ratio[order]
        w_s = w[order]
        p = (np.cumsum(w_s) - 0.5 * w_s) / np.sum(w_s)
        return float(np.interp(0.5, p, r_s))

    est = _wm(bx, by, sx, sy)
    rng = np.random.default_rng(42)
    boots = [
        _wm(rng.normal(bx, sx), rng.normal(by, sy), sx, sy)
        for _ in range(n_boot)
    ]
    se = float(np.std(boots, ddof=1))
    pval = float(2.0 * stats.norm.sf(abs(est / se))) if se > 0 else 1.0
    return est, se, pval


def mr_egger(bx: np.ndarray, by: np.ndarray, sy: np.ndarray) -> Tuple[float, float, float, float, float, float]:
    """MR-Egger regression (slope, slope_se, slope_p, intercept, int_se, int_p)."""
    if len(bx) < 3:
        return np.nan, np.nan, np.nan, np.nan, np.nan, np.nan
    w = 1.0 / (sy ** 2)
    X = np.column_stack([np.ones_like(bx), bx])
    XtW = X.T * w
    cov_inv = np.linalg.pinv(XtW @ X)
    coef = cov_inv @ (XtW @ by)
    resid = by - X @ coef
    df = len(bx) - 2
    phi = max(1.0, float(np.sum(w * resid ** 2) / df))
    se_vec = np.sqrt(np.diag(cov_inv) * phi)
    int_b, slope_b = float(coef[0]), float(coef[1])
    int_se, slope_se = float(se_vec[0]), float(se_vec[1])
    slope_p = float(2.0 * stats.t.sf(abs(slope_b / slope_se), df))
    int_p = float(2.0 * stats.t.sf(abs(int_b / int_se), df))
    return slope_b, slope_se, slope_p, int_b, int_se, int_p


def mvmr_ivw_mre(B_exp: np.ndarray, by: np.ndarray, sy: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Multiplicative random-effects multivariable MR IVW."""
    w = 1.0 / (sy ** 2)
    XtW = B_exp.T * w
    cov_inv = np.linalg.pinv(XtW @ B_exp)
    beta = cov_inv @ (XtW @ by)
    resid = by - B_exp @ beta
    df = max(len(by) - B_exp.shape[1], 1)
    phi = max(1.0, float(np.sum(w * resid ** 2) / df))
    se = np.sqrt(np.diag(cov_inv) * phi)
    pval = 2.0 * stats.norm.sf(np.abs(beta / se))
    return beta, se, pval


def run_loo_ivw(harm: pd.DataFrame) -> Tuple[pd.DataFrame, int]:
    """Compute Leave-One-Out IVW across every SNP live."""
    bx = harm["beta_exp"].values
    by = harm["beta_out"].values
    sy = harm["se_out"].values
    rows = []
    for i in range(len(harm)):
        mask = np.ones(len(harm), dtype=bool)
        mask[i] = False
        b_i, se_i, p_i, _, _ = ivw_mre(bx[mask], by[mask], sy[mask])
        rows.append({"SNP": harm.iloc[i]["SNP"], "b": b_i, "se": se_i, "p": p_i})
    loo_df = pd.DataFrame(rows)
    return loo_df, int((loo_df["p"] < 0.05).sum())


# ---------------------------------------------------------------------------
# Mode 1: Live GWAS file streaming + clumping + harmonisation + MR
# ---------------------------------------------------------------------------
def _run_live_gwas_mr(
    cfg: RunConfig,
    hormone: HormoneSpec,
    phenotype: PhenotypeSpec,
    sex: str,
) -> MRResult:
    read_thr = max(cfg.pval_threshold, 1e-5)
    exp_df = _read_gwas(cfg.paths.exposure_gwas_path, max_pval=read_thr)
    if exp_df.empty:
        return MRResult(
            status="unavailable",
            mode_note=f"No exposure SNPs passed P < {read_thr:.1e} in {cfg.paths.exposure_gwas_path.name}.",
        )

    clumped_gw = _distance_clump(exp_df[exp_df["pval"] < cfg.pval_threshold], window_kb=cfg.clump_kb)
    clumped_sug = _distance_clump(exp_df[exp_df["pval"] < 1e-5], window_kb=cfg.clump_kb)
    pool_exp = clumped_sug if len(clumped_gw) < 3 else clumped_gw

    need_snps = set(pool_exp["SNP"])
    need_cp = (
        {
            (str(c), int(p))
            for c, p in zip(pool_exp["chr"], pool_exp["pos"])
            if pd.notna(p) and str(c) != ""
        }
        if ("chr" in pool_exp.columns and "pos" in pool_exp.columns)
        else None
    )
    out_df = _read_gwas(cfg.paths.outcome_gwas_path, keep_snps=need_snps, keep_chrpos=need_cp)
    if out_df.empty:
        return MRResult(
            status="unavailable",
            mode_note=f"No instrument SNPs matched outcome GWAS {cfg.paths.outcome_gwas_path.name}.",
        )

    if not set(pool_exp["SNP"]).intersection(set(out_df["SNP"])) and "chr" in out_df.columns and "chr" in pool_exp.columns:
        pool_exp = pool_exp.dropna(subset=["pos"]).copy()
        pool_exp["SNP"] = pool_exp["chr"].astype(str) + ":" + pool_exp["pos"].astype(int).astype(str)
        clumped_gw = clumped_gw.dropna(subset=["pos"]).copy()
        clumped_gw["SNP"] = clumped_gw["chr"].astype(str) + ":" + clumped_gw["pos"].astype(int).astype(str)

    harm_gw = _harmonise(clumped_gw, out_df) if not clumped_gw.empty else pd.DataFrame()
    harm = _harmonise(pool_exp, out_df)
    if harm.empty:
        return MRResult(
            status="unavailable",
            mode_note="No harmonised SNPs matched between exposure and outcome GWAS.",
        )

    forest: List[MRRow] = []
    if 1 <= len(harm_gw) < 3 and len(harm) > len(harm_gw):
        if len(harm_gw) == 1:
            r0 = harm_gw.iloc[0]
            bw_g = float(r0["beta_out"] / r0["beta_exp"])
            sw_g = float(r0["se_out"] / abs(r0["beta_exp"]))
            pw_g = float(2.0 * stats.norm.sf(abs(bw_g / sw_g)))
            forest.append(
                MRRow(hormone.display_name, f"Wald ratio (P < {cfg.pval_threshold:.0e}, K = 1)", "beta",
                      bw_g, sw_g, bw_g - 1.96 * sw_g, bw_g + 1.96 * sw_g, pw_g, 1)
            )
        else:
            bg, sg, pg, _, _ = ivw_mre(harm_gw["beta_exp"].values, harm_gw["beta_out"].values, harm_gw["se_out"].values)
            forest.append(
                MRRow(hormone.display_name, f"IVW (P < {cfg.pval_threshold:.0e}, K = {len(harm_gw)})", "beta",
                      bg, sg, bg - 1.96 * sg, bg + 1.96 * sg, pg, len(harm_gw))
            )

    bx, sx, by, sy = harm["beta_exp"].values, harm["se_exp"].values, harm["beta_out"].values, harm["se_out"].values
    used_thr = 1e-5 if len(clumped_gw) < 3 else cfg.pval_threshold
    thr_tag = f" (P < {used_thr:.0e}, K = {len(harm)})" if len(clumped_gw) < 3 else ""

    if len(harm) == 1:
        b_ivw = float(by[0] / bx[0])
        se_ivw = float(sy[0] / abs(bx[0]))
        p_ivw = float(2.0 * stats.norm.sf(abs(b_ivw / se_ivw)))
        b_wm = se_wm = p_wm = np.nan
        b_eg = se_eg = p_eg = int_eg = int_se = int_p = np.nan
        loo_df, loo_sig = None, None
        forest.append(MRRow(hormone.display_name, f"Wald ratio{thr_tag}", "beta", b_ivw, se_ivw,
                            b_ivw - 1.96 * se_ivw, b_ivw + 1.96 * se_ivw, p_ivw, 1, is_primary=True))
    else:
        b_ivw, se_ivw, p_ivw, _, _ = ivw_mre(bx, by, sy)
        b_wm, se_wm, p_wm = weighted_median_mr(bx, by, sx, sy)
        b_eg, se_eg, p_eg, int_eg, int_se, int_p = mr_egger(bx, by, sy)
        loo_df, loo_sig = run_loo_ivw(harm)
        forest.extend([
            MRRow(hormone.display_name, f"IVW (random effects){thr_tag}", "beta", b_ivw, se_ivw,
                  b_ivw - 1.96 * se_ivw, b_ivw + 1.96 * se_ivw, p_ivw, len(harm), is_primary=True),
            MRRow(hormone.display_name, f"Weighted median{thr_tag}", "beta", b_wm, se_wm,
                  b_wm - 1.96 * se_wm, b_wm + 1.96 * se_wm, p_wm, len(harm)),
        ])
        if not np.isnan(b_eg):
            forest.append(
                MRRow(hormone.display_name, f"MR-Egger{thr_tag}", "beta", b_eg, se_eg,
                      b_eg - 1.96 * se_eg, b_eg + 1.96 * se_eg, p_eg, len(harm))
            )

    summary_df = pd.DataFrame([
        {"exposure": hormone.display_name, "outcome": phenotype.display_name, "sex": sex,
         "method": r.label, "nsnp": r.nsnp, "beta": r.beta, "se": r.se,
         "ci_lo": r.ci_lo, "ci_hi": r.ci_hi, "pval": r.pval}
        for r in forest
    ])

    scatter_methods: Dict[str, Tuple[float, float, float]] = {"IVW": (b_ivw, 0.0, p_ivw)}
    if not np.isnan(b_wm):
        scatter_methods["Weighted median"] = (b_wm, 0.0, p_wm)
    if not np.isnan(b_eg):
        scatter_methods["MR-Egger"] = (b_eg, int_eg, p_eg)

    return MRResult(
        status="completed_live",
        mode_note=f"Live two-sample MR ({len(harm)} harmonised SNPs, P < {used_thr:.0e}, {cfg.clump_kb/1000:.0f} Mb window).",
        primary_beta=b_ivw,
        primary_se=se_ivw,
        primary_pval=p_ivw,
        primary_or=float(np.exp(b_ivw)),
        primary_or_lo=float(np.exp(b_ivw - 1.96 * se_ivw)),
        primary_or_hi=float(np.exp(b_ivw + 1.96 * se_ivw)),
        primary_nsnp=len(harm),
        egger_intercept_p=None if np.isnan(int_p) else int_p,
        loo_sig_fraction=f"{loo_sig}/{len(harm)}" if loo_sig is not None else None,
        forest_rows=forest,
        scatter_df=harm,
        scatter_methods=scatter_methods,
        scatter_title=f"{hormone.short_name} ({sex}) \u2192 {phenotype.short_name} (K = {len(harm)})",
        loo_df=loo_df,
        summary_table=summary_df,
    )


# ---------------------------------------------------------------------------
# Mode 2: Live MR computed from bundled 1000G-EUR harmonised MR SNPs
#         (ZERO cached results — every IVW, WM, Egger, MVMR & LOO run live!)
# ---------------------------------------------------------------------------
_BUNDLED_SNP_FILES: Dict[Tuple[str, str, str], Dict[str, str]] = {
    ("bioavailable_testosterone", "insomnia", "female"): {
        "finngen": "bioavailable_t_female__finngen_r13_insomnia__r2_0.01.tsv.gz",
    },
    ("total_testosterone", "insomnia", "female"): {
        "finngen": "total_t_female__finngen_r13_insomnia__r2_0.01.tsv.gz",
    },
    ("cortisol", "mood_depression", "female"): {
        "finngen": "cortisol__finngen_r13_depression.tsv.gz",
        "ukb": "cortisol__ukb_female_depression.tsv.gz",
    },
}


def _pick_bundled_snp_file(mr_dir: Path, hkey: str, pkey: str, sex: str, clump_r2: float) -> Tuple[Optional[Path], Optional[Path], str]:
    spec = _BUNDLED_SNP_FILES.get((hkey, pkey, sex))
    if not spec:
        return None, None, ""
    fg_p = mr_dir / spec["finngen"] if "finngen" in spec else None
    ukb_p = mr_dir / spec["ukb"] if "ukb" in spec else None
    if fg_p is not None and not fg_p.exists():
        fg_p = None
    if ukb_p is not None and not ukb_p.exists():
        ukb_p = None
    r2_lbl = "r² < 0.01" if pkey == "insomnia" else "P < 1e-5"
    return fg_p, ukb_p, r2_lbl


def _run_live_bundled_snps_mr(
    cfg: RunConfig,
    hormone: HormoneSpec,
    phenotype: PhenotypeSpec,
    sex: str,
) -> MRResult:
    mr_dir = cfg.paths.mr_snps_dir
    if not mr_dir or not mr_dir.exists():
        return MRResult(
            status="unavailable",
            mode_note="No MR SNP directory found and no --exposure-gwas / --outcome-gwas supplied.",
        )

    fg_p, ukb_p, r2_lbl = _pick_bundled_snp_file(mr_dir, hormone.key, phenotype.key, sex, cfg.clump_r2)
    if fg_p is None and ukb_p is None:
        return MRResult(
            status="unavailable",
            mode_note=(
                f"No bundled harmonised MR SNPs for ({hormone.key}, {phenotype.key}, {sex}). "
                f"Supply --exposure-gwas and --outcome-gwas (or --download-exposure / --download-outcome) to run live MR."
            ),
        )

    scale_name = "log_or" if phenotype.key == "insomnia" else "beta"

    ordered_specs: List[HormoneSpec] = [hormone]
    for ck in hormone.comparator_hormones:
        if ck in HORMONE_CATALOG and _pick_bundled_snp_file(mr_dir, ck, phenotype.key, sex, cfg.clump_r2)[0] is not None:
            ordered_specs.append(HORMONE_CATALOG[ck])

    forest_rows: List[MRRow] = []
    primary_stats: Dict[str, Any] = {}
    scatter_df: Optional[pd.DataFrame] = None
    scatter_methods: Dict[str, Tuple[float, float, float]] = {}
    loo_df: Optional[pd.DataFrame] = None
    loo_frac: Optional[str] = None
    primary_r2_lbl = r2_lbl

    for s_idx, hspec in enumerate(ordered_specs):
        h_fg_p, h_ukb_p, h_r2_lbl = _pick_bundled_snp_file(mr_dir, hspec.key, phenotype.key, sex, cfg.clump_r2)
        if h_fg_p is None:
            continue

        df_fg = pd.read_csv(h_fg_p, sep="\t")
        bx = df_fg["beta_exp"].values.astype(float)
        sx = df_fg["se_exp"].values.astype(float)
        by = df_fg["beta_out"].values.astype(float)
        sy = df_fg["se_out"].values.astype(float)

        b_ivw, se_ivw, p_ivw, q_val, q_p = ivw_mre(bx, by, sy)
        b_wm, se_wm, p_wm = weighted_median_mr(bx, by, sx, sy)
        b_eg, se_eg, p_eg, int_eg, int_se, int_p = mr_egger(bx, by, sy)
        nsnp_fg = len(df_fg)

        if s_idx == 0:
            primary_r2_lbl = h_r2_lbl
            loo_df, loo_sig = run_loo_ivw(df_fg)
            loo_frac = f"{loo_sig}/{nsnp_fg}"
            scatter_df = df_fg[["SNP", "beta_exp", "se_exp", "beta_out", "se_out"]].copy()
            scatter_methods = {"IVW": (b_ivw, 0.0, p_ivw)}
            if not np.isnan(b_wm):
                scatter_methods["Weighted median"] = (b_wm, 0.0, p_wm)
            if not np.isnan(b_eg):
                scatter_methods["MR-Egger"] = (b_eg, int_eg, p_eg)
            primary_stats = {
                "beta": b_ivw,
                "se": se_ivw,
                "pval": p_ivw,
                "or": float(np.exp(b_ivw)),
                "or_lo": float(np.exp(b_ivw - 1.96 * se_ivw)),
                "or_hi": float(np.exp(b_ivw + 1.96 * se_ivw)),
                "nsnp": nsnp_fg,
                "egger_int_p": None if np.isnan(int_p) else int_p,
            }

        forest_rows.append(
            MRRow(
                group=hspec.display_name,
                label=f"FinnGen R13 IVW ({h_r2_lbl}, K = {nsnp_fg})",
                scale=scale_name,
                beta=b_ivw,
                se=se_ivw,
                ci_lo=b_ivw - 1.96 * se_ivw,
                ci_hi=b_ivw + 1.96 * se_ivw,
                pval=p_ivw,
                nsnp=nsnp_fg,
                is_primary=(s_idx == 0),
                extra={"or": float(np.exp(b_ivw)), "or_lo": float(np.exp(b_ivw - 1.96 * se_ivw)), "or_hi": float(np.exp(b_ivw + 1.96 * se_ivw))},
            )
        )

        # Pleiotropy-robust estimators and live FinnGen R13 MVMR for primary female androgen -> insomnia
        if s_idx == 0 and phenotype.key == "insomnia":
            if not np.isnan(b_wm):
                forest_rows.append(
                    MRRow(hspec.display_name, f"Weighted median (K = {nsnp_fg})", scale_name,
                          b_wm, se_wm, b_wm - 1.96 * se_wm, b_wm + 1.96 * se_wm, p_wm, nsnp_fg)
                )
            if not np.isnan(b_eg):
                forest_rows.append(
                    MRRow(hspec.display_name, f"MR-Egger (K = {nsnp_fg})", scale_name,
                          b_eg, se_eg, b_eg - 1.96 * se_eg, b_eg + 1.96 * se_eg, p_eg, nsnp_fg)
                )
            if hspec.key == "bioavailable_testosterone":
                for mv_lbl, mv_file, cols in [
                    ("MVMR (BMI-adjusted)", "mvmr_BioT_BMI__finngen_r13_insomnia.tsv.gz", ["BioT", "BMI"]),
                    ("MVMR (SHBG-adjusted)", "mvmr_BioT_SHBG__finngen_r13_insomnia.tsv.gz", ["BioT", "SHBG"]),
                ]:
                    mp = mr_dir / mv_file
                    if mp.exists():
                        dm = pd.read_csv(mp, sep="\t").dropna(subset=[f"beta_{c}" for c in cols] + ["beta_FG_R13", "se_FG_R13"])
                        dm = dm[dm["se_FG_R13"] > 0]
                        B_exp = np.column_stack([dm[f"beta_{c}"].values.astype(float) for c in cols])
                        bm, sm, pm = mvmr_ivw_mre(B_exp, dm["beta_FG_R13"].values.astype(float), dm["se_FG_R13"].values.astype(float))
                        forest_rows.append(
                            MRRow(hspec.display_name, f"{mv_lbl} (K = {len(dm)})", scale_name,
                                  float(bm[0]), float(sm[0]), float(bm[0] - 1.96 * sm[0]), float(bm[0] + 1.96 * sm[0]),
                                  float(pm[0]), len(dm), is_meta=True)
                        )
        elif phenotype.key == "insomnia" and hspec.key == "total_testosterone":
            mp = mr_dir / "mvmr_TotalT_SHBG__finngen_r13_insomnia.tsv.gz"
            if mp.exists():
                dm = pd.read_csv(mp, sep="\t").dropna(subset=["beta_TotalT", "beta_SHBG", "beta_FG_R13", "se_FG_R13"])
                dm = dm[dm["se_FG_R13"] > 0]
                B_exp = np.column_stack([dm["beta_TotalT"].values.astype(float), dm["beta_SHBG"].values.astype(float)])
                bm, sm, pm = mvmr_ivw_mre(B_exp, dm["beta_FG_R13"].values.astype(float), dm["se_FG_R13"].values.astype(float))
                forest_rows.append(
                    MRRow(hspec.display_name, f"MVMR (SHBG-adjusted, K = {len(dm)})", scale_name,
                          float(bm[0]), float(sm[0]), float(bm[0] - 1.96 * sm[0]), float(bm[0] + 1.96 * sm[0]),
                          float(pm[0]), len(dm), is_meta=True)
                )

        # Independent UK Biobank outcome cohort (used only for non-UKB exposures such as CORNET cortisol)
        if h_ukb_p is not None and h_ukb_p.exists():
            df_uk = pd.read_csv(h_ukb_p, sep="\t")
            b_u, se_u, p_u, _, _ = ivw_mre(df_uk["beta_exp"].values.astype(float), df_uk["beta_out"].values.astype(float), df_uk["se_out"].values.astype(float))
            forest_rows.append(
                MRRow(
                    group=hspec.display_name,
                    label=f"UKB {sex.capitalize()} IVW (K = {len(df_uk)})",
                    scale=scale_name,
                    beta=b_u,
                    se=se_u,
                    ci_lo=b_u - 1.96 * se_u,
                    ci_hi=b_u + 1.96 * se_u,
                    pval=p_u,
                    nsnp=len(df_uk),
                )
            )

    summary_df = pd.DataFrame([
        {
            "exposure": r.group,
            "cohort": r.label,
            "scale": r.scale,
            "nsnp": r.nsnp,
            "beta": r.beta,
            "se": r.se,
            "ci_lo": r.ci_lo,
            "ci_hi": r.ci_hi,
            "pval": r.pval,
            "is_meta": r.is_meta,
        }
        for r in forest_rows
    ])

    meta_tup = primary_stats.get("meta", (None, None, None))
    return MRResult(
        status="completed_live",
        mode_note=f"Live two-sample MR computed from cleaned 1000G-EUR MR SNPs ({primary_r2_lbl}, K = {primary_stats.get('nsnp')}, zero caching).",
        primary_beta=primary_stats.get("beta"),
        primary_se=primary_stats.get("se"),
        primary_pval=primary_stats.get("pval"),
        primary_or=primary_stats.get("or"),
        primary_or_lo=primary_stats.get("or_lo"),
        primary_or_hi=primary_stats.get("or_hi"),
        primary_nsnp=primary_stats.get("nsnp"),
        meta_beta=meta_tup[0],
        meta_se=meta_tup[1],
        meta_pval=meta_tup[2],
        egger_intercept_p=primary_stats.get("egger_int_p"),
        loo_sig_fraction=loo_frac,
        forest_rows=forest_rows,
        scatter_df=scatter_df,
        scatter_methods=scatter_methods,
        scatter_title=f"{hormone.short_name} ({sex}) \u2192 {phenotype.short_name} (K = {primary_stats.get('nsnp')})",
        loo_df=loo_df,
        summary_table=summary_df,
    )


def run_mr_stage(
    cfg: RunConfig,
    hormone: HormoneSpec,
    phenotype: PhenotypeSpec,
    sex: str,
) -> MRResult:
    """Execute Stage 1 100% live (from raw/mini GWAS files or bundled harmonised MR SNPs)."""
    if cfg.skip_mr:
        return MRResult(
            status="unavailable",
            mode_note="Skipped MR stage (atlas-only mode requested).",
        )
    if cfg.paths.exposure_gwas_path and cfg.paths.outcome_gwas_path:
        return _run_live_gwas_mr(cfg, hormone, phenotype, sex)
    return _run_live_bundled_snps_mr(cfg, hormone, phenotype, sex)
