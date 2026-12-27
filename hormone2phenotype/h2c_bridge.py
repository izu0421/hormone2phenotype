"""
Optional adapter for the independent `Teichlab/hormone2cell` package (Fei et al., 2026).

Allows any user-supplied or bundled single-cell / single-nucleus `.h5ad` file
to be scored using the third-party `hormone2cell` package for both:
  - Hormone-Producing Cell types (HPCs, specificity-adjusted enzymatic logic)
  - Hormone-Receiving Cell types (HRCs, receptor expression strength)

and renders a clean two-panel summary figure (`fig_h2c_live.{pdf,png,svg}`)
plus machine-readable TSV tables inside the `hormone2phenotype` output folder.
"""

from __future__ import annotations

from contextlib import redirect_stdout
from dataclasses import dataclass, field
import io
from pathlib import Path
import sys
from typing import Dict, List, Optional
import tempfile
import numpy as np
import pandas as pd
import scipy.sparse as sp

from .registry import HormoneSpec


@dataclass
class Hormone2CellResult:
    """Structured output from live `hormone2cell` scoring on an AnnData `.h5ad`."""

    status: str                                 # "completed" | "unavailable"
    mode_note: str
    n_cells: int = 0
    n_genes: int = 0
    tissues: List[str] = field(default_factory=list)
    assays: List[str] = field(default_factory=list)
    ave_exp: Optional[pd.DataFrame] = None
    hpc_all: Optional[pd.DataFrame] = None
    hrc_all: Optional[pd.DataFrame] = None
    hpc_hormone: Optional[pd.DataFrame] = None
    hrc_hormone: Optional[pd.DataFrame] = None


def is_hormone2cell_available() -> bool:
    """Return True if the `hormone2cell` package is importable."""
    try:
        import hormone2cell  # noqa: F401
        return True
    except ImportError:
        return False


def _pick_obs_col(obs: pd.DataFrame, candidates: List[str]) -> Optional[str]:
    low = {c.lower(): c for c in obs.columns}
    for cand in candidates:
        if cand.lower() in low:
            return low[cand.lower()]
    return None


def prepare_anndata_for_hormone2cell(
    adata,
    *,
    tissue_col: Optional[str] = None,
    celltype_col: Optional[str] = None,
    assay_col: Optional[str] = None,
    default_tissue: str = "Tissue",
    default_assay: str = "cell",
):
    """
    Standardise an AnnData object for `hormone2cell.compute_aveExp_by_category`.

    Handles:
      - Unpacking `adata.raw.to_adata()` when `.X` is log-normalised and `.raw` has raw UMI counts
      - Setting `var_names` to HGNC symbols from `var['feature_name']` / `var['gene_symbol']` if indexed by Ensembl IDs
      - Standardising `obs['Tissue']`, `obs['cell_type']`, and `obs['suspension_type']` (`'cell'` / `'nucleus'`)
    """
    a = adata.copy()

    # Safely inspect max expression on sparse OR dense numpy X (avoids memoryview .size crash!)
    def _max_val(mat) -> float:
        if sp.issparse(mat):
            return float(mat.data.max()) if mat.data.size > 0 else 0.0
        arr = np.asarray(mat)
        return float(np.nanmax(arr)) if arr.size > 0 else 0.0

    if _max_val(a.X) <= 100 and a.raw is not None and _max_val(a.raw.X) > 100:
        a = a.raw.to_adata()

    # hormone2cell.check_count_data assumes CSR sparse matrix (.data.size / .data.max())
    if not isinstance(a.X, sp.csr_matrix):
        a.X = sp.csr_matrix(a.X)

    # Map var_names to HGNC symbols if indexed by Ensembl IDs
    if len(a.var_names) > 0 and str(a.var_names[0]).startswith("ENSG"):
        sym_col = _pick_obs_col(a.var, ["feature_name", "gene_symbol", "gene_name", "symbol", "hgnc_symbol"])
        if sym_col is not None:
            a.var["gene_id"] = a.var_names.astype(str)
            a.var_names = a.var[sym_col].astype(str)
            a.var_names_make_unique()

    # Standardise Tissue
    t_col = tissue_col or _pick_obs_col(a.obs, ["Tissue", "tissue", "organ", "tissue_general"])
    if t_col is not None:
        a.obs["Tissue"] = a.obs[t_col].astype(str)
    else:
        a.obs["Tissue"] = str(default_tissue)

    # Standardise cell_type
    ct_col = celltype_col or _pick_obs_col(
        a.obs,
        ["cell_type", "celltype_level1", "Celltype", "Curated_annotation", "cell_ontology_class", "cluster", "leiden"],
    )
    if ct_col is None:
        raise ValueError(
            f"Could not detect a cell-type column in adata.obs ({list(a.obs.columns)}). "
            f"Pass celltype_col='...'."
        )
    a.obs["cell_type"] = a.obs[ct_col].astype(str)

    # Standardise suspension_type -> 'cell' or 'nucleus'
    s_col = assay_col or _pick_obs_col(a.obs, ["suspension_type", "assay", "assay_type"])
    if s_col is not None:
        raw_s = a.obs[s_col].astype(str).str.lower()
        a.obs["suspension_type"] = np.where(
            raw_s.str.contains("nuc|snrna|sn_", regex=True), "nucleus", "cell"
        )
    else:
        a.obs["suspension_type"] = default_assay

    return a


def _clean_ct_tissue(raw: str) -> str:
    if "____" in raw:
        t, ct = raw.split("____", 1)
        t_short = {
            "AdrenalGland": "Adrenal",
            "Hypothalamus": "Hyp",
            "CerebralCortex": "Cortex",
        }.get(t, t)
        ct_clean = (
            ct.replace("adrenal_cortex_zona_glomerulosa_aldosterone_producing_cell", "ZG (aldosterone+)")
            .replace("adrenal_cortex_zona_", "zona ")
            .replace("adrenal_medulla_", "medulla ")
            .replace("adrenal_capsule_", "capsule ")
            .replace("_", " ")
        )
        return f"{t_short}: {ct_clean}"
    return raw.replace("_", " ")


def _reshape_hormone_wide_pandas3_safe(
    hormone_wide: pd.DataFrame,
    celltype_column: str = "Celltype_unique",
    tissue_col: str = "Tissue",
    split: str = "____",
) -> pd.DataFrame:
    """Pandas 3.0 / PyArrow-safe drop-in replacement for `hormone2cell.utils.reshape_hormone_wide`.

    Upstream `hormone2cell` executes `hormone_long.columns.values[0] = 'Hormone'`,
    which raises `ValueError: Cannot modify read-only array` on pandas 3.0's
    read-only ArrowStringArray columns (default on Python 3.13 / Google Colab).
    """
    hormone_long = hormone_wide.reset_index()
    cols = list(hormone_long.columns)
    cols[0] = "Hormone"
    hormone_long.columns = cols
    hormone_long = pd.melt(
        hormone_long,
        id_vars=["Hormone"],
        var_name=celltype_column,
        value_name="Strength",
    )
    hormone_long[tissue_col] = [str(i).split(split)[0] for i in hormone_long[celltype_column]]
    return hormone_long


def _patch_hormone2cell_for_pandas3() -> None:
    """Ensure `hormone2cell` works seamlessly on pandas 3.0+ (PyArrow read-only Index).

    Note: `hormone2cell.__init__` imports the function `hormone_strength` with the
    same name as the submodule `hormone2cell.hormone_strength`, shadowing attribute
    lookup. We therefore patch `sys.modules[...]` AND `hormone_strength.__globals__`
    directly so both `adjustment=True` (HPC) and `adjustment=False` (HRC) use the
    pandas 3.0-safe implementation.
    """
    import hormone2cell

    for mod_name, mod in list(sys.modules.items()):
        if mod is not None and (mod_name == "hormone2cell" or mod_name.startswith("hormone2cell.")):
            if hasattr(mod, "reshape_hormone_wide"):
                setattr(mod, "reshape_hormone_wide", _reshape_hormone_wide_pandas3_safe)
    if hasattr(hormone2cell, "hormone_strength") and hasattr(hormone2cell.hormone_strength, "__globals__"):
        hormone2cell.hormone_strength.__globals__["reshape_hormone_wide"] = _reshape_hormone_wide_pandas3_safe


def run_hormone2cell(
    adata_or_path,
    hormone: Optional[HormoneSpec] = None,
    *,
    tissue_col: Optional[str] = None,
    celltype_col: Optional[str] = None,
    assay_col: Optional[str] = None,
    use_precomputed: bool = True,
    verbose: bool = True,
) -> Hormone2CellResult:
    """Execute live `hormone2cell` HPC + HRC scoring on an AnnData object or `.h5ad` path."""
    if not is_hormone2cell_available():
        return Hormone2CellResult(
            status="unavailable",
            mode_note="Package `hormone2cell` is not installed. Run `pip install hormone2cell` to enable live .h5ad scoring.",
        )

    import anndata as ad
    import hormone2cell

    _patch_hormone2cell_for_pandas3()

    adata = ad.read_h5ad(adata_or_path) if isinstance(adata_or_path, (str, Path)) else adata_or_path
    a = prepare_anndata_for_hormone2cell(
        adata, tissue_col=tissue_col, celltype_col=celltype_col, assay_col=assay_col
    )

    tissues = sorted(a.obs["Tissue"].unique().tolist())
    assays = sorted(a.obs["suspension_type"].unique().tolist())

    if verbose:
        print(f"[hormone2cell] Scoring {a.n_obs:,} cells x {a.n_vars:,} genes | tissues={tissues} | assays={assays}")

    # Quiet noisy internal hormone2cell stdout prints while keeping clean summary messages
    with redirect_stdout(io.StringIO()):
        ave = hormone2cell.compute_aveExp_by_category(
            a,
            sc_sn_col="suspension_type",
            celltype_col="cell_type",
            tissue_col="Tissue",
        )

    hprod_def = hormone2cell.data.load_hormone_producing_file()
    hrec_def = hormone2cell.data.load_hormone_receptor_file()

    def _score_by_assay(geneset_def: pd.DataFrame, *, is_hpc: bool) -> pd.DataFrame:
        import os
        import warnings

        per_assay: Dict[str, pd.DataFrame] = {}
        orig_cwd = os.getcwd()
        with tempfile.TemporaryDirectory(prefix="h2c_") as tmpdir:
            try:
                # hormone2cell prepends "Adjustment_" to max_expression_file, so run inside tmpdir with a bare filename
                os.chdir(tmpdir)
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", FutureWarning)
                    with redirect_stdout(io.StringIO()):
                        for assay_name in assays:
                            sub = ave[ave["suspension_type"] == assay_name].copy()
                            if sub.empty:
                                continue
                            res_a = hormone2cell.hormone_strength(
                                ave_all=sub,
                                geneset_definition=geneset_def,
                                celltype_column="Celltype_tissue",
                                tissue_col="Tissue",
                                adjustment=is_hpc,
                                assay=assay_name,
                                include_cols=[f"hpc_include{i}" for i in range(1, 9)] if is_hpc else ["receptorgene1", "receptorgene2"],
                                exclude_cols=["hpc_exclude1", "hpc_exclude2"] if is_hpc else [],
                                use_precomputed=assay_name if use_precomputed else None,
                                max_expression_file=f"max_{'hpc' if is_hpc else 'hrc'}_{assay_name}.csv",
                            )
                            per_assay[assay_name] = res_a
            finally:
                os.chdir(orig_cwd)

        if "cell" in per_assay and "nucleus" in per_assay and not per_assay["cell"].empty and not per_assay["nucleus"].empty:
            out = hormone2cell.combine_assay(
                cell=per_assay["cell"],
                nucleus=per_assay["nucleus"],
                celltype_column="Celltype_tissue",
            )
        elif per_assay:
            out = pd.concat(per_assay.values(), ignore_index=True)
        else:
            out = pd.DataFrame(columns=["Hormone", "Celltype_tissue", "Strength", "assay"])
        if not out.empty and "Celltype_tissue" in out.columns:
            out = out.copy()
            out["cell_type_clean"] = [_clean_ct_tissue(str(x)) for x in out["Celltype_tissue"]]
            out["tissue"] = [str(x).split("____")[0] if "____" in str(x) else "" for x in out["Celltype_tissue"]]
            out = out.sort_values("Strength", ascending=False).reset_index(drop=True)
        return out

    hpc_all = _score_by_assay(hprod_def, is_hpc=True)
    hrc_all = _score_by_assay(hrec_def, is_hpc=False)

    hpc_h = hrc_h = None
    if hormone is not None:
        q = hormone.htc_hormone.lower()
        q_tokens = {q, hormone.key.lower(), hormone.short_name.lower().split()[0]}
        # Include canonical family synonyms used in hormone2cell's producing table
        if q in {"testosterone", "androgens"}:
            q_tokens |= {"testosterone", "androgens", "androgen"}
        elif q in {"estradiol_17beta", "estrogens"}:
            q_tokens |= {"estradiol_17beta", "estrogens", "estradiol"}
        if not hpc_all.empty:
            m_hpc = hpc_all["Hormone"].astype(str).str.lower().apply(
                lambda x: x in q_tokens or any(tok in x for tok in q_tokens if len(tok) >= 4)
            )
            hpc_h = (
                hpc_all[m_hpc]
                .sort_values("Strength", ascending=False)
                .drop_duplicates(subset=["Celltype_tissue"], keep="first")
                .reset_index(drop=True)
            )
        if not hrc_all.empty:
            m_hrc = hrc_all["Hormone"].astype(str).str.lower().apply(
                lambda x: x in q_tokens or any(tok in x for tok in q_tokens if len(tok) >= 4)
            )
            hrc_h = (
                hrc_all[m_hrc]
                .sort_values("Strength", ascending=False)
                .drop_duplicates(subset=["Celltype_tissue"], keep="first")
                .reset_index(drop=True)
            )

    note = (
        f"Live hormone2cell scored {a.n_obs:,} cells across {len(tissues)} tissue(s) "
        f"({', '.join(tissues)}): {len(hpc_all):,} HPC pairs, {len(hrc_all):,} HRC pairs."
    )
    return Hormone2CellResult(
        status="completed",
        mode_note=note,
        n_cells=int(a.n_obs),
        n_genes=int(a.n_vars),
        tissues=tissues,
        assays=assays,
        ave_exp=ave,
        hpc_all=hpc_all,
        hrc_all=hrc_all,
        hpc_hormone=hpc_h,
        hrc_hormone=hrc_h,
    )


def plot_hormone2cell_figure(
    h2c: Hormone2CellResult,
    hormone: HormoneSpec,
    out_dir: Path,
    formats: tuple[str, ...] = ("pdf", "png", "svg"),
    dpi: int = 300,
) -> Optional[Dict[str, Path]]:
    """Render a clean 2-panel summary of live `hormone2cell` HPC and HRC predictions."""
    if h2c.status != "completed" or (h2c.hpc_all is None and h2c.hrc_all is None):
        return None

    import matplotlib
    if "matplotlib.pyplot" not in sys.modules:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from .plotting import _apply_style, NAVY, RED, TEAL, BLUE, PLUM, AMBER, SLATE, TISSUE_COL

    _apply_style()
    fig, (axL, axR) = plt.subplots(1, 2, figsize=(9.4, 4.15), facecolor="white")
    fig.subplots_adjust(left=0.22, right=0.98, top=0.86, bottom=0.14, wspace=0.72)

    pal = [RED, TEAL, BLUE, PLUM, AMBER]

    def _draw(ax, df_sub: Optional[pd.DataFrame], df_all: Optional[pd.DataFrame], letter: str, kind: str, accent: str):
        use_all = df_sub is None or df_sub.empty
        src = df_all if use_all else df_sub
        if src is None or src.empty:
            ax.text(0.5, 0.5, f"No {kind} pairs detected", ha="center", va="center", color=SLATE, transform=ax.transAxes)
            ax.axis("off")
            return
        top = src.head(12).iloc[::-1].reset_index(drop=True)
        labels = [
            f"{r['cell_type_clean']} ({r['Hormone']})" if use_all else str(r["cell_type_clean"])
            for _, r in top.iterrows()
        ]
        tissues = top["tissue"].astype(str).tolist()
        uniq_t = list(dict.fromkeys(tissues))
        t_col = {t: TISSUE_COL.get(t, pal[i % len(pal)]) for i, t in enumerate(uniq_t)}
        cols = [t_col[t] for t in tissues]
        ax.barh(range(len(top)), top["Strength"].values, height=0.62, color=cols, edgecolor=NAVY, lw=0.55)
        ax.set_yticks(range(len(top)), labels, fontsize=5.8)
        if len(top) < 5:
            pad = (5 - len(top)) * 0.55
            ax.set_ylim(-0.6 - pad, len(top) - 0.4 + pad)
        ax.set_xlabel(f"hormone2cell {kind} strength", fontsize=6.4)
        scope = "all hormones (top pairs)" if use_all else hormone.short_name
        ax.set_title(f"{letter}   Live hormone2cell {kind}: {scope}", loc="left", fontsize=7.4, fontweight="bold", color=NAVY, pad=8)

    _draw(axL, h2c.hpc_hormone, h2c.hpc_all, "a", "producing (HPC)", PLUM)
    _draw(axR, h2c.hrc_hormone, h2c.hrc_all, "b", "receiving (HRC)", TEAL)

    out_dir.mkdir(parents=True, exist_ok=True)
    saved: Dict[str, Path] = {}
    for ext in formats:
        p = out_dir / f"fig_h2c_live.{ext}"
        fig.savefig(p, dpi=dpi, facecolor="white", bbox_inches="tight", pad_inches=0.08)
        saved[ext] = p
    plt.close(fig)
    return saved
