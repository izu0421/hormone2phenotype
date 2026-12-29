"""End-to-end orchestrator for hormone2phenotype."""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, Optional

from .alphagenome import AlphaGenomeResult, run_alphagenome_stage
from .atlas import AtlasResult, run_atlas_stage
from .config import RunConfig
from .h2c_bridge import Hormone2CellResult, plot_hormone2cell_figure, run_hormone2cell
from .mr import MRResult, run_mr_stage
from .plotting import (
    plot_alphagenome_figure,
    plot_circuit_summary,
    plot_mr_figure,
    plot_single_cell_figure,
    write_html_report,
)
from .registry import HormoneSpec, PhenotypeSpec, resolve_hormone, resolve_phenotype, resolve_sex


@dataclass
class PipelineResult:
    """Complete result bundle returned by `run_pipeline()`."""

    hormone: HormoneSpec
    phenotype: PhenotypeSpec
    sex: str
    out_dir: Path
    mr: MRResult
    atlas: AtlasResult
    alphagenome: AlphaGenomeResult
    h2c: Optional[Hormone2CellResult] = None
    figures: Dict[str, Dict[str, Path]] = field(default_factory=dict)
    report_html: Optional[Path] = None
    summary_json: Optional[Path] = None


def run_pipeline(cfg: RunConfig, verbose: bool = True) -> PipelineResult:
    """Run all stages of hormone2phenotype for a (hormone, phenotype, sex) query."""
    sex = resolve_sex(cfg.sex)
    hormone = resolve_hormone(cfg.hormone, htc_csv=cfg.paths.htc_csv)
    phenotype = resolve_phenotype(cfg.phenotype)

    cfg.out_dir.mkdir(parents=True, exist_ok=True)
    tables_dir = cfg.out_dir / "tables"
    tables_dir.mkdir(exist_ok=True)

    if verbose:
        print(f"hormone2phenotype | {hormone.display_name} -> {phenotype.display_name} ({sex})")

    # Stage 1 — Causal genetics (MR)
    mr = run_mr_stage(cfg, hormone, phenotype, sex)
    if mr.summary_table is not None:
        mr.summary_table.to_csv(tables_dir / "mr_summary.tsv", sep="\t", index=False)
    if mr.scatter_df is not None:
        mr.scatter_df.to_csv(tables_dir / "mr_harmonised_snps.tsv", sep="\t", index=False)
    if mr.loo_df is not None:
        mr.loo_df.to_csv(tables_dir / "mr_loo_live.tsv", sep="\t", index=False)
    if verbose:
        if mr.primary_or is not None and mr.primary_pval is not None:
            print(f"  [1/4 MR]     OR = {mr.primary_or:.3f} (P = {mr.primary_pval:.3g}, K = {mr.primary_nsnp})")
        elif mr.primary_beta is not None and mr.primary_pval is not None:
            print(f"  [1/4 MR]     beta = {mr.primary_beta:+.3f} (P = {mr.primary_pval:.3g}, K = {mr.primary_nsnp})")
        else:
            print(f"  [1/4 MR]     {mr.status}")

    # Stage 2 — Hormone Cell Atlas source/target & ageing
    atlas = run_atlas_stage(cfg, hormone, phenotype, sex)
    if atlas.tissue_summary is not None:
        atlas.tissue_summary.to_csv(tables_dir / "hca_tissue_summary.tsv", sep="\t", index=False)
    if atlas.target_celltypes is not None:
        atlas.target_celltypes.to_csv(tables_dir / "hca_target_celltypes.tsv", sep="\t", index=False)
    if atlas.ovary_lmer is not None and not atlas.ovary_lmer.empty:
        atlas.ovary_lmer.to_csv(tables_dir / "ovary_lmer_live.tsv", sep="\t", index=False)
    if atlas.adrenal_lmer is not None and not atlas.adrenal_lmer.empty:
        atlas.adrenal_lmer.to_csv(tables_dir / "adrenal_lmer_live.tsv", sep="\t", index=False)
    if verbose:
        top_t = atlas.top_target_celltype or "n/a"
        print(f"  [2/4 Atlas]  {atlas.n_tissues_expressing} tissues, {atlas.n_celltypes_expressing} cell types | top: {top_t}")

    # Optional Stage 2b — Live `hormone2cell` scoring on user or demo `.h5ad`
    h2c_res: Optional[Hormone2CellResult] = None
    h5ad_src = cfg.h5ad_adata if cfg.h5ad_adata is not None else cfg.paths.h5ad_path
    if h5ad_src is not None:
        h2c_res = run_hormone2cell(
            h5ad_src,
            hormone=hormone,
            tissue_col=cfg.h2c_tissue_col,
            celltype_col=cfg.h2c_celltype_col,
            assay_col=cfg.h2c_assay_col,
            use_precomputed=cfg.h2c_use_precomputed,
            verbose=verbose,
        )
        if h2c_res.hpc_all is not None and not h2c_res.hpc_all.empty:
            h2c_res.hpc_all.to_csv(tables_dir / "h2c_hpc_all.tsv", sep="\t", index=False)
        if h2c_res.hrc_all is not None and not h2c_res.hrc_all.empty:
            h2c_res.hrc_all.to_csv(tables_dir / "h2c_hrc_all.tsv", sep="\t", index=False)
        if verbose:
            if h2c_res.status == "completed":
                print(f"  [2b  h2c]    {h2c_res.n_cells:,} cells scored ({len(h2c_res.tissues)} tissues)")
            else:
                print(f"  [2b  h2c]    {h2c_res.status}")

    # Stage 3 — AlphaGenome 2 cell-conditioned variant-to-gene circuit
    ag2 = run_alphagenome_stage(cfg, hormone, phenotype, sex)
    if ag2.curated_loci is not None:
        ag2.curated_loci.to_csv(tables_dir / "ag2_curated_loci.tsv", sep="\t", index=False)
    if verbose:
        if ag2.enrichment_adrenal_or is not None:
            print(f"  [3/4 AG2]    {ag2.n_variants} variants x {ag2.n_celltypes} pools | adrenal OR = {ag2.enrichment_adrenal_or:.1f} (P = {ag2.enrichment_adrenal_p:.3g})")
        else:
            print(f"  [3/4 AG2]    {ag2.status}")

    # Stage 4 — Publication-grade figures & HTML summary dashboard
    figs: Dict[str, Dict[str, Path]] = {}
    f1 = plot_mr_figure(mr, hormone, phenotype, sex, cfg)
    if f1:
        figs["fig1_mr_causality"] = f1
    f2 = plot_single_cell_figure(atlas, hormone, phenotype, sex, cfg)
    if f2:
        figs["fig2_single_cell_axis"] = f2
    if h2c_res is not None and h2c_res.status == "completed":
        fh2c = plot_hormone2cell_figure(h2c_res, hormone, cfg.out_dir, formats=cfg.formats, dpi=cfg.dpi)
        if fh2c:
            figs["fig_h2c_live"] = fh2c
    f3 = plot_alphagenome_figure(ag2, hormone, phenotype, sex, cfg)
    if f3:
        figs["fig3_alphagenome_circuit"] = f3
    figs["fig4_circuit_summary"] = plot_circuit_summary(mr, atlas, ag2, hormone, phenotype, sex, cfg)

    report_p = write_html_report(cfg.out_dir, hormone, phenotype, sex, mr, atlas, ag2, figs)

    summary_payload: Dict[str, Any] = {
        "query": {
            "hormone": hormone.key,
            "hormone_display": hormone.display_name,
            "phenotype": phenotype.key,
            "phenotype_display": phenotype.display_name,
            "sex": sex,
        },
        "mr": {
            "status": mr.status,
            "mode_note": mr.mode_note,
            "primary_beta": mr.primary_beta,
            "primary_se": mr.primary_se,
            "primary_pval": mr.primary_pval,
            "primary_or": mr.primary_or,
            "primary_nsnp": mr.primary_nsnp,
            "meta_beta": mr.meta_beta,
            "meta_pval": mr.meta_pval,
            "loo_sig_fraction": mr.loo_sig_fraction,
            "ldsc_rg": mr.ldsc_rg,
            "ldsc_gcov_int": mr.ldsc_gcov_int,
        },
        "atlas": {
            "status": atlas.status,
            "htc_hormone": atlas.htc_hormone_used,
            "n_tissues_expressing": atlas.n_tissues_expressing,
            "n_celltypes_expressing": atlas.n_celltypes_expressing,
            "top_source_tissues": atlas.top_source_tissues,
            "top_target_tissue": atlas.top_target_tissue,
            "top_target_celltype": atlas.top_target_celltype,
            "top_target_strength": atlas.top_target_strength,
        },
        "hormone2cell_live": (
            {
                "status": h2c_res.status,
                "mode_note": h2c_res.mode_note,
                "n_cells": h2c_res.n_cells,
                "n_genes": h2c_res.n_genes,
                "tissues": h2c_res.tissues,
                "assays": h2c_res.assays,
                "n_hpc_pairs": len(h2c_res.hpc_all) if h2c_res.hpc_all is not None else 0,
                "n_hrc_pairs": len(h2c_res.hrc_all) if h2c_res.hrc_all is not None else 0,
            }
            if h2c_res is not None
            else {"status": "not_requested"}
        ),
        "alphagenome": {
            "status": ag2.status,
            "n_variants": ag2.n_variants,
            "n_celltypes": ag2.n_celltypes,
            "enrichment_adrenal_or": ag2.enrichment_adrenal_or,
            "enrichment_adrenal_p": ag2.enrichment_adrenal_p,
            "top_regulatory_targets": ag2.top_regulatory_targets,
        },
        "figures": {k: {ext: str(p) for ext, p in v.items()} for k, v in figs.items()},
        "report_html": str(report_p),
    }
    json_p = cfg.out_dir / "circuit_summary.json"
    json_p.write_text(json.dumps(summary_payload, indent=2), encoding="utf-8")

    if verbose:
        try:
            out_disp = cfg.out_dir.relative_to(Path.cwd())
        except ValueError:
            out_disp = cfg.out_dir.name
        print(f"  [4/4 Output] {len(figs)} figures + {report_p.name} -> {out_disp}")

    return PipelineResult(
        hormone=hormone,
        phenotype=phenotype,
        sex=sex,
        out_dir=cfg.out_dir,
        mr=mr,
        atlas=atlas,
        alphagenome=ag2,
        h2c=h2c_res,
        figures=figs,
        report_html=report_p,
        summary_json=json_p,
    )
