"""Command-line interface for `hormone2phenotype`."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import List, Optional

from . import __version__
from .config import DataPaths, RunConfig
from .datasets import (
    DEMO_GWAS_PRESETS,
    PUBLIC_H5AD_CATALOG,
    download_gwas,
    ensure_reference_data,
    get_demo_gwas_pair,
    get_demo_h5ad_path,
    list_available_datasets,
    list_demo_gwas_presets,
)
from .pipeline import run_pipeline
from .registry import list_supported_hormones, list_supported_phenotypes


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="hormone2phenotype",
        description=(
            "Map a clinical (hormone, phenotype, sex) hypothesis to a causal "
            "multi-organ endocrine circuit across Mendelian randomisation, "
            "multi-organ single-cell transcriptomics (Hormone Cell Atlas and "
            "optional hormone2cell .h5ad scoring), and cell-conditioned AlphaGenome 2."
        ),
    )
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    sub = p.add_subparsers(dest="command", required=True)

    # `run`
    r = sub.add_parser("run", help="Run the end-to-end hormone2phenotype pipeline and generate figures.")
    r.add_argument("--hormone", "-H", required=True, help="Hormone name (e.g. bioavailable_testosterone, shbg, estradiol, cortisol)")
    r.add_argument("--phenotype", "-P", required=True, help="Phenotype name (e.g. insomnia, mood_depression, metabolic_bmi)")
    r.add_argument("--sex", "-S", default="female", choices=["female", "male", "both"], help="Biological sex stratification (default: female)")
    r.add_argument("--out", "-o", default=None, help="Output directory (default: ./h2p_<hormone>_<phenotype>_<sex>)")
    r.add_argument("--data-dir", default=None, help="Reference data directory (auto-discovered by default)")
    r.add_argument("--exposure-gwas", default=None, help="Local exposure GWAS TSV/TSV.gz for live two-sample MR")
    r.add_argument("--outcome-gwas", default=None, help="Local outcome GWAS TSV/TSV.gz for live two-sample MR")
    r.add_argument("--download-exposure", default=None, help="Public GWAS key or URL to auto-download as exposure (e.g. cortisol)")
    r.add_argument("--download-outcome", default=None, help="Public GWAS key or URL to auto-download as outcome (e.g. depression_ukb_female)")
    r.add_argument("--demo-preset", default=None, help="Instant bundled real-GWAS preset (e.g. shbg_bmi_ukb_female, cortisol_depression_finngen)")
    r.add_argument("--h5ad", default=None, help="Local .h5ad path OR preset ('female_endocrine_axis', 'pancreas_hormone2cell') for live hormone2cell scoring")
    r.add_argument("--htc-csv", default=None, help="Optional explicit path to Hormone Cell Atlas HTC CSV/CSV.gz")
    r.add_argument("--ag2-dir", default=None, help="Optional explicit path to AlphaGenome 2 output directory")
    r.add_argument("--pval-threshold", type=float, default=5e-8, help="GWAS P-value threshold for live MR instruments (default: 5e-8)")
    r.add_argument("--clump-kb", type=int, default=10_000, help="Distance clumping window in kb for live MR (default: 10000)")
    r.add_argument("--clump-r2", type=float, default=0.01, help="LD clumping r2 threshold for bundled 1000G-EUR MR SNPs (0.01 or 0.001; default: 0.01)")
    r.add_argument("--include-breast", action="store_true", help="Include off-target breast cell pools in AlphaGenome 2 heatmap")
    r.add_argument("--formats", default="pdf,png,svg", help="Comma-separated figure formats (default: pdf,png,svg)")
    r.add_argument("--quiet", action="store_true", help="Suppress progress output")

    # `list-hormones`
    lh = sub.add_parser("list-hormones", help="List supported hormones (curated + 153 Hormone Cell Atlas entries).")
    lh.add_argument("--data-dir", default=None, help="Optional reference data directory")

    # `list-phenotypes`
    sub.add_parser("list-phenotypes", help="List built-in clinical phenotype presets.")

    # `list-datasets`
    ld = sub.add_parser("list-datasets", help="List downloadable public GWAS & bundled single-cell .h5ad datasets.")
    ld.add_argument("--kind", default=None, choices=["exposure_gwas", "outcome_gwas", "h5ad"], help="Optional filter by dataset kind")

    # `download`
    dl = sub.add_parser("download", help="Download a public GWAS, demo .h5ad, or the compact reference bundle.")
    dl.add_argument("--dataset", required=True, help="Dataset key (from list-datasets) or 'reference_bundle'")
    dl.add_argument("--dest", default=None, help="Optional destination directory")

    # `check-env`
    ce = sub.add_parser("check-env", help="Inspect discovered local data caches and optional dependencies.")
    ce.add_argument("--data-dir", default=None, help="Optional reference data directory")

    return p


def main(argv: Optional[List[str]] = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)

    if args.command == "list-hormones":
        paths = DataPaths.discover(data_dir=args.data_dir)
        hs = list_supported_hormones(htc_csv=paths.htc_csv)
        print(f"Supported hormones ({len(hs)}):")
        for h in hs:
            print(f"  - {h}")
        return 0

    if args.command == "list-phenotypes":
        ps = list_supported_phenotypes()
        print(f"Built-in phenotype presets ({len(ps)}):")
        for p in ps:
            print(f"  - {p}")
        return 0

    if args.command == "list-datasets":
        df = list_available_datasets(kind=args.kind)
        print(df[["key", "kind", "sample_size", "approx_mb", "title"]].to_string(index=False))
        return 0

    if args.command == "download":
        ds = args.dataset.strip().lower()
        if ds == "reference_bundle":
            p = ensure_reference_data(dest_dir=args.dest, verbose=True)
            print(f"Reference bundle ready: {p}")
        elif ds in PUBLIC_H5AD_CATALOG:
            p = get_demo_h5ad_path(ds, dest_dir=args.dest, verbose=True)
            print(f"Single-cell .h5ad ready: {p}")
        else:
            p = download_gwas(args.dataset, dest_dir=args.dest, verbose=True)
            print(f"GWAS ready: {p}")
        return 0

    if args.command == "check-env":
        paths = DataPaths.discover(data_dir=args.data_dir)
        print(f"hormone2phenotype v{__version__} environment check (zero-cache):")
        for k in ("project_root", "data_dir", "mr_snps_dir", "ageing_h5ad_path", "htc_csv", "hpc_tissue_csv", "ag2_dir"):
            v = getattr(paths, k)
            mark = "OK" if (v and Path(v).exists()) else "missing"
            print(f"  {k:<18} [{mark:<7}] {v}")
        from .h2c_bridge import is_hormone2cell_available
        print(f"  {'hormone2cell':<18} [{'OK' if is_hormone2cell_available() else 'missing':<7}] Teichlab/hormone2cell")
        return 0

    if args.command == "run":
        exp_path = args.exposure_gwas
        out_path = args.outcome_gwas
        if args.demo_preset:
            ep, op, _ = get_demo_gwas_pair(args.demo_preset, verbose=not args.quiet)
            exp_path = exp_path or str(ep)
            out_path = out_path or str(op)
        if args.download_exposure and not exp_path:
            exp_path = str(download_gwas(args.download_exposure, verbose=not args.quiet))
        if args.download_outcome and not out_path:
            out_path = str(download_gwas(args.download_outcome, verbose=not args.quiet))

        paths = DataPaths.discover(
            data_dir=args.data_dir,
            htc_csv=args.htc_csv,
            ag2_dir=args.ag2_dir,
            exposure_gwas=exp_path,
            outcome_gwas=out_path,
            h5ad=args.h5ad,
        )
        default_out = f"h2p_{args.hormone.lower()}_{args.phenotype.lower()}_{args.sex.lower()}"
        cfg = RunConfig(
            hormone=args.hormone,
            phenotype=args.phenotype,
            sex=args.sex,
            out_dir=Path(args.out or default_out),
            paths=paths,
            pval_threshold=args.pval_threshold,
            clump_kb=args.clump_kb,
            clump_r2=args.clump_r2,
            include_offtarget_breast=args.include_breast,
            formats=tuple(f.strip().lower() for f in args.formats.split(",") if f.strip()),
        )
        run_pipeline(cfg, verbose=not args.quiet)
        return 0

    return 1


if __name__ == "__main__":
    sys.exit(main())
