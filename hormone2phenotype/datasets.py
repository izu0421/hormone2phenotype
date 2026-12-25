"""
Direct dataset downloaders and bundled single-cell `.h5ad` loaders for `hormone2phenotype`.

Provides one-call helpers for Google Colab and local workflows:
  - `list_available_datasets()`  — inspect curated public GWAS & single-cell `.h5ad` catalogs
  - `download_gwas(key)`         — fetch real public GWAS summary statistics (Ruth 2020, CORNET,
                                   FinnGen R13, Neale Lab UK Biobank) with resumable caching
  - `load_demo_h5ad(name)`       — load bundled `female_endocrine_axis_demo.h5ad` (11-female
                                   AdrenalGland + Ovary + Hypothalamus) or `hormone2cell`'s
                                   pancreas multi-assay `.h5ad`
  - `ensure_reference_data()`    — auto-locate or fetch the compact 37-tissue Hormone Cell Atlas,
                                   ageing `lmer`, MR, and AlphaGenome 2 reference bundle from GitHub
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


PUBLIC_GWAS_CATALOG: Dict[str, DatasetSpec] = {
    # --- Hormone exposure GWAS ---
    "cortisol": DatasetSpec(
        key="cortisol",
        kind="exposure_gwas",
        title="Morning plasma cortisol (CORNET 2021)",
        cohort="CORNET GWAMA (Crawford et al. 2021)",
        sex="both",
        sample_size="N = 25,314",
        filename="CORNET_2021_cortisol_gwama.txt",
        urls=("https://datashare.ed.ac.uk/server/api/core/bitstreams/2e37b2cb-9785-4c9f-91c2-48397cd9ba56/content",),
        approx_size_mb=95,
        notes="Fast public GWAMA download; canonical SERPINA6/CBG locus + suggestive polygenic loci.",
    ),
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
        approx_size_mb=330,
        notes="Genome-wide female bioavailable testosterone summary statistics (GRCh37).",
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
        approx_size_mb=330,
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
        approx_size_mb=330,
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
        approx_size_mb=330,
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
        approx_size_mb=330,
    ),
    # --- Outcome phenotype GWAS ---
    "insomnia_ukb_female": DatasetSpec(
        key="insomnia_ukb_female",
        kind="outcome_gwas",
        title="Insomnia symptoms (UKB female, field 1200)",
        cohort="Neale Lab UK Biobank Round 2",
        sex="female",
        sample_size="N = 193,987",
        filename="neale_1200_insomnia_female.tsv.bgz",
        urls=(f"{_NEALE_S3}/1200.gwas.imputed_v3.female.tsv.bgz",),
        approx_size_mb=42,
        notes="Fast S3 download; chr:pos:ref:alt format handled natively by hormone2phenotype.",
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
        approx_size_mb=42,
        notes="Fast S3 download; ideal external benchmark paired with CORNET cortisol.",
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
        approx_size_mb=42,
    ),
    "insomnia_finngen_r13": DatasetSpec(
        key="insomnia_finngen_r13",
        kind="outcome_gwas",
        title="Clinical insomnia (FinnGen R13 F5_INSOMNIA)",
        cohort="FinnGen Release 13",
        sex="both",
        sample_size="N = 483,667 (50,165 cases / 433,501 controls)",
        filename="finngen_R13_F5_INSOMNIA.gz",
        urls=(f"{_FG_R13}/finngen_R13_F5_INSOMNIA.gz",),
        approx_size_mb=620,
    ),
    "depression_finngen_r13": DatasetSpec(
        key="depression_finngen_r13",
        kind="outcome_gwas",
        title="Clinical depression (FinnGen R13 F5_DEPRESSIO)",
        cohort="FinnGen Release 13",
        sex="both",
        sample_size="N ~ 500,000",
        filename="finngen_R13_F5_DEPRESSIO.gz",
        urls=(f"{_FG_R13}/finngen_R13_F5_DEPRESSIO.gz",),
        approx_size_mb=620,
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
        approx_size_mb=620,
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
        approx_size_mb=620,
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
        approx_size_mb=620,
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
        approx_size_mb=12,
        notes="Bundled directly in the hormone2phenotype GitHub repository; ready for hormone2cell.",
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

# Compact reference bundle files hosted inside `data/reference/` on GitHub
REFERENCE_BUNDLE_FILES: Tuple[str, ...] = (
    "hca_female_htc.csv.gz",
    "hca_female_hpc_tissue.csv",
    "hca_female_hpc_broadct.csv",
    "pseudobulk_ovary_breast.csv",
    "sc_lmer_results.tsv",
    "adrenal_female_pseudobulk.csv",
    "adrenal_female_lmer_results.tsv",
    "adrenal_11donor_projected_umap.csv.gz",
    "mr_r13_forward.tsv",
    "mr_validation_mrlap.tsv",
    "mr_r13_ldsc.tsv",
    "mr_r13_loo.tsv",
    "mr_r13_cache/univ_harm_BioT_FG_R13.tsv",
    "ag2_multidonor/cc_variant_summary_multidonor.csv",
    "ag2_multidonor/cc_nominated_gene_multidonor.csv",
)


def default_cache_dir() -> Path:
    env = os.environ.get("H2P_CACHE_DIR", "").strip()
    base = Path(env).expanduser().resolve() if env else (Path.home() / ".cache" / "hormone2phenotype")
    base.mkdir(parents=True, exist_ok=True)
    return base


def _repo_data_dir() -> Optional[Path]:
    """Return `<repo>/data` when running from a local git clone or editable install."""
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

    # Standard streaming download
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
                    if verbose and total_i and (n_bytes - last_report >= 40 * 1024 * 1024):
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

    # 1. Check local repo `data/h5ad/` first (zero download if cloned!)
    repo_data = _repo_data_dir()
    if repo_data is not None:
        local_cand = repo_data / "h5ad" / spec.filename
        if local_cand.exists():
            if verbose:
                print(f"[local] {spec.title} -> {local_cand}")
            return local_cand

    # 2. Download to local cache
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
    """
    Ensure the compact `hormone2phenotype` reference bundle (~3.5 MB) is present locally.

    Returns the directory containing `hca_female_htc.csv.gz`, donor `lmer` ageing tables,
    flagship cached MR tables, and multi-donor AlphaGenome 2 tables.
    """
    if not force_download:
        repo_data = _repo_data_dir()
        if repo_data is not None and (repo_data / "reference" / "hca_female_htc.csv.gz").exists():
            return repo_data / "reference"

    ref_dir = Path(dest_dir).expanduser().resolve() if dest_dir else (default_cache_dir() / "reference")
    ref_dir.mkdir(parents=True, exist_ok=True)

    missing = [rel for rel in REFERENCE_BUNDLE_FILES if force_download or not (ref_dir / rel).exists()]
    if missing and verbose:
        print(f"[hormone2phenotype] Fetching {len(missing)} compact reference files from github.com/{GITHUB_REPO}...")
    for rel in missing:
        url = f"{GITHUB_RAW_BASE}/data/reference/{rel}"
        download_file(url, ref_dir / rel, overwrite=force_download, verbose=False)
    if missing and verbose:
        print(f"[ok] Reference bundle ready at {ref_dir}")
    return ref_dir
