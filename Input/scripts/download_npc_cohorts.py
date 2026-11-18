#!/usr/bin/env python3
"""Download the two nasopharyngeal carcinoma cohorts (UMPDO3 clinical side).

UMPDO3 (NPC PDO, 14 paired samples) has no TCGA counterpart -- NPC is not in
TCGA/ICGC -- so the clinical axes (T4-A survival, T4-B response) need GEO.
Two cohorts are fetched here:

  GSE132112  induction-chemotherapy RESPONSE (T4-B)
             95 LA-NPC patients, real RECIST label: CR 32 / PR 39 / SD 24.
             TPF regimen (docetaxel + cisplatin + 5-FU). HTA-2.0 (GPL17585),
             same platform family as GSE106584 (GPL17586).
             Expression: supplement probe-level matrix (283 MB gz); the series
             matrix carries only metadata.

  GSE102349  treatment-naive NPC with PFS (T4-A substitute)
             113 patients, RNA-seq (Illumina HiSeq 2000), time-to-event +
             event (disease progression / last follow-up). No drug record, so
             this is the weak form of class A (score vs prognosis only).
             Expression: supplement processed matrix (5.9 MB gz).

Both land in Input/raw/GEO/ following the existing convention:
  <GSE>_expression.tsv   feature x sample, first column 'feature'
  <GSE>_phenotype.tsv    one row per GSM, GEO-style column names
  <GSE>_series_matrix.txt.gz

The TSV pair is what build_geo_dataset.py consumes; keeping the raw GEO files
alongside makes the provenance auditable without re-downloading.

Usage (direct connection is 2.3x faster than the Clash proxy -- see
Input/README.md appendix D):
  env -u http_proxy -u https_proxy -u all_proxy python3 scripts/download_npc_cohorts.py
  env -u http_proxy -u https_proxy -u all_proxy python3 scripts/download_npc_cohorts.py --check
"""

import argparse
import gzip
import subprocess
import sys
from pathlib import Path

INPUT = Path(__file__).resolve().parent.parent
GEO = INPUT / "raw" / "GEO"

FTP = "https://ftp.ncbi.nlm.nih.gov/geo/series"

# gse -> (platform, series matrix url, expression url, local expression name)
COHORTS = {
    "GSE132112": dict(
        platform="GPL17585",
        series=f"{FTP}/GSE132nnn/GSE132112/matrix/GSE132112_series_matrix.txt.gz",
        expression=f"{FTP}/GSE132nnn/GSE132112/suppl/"
                   "GSE132112_nor_data_probelevel.txt.gz",
        expression_name="GSE132112_probelevel.txt.gz",
        note="HTA-2.0 probe-level, 283MB gz; series matrix is metadata only"),
    "GSE102349": dict(
        platform="GPL11154",
        series=f"{FTP}/GSE102nnn/GSE102349/matrix/GSE102349_series_matrix.txt.gz",
        expression=f"{FTP}/GSE102nnn/GSE102349/suppl/"
                   "GSE102349_NPC_mRNA_processed.txt.gz",
        expression_name="GSE102349_processed.txt.gz",
        note="RNA-seq processed matrix, 5.9MB gz; gene symbols + accessions"),
}


def _curl(url: str, out: Path, timeout: int = 3600) -> bool:
    """Direct download (proxy stripped). Resume when the server allows it."""
    out.parent.mkdir(parents=True, exist_ok=True)
    cmd = ["env", "-u", "http_proxy", "-u", "https_proxy", "-u", "all_proxy",
           "curl", "-sSL", "--max-time", str(timeout), "-C", "-",
           "-o", str(out), url]
    r = subprocess.run(cmd)
    if r.returncode not in (0, 33):        # 33 = "server does not support resume"
        return False
    return out.exists() and out.stat().st_size > 0


def _gzip_ok(path: Path) -> bool:
    if not path.exists():
        return False
    try:
        with gzip.open(path, "rb") as fh:
            fh.read(1 << 20)
        return True
    except (OSError, EOFError):
        return False


def fetch(gse: str) -> None:
    meta = COHORTS[gse]
    GEO.mkdir(parents=True, exist_ok=True)

    sm = GEO / f"{gse}_series_matrix.txt.gz"
    if not _gzip_ok(sm):
        print(f"  series matrix -> {sm.name}", flush=True)
        _curl(meta["series"], sm, timeout=300)
    print(f"  series matrix: {sm.stat().st_size / 1e6:.2f} MB" if sm.exists()
          else "  series matrix: MISSING", flush=True)

    expr = GEO / meta["expression_name"]
    if not _gzip_ok(expr):
        print(f"  expression -> {expr.name} ({meta['note']})", flush=True)
        _curl(meta["expression"], expr)
    if expr.exists():
        print(f"  expression: {expr.stat().st_size / 1e6:.1f} MB", flush=True)
    else:
        print("  expression: MISSING", flush=True)


def check() -> None:
    for gse, meta in COHORTS.items():
        sm = GEO / f"{gse}_series_matrix.txt.gz"
        expr = GEO / meta["expression_name"]
        print(f"{gse} ({meta['platform']}): "
              f"series={'OK' if _gzip_ok(sm) else 'missing'}, "
              f"expression={'OK' if _gzip_ok(expr) else 'missing'}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gse", nargs="*", default=list(COHORTS))
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    if args.check:
        check()
        return
    for gse in args.gse:
        print(f"=== {gse} ({COHORTS[gse]['platform']}) ===", flush=True)
        fetch(gse)
    check()


if __name__ == "__main__":
    sys.exit(main())
