"""Download GEO platform annotations (probe -> gene symbol) into Input/raw/GEO/annot/.

Two access paths, because neither alone works for all four platforms:
  * FTP  <platform>/annot/<GPL>.annot.gz  -- compact, supports byte ranges (resumable),
    but only exists for GPL3282 / GPL570 / GPL6480 and is slow (~500 KB/min direct).
  * acc.cgi ...&targ=self&form=text&view=full -- full SOFT record (10-30x bigger), does
    NOT support byte ranges, so it must be re-fetched from scratch on each attempt.
    Needed for GPL17586 (HTA-2.0), which has no annot/ file on the FTP.

Direct connection beats the Clash proxy here (see Input/README.md appendix D), so the
proxy env vars are stripped. Run with --check to verify what is already cached.

Usage:
  python3 scripts/download_geo_annot.py            # fetch whatever is missing
  python3 scripts/download_geo_annot.py --check    # status only
"""

import argparse
import gzip
import subprocess
import time
from pathlib import Path

ANNOT = Path(__file__).resolve().parent.parent / "raw" / "GEO" / "annot"
PLATFORMS = {"GSE3964": "GPL3282", "GSE19860": "GPL570",
             "GSE104645": "GPL6480", "GSE106584": "GPL17586"}
# GPL17586 has no annot/ dir on the FTP; only reachable via acc.cgi
ACC_ONLY = {"GPL17586"}
MAX_TRIES = 25


def ftp_url(gpl: str) -> str:
    num = gpl[3:]
    pre = "GPLnnn" if len(num) <= 3 else f"GPL{num[:len(num) - 3]}nnn"
    return f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{pre}/{gpl}/annot/{gpl}.annot.gz"


def acc_url(gpl: str) -> str:
    return ("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
            f"?acc={gpl}&targ=self&form=text&view=full")


def _curl(url: str, out: Path, resume: bool, timeout: int) -> None:
    cmd = ["env", "-u", "http_proxy", "-u", "https_proxy", "-u", "all_proxy",
           "curl", "-sS", "--max-time", str(timeout)]
    if resume:
        cmd += ["-C", "-"]
    cmd += ["-o", str(out), url]
    subprocess.run(cmd, capture_output=True)


def _ok(gpl: str) -> bool:
    if gpl in ACC_ONLY:
        f = ANNOT / f"{gpl}.soft.txt"
        return f.exists() and "platform_table_end" in f.read_text(errors="ignore")[-200_000:]
    f = ANNOT / f"{gpl}.annot.gz"
    if not f.exists():
        return False
    try:
        with gzip.open(f, "rt", errors="ignore") as fh:
            fh.read(1 << 20)
        return True
    except (OSError, EOFError):
        return False


def fetch(gpl: str) -> bool:
    ANNOT.mkdir(parents=True, exist_ok=True)
    for i in range(1, MAX_TRIES + 1):
        if _ok(gpl):
            return True
        if gpl in ACC_ONLY:
            f = ANNOT / f"{gpl}.soft.txt"
            f.unlink(missing_ok=True)          # no range support: restart clean
            _curl(acc_url(gpl), f, resume=False, timeout=500)
        else:
            f = ANNOT / f"{gpl}.annot.gz"
            _curl(ftp_url(gpl), f, resume=True, timeout=240)
        size = f.stat().st_size if f.exists() else 0
        print(f"  {gpl} try {i}: {size / 1e6:.1f} MB", flush=True)
        time.sleep(2)
    return _ok(gpl)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    for gse, gpl in PLATFORMS.items():
        if args.check:
            print(f"{gse} {gpl}: {'OK' if _ok(gpl) else 'missing/incomplete'}")
            continue
        print(f"=== {gse} ({gpl}) ===", flush=True)
        print(f"  -> {'OK' if fetch(gpl) else 'FAILED'}", flush=True)


if __name__ == "__main__":
    main()
