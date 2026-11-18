"""Generate log10 IC50 tables from the raw IC50 tables.

Why log10 and nothing else
--------------------------
IC50 is a concentration, so its natural scale is logarithmic: doubling the
dose halves the IC50.  The raw tables also span five orders of magnitude
(GDSC1 6.6e-05 to 3.1e+04 uM) and are right-skewed, which makes any
correlation against them unstable.  Taking log10 turns the per-drug spread
into something close to log-normal and keeps the drug-to-drug differences
intact -- which is what per-drug normalisation would destroy.

So: log10 only.  No z-score, no quantile mapping, no per-drug rescaling.
Cross-dataset absolute levels still differ (each study tested up to a
different maximum concentration), and that difference is preserved on
purpose.

What this script does NOT do
----------------------------
It does not touch the censoring.  About 44% of the cell-line IC50 pairs are
boundary values rather than measurements (the ``right`` class is pinned at
``dmax``, which is nearly a per-drug constant), so a log table on its own
cannot tell a measurement from a bound.  The ``censor`` flag lives in the
sibling ``<proj>_drug_ic50_censor`` long table and has to be joined back by
(drug, cell) -- the wide table has no censor column.  See Input/README.md
section 2+ for the full censoring rules.

Usage
-----
    python3 scripts/make_ic50_log10.py            # every project
    python3 scripts/make_ic50_log10.py GDSC2     # one project
    python3 scripts/make_ic50_log10.py --check   # report only, no writes

The source tables are left untouched.
"""
import os
import sqlite3
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DB = Path(os.environ.get("DROMA_DB", HERE.parent / "droma.sqlite"))

#: Every project that carries an IC50 table, cell lines and organoids alike.
PROJECTS = ["CCLE", "CTRP2", "GDSC1", "GDSC2", "Prism", "gCSI",
            "UMPDO1", "UMPDO2", "UMPDO3"]

#: Floor for log10.  The smallest IC50 in the library is ~1e-05 uM, so this
#: never fires in practice; it guards against a zero slipping in.
LOG_FLOOR = 1e-9


def log10_table(con: sqlite3.Connection, src: str) -> tuple[str, int, int, float, float]:
    """Read one wide IC50 table and return its log10 counterpart.

    The layout is copied verbatim from the source: one column per sample, one
    row per drug, ``feature_id`` last.  Column order is preserved so the two
    tables line up positionally as well as by name.
    """
    cur = con.execute(f'SELECT * FROM "{src}"')
    cols = [d[0] for d in cur.description]
    rows = cur.fetchall()
    if not rows:
        raise ValueError(f"{src}: empty table")

    n_drugs, n_samples = len(rows), len(cols) - 1
    out = []
    for row in rows:
        vals = [v for v in row[:-1]]
        arr = np.array([np.nan if v is None else float(v) for v in vals], dtype=float)
        with np.errstate(divide="ignore", invalid="ignore"):
            logged = np.log10(np.clip(arr, LOG_FLOOR, None))
        out.append([None if not np.isfinite(x) else float(x) for x in logged] + [row[-1]])

    finite = np.array([v for r in out for v in r[:-1] if v is not None], dtype=float)
    lo, hi = (float(finite.min()), float(finite.max())) if finite.size else (np.nan, np.nan)
    return out, n_drugs, n_samples, lo, hi


def create_table(con: sqlite3.Connection, dst: str, cols: list[str], rows: list[list]) -> None:
    """(Re)create the destination table with the source's column layout."""
    coldef = ", ".join(f'"{c}" REAL' for c in cols[:-1]) + f', "{cols[-1]}" TEXT'
    con.execute(f'DROP TABLE IF EXISTS "{dst}"')
    con.execute(f'CREATE TABLE "{dst}" ({coldef})')
    ph = ", ".join("?" for _ in cols)
    con.executemany(f'INSERT INTO "{dst}" VALUES ({ph})', rows)
    con.execute(f'CREATE INDEX IF NOT EXISTS "idx_{dst}_feature_id" ON "{dst}"(feature_id)')


def main() -> int:
    args = sys.argv[1:]
    check_only = "--check" in args
    only = [a for a in args if not a.startswith("--")] or PROJECTS

    # Read-only for --check, read-write otherwise: the destination tables are
    # created in the database.
    uri = f"file:{DB}?mode={'ro' if check_only else 'rw'}"
    con = sqlite3.connect(uri, uri=True)
    con.text_factory = lambda b: b.decode("utf-8", "replace")

    for pj in only:
        src = f"{pj}_drug_ic50"
        dst = f"{pj}_drug_ic50_log10"
        if not con.execute(
            "SELECT 1 FROM sqlite_master WHERE type='table' AND name=?", (src,)
        ).fetchone():
            # The library keeps only the log10 table; the micromolar one is
            # gone by design (10 ** log10 recovers it).  So this script has
            # nothing to read once the raw table has been dropped -- it is
            # kept for the case where a raw table reappears.
            print(f"[skip] {pj}: {src} not in library "
                  f"(the library stores {dst} only)")
            continue

        cur = con.execute(f'SELECT * FROM "{src}"')
        cols = [d[0] for d in cur.description]
        rows, n_drugs, n_samples, lo, hi = log10_table(con, src)
        fill = 100 * sum(v is not None for r in rows for v in r[:-1]) / (n_drugs * n_samples)

        print(f"{pj:6s} {src:22s} -> {dst:26s} {n_drugs:5d} 药 x {n_samples:4d} 细胞 | "
              f"fill {fill:5.1f}% | log10 range [{lo:.4f}, {hi:.4f}]")

        if check_only:
            continue

        con.execute("BEGIN IMMEDIATE")
        create_table(con, dst, cols, rows)

        # Register the new data type next to the IC50 one it derives from.
        dt = con.execute("SELECT data_types FROM projects WHERE project_name=?", (pj,)).fetchone()
        if dt and dt[0]:
            toks = [t.strip() for t in dt[0].split(",")]
            if "drug_ic50_log10" not in toks:
                toks.insert(toks.index("drug_ic50") + 1 if "drug_ic50" in toks else 0,
                            "drug_ic50_log10")
                con.execute("UPDATE projects SET data_types=? WHERE project_name=?",
                            (",".join(toks), pj))
        con.commit()

    con.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
