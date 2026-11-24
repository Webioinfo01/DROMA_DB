#!/usr/bin/env python3
"""ctrdb_log2.py -- bring every CTRDB expression table onto the log2 scale.

Why
---
``Input/ctrdb.sqlite`` stored its 46 cohort tables on whatever scale the
source used: 28 were already log2, 15 were raw RNA-seq counts, one was
linear microarray intensity and one was MAS5 signal with negative values.
The DROMAS package brought them to log2 at read time, from the per-cohort
rules in ``dromas/Rpackage/DROMAS/inst/extdata/ctrdb-cohorts.csv``.

That put the same decision in two places (the file and the reader) and left
the file unable to answer "is this logged?" on its own. This script applies
the manifest rules once, into the database, so the stored value is the
analysed value:

    identity       already log2, copied as stored
    log2p1         log2(max(x, 0) + 1)        raw counts, linear intensity
    log2clamp1     log2(max(x, 1))            MAS5 signal (negatives -> 0)

After it runs, every usable table is log2 and the loader's read-time rule
becomes a no-op.

The manifest carries two rules per cohort. ``applied_rule`` is what this
script does to the source, and it is the only column read here: it stays
``log2p1`` / ``log2clamp1`` after the conversion, so the file can be rebuilt
from the backup. ``log2_rule`` is what the R loader applies, ``identity``
everywhere once the file is log2.

What is lossy
-------------
``log2clamp1`` only. MAS5 values below 1 (GSE9782: 14,327 cells, 0.96%) all
collapse to 0, so the source database is kept as the backup. ``log2p1`` is
invertible (2**x - 1) and ``identity`` copies verbatim, NULLs included.

An unusable cohort (``usable = FALSE``, e.g. the constant table GSE59515) is
copied as stored: the loader already refuses it, and logging a constant only
changes the constant.

Safety
------
* reads the source read-only and never writes to it;
* builds a fresh output file, refuses to overwrite one that exists;
* refuses to run twice (a table whose rule is log2p1 but whose values are
  already log2 is stopped, so nothing is logged twice);
* ``--verify`` re-reads the output and compares every cell with what the
  loader's rule produces from the source.

Usage
-----
    python3 Input/scripts/ctrdb_log2.py --check          # report, write nothing
    python3 Input/scripts/ctrdb_log2.py --out Input/others/backup/ctrdb_log2.sqlite
    python3 Input/scripts/ctrdb_log2.py --verify <built file>
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import sqlite3
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_DB = ROOT / "Input" / "ctrdb.sqlite"
DEFAULT_MANIFEST = (ROOT / "dromas" / "Rpackage" / "DROMAS" / "inst" / "extdata"
                    / "ctrdb-cohorts.csv")
DEFAULT_OUT = ROOT / "Input" / "others" / "backup" / "ctrdb_log2.sqlite"

#: Rules this script knows how to apply. Anything else is an error, never a
#: guess -- guessing a scale per gene is the bug the manifest replaced.
RULES = ("identity", "log2p1", "log2clamp1")

#: A table already on the log2 scale lies below this. Raw counts and linear
#: intensities do not. Used only to stop a second conversion.
LOG2_MAX = 30.0

META_TABLE = "ctrdb_meta"
COHORT_TABLE = "ctrdb_cohorts"


def quote(ident: str) -> str:
    return '"' + ident.replace('"', '""') + '"'


# --------------------------------------------------------------------------
# pure pieces
# --------------------------------------------------------------------------

def transform_values(values, rule: str) -> np.ndarray:
    """Apply one manifest rule. None/NaN/inf stay None (stored as NULL).

    The arithmetic is written to match ``.dromas_apply_log2()`` in the R
    package exactly: ``log2(pmax(values, 0) + 1)`` and
    ``log2(pmax(values, 1))``.
    """
    arr = np.array([np.nan if v is None else float(v) for v in values], dtype=float)
    out = np.full(arr.shape, np.nan)
    finite = np.isfinite(arr)
    if rule == "identity":
        out[finite] = arr[finite]
    elif rule == "log2p1":
        out[finite] = np.log2(np.maximum(arr[finite], 0) + 1)
    elif rule == "log2clamp1":
        out[finite] = np.log2(np.maximum(arr[finite], 1))
    else:
        raise ValueError(f"unknown log2_rule: {rule!r}")
    return out


def to_cells(arr: np.ndarray) -> list:
    return [None if not np.isfinite(x) else float(x) for x in arr]


def read_manifest(path: Path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    for row in rows:
        row["usable"] = row["usable"].strip().upper() == "TRUE"
    return rows


def table_names(con: sqlite3.Connection) -> set[str]:
    return {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'")}


def load_table(con: sqlite3.Connection, table: str):
    cur = con.execute(f"SELECT * FROM {quote(table)}")
    cols = [d[0] for d in cur.description]
    rows = cur.fetchall()
    if not rows:
        raise ValueError(f"{table}: empty table")
    return cols, rows


def already_log2(rows) -> bool:
    """True when every finite value is below LOG2_MAX. A raw count or linear
    intensity table always has values far above it."""
    for row in rows:
        for v in row[1:]:
            if v is not None and np.isfinite(v) and abs(v) >= LOG2_MAX:
                return False
    return True


def plan(con: sqlite3.Connection, manifest: list[dict]) -> list[dict]:
    """Join the manifest with the database and decide, per table, what to do.

    Raises on the two states that must not be converted: a table the manifest
    does not know, and a table that was already converted.
    """
    present = table_names(con) - {META_TABLE, COHORT_TABLE}
    listed = {row["table_name"] for row in manifest}
    if present != listed:
        unknown = sorted(present - listed)
        missing = sorted(listed - present)
        raise ValueError(
            "manifest and database disagree: "
            f"not in manifest={unknown}, not in database={missing}")

    out = []
    for row in manifest:
        rule = row["applied_rule"]
        if rule not in RULES:
            raise ValueError(f"{row['table_name']}: unknown applied_rule {rule!r}")
        convert = row["usable"] and rule != "identity"
        if convert:
            _, rows = load_table(con, row["table_name"])
            if already_log2(rows):
                raise ValueError(
                    f"{row['table_name']}: applied_rule is {rule} but every value "
                    f"is below {LOG2_MAX:g}, i.e. the table is already on the log2 "
                    "scale. Refusing to convert it twice -- point --db at the "
                    "original database (Input/others/backup/ctrdb_raw.sqlite).")
        out.append({**row, "convert": convert})
    return out


# --------------------------------------------------------------------------
# build / verify
# --------------------------------------------------------------------------

def create_table(dst: sqlite3.Connection, table: str, cols: list[str],
                 rows: list[list]) -> None:
    """Create one table with the source's column order.

    Sample columns are always REAL: a converted table holds fractions, and
    the source declares its count tables INTEGER (which would round them on
    a later rewrite). Tables copied as stored are REAL in the source already,
    so this does not change their type.
    """
    coldef = ", ".join(f"{quote(c)} REAL" for c in cols[1:])
    dst.execute(f"CREATE TABLE {quote(table)} ({quote(cols[0])} TEXT, {coldef})")
    ph = ", ".join("?" * len(cols))
    dst.executemany(f"INSERT INTO {quote(table)} VALUES ({ph})", rows)
    dst.execute(f"CREATE INDEX {quote('idx_' + table + '_feature_id')} "
                f"ON {quote(table)} ({quote(cols[0])})")


def write_meta(dst: sqlite3.Connection, manifest: list[dict], source: Path) -> None:
    """Record what the file holds, so it answers 'is this logged?' by itself.

    ``ctrdb_meta`` is a handful of key/value facts; ``ctrdb_cohorts`` carries
    one row per table: the scale it was stored on before conversion and the
    rule that was applied. Together they are the provenance the manifest
    used to hold alone.
    """
    dst.execute(f"CREATE TABLE {META_TABLE} (key TEXT PRIMARY KEY, value TEXT NOT NULL)")
    dst.executemany(f"INSERT INTO {META_TABLE} VALUES (?, ?)", [
        ("expression_scale", "log2"),
        ("unusable_tables", ",".join(r["table_name"] for r in manifest if not r["usable"])),
        ("source_database", source.name),
        ("built", dt.datetime.now().isoformat(timespec="seconds")),
        ("built_by", "Input/scripts/ctrdb_log2.py"),
    ])
    dst.execute(
        f"CREATE TABLE {COHORT_TABLE} ("
        " cohort TEXT NOT NULL, table_name TEXT NOT NULL, platform TEXT,"
        " source_scale TEXT NOT NULL, applied_rule TEXT NOT NULL,"
        " converted INTEGER NOT NULL, usable INTEGER NOT NULL, note TEXT,"
        " PRIMARY KEY (table_name))")
    dst.executemany(f"INSERT INTO {COHORT_TABLE} VALUES (?, ?, ?, ?, ?, ?, ?, ?)", [
        (r["cohort"], r["table_name"], r["platform"], r["source_scale"], r["applied_rule"],
         int(r["convert"]), int(r["usable"]), r["note"] or None)
        for r in manifest
    ])


def build(db: Path, manifest_path: Path, out: Path, check_only: bool) -> int:
    src = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    src.text_factory = lambda b: b.decode("utf-8", "replace")
    manifest = plan(src, read_manifest(manifest_path))

    converted = [r for r in manifest if r["convert"]]
    print(f"{db.name}: {len(manifest)} tables, {len(converted)} to convert, "
          f"{sum(not r['usable'] for r in manifest)} unusable (copied as stored)")

    lossy = 0
    for row in converted:
        cols, rows = load_table(src, row["table_name"])
        arr = np.array([[np.nan if v is None else float(v) for v in r[1:]] for r in rows])
        if row["applied_rule"] == "log2clamp1":
            lossy += int(np.sum(arr < 1))
        new_max = float(np.nanmax(transform_values(arr.ravel(), row["applied_rule"])))
        print(f"  {row['table_name']:13s} {row['source_scale']:8s} -> log2   "
              f"{len(rows):6d} rows x {len(cols) - 1:3d} samples   "
              f"max {np.nanmax(arr):>12.4g} -> {new_max:6.2f}")
    if lossy:
        print(f"  lossy: {lossy} cells below 1 collapse to 0 under log2clamp1 "
              f"(MAS5); keep {db} as the backup")

    if check_only:
        src.close()
        return 0

    if out.exists():
        raise FileExistsError(f"refusing to overwrite {out}")
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(out.name + ".building")

    dst = sqlite3.connect(tmp)
    try:
        dst.execute("BEGIN")
        for row in manifest:
            cols, rows = load_table(src, row["table_name"])
            if row["convert"]:
                kept = [[r[0], *to_cells(transform_values(r[1:], row["applied_rule"]))]
                        for r in rows]
            else:
                kept = [list(r) for r in rows]
            # A converted table holds fractions, so the declared type has to
            # be REAL: the source declares its count tables INTEGER.
            create_table(dst, row["table_name"], cols, kept)
        write_meta(dst, manifest, db)
        dst.commit()
    except BaseException:
        dst.close()
        tmp.unlink(missing_ok=True)
        raise
    dst.close()
    src.close()
    tmp.rename(out)
    print(f"written: {out}")
    return 0


def verify(db: Path, manifest_path: Path, built: Path) -> int:
    """Compare the built file with the loader's rule applied to the source.

    This is the acceptance test: every cell of every table must equal what
    ``dromas_load_patient_expression(log_transform = TRUE)`` computes today,
    so no reported number can move when the file is swapped in.
    """
    src = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    src.text_factory = lambda b: b.decode("utf-8", "replace")
    got = sqlite3.connect(f"file:{built}?mode=ro", uri=True)
    manifest = plan(src, read_manifest(manifest_path))

    bad = 0
    cells = 0
    for row in manifest:
        cols_a, rows_a = load_table(src, row["table_name"])
        cols_b, rows_b = load_table(got, row["table_name"])
        if cols_a != cols_b or len(rows_a) != len(rows_b):
            print(f"  {row['table_name']}: layout differs")
            bad += 1
            continue
        types = {c[1]: c[2].upper() for c in got.execute(
            f"PRAGMA table_info({quote(row['table_name'])})")}
        if row["convert"] and set(types.values()) != {"TEXT", "REAL"}:
            print(f"  {row['table_name']}: converted columns must be REAL, got {set(types.values())}")
            bad += 1
        for ra, rb in zip(rows_a, rows_b):
            if ra[0] != rb[0]:
                bad += 1
                continue
            want = transform_values(ra[1:], row["applied_rule"] if row["usable"] else "identity")
            have = np.array([np.nan if v is None else float(v) for v in rb[1:]], dtype=float)
            cells += len(want)
            # NaN == NaN is the intended "both NULL" case
            diff = ~((want == have) | (np.isnan(want) & np.isnan(have)))
            bad += int(np.sum(diff))
    got.close()
    src.close()
    status = "OK" if bad == 0 else "MISMATCH"
    print(f"{status}: {cells} cells compared, {bad} differ")
    return 0 if bad == 0 else 1


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--db", type=Path, default=DEFAULT_DB)
    ap.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--check", action="store_true", help="report only, write nothing")
    ap.add_argument("--verify", type=Path, metavar="BUILT",
                    help="compare BUILT with the rule applied to --db")
    args = ap.parse_args(argv)

    try:
        if args.verify:
            return verify(args.db, args.manifest, args.verify)
        return build(args.db, args.manifest, args.out, args.check)
    except (ValueError, FileExistsError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    except (OSError, sqlite3.Error) as error:
        # a path that does not open, or a file that is not a database
        print(f"error: {args.db if not args.verify else args.verify}: {error}",
              file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
