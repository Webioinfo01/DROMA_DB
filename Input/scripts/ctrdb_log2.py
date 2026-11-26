#!/usr/bin/env python3
"""ctrdb_log2.py -- bring every CTRDB expression table onto a documented
log2 scale.

Why
---
``Input/ctrdb.sqlite`` stores 46 cohort tables that arrived on four different
scales: 28 were already log2, 15 were raw RNA-seq counts, one was linear
microarray intensity and one was MAS5 signal with negative values.  The
manifest in ``dromas/Rpackage/DROMAS/inst/extdata/ctrdb-cohorts.csv`` records
what each one was; this script applies that rule once, into the database, so
the stored value is the analysed value:

    identity       already log2, copied as stored
    log2p1         log2(max(x, 0) + 1)              linear intensity
    log2clamp1     log2(max(x, 1))                  MAS5 (negatives -> 0)
    log2cpm1       log2(x / colsum(x) * 1e6 + 1)    RNA-seq raw counts

``log2cpm1`` is the depth normalisation missing from a bare ``log2(x + 1)``:
each sample is divided by its own library size before the log.  The gene
length term of TPM is deliberately not applied here: these tables carry gene
symbols only, and a per-gene length is a constant for the within-cohort,
single-gene statistics these cohorts are used for.  TPM, when a model needs
it, is derived separately from the counts.

After the script runs, every usable table is log2 and the loader's read-time
rule becomes a no-op.

The manifest carries two rules per cohort.  ``applied_rule`` is what this
script does to the source, and it is the only column read here: it stays
``log2cpm1`` / ``log2p1`` / ``log2clamp1`` after the conversion, so the file
can be rebuilt from the backup.  ``log2_rule`` is what the R loader applies,
``identity`` everywhere once the file is log2.

What is lossy
-------------
``log2clamp1`` only.  MAS5 values below 1 (GSE9782: 15,583 cells, 1.045%,
including 14,327 negatives) all collapse to 0, so the source database is kept
as the backup.  ``log2p1`` is invertible from the table (2**x - 1).
``log2cpm1`` is invertible only with the per-sample library size, which the
converted table no longer carries; the raw counts survive in the backup.

An unusable cohort (``usable = FALSE``, e.g. the constant table GSE59515) is
copied as stored: the loader already refuses it, and logging a constant only
changes the constant.

Safety
------
* reads the source read-only and never writes to it;
* builds a fresh output file, refuses to overwrite one that exists;
* refuses to run twice (a table whose rule converts counts but whose values
  already look logged is stopped, so nothing is logged twice);
* ``--verify`` re-reads the output and compares every cell with what the
  rule produces from the source.

Usage
-----
The canonical source is the untouched backup, not the already-converted
``Input/ctrdb.sqlite``::

    python3 Input/scripts/ctrdb_log2.py --check \
        --db Input/others/backup/ctrdb_raw.sqlite
    python3 Input/scripts/ctrdb_log2.py \
        --db Input/others/backup/ctrdb_raw.sqlite \
        --out Input/others/backup/ctrdb_converted.sqlite
    python3 Input/scripts/ctrdb_log2.py \
        --db Input/others/backup/ctrdb_raw.sqlite \
        --verify Input/others/backup/ctrdb_converted.sqlite

The file name is historical; the script now applies the manifest's whole
stored-scale vocabulary, not just ``log2(x + 1)``.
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
#: The canonical source is the untouched backup.  Pointing the build at the
#: already-converted ``Input/ctrdb.sqlite`` is refused by the double-log guard.
DEFAULT_DB = ROOT / "Input" / "others" / "backup" / "ctrdb_raw.sqlite"
DEFAULT_MANIFEST = (ROOT / "dromas" / "Rpackage" / "DROMAS" / "inst" / "extdata"
                    / "ctrdb-cohorts.csv")
DEFAULT_OUT = ROOT / "Input" / "others" / "backup" / "ctrdb_converted.sqlite"

#: Rules this script knows how to apply. Anything else is an error, never a
#: guess -- guessing a scale per gene is the bug the manifest replaced.
RULES = ("identity", "log2p1", "log2clamp1", "log2cpm1")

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
    """Apply one elementwise manifest rule to a 1-D sequence.

    ``log2cpm1`` is not elementwise: it needs the per-sample library size, so
    use :func:`transform_matrix` for it.  None/NaN/inf stay None (stored as
    NULL).

    The arithmetic is written to match ``.dromas_apply_log2()`` in the R
    package exactly: ``log2(pmax(values, 0) + 1)`` and
    ``log2(pmax(values, 1))``.
    """
    if rule == "log2cpm1":
        raise ValueError("log2cpm1 needs a genes x samples matrix; "
                         "use transform_matrix()")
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


def transform_matrix(arr: np.ndarray, rule: str) -> np.ndarray:
    """Apply one manifest rule to a genes x samples matrix.

    ``log2cpm1`` divides each sample by its own library size (the column sum
    of the stored counts) before the log, so depth is not read as expression.
    The column sum is taken from the same table being converted, the same way
    CPM is defined; no external annotation is involved.  NULL/NaN/inf stay
    NaN, which ``to_cells()`` writes back as NULL.
    """
    arr = np.asarray(arr, dtype=float)
    if arr.ndim != 2:
        raise ValueError("transform_matrix expects a 2-D genes x samples array")
    if rule != "log2cpm1":
        return transform_values(arr.ravel(), rule).reshape(arr.shape)

    finite = np.isfinite(arr)
    totals = np.nansum(np.where(finite, arr, 0.0), axis=0)
    if np.any(totals <= 0):
        bad = int(np.sum(totals <= 0))
        raise ValueError(f"log2cpm1: {bad} sample(s) have zero total counts")
    out = np.full(arr.shape, np.nan)
    cpm = arr / totals * 1e6
    out[finite] = np.log2(np.maximum(cpm[finite], 0) + 1)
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
    """True when the table looks stored on the log2 scale.

    Two signals together: every finite value is below ``LOG2_MAX`` and a
    meaningful fraction of them is non-integer.  Raw counts are integer
    valued; a converted table is not.  The integer test matters for the
    ``log2cpm1`` rule: a sparse count table can stay below 30 and would
    otherwise be mistaken for an already-converted one.  A small tolerance
    absorbs the floating-point dust in the TCGA count tables, whose values
    are integers that were written through a REAL column.
    """
    total = non_integer = 0
    for row in rows:
        for v in row[1:]:
            if v is None or not np.isfinite(v):
                continue
            if abs(v) >= LOG2_MAX:
                return False
            total += 1
            if abs(v - round(v)) > 1e-2:
                non_integer += 1
    return total > 0 and non_integer / total > 0.01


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
                    f"is below {LOG2_MAX:g} and not integer-like, i.e. the table "
                    "is already on the log2 scale. Refusing to convert it twice -- "
                    "point --db at the original database "
                    "(Input/others/backup/ctrdb_raw.sqlite).")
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
        ("rna_seq_normalization", "log2(CPM+1)"),
        ("unusable_tables", ",".join(r["table_name"] for r in manifest if not r["usable"])),
        ("source_database", source.name),
        ("built", dt.datetime.now().isoformat(timespec="seconds")),
        ("built_by", "Input/scripts/ctrdb_log2.py"),
    ])
    dst.execute(
        f"CREATE TABLE {COHORT_TABLE} ("
        " cohort TEXT NOT NULL, table_name TEXT NOT NULL, platform TEXT,"
        " source_scale TEXT NOT NULL, applied_rule TEXT NOT NULL,"
        " log2_rule TEXT NOT NULL, converted INTEGER NOT NULL,"
        " usable INTEGER NOT NULL, note TEXT,"
        " PRIMARY KEY (table_name))")
    dst.executemany(f"INSERT INTO {COHORT_TABLE} VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)", [
        (r["cohort"], r["table_name"], r["platform"], r["source_scale"],
         r["applied_rule"], r["log2_rule"], int(r["convert"]), int(r["usable"]),
         r["note"] or None)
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
        new = transform_matrix(arr, row["applied_rule"])
        new_max = float(np.nanmax(new))
        detail = ""
        if row["applied_rule"] == "log2cpm1":
            totals = np.nansum(arr, axis=0)
            detail = (f"   library {np.median(totals):.3g} "
                      f"[{totals.min():.3g}, {totals.max():.3g}]")
        print(f"  {row['table_name']:13s} {row['source_scale']:8s} -> log2   "
              f"{len(rows):6d} rows x {len(cols) - 1:3d} samples   "
              f"max {np.nanmax(arr):>12.4g} -> {new_max:6.2f}{detail}")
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
                arr = np.array([[np.nan if v is None else float(v) for v in r[1:]]
                                for r in rows])
                new = transform_matrix(arr, row["applied_rule"])
                kept = [[r[0], *to_cells(new[i])] for i, r in enumerate(rows)]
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
    """Compare the built file with the manifest rule applied to the source.

    This is the acceptance test: every cell of every table must equal what the
    rule produces from the source, so the file matches its manifest exactly.
    It checks the rule, not the old file: after a rule changes (e.g.
    ``log2p1`` -> ``log2cpm1``) the old values are expected to differ, and
    only this comparison is meaningful.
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
        arr = np.array([[np.nan if v is None else float(v) for v in r[1:]]
                        for r in rows_a])
        want = transform_matrix(arr, row["applied_rule"] if row["usable"] else "identity")
        have = np.array([[np.nan if v is None else float(v) for v in r[1:]]
                         for r in rows_b])
        for ra, rb, wa, ha in zip(rows_a, rows_b, want, have):
            if ra[0] != rb[0]:
                bad += 1
                continue
            cells += len(wa)
            # NaN == NaN is the intended "both NULL" case
            diff = ~((wa == ha) | (np.isnan(wa) & np.isnan(ha)))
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
