#!/usr/bin/env python3
"""split_cmp_tables.py -- split CMP_mRNA into source x model-type sub-tables.

CMP (1,898 models x 40,897 genes) is stored as one wide table per column set.
Analysis needs the two axes separated: sequencing source (Broad / Sanger) and
model type (Cell Line / Organoid, i.e. PDO). This script writes:

    cmp_mrna_broad_cellline   1203 samples
    cmp_mrna_sanger_cellline   440 samples
    cmp_mrna_sanger_pdo        255 samples
    cmp_model_anno            1898 rows x 21 annotation columns

and then drops the combined CMP_mRNA table (the raw CSV remains the source of
truth: Input/others/CMP/rnaseq_merged_rsem_tpm_20260323.csv).

Safety:
  * a full `VACUUM INTO` backup is written before any write, unless --no-backup
  * every step runs in one transaction; any failure rolls back
  * row counts, column counts and sampled cells are verified before the source
    table is dropped
  * re-running refuses if target tables already exist (use --force to rebuild
    from a still-present CMP_mRNA)

Usage:
    python3 Input/scripts/split_cmp_tables.py
    python3 Input/scripts/split_cmp_tables.py --db Input/droma.sqlite --force
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import random
import sqlite3
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_DB = ROOT / "Input" / "droma.sqlite"
DEFAULT_ANNO = ROOT / "Input" / "others" / "CMP" / "cmp_model_anno_v2.csv"
DEFAULT_BACKUP_DIR = ROOT / "scratch" / "cmp_split_backup"
SOURCE_TABLE = "CMP_mRNA"

# (cmp_source, model_type) -> table name
GROUPS = {
    ("Broad", "Cell Line"): "cmp_mrna_broad_cellline",
    ("Sanger", "Cell Line"): "cmp_mrna_sanger_cellline",
    ("Sanger", "Organoid"): "cmp_mrna_sanger_pdo",
}
ANNO_TABLE = "cmp_model_anno"
ANNO_COLUMNS = [
    ("cmp_model_id", "TEXT"),
    ("cmp_model_name", "TEXT"),
    ("cmp_source", "TEXT"),
    ("model_type", "TEXT"),
    ("cancer_type", "TEXT"),
    ("tissue", "TEXT"),
    ("rrid", "TEXT"),
    ("harmonized_identifier", "TEXT"),
    ("droma_sample_id", "TEXT"),
    ("droma_projects", "TEXT"),
    ("droma_sample_ids", "TEXT"),
    ("match_method", "TEXT"),
    ("n_droma_projects", "INTEGER"),
    ("ccle_id", "TEXT"),
    ("cosmic_id", "TEXT"),
    ("broad_id", "TEXT"),
    ("hcmi", "TEXT"),
    ("match_v2", "TEXT"),
    ("droma_sid_v2", "TEXT"),
    ("reject_reason", "TEXT"),
    ("cmp_mrna_column", "TEXT"),
]


def quote(identifier: str) -> str:
    return '"' + identifier.replace('"', '""') + '"'


def table_columns(con: sqlite3.Connection, table: str) -> list[str]:
    return [r[1] for r in con.execute(f"PRAGMA table_info({quote(table)})")]


def table_exists(con: sqlite3.Connection, table: str) -> bool:
    row = con.execute(
        "SELECT 1 FROM sqlite_master WHERE type='table' AND name=?", (table,)
    ).fetchone()
    return row is not None


def backup(db: Path, backup_dir: Path) -> Path:
    backup_dir.mkdir(parents=True, exist_ok=True)
    stamp = dt.datetime.now().strftime("%Y%m%d_%H%M%S")
    target = backup_dir / f"droma_pre_cmp_split_{stamp}.sqlite"
    print(f"[backup] {db} -> {target}")
    src = sqlite3.connect(f"file:{db}?immutable=1", uri=True)
    try:
        src.execute(f"VACUUM INTO '{target}'")
    finally:
        src.close()
    print(f"[backup] done: {target.stat().st_size / 1e9:.2f} GB")
    return target


def load_anno(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    missing = [c for c, _ in ANNO_COLUMNS if c not in rows[0]]
    if missing:
        raise SystemExit(f"annotation is missing columns: {missing}")
    return rows


def build_groups(anno: list[dict], source_cols: list[str]) -> dict[str, list[str]]:
    known = set(source_cols)
    out: dict[str, list[str]] = {name: [] for name in GROUPS.values()}
    seen: dict[str, str] = {}
    for row in anno:
        key = (row["cmp_source"], row["model_type"])
        if key not in GROUPS:
            raise SystemExit(f"unexpected (source, model_type): {key}")
        column = row["cmp_mrna_column"]
        if column not in known:
            raise SystemExit(f"annotation column not in {SOURCE_TABLE}: {column}")
        if column in seen:
            raise SystemExit(f"column assigned twice: {column}")
        seen[column] = GROUPS[key]
        out[GROUPS[key]].append(column)

    unassigned = known - set(seen)
    if unassigned:
        raise SystemExit(f"{len(unassigned)} table columns absent from annotation: "
                         f"{sorted(unassigned)[:5]}")
    return out


def create_subset(con: sqlite3.Connection, target: str, columns: list[str]) -> None:
    print(f"[create] {target}: {len(columns)} samples")
    select_cols = ", ".join(quote(c) for c in columns)
    con.execute(
        f"CREATE TABLE {quote(target)} AS "
        f"SELECT feature_id, {select_cols} FROM {quote(SOURCE_TABLE)}"
    )
    con.execute(
        f"CREATE INDEX idx_{target}_feature_id ON {quote(target)} (feature_id)"
    )


def create_anno(con: sqlite3.Connection, anno: list[dict]) -> None:
    print(f"[create] {ANNO_TABLE}: {len(anno)} rows")
    columns_sql = ", ".join(f"{quote(name)} {kind}" for name, kind in ANNO_COLUMNS)
    con.execute(f"CREATE TABLE {quote(ANNO_TABLE)} ({columns_sql})")
    placeholders = ", ".join("?" for _ in ANNO_COLUMNS)
    insert = f"INSERT INTO {quote(ANNO_TABLE)} VALUES ({placeholders})"
    payload = []
    for row in anno:
        values = []
        for name, _ in ANNO_COLUMNS:
            value = row.get(name, "")
            if name == "n_droma_projects":
                value = int(float(value)) if value not in ("", None) else None
            values.append(value if value != "" else None)
        payload.append(tuple(values))
    con.executemany(insert, payload)


def verify(con: sqlite3.Connection, groups: dict[str, list[str]],
           expected_rows: int) -> None:
    for target, columns in groups.items():
        rows = con.execute(f"SELECT COUNT(*) FROM {quote(target)}").fetchone()[0]
        if rows != expected_rows:
            raise SystemExit(f"{target}: {rows} rows, expected {expected_rows}")
        got = table_columns(con, target)
        if got[0] != "feature_id" or set(got[1:]) != set(columns):
            raise SystemExit(f"{target}: column mismatch")

    print("[verify] sampled cells")
    rng = random.Random(20261118)
    features = [r[0] for r in con.execute(
        f"SELECT feature_id FROM {quote(SOURCE_TABLE)} "
        f"ORDER BY rowid LIMIT 500")]
    for target, columns in groups.items():
        for _ in range(300):
            feature = rng.choice(features)
            column = rng.choice(columns)
            left = con.execute(
                f"SELECT {quote(column)} FROM {quote(SOURCE_TABLE)} "
                f"WHERE feature_id = ?", (feature,)).fetchone()[0]
            right = con.execute(
                f"SELECT {quote(column)} FROM {quote(target)} "
                f"WHERE feature_id = ?", (feature,)).fetchone()[0]
            if left != right:
                raise SystemExit(
                    f"{target}: value mismatch at {feature}/{column}: {left} != {right}")
    print("[verify] 900 cells identical")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--db", type=Path, default=DEFAULT_DB)
    parser.add_argument("--anno", type=Path, default=DEFAULT_ANNO)
    parser.add_argument("--backup-dir", type=Path, default=DEFAULT_BACKUP_DIR)
    parser.add_argument("--no-backup", action="store_true")
    parser.add_argument("--force", action="store_true",
                        help="drop existing cmp_* tables before rebuilding")
    parser.add_argument("--keep-source", action="store_true",
                        help="do not drop CMP_mRNA after verification")
    args = parser.parse_args()

    if not args.db.exists():
        raise SystemExit(f"database not found: {args.db}")
    if not args.anno.exists():
        raise SystemExit(f"annotation not found: {args.anno}")
    if not args.no_backup:
        backup(args.db, args.backup_dir)

    anno = load_anno(args.anno)
    con = sqlite3.connect(args.db)
    try:
        con.execute("PRAGMA foreign_keys = OFF")
        if not table_exists(con, SOURCE_TABLE):
            raise SystemExit(f"{SOURCE_TABLE} not found; nothing to split")

        source_cols = [c for c in table_columns(con, SOURCE_TABLE)
                       if c != "feature_id"]
        groups = build_groups(anno, source_cols)
        expected_rows = con.execute(
            f"SELECT COUNT(*) FROM {quote(SOURCE_TABLE)}").fetchone()[0]
        print(f"[source] {SOURCE_TABLE}: {expected_rows} features x "
              f"{len(source_cols)} samples")

        existing = [t for t in list(GROUPS.values()) + [ANNO_TABLE]
                    if table_exists(con, t)]
        if existing and not args.force:
            raise SystemExit(f"target tables already exist: {existing}; "
                             f"use --force to rebuild")
        if existing:
            for table in existing:
                con.execute(f"DROP TABLE {quote(table)}")

        con.execute("BEGIN")
        try:
            for target, columns in groups.items():
                create_subset(con, target, columns)
            create_anno(con, anno)
            verify(con, groups, expected_rows)
            if not args.keep_source:
                print(f"[drop] {SOURCE_TABLE}")
                con.execute(f"DROP TABLE {quote(SOURCE_TABLE)}")
            con.execute(
                "UPDATE projects SET updated_date = ? WHERE project_name = 'CMP'",
                (dt.datetime.now().strftime("%Y-%m-%d %H:%M:%S"),))
            con.commit()
        except Exception:
            con.rollback()
            raise
    finally:
        con.close()

    print("\n[done]")
    for target, columns in groups.items():
        print(f"  {target}: {expected_rows} x {len(columns)}")
    print(f"  {ANNO_TABLE}: {len(anno)} x {len(ANNO_COLUMNS)}")
    print("\nRun `VACUUM;` separately to reclaim the pages freed by the drop.")


if __name__ == "__main__":
    sys.exit(main())
