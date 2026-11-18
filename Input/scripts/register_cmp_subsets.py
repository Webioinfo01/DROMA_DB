#!/usr/bin/env python3
"""register_cmp_subsets.py -- add per-model and per-subset model types for CMP.

CMP is a mixed compendium (1,643 cell lines + 255 organoids). The project-level
`dataset_type` therefore stays 'Mixed', but two levels of machine-readable type
information are added:

  cmp_model_anno.dataset_type   one value per model
                                (Cell Line -> CellLine, Organoid -> PDO)
  cmp_subsets                   one row per stored matrix
                                (subset, table_name, dataset_type,
                                 n_samples, n_features)

Idempotent: skips a column/table that already exists and refreshes the rows.

Usage:
    python3 Input/scripts/register_cmp_subsets.py
"""

from __future__ import annotations

import sqlite3
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DB = ROOT / "Input" / "droma.sqlite"

# subset name -> (table, dataset_type)
SUBSETS = {
    "broad_cellline": ("cmp_mrna_broad_cellline", "CellLine"),
    "sanger_cellline": ("cmp_mrna_sanger_cellline", "CellLine"),
    "sanger_pdo": ("cmp_mrna_sanger_pdo", "PDO"),
}
MODEL_TYPE_MAP = {
    "Cell Line": "CellLine",
    "Organoid": "PDO",
}


def columns(con: sqlite3.Connection, table: str) -> list[str]:
    return [r[1] for r in con.execute(f'PRAGMA table_info("{table}")')]


def table_exists(con: sqlite3.Connection, table: str) -> bool:
    return con.execute(
        "SELECT 1 FROM sqlite_master WHERE type='table' AND name=?", (table,)
    ).fetchone() is not None


def main() -> None:
    if not DB.exists():
        raise SystemExit(f"database not found: {DB}")
    con = sqlite3.connect(DB)
    try:
        if not table_exists(con, "cmp_model_anno"):
            raise SystemExit("cmp_model_anno not found; run split_cmp_tables.py first")
        for subset, (table, _) in SUBSETS.items():
            if not table_exists(con, table):
                raise SystemExit(f"missing subset table: {table}")

        con.execute("BEGIN")

        # 1) per-model dataset_type
        if "dataset_type" not in columns(con, "cmp_model_anno"):
            print("[alter] cmp_model_anno + dataset_type")
            con.execute("ALTER TABLE cmp_model_anno ADD COLUMN dataset_type TEXT")
        for model_type, dataset_type in MODEL_TYPE_MAP.items():
            con.execute(
                "UPDATE cmp_model_anno SET dataset_type = ? WHERE model_type = ?",
                (dataset_type, model_type),
            )
        unknown = con.execute(
            "SELECT COUNT(*) FROM cmp_model_anno WHERE dataset_type IS NULL "
            "OR dataset_type NOT IN ('CellLine', 'PDO')").fetchone()[0]
        if unknown:
            raise SystemExit(f"{unknown} models have no mapped dataset_type")

        # 2) subset registry
        print("[create] cmp_subsets")
        con.execute(
            """CREATE TABLE IF NOT EXISTS cmp_subsets (
                   subset TEXT PRIMARY KEY,
                   table_name TEXT NOT NULL,
                   dataset_type TEXT NOT NULL,
                   n_samples INTEGER NOT NULL,
                   n_features INTEGER NOT NULL
               )"""
        )
        con.execute("DELETE FROM cmp_subsets")
        rows = []
        for subset, (table, dataset_type) in SUBSETS.items():
            n_samples = len(columns(con, table)) - 1  # minus feature_id
            n_features = con.execute(
                f'SELECT COUNT(*) FROM "{table}"').fetchone()[0]
            rows.append((subset, table, dataset_type, n_samples, n_features))
        con.executemany(
            "INSERT INTO cmp_subsets VALUES (?, ?, ?, ?, ?)", rows)

        # 3) consistency: registry sample counts must reproduce the model table
        total = sum(r[3] for r in rows)
        expected = con.execute(
            "SELECT COUNT(*) FROM cmp_model_anno").fetchone()[0]
        if total != expected:
            raise SystemExit(
                f"subset samples sum to {total}, annotation has {expected}")
        for subset, table, dataset_type, n_samples, _ in rows:
            observed = con.execute(
                "SELECT COUNT(*) FROM cmp_model_anno "
                "WHERE lower(cmp_source) || '_' || "
                "CASE model_type WHEN 'Cell Line' THEN 'cellline' "
                "ELSE 'pdo' END = ?", (subset,)).fetchone()[0]
            if observed != n_samples:
                raise SystemExit(
                    f"{subset}: {n_samples} columns but {observed} annotations")

        con.commit()
    except Exception:
        con.rollback()
        raise
    finally:
        con.close()

    print("\n[done]")
    for row in rows:
        print(f"  {row[0]:16s} {row[1]:28s} {row[2]:9s} "
              f"{row[3]:5d} samples x {row[4]} features")
    print("\nRun `PRAGMA wal_checkpoint(TRUNCATE);` before the API reads again.")


if __name__ == "__main__":
    sys.exit(main())
