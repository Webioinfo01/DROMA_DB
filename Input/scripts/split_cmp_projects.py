#!/usr/bin/env python3
"""split_cmp_projects.py -- rename CMP subset tables into three plain projects.

The subset layout (`cmp_mrna_*` + `cmp_subsets` + project `CMP`) forced every
caller to know about CMP. This script turns each subset into an ordinary
project so the generic `<project>_<type>` convention just works:

    cmp_mrna_broad_cellline   -> cmp_broad_mRNA      project cmp_broad
    cmp_mrna_sanger_cellline  -> cmp_sanger_mRNA     project cmp_sanger
    cmp_mrna_sanger_pdo       -> cmp_pdo_mRNA        project cmp_pdo

`cmp_pdo` additionally receives the published 21-organoid x 8-drug IC50 panel
(`Input/others/CMP_PDO_panel/cmp_pdo_ic50_um.csv`, Herranz-Ors et al. 2026
Supplementary Table 9) as `cmp_pdo_drug_ic50_log10` (log10 uM, NA = not
tested; no censor table -- the paper does not publish censoring flags).

Projects / sample_anno rows move from `CMP` to the three new names; the old
`CMP` project disappears. `cmp_model_anno` and the change log are untouched.

Safety: VACUUM INTO backup first, one transaction, refuses when target names
already exist. Idempotence is NOT provided on purpose (a second run fails on
existing tables); restore from the backup instead.

Usage:
    python3 Input/scripts/split_cmp_projects.py
    python3 Input/scripts/split_cmp_projects.py --db Input/droma.sqlite
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import math
import sqlite3
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_DB = ROOT / "Input" / "droma.sqlite"
DEFAULT_CSV = ROOT / "Input" / "others" / "CMP_PDO_panel" / "cmp_pdo_ic50_um.csv"
BACKUP_DIR = ROOT / "scratch" / "cmp_split_backup"

# old subset table -> (new project, new table, dataset_type, model_type)
SPLITS = {
    "cmp_mrna_broad_cellline": ("cmp_broad", "cmp_broad_mRNA", "CellLine", "Cell Line"),
    "cmp_mrna_sanger_cellline": ("cmp_sanger", "cmp_sanger_mRNA", "CellLine", "Cell Line"),
    "cmp_mrna_sanger_pdo": ("cmp_pdo", "cmp_pdo_mRNA", "PDO", "Organoid"),
}
DRUG_TABLE = "cmp_pdo_drug_ic50_log10"
DRUGS = ["ACBI3", "Afatinib", "BI-2865", "Gefitinib",
         "MRTX1133", "RMC-6236", "RMC-7977", "Sotorasib"]


def quote(ident: str) -> str:
    return '"' + ident.replace('"', '""') + '"'


def table_exists(con: sqlite3.Connection, table: str) -> bool:
    return con.execute(
        "SELECT 1 FROM sqlite_master WHERE type='table' AND name=?",
        (table,)).fetchone() is not None


def columns(con: sqlite3.Connection, table: str) -> list[str]:
    return [r[1] for r in con.execute(f"PRAGMA table_info({quote(table)})")]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--db", type=Path, default=DEFAULT_DB)
    parser.add_argument("--csv", type=Path, default=DEFAULT_CSV)
    parser.add_argument("--backup-dir", type=Path, default=BACKUP_DIR)
    parser.add_argument("--no-backup", action="store_true")
    args = parser.parse_args()

    if not args.db.exists():
        raise SystemExit(f"database not found: {args.db}")
    if not args.csv.exists():
        raise SystemExit(f"IC50 csv not found: {args.csv}")

    con = sqlite3.connect(args.db)
    try:
        # ---- preconditions -------------------------------------------------
        for old in SPLITS:
            if not table_exists(con, old):
                raise SystemExit(f"missing source table: {old}")
        for _, new, _, _ in SPLITS.values():
            if table_exists(con, new):
                raise SystemExit(f"target table already exists: {new}")
        if table_exists(con, DRUG_TABLE):
            raise SystemExit(f"target table already exists: {DRUG_TABLE}")
        old_projects = con.execute(
            "SELECT project_name FROM projects").fetchall()
        if ("CMP",) not in old_projects:
            raise SystemExit("projects has no CMP row; already migrated?")
        clashes = {p for (p,) in old_projects} & {s[0] for s in SPLITS.values()}
        if clashes:
            raise SystemExit(f"project names already taken: {sorted(clashes)}")

        # ---- backup --------------------------------------------------------
        if not args.no_backup:
            args.backup_dir.mkdir(parents=True, exist_ok=True)
            stamp = dt.datetime.now().strftime("%Y%m%d_%H%M%S")
            target = args.backup_dir / f"droma_pre_cmp_projects_{stamp}.sqlite"
            print(f"[backup] {args.db} -> {target}")
            src = sqlite3.connect(f"file:{args.db}?immutable=1", uri=True)
            try:
                src.execute(f"VACUUM INTO '{target}'")
            finally:
                src.close()
            print(f"[backup] done: {target.stat().st_size / 1e9:.2f} GB")

        panel = list(csv.DictReader(args.csv.open(newline="", encoding="utf-8")))
        expected = {"paper_model_id", "model_id", "sample", *DRUGS}
        missing = expected - set(panel[0])
        if missing:
            raise SystemExit(f"csv is missing columns: {sorted(missing)}")

        con.execute("BEGIN")

        # ---- 1) rename the three matrices ----------------------------------
        for old, (project, new, dtype, _) in SPLITS.items():
            con.execute(f"ALTER TABLE {quote(old)} RENAME TO {quote(new)}")
            old_idx = f"idx_{old}_feature_id"
            con.execute(
                f"DROP INDEX IF EXISTS {quote(old_idx)}")
            con.execute(
                f"CREATE INDEX {quote('idx_' + new + '_feature_id')} "
                f"ON {quote(new)} (feature_id)")
            print(f"[rename] {old} -> {new} (project {project}, {dtype})")

        # ---- 2) split projects / sample_anno --------------------------------
        # per-model project assignment from the annotation table
        def subset_key(source: str, model_type: str) -> str:
            kind = "cellline" if model_type == "Cell Line" else "pdo"
            return f"cmp_mrna_{source.lower()}_{kind}"

        assign = {}
        for col, source, model_type in con.execute(
                "SELECT DISTINCT cmp_mrna_column, cmp_source, model_type FROM cmp_model_anno"):
            key = subset_key(source, model_type)
            if key not in SPLITS:
                raise SystemExit(f"unexpected (cmp_source, model_type): {source}/{model_type}")
            if col in assign and assign[col] != SPLITS[key][0]:
                raise SystemExit(f"column {col} maps to two projects")
            assign[col] = SPLITS[key][0]
        n = con.execute(
            "SELECT COUNT(*) FROM sample_anno WHERE ProjectID='CMP'").fetchone()[0]
        moved = 0
        for sample, project in assign.items():
            cur = con.execute(
                "UPDATE sample_anno SET ProjectID=? WHERE ProjectID='CMP' AND SampleID=?",
                (project, sample))
            moved += cur.rowcount
        if moved != n:
            raise SystemExit(f"sample_anno: moved {moved} of {n} CMP rows")
        con.execute("DELETE FROM projects WHERE project_name='CMP'")
        stamp = dt.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        for old, (project, new, dtype, _) in SPLITS.items():
            n_samples = len(columns(con, new)) - 1
            n_features = con.execute(
                f"SELECT COUNT(*) FROM {quote(new)}").fetchone()[0]
            data_types = "mRNA"
            if project == "cmp_pdo":
                data_types = "mRNA,drug_ic50_log10"
            con.execute(
                "INSERT INTO projects VALUES (?,?,?,?,?,?,?)",
                (project, dtype, data_types, n_samples, 0.0, stamp, stamp))
            print(f"[projects] {project}: {dtype}, {n_samples} samples, {n_features} features")

        # ---- 3) cmp_pdo drug table ------------------------------------------
        # feature_id goes LAST, matching every other wide response table
        # (the response_widths() reader in article/scripts/sync_table1.py
        # tells wide matrices from long ones by that column position).
        samples = [r["sample"] for r in panel]
        col_defs = ", ".join([quote(s) + " REAL" for s in samples] +
                             [quote("feature_id") + " TEXT"])
        con.execute(f"CREATE TABLE {quote(DRUG_TABLE)} ({col_defs})")
        for drug in DRUGS:
            values = []
            for r in panel:
                v = r[drug]
                values.append(math.log10(float(v)) if v not in ("", None) else None)
            con.execute(
                f"INSERT INTO {quote(DRUG_TABLE)} ("
                f"{', '.join(quote(s) for s in samples)}, feature_id) "
                f"VALUES ({', '.join(['?'] * (1 + len(samples)))})",
                [*values, drug])
        n_cells = sum(1 for r in panel for d in DRUGS if r[d] not in ("", None))
        con.execute(
            f"CREATE INDEX {quote('idx_' + DRUG_TABLE + '_feature_id')} "
            f"ON {quote(DRUG_TABLE)} (feature_id)")
        con.execute(
            "UPDATE projects SET drug_count=? WHERE project_name='cmp_pdo'",
            (float(len(DRUGS)),))
        print(f"[drugs] {DRUG_TABLE}: {len(samples)} samples x {len(DRUGS)} drugs "
              f"({n_cells} measured cells, log10 uM)")

        # ---- 4) cmp_subsets registry is retired ------------------------------
        con.execute("DROP TABLE IF EXISTS cmp_subsets")
        print("[drop] cmp_subsets (layout is now three plain projects)")

        # ---- verify ----------------------------------------------------------
        for old, (project, new, dtype, _) in SPLITS.items():
            got = con.execute(
                "SELECT dataset_type, data_types, sample_count FROM projects "
                "WHERE project_name=?", (project,)).fetchone()
            if got is None:
                raise SystemExit(f"projects row missing for {project}")
            if got[0] != dtype:
                raise SystemExit(f"{project}: dataset_type {got[0]} != {dtype}")
            n_samples = len(columns(con, new)) - 1
            if got[2] != n_samples:
                raise SystemExit(f"{project}: sample_count {got[2]} != {n_samples}")
            anno_n = con.execute(
                "SELECT COUNT(*) FROM sample_anno WHERE ProjectID=?",
                (project,)).fetchone()[0]
            if anno_n != n_samples:
                raise SystemExit(
                    f"{project}: {n_samples} columns but {anno_n} anno rows")
        orphan = con.execute(
            "SELECT COUNT(*) FROM sample_anno WHERE ProjectID='CMP'").fetchone()[0]
        if orphan:
            raise SystemExit(f"{orphan} sample_anno rows still carry ProjectID='CMP'")
        # spot-check one IC50 cell against the csv
        first = panel[0]
        drug = "Afatinib"
        got = con.execute(
            f"SELECT {quote(first['sample'])} FROM {quote(DRUG_TABLE)} "
            f"WHERE feature_id=?", (drug,)).fetchone()[0]
        want = math.log10(float(first[drug]))
        if abs(got - want) > 1e-12:
            raise SystemExit(f"spot check failed: {got} != {want}")
        print("[verify] projects/anno/tables consistent; IC50 spot check ok")

        con.commit()
    except Exception:
        con.rollback()
        raise
    finally:
        con.close()

    print("\n[done] next: WAL checkpoint (`PRAGMA wal_checkpoint(TRUNCATE);`) "
          "before the API reads the database again")


if __name__ == "__main__":
    sys.exit(main())
