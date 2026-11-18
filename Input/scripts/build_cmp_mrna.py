#!/usr/bin/env python3
"""build_cmp_mrna.py -- CMP merged RNA-seq -> droma.sqlite as CMP_mRNA.

把 Cell Model Passports 合并 RNA-seq（others/CMP/rnaseq_merged_rsem_tpm_20260323.csv，
41,145 基因 x 1,898 模型，log2(TPM+1)）作为 `CMP_mRNA` 表写入 droma.sqlite，
格式与其它 `*_mRNA` 表一致：行=基因（feature_id 为最后一列），列=样本。

同时做两件事：

1. 模型对齐 v2（输出 others/CMP/cmp_model_anno_v2.csv）。v1（cmp_model_anno.csv
   的 match_method）只用 RRID->CVCL 对上了 1,366/1,643 个细胞系；漏掉的主因是
   sample_anno 里 CCLE 行的 HarmonizedIdentifier 大量为空（352 行）。v2 增两级：
   - name:      CMP 模型名与 sample_anno.SampleID 精确同名（不区分大小写）
   - ccle_id:   CCLE 风格 ID 去组织后缀（"SCLC22H_LUNG" -> "sclc22h"）后同名
   每级都做 CVCL 一致性校验：模型 RRID 与目标行已有 CVCL 不一致即拒绝
   （A375_CJ1/CJ2/CJ3 是耐药亚克隆，KMH-2(CVCL_S641) != KM-H2(CVCL_1330)，
   TT(甲状腺 CVCL_1774) != T.T/T.T_2(食管 CVCL_3174)——都退回 CMP 原名做列名，
   绝不把不同模型并进同一列）。ccle_id 级是弱证据，无 RRID 时要求目标行无
   CVCL 才接受。合计 1,577/1,643 细胞系对齐（96.0%）；255 个类器官无药敏、
   不参与对齐，但仍入表。

2. sample_anno 回填与建行：
   - 回填：对齐成功的模型，把 RRID(CVCL) 填进同一 SampleID 所有空的
     HarmonizedIdentifier；非 CVCL 占位值（如 "YAMATO"）一并替换（记日志）；
     已有真 CVCL 的行不动。
   - 建行：为 CMP 建 1,898 行 ProjectID='CMP'（SampleID=列名，IndexID=SIDM，
     DataType=CellLine/PDO）。TumorType 从同名 droma 行拷贝，无对齐则留空。

幂等：CMP_mRNA 已存在时拒绝执行，--force 重建（DROP + DELETE ProjectID='CMP'）。
改 sample_anno/projects 前备份到 scratch/cmp_mrna_backup/。全部写库在一个
事务里，失败自动回滚。

Run:
  python3 Input/scripts/build_cmp_mrna.py [--force]
"""

import argparse
import sqlite3
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
CMP_DIR = ROOT / "Input" / "others" / "CMP"
DB_PATH = ROOT / "Input" / "droma.sqlite"
RAW_CSV = CMP_DIR / "rnaseq_merged_rsem_tpm_20260323.csv"
ANNO_CSV = CMP_DIR / "cmp_model_anno.csv"
ANNO_V2 = CMP_DIR / "cmp_model_anno_v2.csv"
CHANGE_LOG = CMP_DIR / "cmp_mrna_change_log.csv"
BACKUP_DIR = ROOT / "scratch" / "cmp_mrna_backup"

CHANGE = []  # (action, target, old, new, note)


def log(action, target, old="", new="", note=""):
    CHANGE.append((action, target, old, new, note))


def is_cvcl(v):
    return isinstance(v, str) and v.startswith("CVCL_")


# ---------------------------------------------------------------- matching

def build_sid_map(sa):
    m = {}
    for row in sa.itertuples(index=False):
        m.setdefault(str(row.SampleID).strip().lower(), []).append(row)
    return m


def cvcl_ok(rrid, rows, tier):
    """对齐接受条件：模型 RRID 与目标行 CVCL 不冲突。RRID 可能是复合值
    （如 SC-1 的 "CVCL_2717;CVCL_1888"，Cellosaurus 双录入），按 ';' 拆分
    后做集合判断。"""
    real = {r.HarmonizedIdentifier for r in rows if is_cvcl(r.HarmonizedIdentifier)}
    if rrid is None or (isinstance(rrid, float) and np.isnan(rrid)):
        if tier == "ccle_id":
            return not real, "no_rrid_but_target_has_cvcl"
        return True, ""  # name/orig 级：同名本身就是证据
    mine = {v.strip() for v in str(rrid).split(";") if is_cvcl(v.strip())}
    if real and not real <= mine:
        return False, f"cvcl_conflict:{sorted(real)}"
    return True, ""


def match_models(anno, sid_map):
    out = []
    for r in anno.itertuples(index=False):
        if r.model_type != "Cell Line":
            out.append(("organoid", None, "organoid_no_drug_response"))
            continue
        rrid = r.rrid if pd.notna(r.rrid) else None
        # v1 已对齐：orig = rrid_cvcl / exact_name
        if r.match_method != "unmatched":
            sid = r.droma_sample_id if pd.notna(r.droma_sample_id) else r.cmp_model_name
            rows = sid_map.get(str(sid).strip().lower(), [])
            ok, why = cvcl_ok(rrid, rows, "orig")
            out.append(("orig" if ok else "none", sid if ok else None,
                        "" if ok else why))
            continue
        name = str(r.cmp_model_name).strip().lower()
        if name in sid_map:
            ok, why = cvcl_ok(rrid, sid_map[name], "name")
            if ok:
                out.append(("name", sid_map[name][0].SampleID, ""))
                continue
            reject = why
        else:
            reject = "no_name_match"
        short = str(r.ccle_id).split("_")[0].strip().lower() if pd.notna(r.ccle_id) else ""
        if short and short in sid_map:
            ok, why = cvcl_ok(rrid, sid_map[short], "ccle_id")
            if ok:
                out.append(("ccle_id", sid_map[short][0].SampleID, ""))
                continue
            reject = f"{reject}; {why}"
        out.append(("none", None, reject))
    anno = anno.copy()
    anno[["match_v2", "droma_sid_v2", "reject_reason"]] = pd.DataFrame(
        out, index=anno.index)
    return anno


# ---------------------------------------------------------------- sample_anno

def backfill_and_rows(con, anno, sid_map):
    sa = pd.read_sql("SELECT rowid AS rid, * FROM sample_anno", con)
    rid_by = {}
    for r in sa.itertuples(index=False):
        rid_by.setdefault(str(r.SampleID).strip().lower(), []).append(r)

    matched = anno[(anno.match_v2 != "none") & (anno.match_v2 != "organoid")]
    for r in matched.itertuples(index=False):
        if not is_cvcl(r.rrid):
            continue
        mine = {v.strip() for v in str(r.rrid).split(";") if is_cvcl(v.strip())}
        for row in rid_by.get(str(r.droma_sid_v2).strip().lower(), []):
            old = row.HarmonizedIdentifier
            if old is None or str(old).strip() == "":
                con.execute("UPDATE sample_anno SET HarmonizedIdentifier=? WHERE rowid=?",
                            (r.rrid, row.rid))
                log("backfill_cvcl", f"{row.ProjectID}:{row.SampleID}", "", r.rrid)
            elif not is_cvcl(old):
                con.execute("UPDATE sample_anno SET HarmonizedIdentifier=? WHERE rowid=?",
                            (r.rrid, row.rid))
                log("replace_junk_cvcl", f"{row.ProjectID}:{row.SampleID}", old, r.rrid,
                    "原值非 CVCL 占位")
            elif old not in mine:
                log("skip_conflict", f"{row.ProjectID}:{row.SampleID}", old, r.rrid,
                    "目标行已有不同 CVCL，保留原值")

    # ProjectID='CMP' 建行（--force 时已清掉旧行）
    for r in anno.itertuples(index=False):
        col = r.cmp_mrna_column
        twin = rid_by.get(str(r.droma_sid_v2).strip().lower(), []) if pd.notna(r.droma_sid_v2) else []
        tumor = next((t.TumorType for t in twin
                      if t.TumorType is not None and str(t.TumorType).strip()), None)
        con.execute(
            "INSERT INTO sample_anno (SampleID, ProjectID, HarmonizedIdentifier, TumorType,"
            " DataType, ProjectRawName, AlternateName, IndexID) VALUES (?,?,?,?,?,?,?,?)",
            (col, "CMP", r.rrid if is_cvcl(r.rrid) else None, tumor,
             "CellLine" if r.model_type == "Cell Line" else "PDO",
             r.cmp_model_name,
             r.cmp_model_name if r.cmp_model_name != col else None,
             r.cmp_model_id))


# ---------------------------------------------------------------- matrix

def build_matrix(anno):
    print(f"read {RAW_CSV.name} ...", flush=True)
    raw = pd.read_csv(RAW_CSV, skiprows=[1, 2, 3])  # 丢 model_name/data_source/gene_symbol 元数据行
    raw = raw.rename(columns={"model_id": "feature_id", "Unnamed: 1": "ensembl",
                              "Unnamed: 2": "gene_id"})
    sid_cols = [c for c in raw.columns if str(c).startswith("SIDM")]
    assert len(sid_cols) == 1898, len(sid_cols)

    values = raw[sid_cols].astype(np.float32)
    genes = raw[["feature_id", "ensembl"]]

    keep = values.notna().any(axis=1)
    n_drop = int((~keep).sum())
    if n_drop:
        log("drop_allnan_gene", "CMP_mRNA", f"{(~keep).sum()} genes", "",
            "全部模型无表达值")
    values, genes = values[keep], genes[keep]

    dup = genes.feature_id[genes.feature_id.duplicated(keep=False)].unique()
    for g in dup:
        idx = genes.index[genes.feature_id == g]
        means = values.loc[idx].mean(axis=1)
        drop = idx[idx != means.idxmax()]
        for i in drop:
            log("collapse_dup_gene", g, str(genes.loc[i, "ensembl"]), "",
                f"同符号重复行，保留均值最高者 ({genes.loc[means.idxmax(), 'ensembl']})")
        values, genes = values.drop(index=drop), genes.drop(index=drop)

    rename = dict(zip(anno.cmp_model_id, anno.cmp_mrna_column))
    values = values.rename(columns=rename)
    assert values.columns.is_unique
    values["feature_id"] = genes.feature_id.values
    print(f"matrix: {values.shape[0]} genes x {values.shape[1] - 1} models", flush=True)
    return values


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true",
                    help="CMP_mRNA 已存在时重建（DROP 表 + 删除 ProjectID='CMP' 行）")
    args = ap.parse_args()

    anno = pd.read_csv(ANNO_CSV)
    assert anno.cmp_model_id.is_unique and anno.cmp_model_name.is_unique
    con = sqlite3.connect(DB_PATH)
    con.execute("PRAGMA journal_mode=WAL")

    if con.execute("SELECT 1 FROM sqlite_master WHERE name='CMP_mRNA'").fetchone():
        if not args.force:
            sys.exit("CMP_mRNA 已存在；重建请加 --force")
        con.execute("DROP TABLE CMP_mRNA")
        con.execute("DELETE FROM sample_anno WHERE ProjectID='CMP'")
        con.execute("DELETE FROM projects WHERE project_name='CMP'")
        log("force_rebuild", "CMP_mRNA/sample_anno/projects", "", "", "--force")

    # 备份将被改动的两张小表
    BACKUP_DIR.mkdir(parents=True, exist_ok=True)
    for t in ("sample_anno", "projects"):
        pd.read_sql(f"SELECT * FROM {t}", con).to_csv(BACKUP_DIR / f"{t}.csv", index=False)
    print(f"backup -> {BACKUP_DIR}", flush=True)

    sa = pd.read_sql("SELECT * FROM sample_anno", con)
    sid_map = build_sid_map(sa)
    anno = match_models(anno, sid_map)

    cell = anno[anno.model_type == "Cell Line"]
    print("match_v2:", anno.match_v2.value_counts().to_dict())
    print(f"细胞系对齐 {int((cell.match_v2 != 'none').sum())}/{len(cell)}")

    # 列名：对齐者用 droma SampleID，否则 CMP 原名
    anno["cmp_mrna_column"] = anno.apply(
        lambda r: r.droma_sid_v2 if r.match_v2 not in ("none", "organoid") else r.cmp_model_name,
        axis=1)
    assert anno.cmp_mrna_column.is_unique, "列名冲突"

    mat = build_matrix(anno)

    # 全部写库在一个事务里：显式建表 + executemany（pandas to_sql 会中途自行
    # commit，破坏原子性）。numpy 标量不能直接绑定，逐行 tolist() 转原生
    # Python float；生成器避免把 7,800 万个值物化成对象。
    t0 = time.time()
    con.execute("BEGIN")
    cols = list(mat.columns)
    assert cols[-1] == "feature_id", cols[-3:]
    q = lambda c: '"' + str(c).replace('"', '""') + '"'
    con.execute("CREATE TABLE CMP_mRNA (" +
                ", ".join(f"{q(c)} REAL" for c in cols[:-1]) +
                ", feature_id TEXT)")
    stmt = ("INSERT INTO CMP_mRNA VALUES (" +
            ",".join("?" * len(cols)) + ")")
    vals = mat[cols[:-1]].to_numpy()
    feat = mat["feature_id"].tolist()
    con.executemany(stmt, ((*vals[i].tolist(), feat[i])
                           for i in range(vals.shape[0])))
    con.execute("CREATE INDEX idx_CMP_mRNA_feature_id ON CMP_mRNA(feature_id)")
    backfill_and_rows(con, anno, sid_map)
    n_sa = con.execute("SELECT COUNT(*) FROM sample_anno WHERE ProjectID='CMP'").fetchone()[0]
    con.execute(
        "INSERT INTO projects (project_name, dataset_type, data_types, sample_count,"
        " drug_count, created_date, updated_date) VALUES (?,?,?,?,?,?,?)",
        ("CMP", "Mixed", "mRNA", n_sa, 0,
         time.strftime("%Y-%m-%d %H:%M:%S"), time.strftime("%Y-%m-%d %H:%M:%S")))
    con.commit()
    con.execute("PRAGMA wal_checkpoint(TRUNCATE)")
    print(f"write done in {time.time() - t0:.0f}s; sample_anno CMP rows = {n_sa}", flush=True)

    anno.to_csv(ANNO_V2, index=False)
    pd.DataFrame(CHANGE, columns=["action", "target", "old", "new", "note"]).to_csv(
        CHANGE_LOG, index=False)
    log_counts = pd.Series([c[0] for c in CHANGE]).value_counts().to_dict()
    print("change log:", log_counts)
    print(f"wrote {ANNO_V2.name} ({len(anno)} rows) + {CHANGE_LOG.name} ({len(CHANGE)} rows)")
    con.close()


if __name__ == "__main__":
    main()
