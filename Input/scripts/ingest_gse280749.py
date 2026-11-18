#!/usr/bin/env python3
"""把 GSE280749（Karl Melzer et al., Urol Oncol 2024）写入 droma.sqlite。

来源
  GEO GSE280749_rnaseq_deseq_global_fpkms.tsv.gz   8 类器官 + 8 配对亲本肿瘤(FFPE)
  MOESM1 Supplementary Table 1                     20 类器官 × 7 药 AUC + 患者特征
  MOESM1 Supplementary Table 3a                    MIBC consensusClass（类器官 / 肿瘤）
  GSE280749_series_matrix.txt                      GSM ↔ 样本对应

两处口径转换（与库内既有数据集对齐，见 README「药敏标签口径」）
  mRNA : FPKM → TPM → log2(TPM+1)      与 CCLE/GDSC/UMPDO1-3/Xeva 主矩阵同尺度
  drug : 原始 AUC(4–345) → AAC          AAC = 1 − AUC/358.5，与所有 *_drug 表同向

用法
  python3 ingest_gse280749.py --check    只打印将要写入的内容，不动库
  python3 ingest_gse280749.py            事务写入
"""

import argparse
import os
import re
import sqlite3
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DB = os.path.join(ROOT, "droma.sqlite")
GEO = os.path.join(ROOT, "others", "GSE280749")
FPKM_TSV = os.path.join(GEO, "GSE280749_rnaseq_deseq_global_fpkms.tsv.gz")
XLSX = os.path.join(GEO, "40164_2024_579_MOESM1_ESM.xlsx")
SERIES = os.path.join(GEO, "GSE280749_series_matrix.txt")

PROJECT = "GSE280749"
DRUG_COUNT = 7
ORGS = [6, 9, 10, 12, 13, 16, 17, 18, 21, 24, 33, 36, 38, 41, 43, 44, 45, 46, 47, 51]
SEQ = [24, 33, 36, 38, 41, 43, 44, 45]          # 有表达数据的个体

# 补充材料列名 → 库内 drug_anno 的规范药名
DRUG_MAP = {
    "AUC Cisplatin": "Cisplatin",
    "AUC Gemcitabine": "Gemcitabine",
    "AUC Methotrexat": "Methotrexate",
    "AUC Vinblastin": "Vinblastine",
    "AUC Adriamycin": "Doxorubicin",            # 论文图注自己写 "Doxorubicin/Adriamycin"
    "AUC Vinflunin": "Vinflunine",
    "AUC Mitomycin": "Mitomycin-C",
}

# 平坦曲线（100% 活力）的理论 AUC 上限 = 100 × log10(50 µM / 13 nM)
AUC_MAX = 358.5

OR_COL = {i: f"GSE280749-OR-{i:03d}" for i in ORGS}
TU_COL = {i: f"GSE280749-TU-{i:03d}" for i in SEQ}
FPKM_RE = re.compile(r"^hBC_(OR|TU)(\d+)_")


def read_gsm():
    """{Sample_title: GSM}，来自 series matrix。"""
    out = {}
    with open(SERIES, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(("!Sample_title", "!Sample_geo_accession")):
                key, vals = line.rstrip("\n").split("\t")[0], [
                    v.strip('"') for v in line.rstrip("\n").split("\t")[1:]
                ]
                out.setdefault(key, []).extend(vals)
    return {t: g for t, g in zip(out["!Sample_title"], out["!Sample_geo_accession"])}


def load_expr():
    """FPKM → TPM → log2(TPM+1)。重复 gene_symbol 在各样本内取 max。"""
    df = pd.read_csv(FPKM_TSV, sep="\t", compression="gzip", low_memory=False)
    genes = df["gene_name"].astype("string").str.strip()
    df = df.loc[genes.notna() & (genes != "") & (genes != "nan")].copy()
    df["gene_name"] = genes[genes.notna() & (genes != "") & (genes != "nan")]

    fpkm_cols = [c for c in df.columns if FPKM_RE.match(c)]
    expr = df.set_index("gene_name")[fpkm_cols].astype(float)
    n_dup = int(expr.index.duplicated().sum())
    expr = expr.groupby(level=0).max()

    tpm = expr / expr.sum(axis=0) * 1e6
    return np.log2(tpm + 1.0), n_dup


def excel_block(sheet, header_key, stop_prefix=None):
    """补充材料的表头在前两行、且表内可能嵌多个小表，按标记切块。"""
    raw = pd.read_excel(XLSX, sheet_name=sheet, header=None)
    head = raw.index[raw[0].astype(str).str.strip() == header_key][0]
    stop = len(raw)
    if stop_prefix:
        m = raw[0].astype(str).str.strip().str.startswith(stop_prefix)
        if m.any():
            stop = raw.index[m][0]
    blk = raw.loc[head + 1: stop - 1].copy()
    blk.columns = raw.loc[head].tolist()
    return blk.dropna(how="all")


def load_suppl():
    t1 = excel_block("Supplementary Table 1", "Organoid ID")
    t1 = t1[t1["Organoid ID"].apply(lambda v: str(v).strip().isdigit())].copy()
    t1["Organoid ID"] = t1["Organoid ID"].astype(int)
    t1 = t1[t1["Organoid ID"].isin(ORGS)].set_index("Organoid ID").loc[ORGS]

    missing = set(DRUG_MAP) - set(t1.columns)
    if missing:
        sys.exit(f"补充表 1 缺列: {missing}")
    auc = t1[list(DRUG_MAP)].apply(pd.to_numeric, errors="coerce")
    aac = 1.0 - auc / AUC_MAX

    t3 = excel_block("Supplementary Table 3", "sample type", stop_prefix="Supplementary Table 3b")
    t3 = t3[t3["sample type"].isin(["organoids", "tumor"])].copy()
    t3["ind"] = t3["individual"].astype(str).str.lstrip("i").astype(int)
    subtype = {(r["sample type"], r["ind"]): r["consensusClass"] for _, r in t3.iterrows()}
    return t1, auc, aac, subtype


def sex_of(v):
    return {"m": "Male", "f": "Female"}.get(str(v).strip().lower())


def sample_rows(clin, subtype, gsm):
    """20 个类器官 + 8 个配对肿瘤。IndexID 从库内当前上限 5534 往后排。"""
    rows, idx = [], 5534
    for i in ORGS:
        idx += 1
        r = clin.loc[i]
        rows.append(dict(
            SampleID=OR_COL[i], PatientID=f"GSE280749-PAT-{i:03d}", ProjectID=PROJECT,
            HarmonizedIdentifier=None, TumorType="bladder cancer",
            MolecularSubtype=subtype.get(("organoids", i)),
            Gender=sex_of(r["Sexe"]), Age=float(r["Age at Operation"]),
            FullEthnicity=None, SimpleEthnicity=None,
            TNMstage=r.get("Classified as (worst tumor stage)"),
            Primary_Metastasis="Primary", DataType="PDO",
            ProjectRawName=gsm.get(f"organoid, individual {i}"), AlternateName=None,
            IndexID=f"UM_SAMPLE_{idx}", CliUsedDrug=None, Response=None,
        ))
    for i in SEQ:
        idx += 1
        r = clin.loc[i]
        rows.append(dict(
            SampleID=TU_COL[i], PatientID=f"GSE280749-PAT-{i:03d}", ProjectID=PROJECT,
            HarmonizedIdentifier=None, TumorType="bladder cancer",
            MolecularSubtype=subtype.get(("tumor", i)),
            Gender=sex_of(r["Sexe"]), Age=float(r["Age at Operation"]),
            FullEthnicity=None, SimpleEthnicity=None,
            TNMstage=r.get("Classified as (worst tumor stage)"),
            Primary_Metastasis="Primary", DataType="Tumor",
            ProjectRawName=gsm.get(f"tumor, individual {i}"), AlternateName=None,
            IndexID=f"UM_SAMPLE_{idx}", CliUsedDrug=None, Response=None,
        ))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true", help="只打印，不写库")
    args = ap.parse_args()

    gsm = read_gsm()
    expr, n_dup = load_expr()
    ren = {}
    for c in expr.columns:
        m = FPKM_RE.match(c)
        kind, ind = m.group(1), int(m.group(2))
        ren[c] = OR_COL[ind] if kind == "OR" else TU_COL[ind]
    expr = expr.rename(columns=ren)

    clin, auc, aac, subtype = load_suppl()
    rows = sample_rows(clin, subtype, gsm)
    drugs = {DRUG_MAP[c]: aac[c] for c in DRUG_MAP}

    print(f"mRNA : {expr.shape[0]} 基因 × {expr.shape[1]} 样本（重复 gene_symbol {n_dup} 个已取 max）")
    print(f"      列 = {list(expr.columns)}")
    print(f"drug : {len(drugs)} 药 × {len(ORGS)} 类器官，列 = {[OR_COL[i] for i in ORGS][:3]} ...")
    print(f"      AUC 原始 [{auc.min().min():.4g}, {auc.max().max():.4g}]"
          f" → AAC [{aac.min().min():.4f}, {aac.max().max():.4f}]")
    print(f"anno : sample_anno {len(rows)} 行, drug_anno {len(drugs)} 行")
    print("\n-- AAC 抽样（行=类器官编号, 列=药）--")
    print(aac.loc[[24, 33, 36, 13], ["AUC Cisplatin", "AUC Gemcitabine"]]
          .rename(columns=DRUG_MAP).round(4).to_string())
    print("\n-- sample_anno 前2行 --")
    for r in rows[:2]:
        print("  ", {k: v for k, v in r.items() if v is not None})

    if args.check:
        return

    con = sqlite3.connect(DB)
    cur = con.cursor()
    cur.execute("BEGIN")
    try:
        def make_table(name, cols):
            cur.execute(f'CREATE TABLE "{name}" ('
                        + ", ".join(f'"{c}" REAL' for c in cols) + ', "feature_id" TEXT)')
            made = [r[1] for r in cur.execute(f'PRAGMA table_info("{name}")')]
            assert made == list(cols) + ["feature_id"], f"{name} 列顺序不符: {made}"

        # 表的列顺序是 [样本..., feature_id]，插入值必须同序，否则整行错位
        make_table(f"{PROJECT}_mRNA", list(expr.columns))
        place = ",".join("?" * (len(expr.columns) + 1))
        payload = expr.reset_index().rename(columns={"gene_name": "feature_id"})
        payload = payload[list(expr.columns) + ["feature_id"]]
        cur.executemany(
            f'INSERT INTO "{PROJECT}_mRNA" VALUES ({place})',
            [tuple(float(v) for v in row[:-1]) + (row[-1],)
             for row in payload.itertuples(index=False, name=None)])

        make_table(f"{PROJECT}_drug", [OR_COL[i] for i in ORGS])
        place = ",".join("?" * (len(ORGS) + 1))
        for name, series in drugs.items():
            vals = [None if pd.isna(series[i]) else float(series[i]) for i in ORGS]
            cur.execute(f'INSERT INTO "{PROJECT}_drug" VALUES ({place})', vals + [name])

        for name in drugs:
            src = cur.execute(
                """SELECT IndexID, "Harmonized ID (Pubchem ID)", "Source for Clinical Information",
                          "Clinical Phase", MOA, Targets
                     FROM drug_anno WHERE lower(DrugName)=lower(?) LIMIT 1""", (name,)).fetchone()
            if src is None:
                sys.exit(f"{name} 在 drug_anno 中不存在，需先补注释")
            n_struct = cur.execute(
                "SELECT COUNT(*) FROM drug_structure WHERE lower(DrugName)=lower(?)", (name,)).fetchone()[0]
            if n_struct == 0:
                sys.exit(f"{name} 在 drug_structure 中不存在，需先补 SMILES/cid")
            cur.execute(
                """INSERT INTO drug_anno (DrugName, ProjectID, "Harmonized ID (Pubchem ID)",
                       "Source for Clinical Information", "Clinical Phase", MOA, Targets,
                       ProjectRawName, IndexID) VALUES (?,?,?,?,?,?,?,?,?)""",
                (name, PROJECT) + tuple(src) + (name,))

        cols = list(rows[0])
        cur.executemany(
            f'INSERT INTO sample_anno ({",".join(chr(34) + c + chr(34) for c in cols)}) '
            f'VALUES ({",".join("?" * len(cols))})',
            [[r[c] for c in cols] for r in rows])

        cur.execute(
            "INSERT INTO projects (project_name, dataset_type, data_types, sample_count,"
            " drug_count, created_date, updated_date) VALUES (?,?,?,?,?,datetime('now'),datetime('now'))",
            (PROJECT, "PDO", "drug,mRNA", len(rows), float(DRUG_COUNT)))
        con.commit()
    except BaseException:
        con.rollback()
        raise
    finally:
        con.close()

    print(f"\n已写入 {DB}")


if __name__ == "__main__":
    main()