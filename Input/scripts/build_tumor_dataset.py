#!/usr/bin/env python3
"""按肿瘤种类构建统一 TCGA 数据集目录：每肿瘤一个文件夹，两个文件。

产物（Input/processed/tcga/<tumor>/）：
  expression.feather   行=基因 symbol，列=患者 TCGA barcode（合并该项目下所有 TCGA project，Primary Tumor），
                        **log2(TPM+1)**——与 GDSC/UMPDO/Xeva 训练端同尺度，下游可直接用
  phenotype.feather    每患者一行：生存（OS/DSS/DFS/PFS）+ 关键临床 + 全部药物使用标记（drug_<AGENT> 并集）

前置：build_tcga_expr.py 已生成各 project 的 TCGA-<PROJ>_tpm.feather（那层就已经是 log2(TPM+1)；
本步只做项目合并与去重，不再做任何尺度转换）。

用法：
  python3 build_tumor_dataset.py --tumor colon
  python3 build_tumor_dataset.py --all
"""

import argparse
import json
import shutil
from pathlib import Path

import pandas as pd

BASE = Path(__file__).resolve().parent.parent  # Input/
EXPR_DIR = BASE / "processed" / "tcga_expr"
OUTROOT = BASE / "processed" / "tcga"

# 肿瘤 -> 定义。clinical_source: s3 = data_clinical_patient.txt + data_timeline_treatment.txt
#                          api = clinical_patient_wide.tsv + treatments.tsv
TUMORS = {
    "colon":     {"projects": ["COAD", "READ"], "study_dir": "coadread_tcga_pan_can_atlas_2018", "clinical_source": "s3"},
    "breast":    {"projects": ["BRCA"], "study_dir": "brca_tcga_pan_can_atlas_2018", "clinical_source": "api"},
    "bladder":   {"projects": ["BLCA"], "study_dir": "blca_tcga_pan_can_atlas_2018", "clinical_source": "s3"},
    "liver":     {"projects": ["LIHC"], "study_dir": "lihc_tcga_pan_can_atlas_2018", "clinical_source": "s3"},
    "stomach":   {"projects": ["STAD"], "study_dir": "stad_tcga_pan_can_atlas_2018", "clinical_source": "api"},
    "pancreatic": {"projects": ["PAAD"], "study_dir": "paad_tcga_pan_can_atlas_2018", "clinical_source": "api"},
    "luad":      {"projects": ["LUAD"], "study_dir": "luad_tcga_pan_can_atlas_2018", "clinical_source": "api"},
    "lusc":      {"projects": ["LUSC"], "study_dir": "lusc_tcga_pan_can_atlas_2018", "clinical_source": "api"},
    "melanoma":  {"projects": ["SKCM"], "study_dir": "skcm_tcga_pan_can_atlas_2018", "clinical_source": "api"},
}

CLINICAL_KEEP = [
    # 两种来源表头统一后的短名
    "PATIENT_ID", "SEX", "AGE", "AJCC_PATHOLOGIC_TUMOR_STAGE",
    "OS_STATUS", "OS_MONTHS", "DSS_STATUS", "DSS_MONTHS",
    "DFS_STATUS", "DFS_MONTHS", "PFS_STATUS", "PFS_MONTHS",
]


def load_clinical(study: Path, source: str) -> pd.DataFrame:
    if source == "s3":
        # 前 4 行是 # 注释，第 5 行才是表头
        df = pd.read_csv(study / "data_clinical_patient.txt", sep="\t", skiprows=4)
    else:
        df = pd.read_csv(study / "clinical_patient_wide.tsv", sep="\t")
    keep = [c for c in CLINICAL_KEEP if c in df.columns]
    return df[keep].drop_duplicates("PATIENT_ID")


def load_treatments(study: Path, source: str) -> pd.DataFrame:
    if source == "s3":
        trt = pd.read_csv(study / "data_timeline_treatment.txt", sep="\t")
    else:
        trt = pd.read_csv(study / "treatments.tsv", sep="\t")
    trt = trt[trt["EVENT_TYPE"].str.lower() != "radiation"]
    # 个别记录 EVENT_TYPE=Treatment 但 AGENT 实为放疗序号（"Radiation 1"），一并剔除
    trt = trt[~trt["AGENT"].astype(str).str.match(r"(?i)radiation", na=False)]
    return trt


def build(tumor: str) -> dict:
    cfg = TUMORS[tumor]
    outdir = OUTROOT / tumor
    outdir.mkdir(parents=True, exist_ok=True)

    # ---- 表达：合并各 project 的 feather ----
    # 上游 build_tcga_expr.py 已把 raw TPM 转成 log2(TPM+1)，这里只做项目合并与去重，
    # 不再 log（整条 TCGA 链只有一种尺度）。
    exprs = [pd.read_feather(EXPR_DIR / f"TCGA-{p}_tpm.feather").set_index("gene") for p in cfg["projects"]]
    expr = pd.concat(exprs, axis=1)
    expr = expr.loc[:, ~expr.columns.duplicated()]
    expr.reset_index(names="gene").to_feather(outdir / "expression.feather", compression="zstd")

    # ---- 表型：生存/临床 + 用药并集 ----
    study = BASE / "raw" / "cbioportal_tcga" / cfg["study_dir"]
    clin = load_clinical(study, cfg["clinical_source"]).set_index("PATIENT_ID")
    trt = load_treatments(study, cfg["clinical_source"])
    trt["AGENT"] = trt["AGENT"].astype(str).str.strip()
    trt = trt[trt["AGENT"] != "nan"]

    flags = pd.crosstab(trt["PATIENT_ID"], trt["AGENT"]).astype(bool)
    pheno = clin.join(flags.add_prefix("drug_"))
    drug_cols = [c for c in pheno.columns if c.startswith("drug_")]
    pheno[drug_cols] = pheno[drug_cols].fillna(False).astype(bool)
    pheno["n_drugs"] = flags.sum(axis=1).reindex(pheno.index).fillna(0).astype(int)
    pheno["drugs"] = trt.groupby("PATIENT_ID")["AGENT"].apply(
        lambda s: "; ".join(sorted(set(s)))).reindex(pheno.index)
    pheno = pheno.reset_index()
    pheno.to_feather(outdir / "phenotype.feather", compression="zstd")

    summary = {
        "tumor": tumor,
        "expression": f"{expr.shape[0]} genes x {expr.shape[1]} patients",
        "phenotype": {
            "n_patients": len(pheno),
            "os_deceased": int((pheno["OS_STATUS"] == "1:DECEASED").sum()) if "OS_STATUS" in pheno else None,
            "os_months_nonnull": int(pheno["OS_MONTHS"].notna().sum()) if "OS_MONTHS" in pheno else 0,
            "patients_with_drug": int((pheno["n_drugs"] > 0).sum()),
            "n_distinct_agents": len(drug_cols),
        },
        "expr_pheno_overlap": len(set(expr.columns) & set(pheno["PATIENT_ID"])),
        "top5_agents": trt["AGENT"].value_counts().head(5).to_dict(),
    }
    print(f"[{tumor}] {summary['expression']} | pheno {summary['phenotype']} | overlap {summary['expr_pheno_overlap']}")
    return summary


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tumor", choices=sorted(TUMORS))
    ap.add_argument("--all", action="store_true")
    args = ap.parse_args()
    if args.all:
        summaries = {t: build(t) for t in sorted(TUMORS)}
        (OUTROOT / "summary.json").write_text(json.dumps(summaries, indent=2))
        print(f"-> {OUTROOT}/summary.json")
    elif args.tumor:
        build(args.tumor)
    else:
        ap.error("需要 --tumor <name> 或 --all")


if __name__ == "__main__":
    main()
