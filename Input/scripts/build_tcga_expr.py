#!/usr/bin/env python3
"""把 GDC STAR counts TSV（每样本一个文件）整合为每项目一张统一 TPM 表。

产物（写入 Input/processed/tcga_expr/）：
  TCGA-<PROJ>_tpm.feather   行=基因 symbol，列=样本 barcode（TCGA-XX-XXXX-01 样本级），**log2(TPM+1)**
  TCGA-<PROJ>_tpm_meta.json 样本数、基因数、聚合统计对账单

处理规则：
  - 只取 gene_type == protein_coding 的行（--gene-types 可扩展，如 lncRNA）
  - 同一 symbol 多行（多 gene_id）按 sum 聚合；剔除空/带 ? 的 symbol
  - 值 = tpm_unstranded 聚合后做 log2(x+1)，与 GDSC/UMPDO/Xeva 训练端同尺度。
    该转换对非负值可逆（raw = 2^v - 1），不丢信息；raw 列和校验值记在 meta 里。
    整条 TCGA 链（tcga_expr/ 与 processed/tcga/）从此只有一种尺度，下游一律不再 log。
  - 列名取文件名前 16 位（患者 12 位 + sample 位 '-01' 等）

用法：
  python3 build_tcga_expr.py [--projects COAD READ] [--gene-types protein_coding] [--jobs 8]
"""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

INPUT = Path(__file__).resolve().parent.parent / "raw" / "TCGA_raw"
OUTDIR = Path(__file__).resolve().parent.parent / "processed" / "tcga_expr"

CHUNKSAMPLES = 64  # 每凑多少样本写一次临时 npy，控制内存


def read_one(args):
    path, gene_types = args
    # header 首行是 "# gene-model: ..." 注释，真实表头在第 2 行
    df = pd.read_csv(path, sep="\t", skiprows=1, usecols=["gene_name", "gene_type", "tpm_unstranded"])
    df = df[df["gene_type"].isin(gene_types)]
    df = df[~df["gene_name"].str.contains(r"[?]", na=True)]
    agg = df.groupby("gene_name", sort=False)["tpm_unstranded"].sum()
    barcode = path.name[:12]  # 文件名只含患者级 barcode（TCGA-XX-XXXX__uuid），无 sample 位
    uuid = path.name[14:50]   # TCGA-XX-XXXX__<36位uuid>.rna_seq...
    return barcode, uuid, agg


# sample_type 选择优先级：原发瘤 > 转移灶 > 其他（正常组织排最后）
SAMPLE_TYPE_PRIORITY = ["Primary Tumor", "Recurrent Tumor", "Metastatic", "Solid Tissue Normal", "Blood Derived Normal"]
TUMOR_TYPES = {"Primary Tumor", "Recurrent Tumor", "Metastatic"}


def st_is_tumor(sample_types: dict, uuid: str) -> bool:
    # 查不到 sample_type（API 失败）时保守放行，避免整表被清空
    return sample_types.get(uuid, "unknown") in TUMOR_TYPES | {"unknown"}


def fetch_sample_types(proj: str) -> dict:
    """从 GDC API 拉本项目全部 RNA-seq TSV 的 uuid -> sample_type（直连不走代理）。"""
    import urllib.request
    import urllib.error

    filters = {"op": "and", "content": [
        {"op": "=", "content": {"field": "cases.project.project_id", "value": f"TCGA-{proj}"}},
        {"op": "=", "content": {"field": "files.data_type", "value": "Gene Expression Quantification"}},
        {"op": "=", "content": {"field": "files.data_format", "value": "TSV"}},
        {"op": "=", "content": {"field": "files.analysis.workflow_type", "value": "STAR - Counts"}},
        {"op": "=", "content": {"field": "files.access", "value": "open"}},
    ]}
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))  # 直连
    mapping, offset = {}, 0
    while True:
        body = json.dumps({"filters": filters, "size": 500, "from": offset,
                           "fields": "file_id,file_name,cases.samples.sample_type"}).encode()
        req = urllib.request.Request("https://api.gdc.cancer.gov/files", data=body,
                                     headers={"Content-Type": "application/json"})
        with opener.open(req, timeout=120) as r:
            res = json.load(r)
        hits = res["data"]["hits"]
        for h in hits:
            samples = h.get("cases", [{}])[0].get("samples", [{}])
            st = samples[0].get("sample_type", "unknown") if samples else "unknown"
            # 本地文件名 = <submitter>__<file_name>；file_name 的 uuid ≠ file_id，按 file_name 前 36 位做 key
            mapping[h["file_name"][:36]] = st
        offset += len(hits)
        if not hits or offset >= res["data"]["pagination"]["total"]:
            return mapping


def build_project(proj: str, gene_types, jobs: int):
    tsv_dir = INPUT / f"TCGA-{proj}" / "expression_star_counts"
    files = sorted(tsv_dir.glob("*.rna_seq.augmented_star_gene_counts.tsv"))
    if not files:
        print(f"[{proj}] no TSV found in {tsv_dir}, skip")
        return

    tasks = [(f, gene_types) for f in files]
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        results = list(ex.map(read_one, tasks, chunksize=4))

    # 校验样本 barcode 唯一
    barcodes = [b for b, _, _ in results]
    dups = sorted(set(b for b in barcodes if barcodes.count(b) > 1))

    # 同一患者多个文件时，按 GDC sample_type 优先级选一个（原发瘤优先）
    sample_types = {}
    if dups:
        try:
            sample_types = fetch_sample_types(proj)
        except Exception as e:
            print(f"[{proj}] WARNING GDC API failed ({e}); falling back to keep-first", file=sys.stderr)
    def prio(uuid):
        st = sample_types.get(uuid, "unknown")
        return SAMPLE_TYPE_PRIORITY.index(st) if st in SAMPLE_TYPE_PRIORITY else len(SAMPLE_TYPE_PRIORITY)
    picked = {}
    for b, u, agg in results:
        if b not in picked or prio(u) < prio(picked[b][0]):
            picked[b] = (u, agg)
    kept_types = {b: sample_types.get(u, "unknown") for b, (u, _) in picked.items()}

    # 合并为 genes × samples 矩阵；不同样本基因集略有差异，join 缺口填 0（该样本无此基因 = 无读数）
    # 只有正常组织 RNA-seq 的患者（无肿瘤样本）剔除，不进模型
    mat = pd.concat({b: agg for b, (u, agg) in picked.items() if st_is_tumor(sample_types, u)},
                    axis=1).fillna(0.0)
    mat = mat.sort_index()

    # raw TPM 完整性校验：每样本列和应 ≈ 1e6（在 log2 之前算，log 后就看不出来了）
    raw_colsum_median = float(np.median(mat.sum(axis=0)))
    # log2(TPM+1)：与 GDSC/UMPDO/Xeva 训练端同尺度。对非负值可逆，信息不丢。
    mat = np.log2(mat + 1)

    outdir = OUTDIR
    outdir.mkdir(parents=True, exist_ok=True)
    out = outdir / f"TCGA-{proj}_tpm.feather"
    mat.reset_index(names="gene").to_feather(out, compression="zstd")

    meta = {
        "project": proj,
        "gene_types": list(gene_types),
        "n_samples": mat.shape[1],
        "n_genes": mat.shape[0],
        "n_input_tsv": len(files),
        "n_duplicate_patients": len(dups),
        "duplicate_patients": dups,
        "kept_sample_type_counts": pd.Series([kept_types[c] for c in mat.columns]).value_counts().to_dict(),
        "excluded_non_tumor_patients": sorted(b for b, st in kept_types.items()
                                              if st not in TUMOR_TYPES and st != "unknown"),
        "value": "log2(TPM+1) (raw tpm_unstranded summed per symbol, then log2; reversible)",
        "raw_tpm_colsum_median": raw_colsum_median,   # ≈ 1e6，聚合完整性对账
        "gene_key": "gene_name (symbol); multi-gene_id symbols summed",
        "genes_x_samples": list(mat.shape),
    }
    (outdir / f"TCGA-{proj}_tpm_meta.json").write_text(json.dumps(meta, indent=2))
    print(f"[{proj}] {mat.shape[0]} genes x {mat.shape[1]} samples -> {out.name} "
          f"({out.stat().st_size/1e6:.0f} MB), raw colsum median {raw_colsum_median:.3e}, "
          f"log2 range {mat.values.min():.2f}-{mat.values.max():.2f}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--projects", nargs="+", default=["COAD", "READ"])
    ap.add_argument("--gene-types", nargs="+", default=["protein_coding"])
    ap.add_argument("--jobs", type=int, default=8)
    args = ap.parse_args()
    for proj in args.projects:
        build_project(proj, set(args.gene_types), args.jobs)


if __name__ == "__main__":
    main()
