# CMP — Cell Model Passports 合并 RNA-seq

## 来源与版本

- 资源：Cell Model Passports（Wellcome Sanger Institute，Cancer Dependency Map at Sanger）
- 主页 / 下载页：https://cellmodelpassports.sanger.ac.uk/downloads
- 版本：`rnaseq_merged_20260323`（2026-03-23，含 Broad DepMap 24Q2；Sanger 侧以 RSEM 量化对齐 Broad）
- License：DepMap at Sanger Data Usage Policy（非商业研究免费，商业用途需授权）https://depmap.sanger.ac.uk/documentation/data-usage-policy/
- 联系：depmap@sanger.ac.uk

## 文件

| 文件 | 大小 | 内容 |
|---|---|---|
| `rnaseq_merged_20260323.zip` | 1.29 GB | 原始包（4 个矩阵） |
| `rnaseq_merged_rsem_tpm_20260323.csv` | 355 MB | **宽矩阵**：41,145 基因 × 1,898 模型，log2(TPM+1)；前 4 行表头（model_id / model_name / data_source / gene_symbol+ensembl_gene_id+gene_id），第 5 行起为数据 |
| `model_list_20260921.csv` | 958 KB | 2,267 个模型注释（type/cancer/tissue/CVCL RRID/CCLE_ID/COSMIC_ID/synonyms 等 100+ 列） |
| `gene_identifiers_20241212.csv` | 3.9 MB | 基因标识符映射表 |
| `cmp_model_anno.csv` | 313 KB | **命名对齐表**（CMP ↔ droma `sample_anno`，见下） |
| `rnaseq_dl.log` | 23 KB | 下载日志（curl 退出码、文件大小、SHA-256） |

zip 内其余矩阵未抽取（需要时从 zip 取）：`rnaseq_merged_20260323.csv`（长表 5.3 GB，含 htseq/rsem 各指标 + data_source）、`rnaseq_merged_rsem_fpkm_20260323.csv`（109 MB）、`rnaseq_merged_rsem_expected_count_20260323.csv`（261 MB）。

## 单位（重要）

**数值已是 log2(TPM+1)**：全矩阵 max=18.40，ACTB/GAPDH/RPL13A ≈ 11.2–12.7（≈4,000–20,000 TPM），非零值占比 53.6%。下游禁止再做 `log2(x+1)`（PharmaFormer 式写法不适用）。与 droma `GDSC_mRNA`/UMPDO/Xeva 同为 log2(TPM+1)，尺度声称可直接拼。

## 模型构成

- 1,898 个模型 = **1,641 细胞系 + 255 HCMI 类器官**（Sanger 自产，2016–2023 采样，247 个患者；DOI 列为空）
- 来源：**Broad 1,203（全细胞系）+ Sanger 695（440 细胞系 + 255 类器官）**
- 45 个癌种：CRC 211、NSCLC 112、黑色素瘤 101、卵巢 87、食管 86、胰腺 77…
- 重复检查干净：model_name / model_id / CVCL / CCLE_ID / BROAD_ID 均无重复；归一化后仅 2 组巧合冲突（TT vs T-T、KM-H2 vs KMH-2，均为不同组织的不同系）
- Broad vs Sanger 表达差异实测小：逐基因均值差中位 -0.004，|差|>0.5 仅 7.9%，两组表达谱 r=0.99 → 可整体 pool

## 命名对齐（`cmp_model_anno.csv`）

- 对齐轴：**Cellosaurus CVCL**（CMP `model_list.RRID` ↔ droma `sample_anno.HarmonizedIdentifier`），辅以精确名匹配
- 结果：**1,366/1,898 可对齐**（rrid_cvcl 1,363 + exact_name 3）；未对齐 532 = 255 类器官 + 277 条 droma 没有的细胞系
- 例外：MON（Prism 有药响）、TM87-16（CTRP2 有药响）——`sample_anno` 漏收其 CVCL，可手工补
- 列：`cmp_model_id` / `cmp_model_name` / `cmp_source` / `model_type` / `cancer_type` / `tissue` / `rrid` / `harmonized_identifier` / `droma_sample_id` / `droma_projects` / `droma_sample_ids` / `match_method` / `n_droma_projects`
- 对齐后覆盖的 droma 项目：CCLE 1,361、GDSC 984、GDSC1 955、CTRP2 829、GDSC2 785、gCSI 573、Prism 474、CTRP1 236、NCI60 78、GRAY 49、FIMM 49、UHNBreast 46

## 药响

- 类器官：**无药敏**（CMP 的 Drug Sensitivity 组只有 GDSC1/GDSC2 细胞系；类器官仅有 CRISPR 基因依赖性数据）
- 细胞系：药响靠 droma 库内按 CVCL/名字匹配——GDSC2 773 系、CTRP2 816、GDSC1 941、gCSI 561、Prism 467、CTRP1 234、CCLE_drug 476；理论总配对 **~143.5 万**（1,208 系），启用前需 per-drug 归一化（跨资源 AAC/IC50 口径差一个量级）

## 下载记录

- URL：https://cog.sanger.ac.uk/cmp/download/rnaseq_merged_20260323.zip
- 2026-10-15 下载；直连（`curl --noproxy '*'`，不走 Clash），`-C -` 断点续传，实收 1,291,769,946 B 与 Content-Length 一致，`CURL_EXIT:0`
- SHA-256：`d2a6acd70647cc4098a990cdedaca564c74411a87385b6f0d33e8081ce27b4c9`
