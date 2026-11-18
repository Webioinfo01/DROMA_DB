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
| `cmp_model_anno.csv` | 313 KB | **命名对齐表 v1**（CMP ↔ droma `sample_anno`，见下） |
| `cmp_model_anno_v2.csv` | 355 KB | **命名对齐表 v2**（生成物，`Input/scripts/build_cmp_mrna.py` 产出） |
| `cmp_mrna_change_log.csv` | 13 KB | 入库变更日志（CVCL 回填、占位替换、基因合并/剔除逐条记录） |
| `rnaseq_dl.log` | 23 KB | 下载日志（curl 退出码、文件大小、SHA-256） |

zip 内其余矩阵未抽取（需要时从 zip 取）：`rnaseq_merged_20260323.csv`（长表 5.3 GB，含 htseq/rsem 各指标 + data_source）、`rnaseq_merged_rsem_fpkm_20260323.csv`（109 MB）、`rnaseq_merged_rsem_expected_count_20260323.csv`（261 MB）。

## 单位（重要）

**数值已是 log2(TPM+1)**：全矩阵 max=18.40，ACTB/GAPDH/RPL13A ≈ 11.2–12.7（≈4,000–20,000 TPM），非零值占比 53.6%。下游禁止再做 `log2(x+1)`（PharmaFormer 式写法不适用）。与 droma `GDSC_mRNA`/UMPDO/Xeva 同为 log2(TPM+1)，尺度声称可直接拼。

## 模型构成

- 1,898 个模型 = **1,643 细胞系 + 255 HCMI 类器官**（Sanger 自产，2016–2023 采样，247 个患者；DOI 列为空）
- 来源：**Broad 1,203（全细胞系）+ Sanger 695（440 细胞系 + 255 类器官）**
- 45 个癌种：CRC 211、NSCLC 112、黑色素瘤 101、卵巢 87、食管 86、胰腺 77…
- 重复检查干净：model_name / model_id / CVCL / CCLE_ID / BROAD_ID 均无重复；归一化后仅 2 组巧合冲突（TT vs T-T、KM-H2 vs KMH-2，均为不同组织的不同系）
- Broad vs Sanger 表达差异实测小：逐基因均值差中位 -0.004，|差|>0.5 仅 7.9%，两组表达谱 r=0.99 → 可整体 pool

## 命名对齐（`cmp_model_anno.csv` v1 → `cmp_model_anno_v2.csv` v2）

- 对齐轴：**Cellosaurus CVCL**（CMP `model_list.RRID` ↔ droma `sample_anno.HarmonizedIdentifier`）
- **v1**（cmp_model_anno.csv 的 `match_method`）：rrid_cvcl 1,363 + exact_name 3 = **1,366**。漏配主因是
  `sample_anno` 的 CCLE 行大量缺 `HarmonizedIdentifier`（352 行空），CVCL 键匹配够不着。
- **v2**（`build_cmp_mrna.py` 生成，列 `match_v2`）在 v1 之上加两级，逐级做 CVCL 一致性校验
  （模型 RRID 与目标行已有 CVCL 不一致即拒绝；RRID 复合值如 `CVCL_2717;CVCL_1888` 按 `;` 拆分集合判断）：
  - `name`：CMP 模型名与 `SampleID` 精确同名（不区分大小写）→ +81
  - `ccle_id`：CCLE 风格 ID 去组织后缀（`SCLC22H_LUNG`→`sclc22h`）后同名，弱证据、无 RRID 时要求目标行无 CVCL → +127
  - 结果：**1,572/1,643 细胞系对齐（95.7%）**（orig 1,364 + name 81 + ccle_id 127）
- CVCL 校验拦下的误配（一律退回 CMP 原名做列名，绝不并列）：
  `A375_CJ1/CJ2/CJ3`（耐药亚克隆，≠ A375）、`KMH-2`(CVCL_S641) ≠ `KM-H2`(CVCL_1330)、
  `TT`(甲状腺 CVCL_1774) ≠ `T.T/T.T_2`(食管 CVCL_3174)、`SC-1` 复合 RRID 放行。
- 未对齐 71 个细胞系多为 droma 没有的系（NPC 系列 C666-1/HK1/NPC268…、UPCI-SCC 系列、
  HS 系列等）；255 个类器官无药敏、不参与对齐，但表达仍入 `CMP_mRNA`。
- v2 同时**回填 `sample_anno.HarmonizedIdentifier`**：188 行空值填入 CVCL、6 行非 CVCL 占位
  （如 `"YAMATO"`）替换为真 CVCL；CCLE 空 CVCL 行 352 → 167。明细见 `cmp_mrna_change_log.csv`。
- 例外：MON（Prism 有药响）、TM87-16（CTRP2 有药响）——`sample_anno` 漏收其 CVCL，可手工补
- v1 列：`cmp_model_id` / `cmp_model_name` / `cmp_source` / `model_type` / `cancer_type` / `tissue` / `rrid` / `harmonized_identifier` / `droma_sample_id` / `droma_projects` / `droma_sample_ids` / `match_method` / `n_droma_projects`；v2 追加 `match_v2` / `droma_sid_v2` / `reject_reason` / `cmp_mrna_column`
- 对齐后覆盖的 droma 项目：CCLE 1,361、GDSC 984、GDSC1 955、CTRP2 829、GDSC2 785、gCSI 573、Prism 474、CTRP1 236、NCI60 78、GRAY 49、FIMM 49、UHNBreast 46

## 入库（`CMP_mRNA`，2026-11-18）

`Input/scripts/build_cmp_mrna.py` 把合并 RNA-seq 写入 `droma.sqlite`，格式与其它
`*_mRNA` 表一致（行=基因、`feature_id` 末列、列=样本，REAL）：

- `CMP_mRNA`：**40,897 基因 × 1,898 模型**（41,145 行去掉 247 个全空基因 +
  `VARS1` 同符号重复行合并保留均值高者）。列名：对齐者用 droma `SampleID`
  （可与药敏表直接 join），未对齐者用 `cmp_model_name`。
- `sample_anno` 增 1,898 行 `ProjectID='CMP'`（`IndexID`=SIDM，`DataType`=CellLine/PDO，
  `TumorType` 自同名 droma 行拷贝）；`projects` 增 CMP 行（dataset_type=Mixed，drug_count=0）。
- 幂等：`--force` 重建；改动前备份 `sample_anno`/`projects` 到 `scratch/cmp_mrna_backup/`。
- ⚠️ **禁止与 `GDSC_mRNA` 混入同一矩阵**（系统偏移 r≈0.81，见 Input/README）；
  `CMP_mRNA` 与 `CCLE_mRNA`/`GDSC_mRNA` 数值来源不同，同一细胞系的三列不可互换。
- 版本锚：`rnaseq_merged_20260323`。CMP 官方重发合并矩阵后需重跑脚本并升版本号。

## 药响

- 类器官：**无药敏**（CMP 的 Drug Sensitivity 组只有 GDSC1/GDSC2 细胞系；类器官仅有 CRISPR 基因依赖性数据）
- 细胞系：药响靠 droma 库内按 CVCL/名字匹配——GDSC2 773 系、CTRP2 816、GDSC1 941、gCSI 561、Prism 467、CTRP1 234、CCLE_drug 476；理论总配对 **~143.5 万**（1,208 系），启用前需 per-drug 归一化（跨资源 AAC/IC50 口径差一个量级）

## 下载记录

- URL：https://cog.sanger.ac.uk/cmp/download/rnaseq_merged_20260323.zip
- 2026-10-15 下载；直连（`curl --noproxy '*'`，不走 Clash），`-C -` 断点续传，实收 1,291,769,946 B 与 Content-Length 一致，`CURL_EXIT:0`
- SHA-256：`d2a6acd70647cc4098a990cdedaca564c74411a87385b6f0d33e8081ce27b4c9`
