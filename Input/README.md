# Input — 数据资产考据

> **项目总览与数据使用见 `../README.md`**。本文件只记数据来源、下载记录、尺度口径
> 与已知异常，供追溯与排错用。

所有管线只读 `Input/`，产物写入 `Input/processed/`（可再生，不入 git）。

## 目录

```
Input/
├── droma.sqlite            2.5G  药敏+组学主库（25 个数据集：GDSC2 细胞系 + 全部类器官/PDX 药敏与组学 + CMP_mRNA）；关联分析的数据底座，也供预训练/微调管线使用
├── ctrdb.sqlite            444M  验证：46 张队列表（表达，全部 log2；RNA-seq 为 log2(CPM+1)）；响应标注在 droma 的 sample_anno
├── snapshots/              2.4G  冻结论文数据库 + MANIFEST（数据库不入 git）
├── raw/                     20G  验证原始数据（下载即得，不再变动）
│   ├── TCGA_raw/                 10 项目 5,054 个 GDC STAR counts TSV
│   ├── cbioportal_tcga/          临床 + 用药 + OS
│   ├── ucsc_xena_tcga/           ER/PR/HER2/PAM50 补充
│   └── GEO/                      3 个 CRC 微阵列队列 + 平台注释
├── processed/              1.2G  全部可再生
│   ├── tcga_expr/                中间产物：按项目 log2(TPM+1) 表达矩阵
│   ├── tcga/                     验证主力：9 肿瘤 × (expression+phenotype)
│   └── geo/                      验证：GEO 3 队列（表达 + 表型）
├── others/                 4.0G  CMP / GSE280749 / gene / backup / logs
└── scripts/                      管线脚本
```

| 路径 | 性质 | 再生来源 |
|---|---|---|
| `raw/TCGA_raw/` | 原始 | `scripts/download_tcga_parallel.py` |
| `raw/cbioportal_tcga/` | 原始 | `scripts/download_cbioportal_treatment.py` |
| `raw/ucsc_xena_tcga/` | 原始 | `scripts/download_ucsc_xena_clinical.R` |
| `raw/GEO/` | 原始 | `scripts/download_geo_annot.py` |
| `others/GSE280749/` | 原始 | `scripts/ingest_gse280749.py` |
| `others/CMP/` | 原始+抽取 | 官网直链 |
| `processed/` | 派生 | 见下方脚本链 |
| `snapshots/` | 冻结归档 | 2026-11-18 主库快照；SHA-256、表行数与历史分析数值见同名 MANIFEST |
| `README.md`、`scripts/` | 记录/代码 | 入 git |
| 论文表格 `article/table/`（已迁往 OneDrive） | 论文素材 | OneDrive 同步；本仓仅保留历史，见 `../docs/plans/2026-11-30-article-onedrive-migration.md` |

```
raw/TCGA_raw/(5,054 TSV) ──build_tcga_expr.py──▶ processed/tcga_expr/（按项目表达矩阵）
                                                    │ build_tumor_dataset.py
                                                    ▼
droma.sqlite ─────────────────────────────▶ processed/tcga/（按肿瘤两件套）──▶ v1/ 管线

raw/GEO/（3 队列原始 TSV） ─download_geo_annot.py─▶ raw/GEO/annot/（平台注释）
                └─────build_geo_dataset.py───▶ processed/geo/<GSE>/（表达+表型）──▶ 响应 AUROC
```

所有表达谱表结构：列为样本，`feature_id`（基因符号）为最后一列；ctrdb 表 `feature_id`
在第一列。**例外**：`processed/tcga/` 与 `processed/geo/` 的 `expression.feather` 是
「基因为行、样本为列、首列 `gene`」，两者方向一致。

---

## 1. 初版预训练数据（GDSC2 复刻臂）

`GDSC_mRNA`（log2(TPM+1)，与 UMPDO/Xeva 同尺度）+ `GDSC2_drug_auc`（归一化活力曲线下面积）。
实际可用 **~751 细胞系 × 177 药 ≈ 10 万配对**。

- **药敏方向（2026-11-18 复核，已更正措辞）**：库内 `*_drug_auc` 是**活力曲线下面积**
  归一化到 0–1，**高 = 不敏感**——与 Sanger 官方 AUC **同向**，不是反向。
  载入脚本 `AUC <- 1 - aac/100`（见 §B）把它从 AAC 转成了 AUC，所以库里存的**不是 AAC**。
  证据：GDSC2 的 Dactinomycin/MV411 全程活力≈0 → 0.0147（最敏感）；
  zolendronic acid 全程活力≈100 → 1.0000（最不敏感）；Erlotinib 下 HCC827（EGFR 突变）
  0.5585 最低、A549/MCF7 0.92~0.96 最高；6 个有曲线项目
  spearman(曲线活力均值, db_auc) = +0.70 ~ +0.97。
  预训练/微调两端同向无需处理；**TCGA 评估端用 `1-pred` 换回敏感度方向**——这个动作是对的，
  但别再照着"越大越敏感"去多翻一次。
- ⚠️ **`others/umpdo_aac_snapshot_pre_refactor.csv` 的 `aac` 是反方向**（ic50 0.082→aac 0.996，
  高=敏感）。那是类器官侧从 IC50 反算的中间量，与细胞系 `*_drug_auc` 不可直接对齐；
  该 CSV 同时含 `ic50` 列（µM），是类器官 IC50 的**唯一源副本**，删库内表后靠它还原
  （实测 `10**log10表` 与之误差 < 1.4e-14 µM）；类器官在库里只保留 `*_drug_ic50_log10`。
- **SMILES** 来自 `drug_structure`（56k 条）；27 个 GDSC2 药缺失：16 个 PubChem 补回
  （`Input/others/drug/smiles_fix.csv`），11 个工具化合物整药剔除。
- ⚠️ **跨数据集 AAC 分布差一个量级**（各研究最高测试浓度不同，天花板效应），
  微调前需 per-drug 归一化，否则模型学"数据集指纹"。
  例：5-FU GDSC2 mean 0.055 vs UMPDO2 mean 0.338。

其他组学（CNV/meth/protein/mutation，均已在库）暂不使用。

## 1+. 现行预训练数据：CMP 合并 RNA-seq

见 `others/CMP/README.md`。

- 规模：宽矩阵 **41,145 基因 × 1,898 模型**（1,643 细胞系 + 255 HCMI 类器官；
  Broad 1,203 + Sanger 695），版本 `rnaseq_merged_20260323`。
- ⚠️ **单位已是 log2(TPM+1)**（全矩阵 max=18.4，ACTB≈11.9）——禁止再 log。
- 命名对齐按 **Cellosaurus CVCL**（CMP `RRID` ↔ `sample_anno.HarmonizedIdentifier`），
  v2 对齐 **1,572/1,643 细胞系（95.7%）**；未对齐 71 细胞系 + 255 类器官。
  规则与拒绝案例见 `others/CMP/README.md`。
- **2026-11-18 已入库为 `CMP_mRNA`**（40,897 基因 × 1,898 模型，列名=droma SampleID），
  `sample_anno` 增 1,898 行 `ProjectID='CMP'`，`projects` 增 CMP 行；构建脚本
  `scripts/build_cmp_mrna.py`，变更日志 `others/CMP/cmp_mrna_change_log.csv`。
- **2026-11-22 拆分为三个普通项目**（`Input/scripts/split_cmp_projects.py`）：
  `cmp_mrna_broad_cellline` → **`cmp_broad`**（CellLine，1,203）、
  `cmp_mrna_sanger_cellline` → **`cmp_sanger`**（CellLine，440）、
  `cmp_mrna_sanger_pdo` → **`cmp_pdo`**（PDO，255）；表名相应改为
  `cmp_broad_mRNA` / `cmp_sanger_mRNA` / `cmp_pdo_mRNA`，`projects` 的 CMP 行
  删除，`sample_anno` 的 ProjectID 逐模型改派。旧名 `CMP` 不再存在。
- **项目 id 不变、显示名另写**（2026-11-26）：三个项目对外显示为
  **CMP (Broad) / CMP (Sanger) / CMP (PDO)**，库内 id 仍是
  `cmp_broad` / `cmp_sanger` / `cmp_pdo`（id 同时是表名前缀，不能改）。
  显示名只写在 droma R 包一处（`R/labels.R` 的 `droma_project_label()`），
  web / API / MCP / 论文图都从那里取；API 两种写法都能收。
- **`cmp_pdo` 附带已发表药敏**：Herranz-Ors et al. 2026（Nature，类器官生物库）
  补充表 9——21 个结直肠类器官 × 8 个单药 IC50（µM，log10 入库），存为
  `cmp_pdo_drug_ic50_log10`；策展表 `others/CMP_PDO_panel/cmp_pdo_ic50_um.csv`。
  注意：**无删失标记**（论文未发表 censoring），高于测试上限的 IC50 是外推值；
  面板只覆盖 EGFR–RAS–MAPK 靶向药，不是全库筛选。
- ⚠️ Broad/Sanger 内部差异小（逐基因中位差 -0.004，r=0.99）可整体 pool；
  但 **CMP 与 `GDSC_mRNA` 有系统偏移（r≈0.81，中位差 ~0.8）**，禁止混入同一预训练矩阵。
- 定位：现行主线用 Broad×PRISM 训练，Sanger×GDSC2 作主留出面板；
  GDSC2 复刻臂保留作历史参照。准备步骤见 [管线手册](../v1/README.md#运行顺序)，
  当前面板规模以 `../v1/data/cmp/summary.json` 为准。

## 2. 微调数据（类器官 / PDX）

| 数据集 | 类型 | 癌种 | mRNA 样本 | 药敏样本 | 交集 | 药数 | 有效配对 | 尺度 |
|---|---|---|---|---|---|---|---|---|
| **UMPDO1** | PDO | 乳腺癌 | 90 | 78 | 56 | 49 | 3,748 | log2(TPM+1) |
| **UMPDO2** | PDO | 结直肠癌 | 34 | 35 | 30 | 49 | 1,715 | log2(TPM+1) |
| **UMPDO3** | PDO | 鼻咽癌 | 14 | 42 | 14 | 48 | 2,016 | log2(TPM+1) |
| LICOB | PDO | 肝癌 | 65 | 64 | 64 | 76 | 4,864 | z-score |
| HKUPDO | PDO | 胃癌 | 52 | 9 | 9 | 37 | 333 | z-score |
| Tavor | PDC | 血液瘤 | 43 | 53 | 43 | 46 | 2,438 | log2 微阵列 |
| **Xeva** | PDX | 6 癌种 | 191 | 252 | 177 | 38 | 3,467 | log2(TPM+1) |
| PDTXBreast | PDX | 乳腺癌 | 无 mRNA | 37 | 0 | 98 | 2,265 | —（不可用） |
| **GSE280749** | PDO | 膀胱癌 | 16 | 20 | 8 | 7 | 119 | log2(TPM+1) |

- Xeva 177 可用样本构成：breast 38、colon 43、lung 25、pancreatic 39、skin 32、
  stomach 0（无交集）。
- UMPDO3 分子亚型 EC/MSEC/SC/SCC，全为原发灶。
- HKUPDO/LICOB 为 z-score 不可逆；Tavor/NCI60 为微阵列。如需使用应各自内部
  z-score 后单独作为补充数据集。
- CNV：proteinms 各表再标准化一遍即可对齐。
  ⚠️ **2026-11-21 更正**：`Xeva_cnv` 早已是 **log2(CN/2)**（二倍体基线），不是绝对拷贝数。
  实测：min −5.6439、中位数 0.0000、45.8% 为负、14.8% 落在 ±0.01 内 → 已是 log2 ratio；
  min 对应的 CN = 2·2^(−5.6439) = 0.04，正是转换前的绝对拷贝数最小值。
  活库与冻结快照 `Input/snapshots/droma_v1.0.0.sqlite` 的 Xeva_cnv 数值完全一致，无分叉。
  因此 `Xeva_cnv_log2` **从未生成**，库内也没有这张表；
  `scripts/build_xeva_cnv_log2.py` 已过时——它会二次转换，脚本内的 ≤0 守卫会报错退出
  （不会写坏库）。**Xeva_cnv 现在与 CCLE/gCSI/GDSC 的 CNV 同尺度，可直接比较。**

> 实际进入 `v1/data/<dataset>/finetune_pairs.parquet` 的配对数是交集后的可用值，
> 见总 README §3.2。

## 2+. 细胞系 IC50 重建（剂量-反应曲线 → IC50）

2026-11-15。6 个有原始曲线的细胞系项目（CCLE/CTRP2/GDSC1/GDSC2/Prism/gCSI）从
`*_drug_dose` + `*_drug_viability` 重建 IC50，写入库内：

| 表 | 内容 |
|---|---|
| `<proj>_drug_ic50_log10` | 药 × 细胞宽表（与 `UMPDO*_drug_ic50_log10` 同布局，`feature_id` 在最后一列），值 = **log10(IC50 / µM)** |
| `<proj>_drug_ic50_censor` | 每个 (药, 细胞) 一行：`censor`、`n_rep`、`n_meas`、`n_right`、`n_left`、`n_extrap`、`n_interp`、`dmin`、`dmax`、`r2_median` |

> **库内只存 log10 版，不存 µM 原值表**（2026-11-18）。µM 值可用 `10 ** log10表` 还原
> （实测与源快照误差 < 1.4e-14 µM），存两份只会招致混用。`dmin`/`dmax` 仍是 µM ——
> 那是检测上下限，不是测量值。

**方法**：4 参数 Hill `E = E_inf + (1−E_inf)/(1+(c/EC50)^HS)`，多起点 L-BFGS-B（3 起点，
观测穿越点 ±1.5 decade）。`ic50_fit` 由拟合参数反解 `E=0.5`，要求 `E_inf < 50`。
曲线 R² 中位 0.588~0.729。用 PharmacoGx 同一模型但不用其优化器（其 `logLogisticRegression()`
真数据 R² 中位 0.885，多起点最小二乘 0.969，且快约 500×）。

**删失口径**（逐曲线，顺序判定）→ 5 类逐曲线标签，聚合时再产生第 6 类 `conflict`：

| 标签 | 判据 | 取值 |
|---|---|---|
| `none` | 拟合有效且落在 [dmin, dmax] | 拟合值 |
| `extrapolated_high` | `dmax < ic50_fit ≤ 10·dmax` | 拟合值（标记） |
| `interp` | 拟合退化，但观测确实穿过 50% | log 线性插值兜底 |
| `right` | 拟合退化，或观测最低活力 > 50% | **钉在 `dmax`**（真值下界） |
| `left` | `ic50_fit < dmin` | **钉在 `dmin`**（真值上界） |
| `conflict` | 聚合时才出现：左右删失矛盾且无可测曲线 | 全部边界取中位数 |

按对聚合：有可测曲线（`none`/`extrapolated_high`/`interp`）取**几何均值**；全删失时按多数方向钉边界。

| 项目 | 曲线 | 配对 | 药 × 细胞 | right | left | extrap | interp | conflict |
|---|---|---|---|---|---|---|---|---|
| CCLE | 11,589 | 11,566 | 24 × 503 | 52.5% | 0.6% | 1.2% | 0.7% | 0 |
| CTRP2 | 395,263 | 387,130 | 545 × 887 | 42.5% | 0.5% | 1.3% | 2.8% | 4 |
| GDSC1 | 368,495 | 286,297 | 339 × 983 | 58.8% | 1.0% | 1.1% | 1.4% | 98 |
| GDSC2 | 215,780 | 127,969 | 188 × 806 | 66.1% | 0.3% | 0.8% | 1.0% | 22 |
| Prism | 723,738 | 650,587 | 1,442 × 479 | 34.3% | 0.5% | 0.4% | 2.5% | 154 |
| gCSI | 16,688 | 13,291 | 44 × 569 | 47.2% | 0.0% | 0.7% | 1.6% | 0 |

合计 1,731,553 条曲线 → 1,476,840 个配对。

**方向**：库内 IC50 **高 = 不敏感**（已对 6 个项目用 `*_drug_viability` 独立复核：
spearman(曲线活力均值, db_ic50) = +0.47 ~ +0.71，正号即高=不敏感）。

**⚠️ 用这批数据前必须知道**：

1. **44.2% 的标签是边界值，不是测量值**（right 合计 652,888 / 1,476,840；GDSC2 高达 66.1%）。
   `right` 的取值被钉在 `dmax`，而 `dmax` 基本是**每个药的常数**（GDSC2/Prism 每药内
   `dmax` 不同取值数中位 = 1）——直接拿宽表当回归标签，模型很容易退化成学**剂量网格**
   而不是生物学。要么用删失回归（Tobit），要么把 right 子集单独当二分类标签。
2. **宽表没有 `censor` 列，长表没有 IC50 值列**。想知道某个格子是测量还是边界，
   必须把 `*_drug_ic50_log10` 和 `*_drug_ic50_censor` 按 (drug, cell) join 起来。
3. **`*_drug_auc` 与 `*_drug_ic50_log10` 列序不同**（载入时对列名做了排序）。两表列集合相同但
   列序不同，按位置取列会错配 67%~94%。一律按列名 join。
4. **不能和 UMPDO 的源 IC50 混量纲**：UMPDO 上限 20 µM，重建的 IC50 上限 GDSC1 达
   30,626 µM、CTRP2 有 45.5% 的值 > 20 µM。混用前须各自归一化（如 log10 + per-drug 标准化）。

**重跑**（脚本已归档进 `Input/scripts/`）：

```bash
PROJ=GDSC2 CORES=2 nice -n 15 Rscript scripts/gen_ic50.R 0   # 0 = 全量；CORES 别开太大
python3 scripts/load_ic50.py GDSC2
```

`load_ic50.py` 是 `DROP TABLE` + `to_sql` 重建两表并同步 `projects.data_types`；
`gen_ic50.R` 的中间产物（逐曲线 CSV）留在 `scratch/pilot_ic50/`。

## 3. 验证数据

临床验证分两类，**两类都不能互相替代**：

| 类别 | 问题 | 指标 | 数据源 | 局限 |
|---|---|---|---|---|
| **第一类：生存分析** | 打分高低能否区分患者预后 | KM + Cox HR | TCGA §3.1、GSE106584 §3.3 | **无疗效标签** |
| **第二类：响应预测** | 模型打分能否区分 sensitive / resistant | AUROC（有真标签） | GEO §3.2、CTRDB §3.4 | 样本量小，平台差 |

关键纪律：**第一类做出显著性不等于第二类成立**。TCGA 只有用药记录没有疗效标注，
一个评分若在治疗组和未治疗组都与生存相关，它只是预后标志物，不是疗效预测因子。

> 三类数据源与微调端的匹配总览、可用组合清单、执行顺序见**总 README §3.3**。

### 3.1 `processed/tcga/` — 每肿瘤两件套

`expression.feather`（19,938 protein_coding 基因 × 患者，**log2(TPM+1)**，仅 Primary
Tumor，多 gene_id 按 symbol 求和）+ `phenotype.feather`（OS/DSS/DFS/PFS 生存 +
性别年龄分期 + 全队列药物使用并集 `drug_<AGENT>` 布尔列 + `drugs` 清单）。

生成：`raw/TCGA_raw/` → `scripts/build_tcga_expr.py --projects ...` → `processed/tcga_expr/`
（**log2(TPM+1)**，转换在这一步）→ `scripts/build_tumor_dataset.py --tumor <name>`
→ `processed/tcga/<tumor>/`（只合并去重，不再转尺度）。
同一患者多文件按 GDC `sample_type` 保留原发瘤；只有正常组织的患者剔除。

| 肿瘤 | 表达患者 | 死亡事件 | 有用药记录 | 药物种数 | 对应微调数据集 |
|---|---|---|---|---|---|
| colon | 624 | 120 | 210 | 31 | UMPDO2 + Xeva-colon |
| breast | 1,095 | 151 | 745 | 61 | UMPDO1 + Xeva-breast |
| bladder | 406 | 181 | 110 | 26 | GSE280749（仅 8 例） |
| liver | 371 | 131 | 36 | 20 | LICOB（z-score 域偏移） |
| stomach | 412 | 171 | 184 | 30 | HKUPDO（仅 9 例） |
| pancreatic | 178 | 99 | 115 | 16 | Xeva-pancreatic |
| luad | 517 | 186 | 167 | 26 | Xeva-lung |
| lusc | 501 | 210 | 131 | 34 | Xeva-lung |
| melanoma | 469 | 213 | 120 | 55 | Xeva-skin |

**尺度口径**：整条 TCGA 链（`processed/tcga_expr/` 与 `processed/tcga/`）统一为
**log2(TPM+1)**，与 GDSC/UMPDO/Xeva 训练端一致，下游只做 StandardScaler +
MinMaxScaler，**不再 log**。

- 该转换对非负值**可逆**（`raw = 2^v - 1`），不丢信息；raw 列和校验值（应 ≈ 1e6）
  记在各项目的 `TCGA-<PROJ>_tpm_meta.json` 的 `raw_tpm_colsum_median` 字段。
- 两层同一种尺度，杜绝「上游已 log、下游再 log」的双重 log——这类错误不报错，
  只会静默劣化预测。
- ⚠️ 此转换只适用于 TCGA（RNA-seq TPM）；GEO 是微阵列，本来就不是 TPM。

**生存数据取舍**：GDC 的 `days_to_death` 已全废，生存一律走 cBioPortal `OS_MONTHS`；
UCSC Xena 只用来补 cBioPortal 没有的 ER/PR/HER2/PAM50（乳腺线分层才需要），
两者不可混用（事件一致率仅 86.3%）。

### 3.2 `processed/geo/` — GEO 独立队列

`expression.feather`（基因为行、样本为列、首列 `gene`）+ `phenotype.feather`。

| 队列 | 平台 | 可用样本 | 基因数 | 模型轴覆盖 | 响应标注 | 判定 |
|---|---|---|---|---|---|---|
| GSE19860 | GPL570 Affy U133 Plus 2 | 40 | 21,755 | **96.8%** | FL_Responder 15 / Non 25 | ✅ 单药响应 AUROC |
| GSE104645 | GPL6480 Agilent 4x44K | 193 | 19,553 | **97.4%** | CR+PR 112 / SD+PD 69（12 未评） | ✅ 一线**方案**响应 AUROC |
| GSE106584 | GPL17586 Affy HTA-2.0 | 156 | 30,679 | **99.0%** | **无药物响应**，仅 recurrence/DFS/OS | ⚠️ 只能做生存，**唯一带未治疗臂** |

「模型轴覆盖」= 该队列基因 ∩ 13,669 基因轴的占比，写在 `summary.json` 的 `axis_coverage_frac`。

**GSE3964 已剔除**。三条独立理由，任何一条都足以否掉：

1. **轴覆盖仅 31.6%**（4,317/13,669）。GPL3282 是 Agilent 11K cDNA 阵列，
   基因上限就是 9,160，当前注释仍是 2007-11-23 那份，**补不回来**。
2. **样本不独立**：29 个样本只来自 **13 个患者**。响应标注是患者级的，
   把同一患者的多次活检当独立样本算 AUROC 会系统性高估。
3. **组织类型混杂**：混着 `adjacent non tumoral colon`、`liver metastasis`、
   `tumor colon`。癌旁正常组织不该带"耐药"标签。

剔除代价几乎为零——剩下三队列并集仍覆盖 **13,368/13,669 = 99.99%** 的轴（只丢 1 个基因），
而三队列交集从 4,719 解锁到 16,939 基因。原始数据与脚本保留在 `raw/GEO/GSE3964_*`，
`build_geo_dataset.py` 的 `EXCLUDED` 字典里有记录。

| 范围 | 基因数 | ∩ 模型轴 |
|---|---|---|
| GSE19860 / GSE104645 / GSE106584 | 21,755 / 19,553 / 30,679 | 13,228 / 13,310 / 13,537 |
| **三队列并集** | 34,496 | **13,368 = 轴的 99.99%** |
| **三队列交集** | **16,939** | **12,905 = 轴的 94.4%** |

要点：

- **探针映射**：三个队列三个平台，映射到基因符号后**同一基因多个探针取均值**。
- **GSE19860 是混合尺度**：11 列为原始 MAS5 强度（中位 18–41），29 列已是 log2（中位 ≈0）。
  脚本对原始列做 log2 后，**全矩阵按列做 median/IQR 稳健 z-score**，否则两批间有
  ~4.4 的 log2 空间偏移。另外两个队列本身单一尺度，不做额外处理。
- **尺度不是 TPM**：微阵列与 RNA-seq 的 log2(TPM+1) 不可直接比，喂模型前需自行缩放。
- **GSE104645 是一线方案响应**（FOLFOX/FOLFIRI ± Bev），不是单药 5-FU，口径不可混写。
  主分析限定 **FOLFOX 族**（97 例可评）；全部 193 例只能作次要分析。
- **GSE19860 还藏了一层 Bevacizumab 响应**（12 例），样本量太小且是抗体无 SMILES，只能看不能用。

### 3.3 GSE106584 的 5-FU 获益验证（分析规格，待执行）

队列构成（实测）：

| 分组 | n | DFS 事件 | 中位 DFS | OS 事件 |
|---|---|---|---|---|
| 5-FU 族（`any_5fu=1`） | 80 | 37 | 1,720 天 | 36 |
| 非 5-FU（含 "No" 未治疗 40） | 47 | 14 | 2,074 天 | 26 |
| 无用药记录 | 29 | 1 | — | — |

评分 = 微调后模型对表达谱（reindex 到冻结基因轴、缺失补训练集均值）的输出。
本队列属**第一类**（生存/结局口径），三层分析按证据强度排序：

| 层 | 口径 | 样本 | 报什么 | 允许的措辞 |
|---|---|---|---|---|
| ① 主分析 | `DFS ~ 评分` 单变量 Cox（duration=`dfs_days`, event=`dfs_event`） | `any_5fu=1` 80 例 | HR（每 1 SD）、95% CI、p、C-index | "评分与**治疗组** DFS 相关" |
| ② 获益检验 | 治疗组 vs 未治疗组交互（分层 HR 或 `score × treatment`） | 80（37 事件）vs "No" 40（14 事件） | 两组 HR/CI + 交互项 p | 仅当"治疗组有关联、未治疗组无"才可称"预测 5-FU 获益" |
| ③ 次要 | **time-dependent** AUROC（建议 3 年） | 治疗组 37 / 未治疗组 14 事件 | 两组 AUROC + CI | "复发判别"，**不可写 response prediction** |

**为什么 ② 不可替代**：`any_5fu=0` 里 40 例明确 "No"（未接受辅助治疗），构成天然对照臂。
只做 ① 时，"评分高→复发少"有两种解释：模型懂药，或模型只是认出了**预后好**的肿瘤。
TCGA 9 个肿瘤全都没有未治疗臂，这个判别在 TCGA 上**做不了**。

⚠️ **口径纪律**：
1. 组内关联 ≠ 获益预测。若评分在治疗组和未治疗组**都**与 DFS 相关，它只是预后标志物。
2. ③ 不能把 `recurrence` 0/1 当干净标签算普通 AUROC：无复发的 43 人随访长度不一，
   直接当"永不复发"会把**删失**算成阴性，数字虚高。必须用 time-dependent AUROC。
3. **命名纪律**：本队列的 `recurrence` 是**数年随访的结局**，不是 RECIST 疗效评定。
   需要声称"响应预测"的只有 GSE19860、GSE104645、CTRDB 三个真标签队列。

### 3.4 CTRDB

**数据分两处放**：

| 内容 | 位置 |
|---|---|
| 表达矩阵（46 张按队列分的表，`feature_id` 在第一列） | `ctrdb.sqlite`，表名即 GSE/TCGA 队列名 |
| 响应标注（`CliUsedDrug` + `Response`）与癌种 | `droma.sqlite` 的 `sample_anno`，`ProjectID='CTRDB'` |

2,745 条样本-药物记录**全部**有标注（Response 1,133 / Non_response 1,612）。
`Response_standard` 字段**在入库后的 droma 里不存在**——无法核对各队列的 R/NR 判定标准。

**癌种分布与微调端对应**（11 个癌种，只有 5 个有微调数据集）：

| 癌种 | 记录数 | 微调数据集 | 有药物交集？ |
|---|---|---|---|
| haematopoietic/lymphoid | 1,039 | ❌ 无 | — |
| **breast** | **918** | ✅ UMPDO1 + Xeva-breast | ✅ 4 个药 |
| nervous system | 174 | ❌ 无 | — |
| skin | 149 | ✅ Xeva-skin | ❌ 无 |
| ovarian | 145 | ❌ 无 | — |
| **colon** | 130 | ✅ UMPDO2 + Xeva-colon | ❌ 无 |
| aerodigestive tract | 59 | ❌ 无 | — |
| uterine | 47 | ❌ 无 | — |
| **pancreatic** | **46** | ✅ Xeva-pancreatic | ✅ Gemcitabine |
| prostate | 21 | ❌ 无 | — |
| bladder | 17 | ✅ GSE280749 | ❌ 无（只有 vinflunine） |

362 条记录在 `ctrdb.sqlite` 里找不到表达矩阵（血液瘤 269、神经系统 62、皮肤 17、卵巢 14）。
根因不是随机丢样：同一个 GEO/TCGA 号下挂了 2–3 个 CTR 原始研究批次
（`sample_anno.ProjectRawName`，如 `CTR_Microarray_216`），入库时**每个号只导入了一个批次**。
GSE9782 的 478 条里地塞米松那 140 条（`CTR_Microarray_137`）整体缺失，TCGA_LGG 的
117 条只剩 55，其余 8 个队列同理。补齐需要按批次重导，不是改标注能解决的。

**46 张表的构成**：42 个 GEO/ArrayExpress + **4 个 TCGA**（`TCGA_PAAD` 46、`TCGA_CESC` 47、
`TCGA_LGG` 55、`TCGA_PRAD` 21）。后三者不在 `processed/tcga/` 的 9 个瘤种里，无法使用。

⚠️ **pancreatic/Gemcitabine 那 46 例优先用 `processed/tcga/pancreatic`，而不是 `ctrdb.sqlite`**：
`TCGA_PAAD` 现在已是 log2(CPM+1)（2026-11-26 转换），做了样本文库大小归一化，但仍是逐基因
counts 深度归一化，没做 TPM 长度归一化，与训练端的 log2(TPM+1) 不是同一测度。这 46 个样本**全部**已在
`processed/tcga/pancreatic` 里（log2(TPM+1)，178 患者）。正确做法：
**表达用 `processed/tcga/pancreatic`，标签用 CTRDB 的 R/NR**——同为 RNA-seq，省一次域对齐。

**必须处理的问题**：

1. ✅ **R/NR 判定标准无法核对 —— 已通过设计规避**。既然每个队列单独评估、不混池，
   就不再需要拉平标准。若将来做跨队列 meta 分析，必须先回原文补齐。
2. ⚠️ **类别不均衡，有效样本量是少数类**（R/NR 见总 README §3.3 执行清单）。
   AUROC 本身对不均衡稳健，但**必须同时报告 95% CI 与 n**——正例 15 个时 CI 会宽到没有信息量。
3. ⚠️ **`PatientID` 不能用于核查样本独立性**。库里 CTRDB 的 `PatientID` **只是队列名**。
   已核实 6 个队列 `SampleID` 各自唯一、无重复样本、`Response` 100% 完整、表达 0% NaN，
   但**无法从数据本身证明没有同一患者多次活检**。
4. ⚠️ **前 5 个乳腺队列是微阵列，存在平台域偏移**。喂模型前必须做与 RNA-seq 的分布对齐。
5. ⚠️ **`2-Fluoropyrimidine`（colon 24 条，R 12/NR 12）疑似误标**：化学上是嘧啶片段
   而非临床药名，可能是 5-FU 或卡培他滨的类名。用前必须回原文核对。

**数值尺度（2026-11-26 起 RNA-seq 为 log2(CPM+1)，其余仍为来源 log2）**：
`ctrdb.sqlite` 的 46 张表**全部以 log2 存储**，由 `scripts/ctrdb_log2.py` 一次性转换写入
（原始库留底在 `others/backup/ctrdb_raw.sqlite`，不入 git）。来源尺度分四类——28 张已是 log2；
15 张 RNA-seq 是原始整数计数（max 10⁵–10⁷），现为 **`log2(CPM+1)`**（按样本文库大小归一化）；
`GSE5122` 是线性强度（中位 286），现为 `log2(x+1)`；`GSE9782` 是含负值的 MAS5 signal，
现为 `log2(max(x,1))`。`GSE59515` 全表值落在 [4.0104, 4.0461]，是常数表，**不可用**，未转换。

各表口径登记在包内清单 `droma/Rpackage/droma/inst/extdata/ctrdb-cohorts.csv`
（`droma_ctrdb_cohorts()` 读取），三列各管一件事：

| 列 | 含义 | 现值 |
|---|---|---|
| `source_scale` | 来源原本的尺度 | `log2` / `counts` / `linear` / `mas5` / `constant` |
| `applied_rule` | 转换时施加的规则 | `identity`（29：28 张 log2 + 1 张常数表）/ `log2cpm1`（15）/ `log2p1`（1）/ `log2clamp1`（1） |
| `log2_rule` | R 包读取时施加的规则 | **全部 `identity`**（已是 no-op） |

同样的来源信息也写进了库内两张元数据表（`ctrdb_meta`、`ctrdb_cohorts`；后者的列与清单一致），
所以直接用 sqlite3 打开也能查到每个队列的来源尺度，不必再翻清单。`ctrdb_meta` 另记
`rna_seq_normalization = log2(CPM+1)`。

- **`log2cpm1` = `log2(x / colsum(x) × 10⁶ + 1)`**：按**每个样本自己的文库大小**归一化，
  去掉"测序深度深 = 表达高"的假信号。它不是同一样本内的单调变换，因此会改变逐队列的
  Cliff's delta / Wilcoxon / AUROC 数字（GSE163882 的 CACNA1H×Paclitaxel 就变了）；
  这是修缺陷，不是引入噪声。它**不能只从转换后的表反推回 counts**（缺文库大小），
  原始 counts 在留底库里。
- ⚠️ **低深度样本仍在库里**：GSE163882 有 23/221 个样本 total counts <1e6（最小 1.45×10⁴），
  GSE196434 有 3/42、GSE186332 有 4/57、GSE122246 有 2/24。CPM 会把这些样本按 1e6 放大，
  噪声也一起放大。做逐队列统计前建议按 `total counts ≥ 1e6`（或更严的 5e6）过滤，并在
  clinical ledger 里记录剔除了谁；库本身保留全部样本，不静默删。
- **`log2p1` = `log2(max(x,0)+1)`**（仅 `GSE5122`），可逆（`2^x − 1`）；
  **`log2clamp1` = `log2(max(x,1))`**（仅 `GSE9782`），**有损**：15,583 个小于 1 的值
  （其中负值 14,327 个，占 0.96%；其余是 0–1 之间的正值）全部压成 0，原值只在留底库里。
- 逐基因猜尺度的旧实现（`max > 50`）已废弃：计数表里 32–74% 的基因会被漏掉，
  同一张表内一半 log2 一半原始计数。读数一律走 `droma_load_patient_expression()`，
  返回值都是 log2；`log_transform = FALSE` 现在等价于 `TRUE`（规则为 identity）。
- **验收**：`--verify` 按清单规则逐格重算，与写入文件比对。2026-11-26 重建后
  46 张表 **53,127,950 个单元格全部一致**；28 张 `identity`、`GSE5122`、`GSE9782`
  （以及不可用的 `GSE59515`）的值与旧库逐位相同，15 张 counts 表则按新规则改变（预期变化，不是回归）。
- **数据只在 mac 本地**：`Input/ctrdb.sqlite` 已就地换成新库（350M → 444M），
  原始库留底在 `others/backup/ctrdb_raw.sqlite`，不需要任何服务器同步。
  重建与验收（从原始备份重建，**不要**拿已转换的库当输入）：
  `python3 Input/scripts/ctrdb_log2.py --check --db Input/others/backup/ctrdb_raw.sqlite`，
  再
  `python3 Input/scripts/ctrdb_log2.py --db Input/others/backup/ctrdb_raw.sqlite --out <新文件>`，
  最后
  `python3 Input/scripts/ctrdb_log2.py --db Input/others/backup/ctrdb_raw.sqlite --verify <新文件>`。
  若哪天库被换回旧版，R 包按 `identity` 原样返回的就是未取 log 的原始计数，
  临床验证会静默出错——所以换算规则的唯一真实来源是 `ctrdb_meta` /
  `ctrdb_cohorts` 两张表，读库时先看一眼。

**换算后仍有平台偏移**：RNA-seq 的 `log2(CPM+1)` 与微阵列的 log2 强度同量纲，
但整体偏高约 1–3 个单位（GAPDH 微阵列中位 ~13、RNA-seq ~16.5）。CPM 去掉的是样本间
深度差，不是平台差；平台偏移仍在。逐队列统计（Cliff's delta / Wilcoxon / 逐队列 AUROC）
仍是主口径，但要注意它们是**深度归一化之后**的统计量。

**跨队列合并的口径（2026-11-22 起）**：合并证据一律走逐队列统计量的 meta——
delta 用 `droma_meta_condis`，AUROC 用 `droma_meta_auc`（logit 尺度、REML、
Hanley-McNeil SE）。**不再把各队列原始表达值拼成一条合并 ROC 当主指标**：
队列响应率 14%–87%、平台还差 1–3 个单位，拼接值有相当一部分在测"样本来自
哪个队列"（CACNA1H×Paclitaxel：拼接 0.682，meta 合并 0.627；Imatinib×ESR1：
拼接 0.549，meta 合并 0.655——两个方向都出现过）。拼接值保留在
`merged_roc_auc`，仅供口径对照。

---

## 通路分数库 `pathway.sqlite`

GSVA 通路分数，按通路当 feature。纯派生数据，删了可由脚本重建；只服务于
feature type = pathway 的 Pair / Cross / Batch / Advanced，**ORA 与 GSEA 不读它**
（它们只读 GMT 里的基因名单）。

- **来源**：`droma.sqlite` 的 12 张 log2(TPM+1) 表达矩阵 × `others/gene/msigdb/` 的 6 个集合。
- **排除 z-score 数据集**（HKUPDO、LICOB）：GSVA 要看每个样本在全部基因上的表达分布，
  z-score 之后分布被压平，分数无意义。可用数据集 = `droma_projects_with_pathway()`。
- **表结构**：每个（数据集 × 集合）一张表 `<project>__pathway__<collection>`，
  一行一个通路、一列一个样本、`feature_id` 在最后，与 mRNA 表同形。
- **元数据**：`pathway_meta`，每张表一行，记 MSigDB 版本、GSVA 版本、参数、
  保留/丢弃的集合数、NA 分数个数、构建耗时。另记三项来源指纹：
  `expression_rows`（表达表行数）、`sample_fingerprint`（样本名哈希）、
  `gmt_fingerprint`（GMT 路径 + mtime + 大小）。读取时先核对表达表名、样本数、
  行数、样本哈希和 GMT 指纹；任一项不符就回落到现算，避免把另一份
  `droma.sqlite` 的同名表分数当成当前数据的分数。旧库没有这三列时仍核对表名与
  样本数，其余项按旧库接受；`--force` 重建可补指纹。
- **参数**：`method = gsva`、`kcdf = Gaussian`、`minSize = 5`、`maxSize = 500`、
  `use = na.rm`（`droma_gsva_scores()` 同值，两处必须同步）。
- **NA 口径**：缺失的表达值按基因逐个剔除，通路保留分数。GSVA 的默认
  `everything` 会让含缺失基因的通路**整行 NA**——cmp_sanger 和 cmp_pdo 的
  KEGG 因此各空 10 个通路。改 `na.rm` 后无 NA；没有缺失的数据集分数逐位不变。
- **整行无值的基因不算已测**：它不进集合大小，集合按「有值的基因数」判断，
  低于 `minSize = 5` 就丢弃，而不是产出一行 NA。例：`GOMF_MRNA_CDS_BINDING`
  只有 5 个基因，其中 MIR31、MIR485 在 cmp_broad 整行无值，剩 3 个，
  该通路被丢弃。其余通路的分数逐位不变（cmp_broad × GO MF 的 1,821 行相同，
  最大差 0）。每张表的 NA 个数仍记在 `pathway_meta.n_na_scores`（应为 0）。
- **读取**：`droma_gsva_scores()` 与通过它读矩阵的分析层先查这张库，
  命中直接返回（`meta$source = "precomputed"`），未命中才现算。路径解析：
  `DROMA_PATHWAY_DB` → `DROMA_DB` 同目录 → 从工作目录向上找
  `Input/pathway.sqlite`。只读打开且不用 `immutable=1`，所以构建期间可以
  同时读。GSVA 版本、`na_use` 或来源指纹与表里记录的不一致时不用该表，回落到
  现算；用户上传的基因集没有预存表，同样现算。
- **并行**：无缺失的数据集用 4 个 worker；有缺失的三个（cmp_broad、
  cmp_sanger、cmp_pdo）串行。实测 `cmp_pdo × GO MF` 串行 32 s，4 worker
  20 分钟未完成；`cmp_sanger × GO MF` 4 worker 351 s（串行约 56 s）。
  GSVA 在含缺失值时按块 fork 会退化，这是绕开它的唯一办法。
- **规模与耗时**（2026-11-25 实测，mac 10 核，4 worker，含缺失值的数据集串行）：
  6 个集合共 72 张表、546 MB，合计 76 分钟（前 5 个 43 分钟，GO BP 33 分钟）。
- **重建**：`Rscript Input/scripts/make_pathway_sqlite.R`（前 5 个集合，默认 4 核），
  GO BP 单独跑 `--go-bp`；`--only CCLE` 只算指定数据集，`--force` 重算已有表，
  `--dry-run` 只列计划。中断后重跑会跳过已建好的表；表达行数或 GMT 指纹与记录
  不符的表会重算，旧库没有指纹的行按存在跳过，`--force` 可补。
- **验收**：UMPDO2、cmp_pdo、cmp_sanger 的全部 15 张表与
  `droma_gsva_scores()` 现算结果逐位相同（数值、行列名、NA 位置），
  最大绝对差 0；60 张表 `n_na_scores` 合计为 0。
- MSigDB 为 CC BY 4.0，KEGG 子集有附加条款，再分发需保留归属。

---

## 附录

### A. 与 PharmaFormer 三条线的对照

| PharmaFormer 线 | 类器官侧 | 临床侧 | 状态 |
|---|---|---|---|
| 结直肠（5-FU + 奥沙利铂） | UMPDO2(30) + Xeva-colon(43) | processed/tcga/colon + GEO×3 | ✅ v1 在做 |
| 膀胱（吉西他滨 + 顺铂） | GSE280749(8) | processed/tcga/bladder | ✅ 可做，样本少 |
| 肝细胞癌（索拉非尼） | LICOB(64) | processed/tcga/liver | ✅ 可做（z-score 域偏移） |
| 新增：乳腺癌 | UMPDO1(56) + Xeva-breast(38) | processed/tcga/breast + CTRDB 11 队列 | 药物最全 |
| 新增：胰腺 / 肺 / 皮肤 / 胃 | Xeva 各子集 | 对应 processed/tcga | ⚠️ 样本或事件数偏少 |
| 鼻咽癌 | UMPDO3 | 无（TCGA 无 NPC） | ❌ |

### B. 药敏口径验证依据（药敏方向）

| 证据 | 结果 |
|---|---|
| `Tavor.rds` 的 `aac_recomputed` 列 | droma `Tavor_drug` = aac_recomputed/100 逐值相等（中位误差 2.2e-16） |
| Sanger 官方 `sanger-dose-response.csv` 逐药中位数 | droma = 1 − AUC_PUBLISHED：GDSC1 corr +0.979、GDSC2 corr +0.901 |
| 本地 `01-CellLine_data_load.Rmd` | `AUC <- 1 - aac/100`，与库逐值互补（≤5.6e-16） |
| 原始曲线生物学核对 | PharmacoGx computeAUC vs 12 浓度平均活力 Pearson −0.745 |
| **原始曲线生物学核对（2026-11-18 重做，可复现）** | droma 值 vs 该对 `*_drug_viability` 的 log-dose 归一化活力均值（活力高=不敏感）：GDSC2 +0.918、CTRP2 +0.954、gCSI +0.968、GDSC1 +0.946、CCLE +0.953、Prism +0.696 → **库内值高 = 不敏感** |

前四行引用的 `Tavor.rds` / `01-CellLine_data_load.Rmd` / `sanger-dose-response.csv`
**已不在库内**，无法复现；第 4 行的 −0.745 与第 5 行方向相反，疑为漏了取反或符号转写错误，
以第 5 行（可在库内复现）为准。第 2、3 行与第 5 行并不矛盾：Sanger 公布的 AUC 是
"面积**上**"（高=敏感），`1 −` 之后就是"面积**下**"（高=不敏感）。

⚠️ 不要用中位数高低反推方向：GDSC 剂量只跨 3 个数量级，AUC_PUBLISHED 中位 0.925 →
1−AUC 中位 0.075 属正常。`*_drug_raw` 是 IC50（µM，上限 20），无法反推 AUC；
`*_drug_dose` 只有细胞系有。

### C. 原始数据与下载记录

- **`raw/TCGA_raw/`**：10 项目共 5,054 个 GDC STAR counts TSV（DR46，GENCODE v36），
  未压缩文本，列含 `tpm_unstranded`；合计 21.4 GB，与 GDC 清单校验完好 5,054/5,054。
  文件名 = `<患者12位>__<file_name uuid>.rna_seq...tsv`（uuid 是 file_name 的，≠ file_id）。
- **`raw/cbioportal_tcga/`**：coadread/blca/lihc 来自 datahub S3 tarball
  （`data_clinical_patient.txt` 前 4 行 # 注释、`data_timeline_treatment.txt` 绝对日期）；
  brca/stad/paad/luad/lusc/skcm 来自 REST API（相对天数）。GDC 的 `treatments` 节点 0 条，
  药物记录只有这一来源。
- **`raw/ucsc_xena_tcga/`**：`<PROJ>_clinicalMatrix.tsv`（行=字段，列=样本 barcode），
  来源 Firehose 旧快照。只用于补 ER/PR/HER2/PAM50 和 days_to_death 交叉核对。
  Xena 表达变体（HiSeqV2 = log2(norm_count+1)，与 TPM 差 18.8× 文库因子）未采用。
- **`ctrdb.sqlite`**：46 张按队列分的表达表，`feature_id` 在第一列。
  读取需 `text_factory = utf-8 replace`。
- **`others/GSE280749/`**：Karl et al. 2024 膀胱癌类器官 + 配对 FFPE 肿瘤。
  源 AUC 为 4–345 原始积分（耐药方向），入库转 `AAC = 1 − AUC/358.5`
  （358.5 = 100% × log₁₀(50µM/13nM) 固定常数，禁用 max(x)）。
  药物名映射：Adriamycin→Doxorubicin、Methotrexat→Methotrexate、Vinblastin→Vinblastine。
- **`raw/GEO/`**：3 个 CRC 微阵列队列，每队列 `_expression.tsv` + `_phenotype.tsv`
  + `_series_matrix.txt.gz`。
- **`others/CMP/`**：`rnaseq_merged_20260323.zip`（1.29 GB，SHA-256 `d2a6acd7…`）。
  已抽出 TPM 宽矩阵（355 MB）+ `model_list` + `gene_identifiers` + 命名对齐表。
- **`scripts/`**：`download_tcga_parallel.py`（GDC 断点续传）、
  `download_cbioportal_treatment.py`、`download_ucsc_xena_clinical.R`、
  `ingest_gse280749.py`、`build_tcga_expr.py`、`build_tumor_dataset.py`、
  `download_geo_annot.py` + `build_geo_dataset.py`。
- GEO 注释两条路——FTP `annot/*.annot.gz`（小巧、支持 Range、但慢，且 GPL17586 没有）；
  `acc.cgi ...&form=text&view=full`（全量 SOFT，**不支持 Range 必须整段重下**）。
- 下载默认走 Clash 代理，直连快 2.3×：`env -u http_proxy -u https_proxy -u all_proxy python3 ...`。

### D. 已知异常数据集

- CTRDB：`GSE9782` 的 MAS5 负值在转换时被夹到 0（有损，见 §3.4）；`GSE5122` 是非标准微阵列格式；
  `GSE59515` 是常数坏表，**不可用**（清单 `usable=FALSE`，R 包拒读）。前两者可用。
- GSE280749 个体 24 原文为 UTUC，全研究按膀胱癌统一报告。
- droma.sqlite 多组学尺度：CCLE_meth beta 值、**z-score 域表统一带 `_zscore` 后缀**——
  `LICOB_mRNA_zscore`、`HKUPDO_mRNA_zscore`、`LICOB_meth_zscore`（标准化值，非原始 beta）、
  `CCLE_proteinms_zscore`、`CCLE_proteinrppa_zscore`、`LICOB_proteinms_zscore`（蛋白三张也是
  z-score，2026-11-18 逐表按「行 mean≈0/std≈1」验证后改名）。
  z-score 域不可逆，只能内部使用或整表作补充，不得与 log2(TPM+1) 矩阵拼同一预训练矩阵。
  mutation/fusion 表不涉尺度。
- **表名带尺度后缀**（2026-11-18 改名）：z-score 域的表达表用 `_zscore` 后缀——
  `LICOB_mRNA` → `LICOB_mRNA_zscore`、`HKUPDO_mRNA` → `HKUPDO_mRNA_zscore`；
  索引同步改为 `idx_LICOB_mRNA_zscore_feature_id` / `idx_HKUPDO_mRNA_zscore_feature_id`。
  库内其余表达表（CCLE/GDSC/Xeva/UMPDO1-3/GSE280749/NCI60/Tavor）为 log2(TPM+1)
  或微阵列，**无后缀者不代表同尺度**，跨集拼接仍须逐表对齐。
- **CNV 六表统一为 log2 ratio**（2026-11-18）：`Xeva_cnv_log2` 已就地替换 `Xeva_cnv`
  （19,112 基因 × 190 样本，log2(CN/2)），绝对拷贝数原件可由
  `scripts/build_xeva_cnv_log2.py` 从 log2 反推再生（CN = 2·2^x）。
  现全部 `_cnv` 表（CCLE/GDSC/gCSI/LICOB/UMPDO2/Xeva）同量纲。
- **UMPDO1-3 药敏口径为 IC50（µM）**，非 DROMA 原文 Table 1 所写的 AAC；
  原 AAC 快照在 `Input/others/umpdo_aac_snapshot_pre_refactor.csv`。
  细胞系侧（CCLE/CTRP2/PRISM/GDSC1/GDSC2/gCSI）AAC 与 IC50 双轨并存。
