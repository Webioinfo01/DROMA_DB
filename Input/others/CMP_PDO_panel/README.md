# CMP PDO 药敏面板（Herranz-Ors et al. 2026，补充表 9）

来源：A tumour-derived organoid biobank maps cancer gene dependencies.
*Nature* 657, 765–774 (2026). doi:10.1038/s41586-026-10830-y，补充表 9
（`supplementary_table_9_revision.xlsx`，从 Springer ESM 分段下载，原件在
`scratch/organoid_paper/`，不入库）。

## 内容

`cmp_pdo_ic50_um.csv`：21 个结直肠类器官 × 8 个单药 IC50（**µM 原值**）。

- 面板构成：17 个 KRAS 突变 + 4 个野生型，EGFR–RAS–MAPK 靶向药
  （Afatinib / Gefitinib / Sotorasib / MRTX1133 / BI-2865 / ACBI3 /
  RMC-6236 / RMC-7977）。RMC-7977 与 Sotorasib 只有 13 个模型有值，其余 NA
  = 未测试。152/168 个格子有值。
- 联合用药指标（combo_MaxE、Bliss_window，3 组合 × 21 模型）**未入库**——
  是联合效应描述符，不是单药敏感性，与分析层的 metric 语义不符。

## 列

`paper_model_id`（论文原 ID：`HCM-SANG-*` HCMI 名或 `WTSI-COLIVM_*`）、
`model_id`（CMP SIDM）、`sample`（droma `cmp_pdo_mRNA` 列名，即
`cmp_model_anno.cmp_mrna_column`）、8 列药物 IC50（µM，空 = NA）。

ID 映射经 `model_list_20260921.csv` 的 `model_name` / `synonyms` / `HCMI`
字段；21/21 全部解析到 `cmp_pdo_mRNA` 的列，无歧义。

## 入库

`Input/scripts/split_cmp_projects.py` 读取本 CSV，写
`cmp_pdo_drug_ic50_log10`（log10 µM，行=药、列=样本）。

## 口径警告

- **无删失标记**：论文未发表 censoring；高于最大测试浓度的 IC50 是
  GraphPad 外推值（最大见 743 µM），当区间右界理解，不是精确测量。
- 覆盖 21/255 个 PDO；只此一药敏面板，CMP 其余类器官无药敏。
- 表头 `_uM` 与 keys 页的 "log(IC50)" 标签矛盾——数值就是 µM，keys 页写错。
