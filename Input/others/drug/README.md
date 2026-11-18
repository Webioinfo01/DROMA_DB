# drug — 药物结构参考与回填

药物身份的主表是 `droma.sqlite.drug_structure`（56k 条 DrugName + SMILES）。本目录存放手动策展的结构补丁，**不重复主表已有的**，只补主表缺失但实测需要的。

| 文件 | 角色 |
|---|---|
| `smiles_fix.csv` | 16 个 GDSC2 药的 SMILES 回填（`drug_structure` 里为空，按药名从 PubChem 取） |

读取入口是 `v1/pf/config.py` 的 `smiles_patch()`，**不要硬编码路径**——
`prepare_data` / `prepare_cmp` / `prepare_cmp_a2` / `prepare_mlp_targets` 四处
都走这个函数。旧 checkout 里若只有 `v1/smiles_fix.csv`，函数会回退到该位置。

## 写法

```csv
drug,smiles
AZD4547,CC1CN(CC(N1)C)C2=CC=C(C=C2)C(=O)NC3=NNC(=C3)CCC4=CC(=CC(=C4)OC)OC
...
```

行序不重要，drug 名为键。`smiles` 用 RDKit canonical 化字符串以方便跨库去重（这里目前的 23 个是字符串回填，未必全 canonical）。

## 待办

- 258 个测过但缺 SMILES 的药（GDSC1 63、CTRP2 110、Prism 74、GDSC2 11 不含上述 13）需由 PubChem 或 RDKit 名字生成后落为新的 patch 文件（如 `smiles_patch_pubchem.csv`）。结构塔用不了这些药之前，B 的药物面板不能冻结。
- 跨库去重：drug_anno 的 PubChem 列四库全空，目前用 SMILES 字符串 + 名字做 merge，建议加 RDKit canonical SMILES 列以便精确合并。

## 变更记录

- 2026-10-22：**搬迁终于生效**。文件实体移到本目录，读取路径收敛到
  `v1/pf/config.py::smiles_patch()`（带 `v1/smiles_fix.csv` 回退）。
  这次同时修了 `.gitignore` 里 `!/Input/others/drug/Input/others/drug/*`
  的路径笔误，并加了两条否定规则让本文件真正入库——上一轮失败的两个
  技术原因都解决了。
- 2026-10-19：**撤销上一轮搬迁**。`v1/smiles_fix.csv` 恢复为实体文件，本目录的副本删除。
  原因：`v1/prepare/prepare_data.py`、`v1/prepare/prepare_cmp.py`、`v1/legacy/prepare_data.py`
  均以 `config.ROOT / "smiles_fix.csv"`（`config.ROOT` = `v1/`）读取该文件，代码路径是硬约束。
  上一轮只搬走了实体、在 v1 留下符号链接，搬迁实际未生效，且造成同一内容两处记录。
  如需恢复"数据文件不放在训练代码目录"的整洁诉求，正确做法是改 `v1/pf/config.py` 的路径，
  而不是搬文件——需要单独评估影响面。
- 2026-10-18：`v1/smiles_fix.csv`（commit 901eae4 加入，c931ec7 删除）从 v1 移回这里，不再混在 v1/ 训练代码目录中。（**已撤销，见上条**）
