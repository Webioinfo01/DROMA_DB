# PDTXBreast 的 IC50（从 PharmacoGx PSet 抽取）

droma 库的 `PDTXBreast_drug` 只有 AAC，没有 IC50。但 PDTXBreast 的原始 PharmacoGx 对象
带完整剂量-反应曲线和 IC50。

## 来源

`Input/PSet_PDTXBreast.rds`（原 OneDrive 归档里的
`.../250307-DROMA_DB_preprocess/250326-PublicData/Input/PSet_PDTXBreast.rds`，
PharmacoGx 3.12.2，`updateObject()` 之后读）：

- `treatmentResponse$raw`：2,550 × 5 × 2 数组 —— 每个 (sample, drug) 5 个浓度点
  （例：0.039 / 0.156 / 0.625 / 2.5 / 10 µM）与对应活力值
- `treatmentResponse$profiles`：2,550 行，列含
  `aac_recomputed` / `ic50_recomputed` / `ic50_published` / `HS` / `E_inf` / `EC50` / `auc_published`

## 核对结果

droma 的 `PDTXBreast_drug`（98 药 × 37 模型，2,265 个非空 cell）**就是**这个 PSet 的
`aac_recomputed`：对上 2,252 对，逐值相等（max|diff| = 5.6e-16）。

IC50 覆盖（在能对上名字的 2,252 对上）：

| 列 | 非空 | 说明 |
|---|---|---|
| `ic50_published` | 2,252 / 2,252 | **原文发表的 IC50（100% 覆盖）** |
| `ic50_recomputed` | 1,359 / 2,252 | PharmacoGx 自己按 Hill 模型重拟合的 IC50；其余是曲线在测试浓度内没到 50% 杀灭（右删失） |

## 文件

`PDTXBreast_ic50_extracted.csv` —— 列：
`key`（sample-model，如 `HCI001-X5C`）、`drug`（droma 的 harmonized 名）、`dnorm`（归一化匹配键）、
`aac_droma`、`aac_recomputed`、`ic50_recomputed`、`ic50_published`、`HS`、`EC50`。

## 注意

`ic50_published` 的量纲/定义来自原论文（PDTX, Gao et al.），与 `ic50_recomputed`（µM，
PharmacoGx 拟合）不同源，数值可差几个数量级（例：`681640` 在 HCI001-X4C 是 300.58，
在 HCI001-X5C 是 3.67）。用之前先定口径。PDTXBreast 在 droma README 里被标为「无 mRNA，
不可用」，所以它对表达-药敏建模价值有限；但作为 PDX 药敏标签，它比 Xeva 干净得多。
