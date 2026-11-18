# Gao 2015 / NIBR PDXE 官方补充材料

Xeva（PDXE）数据的原始出处，也是 droma 库 `Xeva_*` 各表的源头。

## 出处

- Gao H, et al. *High-throughput screening using patient-derived tumor xenografts to
  predict clinical trial drug response.* **Nat Med** 2015;21(11):1318–25.
  doi:[10.1038/nm.3954](https://doi.org/10.1038/nm.3954)
- 抓取日期：2026-11-15（Nature 文章页的 Supplementary information 段）

## 文件

| 文件 | 大小 | sha256 | 内容 |
|---|---|---|---|
| `MOESM10_ESM.xlsx` | 116.7 MB | `c4b9a6903a4d1f76e3ddca4199039776d56bb99970aa5b7abe4f3abd732a0c6d` | Supplementary Table 1（5 个 sheet） |
| `MOESM9_ESM.pdf` | 1.4 MB | `c2730752c3b492b5f5ad442e946e115f224fcb4ffc0adee882a16ed3ede4a512` | Supplementary Text and Figures 1–13 |
| `PCT_curve_metrics.csv` | 443 KB | — | 从 xlsx 的 `PCT curve metrics` sheet 抽出的（47,558 行） |
| `PCT_raw_data.csv` | 3.0 MB | — | 从 xlsx 的 `PCT raw data` sheet 抽出的（67,445 行） |

下载 URL（Nature ESM 静态资源，无需订阅）：

```
https://static-content.springer.com/esm/art%3A10.1038%2Fnm.3954/MediaObjects/41591_2015_BFnm3954_MOESM10_ESM.xlsx
https://static-content.springer.com/esm/art%3A10.1038%2Fnm.3954/MediaObjects/41591_2015_BFnm3954_MOESM9_ESM.pdf
```

## MOESM10_ESM.xlsx 的 5 个 sheet

| sheet | 维度 | 内容 |
|---|---|---|
| `RNAseq_fpkm` | 22,666 × 400 | PDX 基因表达 FPKM（列=模型 X-xxxx） |
| `copy number` | 23,855 × 376 | 拷贝数（含 ArmLevelCNScore / FocalCNScore） |
| `pdxe_mut_and_cn2` | 262,092 × 5 | 突变与拷贝数事件（Sample / Gene / Entrez / Category / Details） |
| `PCT raw data` | 67,445 × 8 | **肿瘤体积时间序列**：Model, Tumor Type, Treatment, Volume (mm3), body weight (g), Days Post T0, % TVol Difference, % BW Difference |
| `PCT curve metrics` | 4,758 × 11 | **每 (模型, 药) 的响应指标**：Model, Treatment, Treatment target, Treatment type, BestResponse, Day_BestResponse, BestAvgResponse, Day_BestAvgResponse, TimeToDouble, Day_Last, ResponseCategory |

`PCT curve metrics` 覆盖 281 个模型 × 63 个 treatment（single 3,479 / combo 1,279），
ResponseCategory 取值：PD 2761、SD-->PD 1043、SD 373、PR 190、CR 114、PR-->PD 103、
SD-->-->PD 81、PR-->-->PD 64、CR-->-->PD 23、CR-->PD 6。

## 关键结论：这份材料里没有 IC50，也没有剂量

论文的实验设计是 **1 × 1 × 1 PDX clinical trial（1 个 PDX × 1 个药 × 1 个剂量）**，
每个 PDX 只用单一剂量做体内筛选，没有浓度序列：

- `PCT raw data` 8 列里**没有 dose 列**；PDF 里 mg/kg 只出现在图注（MTD / CRD，如
  "Binimetinib was dosed at the MTD (30mg/kg twice daily)"），不是逐对数据
- 因此**无法从官方材料算 IC50**，也没有曲线积分意义上的 AAC
- 可用的药敏口径是生长类指标：`BestResponse` / `BestAvgResponse`（肿瘤体积变化 %）、
  `TimeToDouble`（倍增时间）、`ResponseCategory`（mRECIST）

## 与 droma 库的关系（已逐值核对）

- `PCT raw data` 就是 `Xeva_PDXE.rds` 里 `experiment[[i]]$data` 的同一份体积时间序列
  （例：X-007 / BGJ398 的 volume 202.3 / 590.3 / 796.3 / 1004.3，body.weight 21.5 / 23 / 22.7 / 23.4，
  与 RDS 完全一致）。RDS 的 `data` slot 多出的 `dose` 列 **4,706 个实验全为 NA**。
- droma 库里的 `Xeva_drug_raw` **不是 IC50**，是 `@sensitivity$model$AUC`（肿瘤生长曲线下面积），
  用 `03-PDX_data.Rmd` 的 dcast 命令复算后与库内逐值相等（max|diff| = 4.8e-12，38 × 252 全矩阵）。
- droma 库里的 `Xeva_drug`（0–0.997）是这个生长 AUC 再拿对照归一化出来的值，
  口径对不严（与 `1 − auc.treatment/auc.control` 只有约 1/4 的 cell 逐值相等）。
- `archive/v1_label_sigmoid_20261022/labels.py` 里「Xeva/LICOB/GSE280749 的 AAC 与 IC50
  相关只有 −0.84」这个说法把生长 AUC 当成了 IC50——那个 −0.84 是**生长 AUC vs 归一化 AAC** 的相关。

**因此 Xeva 的 IC50 在本仓内无解**：库里没有、外部材料也没有（实验设计决定的）。
若要换成有文献口径的标签，用本目录 `PCT_curve_metrics.csv` 的 `BestAvgResponse` /
`ResponseCategory` 替掉 droma 现在那张归一化 AUC 即可。
