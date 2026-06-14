# 三角褐指藻盐胁迫代谢组分析（高盐 vs 对照）

GC-MS + LC-MS 代谢组，比较三角褐指藻（*Phaeodactylum tricornutum*）高盐（盐度 60）与正常海水（盐度 35）下的代谢差异，纳入时间点（24h/96h）作因子。数据来自 MetaboLights MTBLS3177，本项目为其三角褐指藻子集的再分析。同一套分析用 Python 和 R 各实现一遍。

标签：`metabolomics` `GC-MS` `LC-MS` `PLS-DA` `双因素ANOVA` `Python` `R`

## 数据来源

| 字段 | 内容 |
|------|------|
| 数据库 | MetaboLights [MTBLS3177](https://www.ebi.ac.uk/metabolights/MTBLS3177) |
| 物种 | *Phaeodactylum tricornutum* |
| 平台 | GC-MS（正离子）+ LC-MS（HILIC）|
| 分组 | 盐度 35（对照）vs 60（高盐）|
| 设计 | 2 盐度 × 2 时间点（24h/96h）× 5 重复 = 20 样本/平台 |

清洗后 GC-MS 33 个、LC-MS 12 个已鉴定代谢物。

## 目录结构

```
03_metabolomics-diatom-salinity-MTBLS3177/
├── data/                 # MetaboLights 原始 MAF + 元数据
├── scripts/
│   ├── python/           # _common.py + 00–04 + run_all.py
│   └── r/                # _common.R  + 00–04 + run_all.R
├── results/
│   ├── figures/ tables/      # Python：每图 PDF+PNG(300ppi) + CSV
│   └── figures_r/ tables_r/  # R：多页 cairo_pdf + CSV
└── README.md  LICENSE  .gitignore
```

## 分析脚本（00–04，两套语言一致）

```
00  双平台加载，抽取三角褐指藻子集，构建丰度矩阵
01  删全空 → 半最小值填补 → 总量归一化 → log2 → QC 图
02  PCA + PLS-DA（LOO 交叉验证 + VIP），颜色=盐度，形状=时间点
03  差异代谢物（log2FC + Welch t + BH-FDR）+ 双因素 ANOVA + 分时间点对比
04  代谢物类别富集（GC+LC 合并）+ 渗透保护物质专题
```

运行（推荐从项目根目录）：

```bash
python scripts/python/run_all.py   # Python 版
Rscript scripts/r/run_all.R        # R 版
```

脚本均用相对路径，R 脚本会自动定位项目根，从任意目录运行均可。R 版未用 ropls/mixOmics，PLS-DA 为 NIPALS 手写实现。

## 主要结果

- PCA 上样本主要按时间点分开，盐度为次级结构；PLS-DA 两平台均能区分高盐/对照（LOO 100%）。
- 差异代谢物：GC-MS 6 个（5 升 1 降），LC-MS 4 个（全升）。柠檬酸是唯一显著下调。
- 双因素 ANOVA（FDR<0.05）：GC-MS 盐度/时间/交互 = 14/18/10，LC-MS = 9/7/6。约三分之一代谢物有显著盐度×时间交互。
- 高盐下糖类、氨基酸、渗透保护物质整体上调，有机酸下调。ectoine、甘氨酸甜菜碱、脯氨酸、DMSP 及多种糖显著累积，符合渗透调节机制。

Python 与 R 两套实现的统计量一致（PLS-DA 准确率、显著数、ANOVA 计数、富集 p 值）。

## 环境

```
Python 3.10+：pandas, numpy, scipy, scikit-learn, statsmodels, matplotlib
R 4.2+：ggplot2, dplyr, tidyr, pheatmap, ggrepel
```

R 的 cairo_pdf 输出中文需指定 `family="SimHei"`，已内置于 `theme_pub_bw()`。

## 数据来源

> MetaboLights MTBLS3177 — *Metabolic adaptation of diatoms to hypersalinity*.
> https://www.ebi.ac.uk/metabolights/MTBLS3177
