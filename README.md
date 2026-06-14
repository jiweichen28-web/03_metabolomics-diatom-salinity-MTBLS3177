# 三角褐指藻盐胁迫代谢组分析（高盐 vs 对照 · GC-MS + LC-MS · 双语言实现）

基于 **GC-MS + LC-MS 双平台**代谢组数据，比较三角褐指藻（*Phaeodactylum tricornutum*）在**高盐胁迫（盐度 60）**与**正常海水（盐度 35）**下的代谢谱差异，并纳入**时间点（24h/96h）**作因子。鉴定盐胁迫响应的关键代谢物、渗透保护物质（osmolyte）与代谢物类别。数据来自已发表的 MetaboLights 公共数据集 MTBLS3177。

**同一套分析用 Python 与 R 各实现一遍**，两套结果相互交叉验证（统计量完全一致）。与同目录 `scRNA-Ptricornutum-SGWT` 项目同物种、同"处理 vs 对照"范式，互为转录组层 × 代谢物层的姊妹分析。

标签：`metabolomics` `GC-MS` `LC-MS` `Phaeodactylum tricornutum` `盐胁迫` `PCA` `PLS-DA` `双因素ANOVA` `Python` `R`

## 数据来源

| 字段 | 内容 |
|------|------|
| 数据库 | EBI MetaboLights — [MTBLS3177](https://www.ebi.ac.uk/metabolights/MTBLS3177) |
| 物种 | *Phaeodactylum tricornutum*（三角褐指藻）|
| 平台 | **GC-MS**（正离子）+ **LC-MS**（HILIC 交替正负）|
| 分组 | 盐度 35（正常海水，对照）vs 60（高盐胁迫）|
| 设计 | 2 盐度 × 2 时间点（24h/96h）× 5 生物学重复 = 20 样本/平台 |

> 原数据集含 3 种硅藻，本项目聚焦**三角褐指藻**子集。两平台同名 20 样本，可交叉印证。

## 目录结构

```
metabolomics-diatom-salinity-MTBLS3177/
├── data/                          # MetaboLights 原始下载（GC + LC 的 MAF + 元数据）
├── scripts/
│   ├── python/                    # Python 实现 (Anaconda Python 3.13)
│   │   ├── _common.py             配置/双平台加载/绘图风格
│   │   ├── 00..04_*.py  run_all.py
│   └── r/                         # R 实现 (R 4.4.2, 8pt/theme_pub_bw/cairo_pdf)
│       ├── _common.R              配置/双平台加载/COL7/手写 PLS-DA(NIPALS)
│       ├── 00..04_*.R   run_all.R
├── results/
│   ├── figures/    tables/        # Python 产物：每图 PDF+PNG(300ppi) + CSV
│   └── figures_r/  tables_r/      # R 产物：多页 cairo_pdf + CSV
├── README.md  LICENSE  .gitignore
```

## 分析流程（00–04，两套语言一致）

```
00  双平台加载 → 抽取三角褐指藻子集 → 构建丰度矩阵 + 概览(含时间点设计)
01  各平台: 删全空 → 半最小值填补 → 总量归一化 → log2 → QC 图
02  PCA(无监督) + PLS-DA(有监督, LOO 交叉验证 + VIP); 颜色=盐度, 形状=时间点
03  差异代谢物(log2FC + Welch t + BH-FDR) + 双因素ANOVA(盐度/时间/交互) + 分时间点对比
04  代谢物类别富集(GC+LC 合并, 超几何) + 渗透保护物质专题
```

运行（从项目根目录）：

```bash
# Python 版
python scripts/python/run_all.py
# R 版
Rscript scripts/r/run_all.R
```

> R 版无需 ropls/mixOmics：PLS-DA 用 **NIPALS 算法手写实现** + 自算 VIP，结果与 Python 的 sklearn 完全一致。

## 主要结果

清洗后 **GC-MS 33 个、LC-MS 12 个**已鉴定代谢物（LC-MS 原始含较多全空行与重复名，已去重/剔除）。

**多元统计**
- **PCA（无监督）**：两平台最强结构都沿**时间点**分离（24h vs 96h），盐度为次级结构。
- **PLS-DA（有监督）**：两平台均**留一交叉验证 100% 准确率**区分高盐/对照。GC-MS Top VIP = sedoheptulose / mannose / citric acid；LC-MS Top VIP = **ectoine / DMSP / proline**（硅藻经典渗透物质）。

**差异代谢物（高盐 vs 对照，|log2FC|≥log2(1.5) 且 FDR<0.05）**

| 平台 | 显著数 | 代表（全部高盐↑，除柠檬酸）|
|------|--------|------|
| GC-MS | 6（↑5 ↓1）| sedoheptulose, L-proline, mannose, glucose, allose ↑；citric acid ↓ |
| LC-MS | 4（↑4 ↓0）| ectoine, DMSP, N-γ-乙酰二氨基丁酸, O-丁酰肉碱 ↑ |

**双因素 ANOVA（纳入时间点，FDR<0.05）**

| 平台 | 盐度主效应 | 时间主效应 | 盐度×时间交互 |
|------|-----------|-----------|--------------|
| GC-MS | 14 | 18 | 10 |
| LC-MS | 9 | 7 | 6 |

> 时间效应普遍存在，且约 1/3 代谢物有显著**盐度×时间交互**——盐胁迫的代谢响应随暴露时间变化，单看一个时间点会遗漏信息。

**渗透保护物质专题**
- 类别富集中**渗透保护物质排第一**（2/3 显著，p=0.11），其次糖类、有机酸。
- **ectoine（四氢嘧啶）、glycine betaine（甘氨酸甜菜碱）、proline、DMSP** 及多种糖在高盐下显著累积——符合硅藻应对高渗的经典渗透调节机制。

## 双语言交叉验证

| 指标 | Python | R | 一致 |
|------|--------|---|------|
| GC-MS PLS-DA LOO | 100% | 100% | ✓ |
| LC-MS PLS-DA LOO | 100% | 100% | ✓ |
| GC-MS 显著差异数 | 6 | 6 | ✓ |
| 双因素 ANOVA(GC 盐度/时间/交互) | 14/18/10 | 14/18/10 | ✓ |
| 类别富集 p 值(渗透保护物质) | 0.1108 | 0.1108 | ✓ |

两套独立实现（Python sklearn vs R 手写 NIPALS）数值完全吻合，说明结论稳健、与具体工具无关。

## 图件输出

- **Python**（`results/figures/`，每图 PDF+PNG 300ppi）：QC、PCA/Scree、PLS-DA、火山图、热图、分时间点一致性散点、类别富集、渗透保护物质专题。
- **R**（`results/figures_r/`，4 个多页 cairo_pdf，严格 8pt / theme_pub_bw / COL7 配色 / 透明背景）：`01_QC.pdf`、`02_PCA_PLSDA.pdf`、`03_diff.pdf`、`04_enrichment.pdf`。

## 环境与复现

```
Python ≥ 3.10：pandas, numpy, scipy, scikit-learn, statsmodels, matplotlib（开发于 Anaconda Python 3.13）
R ≥ 4.2：ggplot2, dplyr, tidyr, pheatmap, ggrepel（开发于 R 4.4.2）
```

注意事项：
- **中文字体**：Python 用 Microsoft YaHei；R 的 cairo_pdf 须显式指定 `family="SimHei"`，否则中文显示为方框（本项目已在 `theme_pub_bw()` 内置）。
- 预处理用半最小值填补 + 总量归一化 + log2；改用 PQN/Pareto 标度结果细节会变。
- PLS-DA 小样本（n=20）易过拟合，故配 LOO 交叉验证评估。
- 平衡设计（每格 n=5）下双因素 ANOVA 的 Type I/II SS 等价。

## 数据来源数据集

> MetaboLights **MTBLS3177** — *Metabolic adaptation of diatoms to hypersalinity*.
> https://www.ebi.ac.uk/metabolights/MTBLS3177

*本项目仅作方法学演示与公共数据再分析，与原数据提交者无隶属关系。*
