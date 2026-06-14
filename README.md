# 三角褐指藻盐胁迫代谢组分析（高盐 vs 对照）

基于 GC-MS 代谢组数据，比较三角褐指藻（*Phaeodactylum tricornutum*）在**高盐胁迫（盐度 60）**与**正常海水（盐度 35）**下的代谢谱差异，鉴定盐胁迫响应的关键代谢物与代谢物类别。数据来自已发表的 MetaboLights 公共数据集 MTBLS3177（Kuhlisch et al.，见文末），本项目为其中三角褐指藻子集的再分析。

与同目录 `scRNA-Ptricornutum-SGWT` 项目同物种、同"处理 vs 对照"范式，互为转录组层 × 代谢物层的姊妹分析。

标签：`metabolomics` `GC-MS` `Phaeodactylum tricornutum` `盐胁迫` `PCA` `PLS-DA` `Python`

## 数据来源

| 字段 | 内容 |
|------|------|
| 数据库 | EBI MetaboLights |
| 编号 | [MTBLS3177](https://www.ebi.ac.uk/metabolights/MTBLS3177) |
| 物种 | *Phaeodactylum tricornutum*（三角褐指藻）|
| 平台 | GC-MS（正离子），本项目用其代谢物丰度矩阵 MAF |
| 分组 | 盐度 35（正常海水，对照）vs 60（高盐胁迫）|
| 设计 | 2 盐度 × 2 时间点（24h/96h）× 5 生物学重复 = 20 样本 |

> 原数据集含 3 种硅藻（三角褐指藻、假微型海链藻、海洋骨条藻）和 GC-MS / LC-MS 多平台。本项目聚焦**三角褐指藻 + GC-MS** 子集。原始 MAF/元数据已纳入 `data/`（体积小），LC-MS 与其他物种可按 `00` 脚本同法扩展。

## 目录结构

```
metabolomics-diatom-salinity-MTBLS3177/
├── data/                         # MetaboLights 原始下载（元数据 + MAF 矩阵）
│   ├── s_MTBLS3177.txt                  样本表（含盐度/时间点因子）
│   ├── a_MTBLS3177_GC-MS_*.txt          assay 表（样本↔MAF 列桥梁）
│   ├── m_MTBLS3177_GC-MS_*_maf.tsv      代谢物×样本 丰度矩阵（GC-MS）
│   └── i_Investigation.txt              研究级元数据
├── scripts/                      # 编号脚本 00–04 + 共享模块
│   ├── _common.py                  路径/配置/绘图风格/数据加载
│   ├── 00_setup_and_load.py
│   ├── 01_clean_normalize.py
│   ├── 02_pca_plsda.py
│   ├── 03_diff_metabolites.py
│   ├── 04_pathway_enrichment.py
│   └── run_all.py                  一键串跑 00→04
├── results/
│   ├── figures/                  每图 .pdf（矢量）+ .png（300ppi）
│   └── tables/                   中间矩阵 + 统计结果（utf-8-sig，Excel 友好）
├── README.md  LICENSE  .gitignore
```

## 分析脚本

```
00_setup_and_load.py     读 MAF → 抽取三角褐指藻子集 → 构建丰度矩阵 + 概览
01_clean_normalize.py    删全空 → 半最小值填补 → 总量归一化 → log2 → QC 图
02_pca_plsda.py          PCA（无监督）+ PLS-DA（有监督，LOO 交叉验证 + VIP）
03_diff_metabolites.py   高盐 vs 对照：log2FC + Welch t 检验 + BH-FDR → 火山图/热图/箱线图
04_pathway_enrichment.py 代谢物类别富集（超几何）+ 各类别盐胁迫整体响应
```

从项目根目录运行（脚本内路径相对引用）：

```bash
cd metabolomics-diatom-salinity-MTBLS3177
python scripts/run_all.py            # 一键全流程
# 或逐步：
python scripts/00_setup_and_load.py
python scripts/01_clean_normalize.py
python scripts/02_pca_plsda.py
python scripts/03_diff_metabolites.py
python scripts/04_pathway_enrichment.py
```

## 主要结果

清洗后 **33 个已鉴定代谢物 × 20 样本**（原 36 个，删 3 个全空）。

**多元统计**
- **PCA（无监督）**：PC1+PC2 解释约 65% 方差，最强结构沿**时间点**分离（24h vs 96h），盐度差异在 PC2 上为次级结构。
- **PLS-DA（有监督）**：以盐度为响应可清晰判别两组，**留一交叉验证准确率 100%**，10 个代谢物 VIP>1 —— 说明盐胁迫信号真实存在，只是被时间效应在无监督层面"盖过"。

**差异代谢物（高盐 vs 对照，|log2FC|≥log2(1.5) 且 FDR<0.05）**

共 6 个显著，全部 VIP>1，单变量与多变量结论一致：

| 代谢物 | log2FC | FDR | VIP | 方向 |
|--------|--------|-----|-----|------|
| sedoheptulose（景天庚酮糖）| +2.33 | <0.001 | 2.00 | 高盐 ↑ |
| L-proline（脯氨酸）| +1.67 | 0.003 | 1.79 | 高盐 ↑ |
| mannose（甘露糖）| +1.23 | 0.001 | 1.85 | 高盐 ↑ |
| allose（阿洛糖）| +0.86 | 0.033 | 1.41 | 高盐 ↑ |
| glucose（葡萄糖）| +0.66 | 0.026 | 1.51 | 高盐 ↑ |
| citric acid（柠檬酸）| −2.27 | 0.003 | 1.80 | 高盐 ↓ |

**代谢物类别响应**
- **糖类**（平均 log2FC +0.69）和**氨基酸**（+0.39）在高盐下整体**上调**——符合盐胁迫经典的渗透保护物质（osmolyte）积累机制：可溶性糖与脯氨酸等帮助细胞维持渗透平衡。
- **有机酸**（−0.82，主要是柠檬酸下调）整体**下调**，提示 TCA 循环中间物在胁迫下被重新分配。
- 糖类是显著差异最富集的类别（4/12 显著，超几何 p≈0.11）。

> 生物学结论与原论文一致：硅藻应对高盐主要通过**氨基酸上调、糖类与肌醇合成**等渗透调节途径重塑代谢。

## 图件输出

`results/figures/`，每图含 `.pdf` + `.png`(300ppi)：

| 编号 | 内容 |
|------|------|
| 01 | QC：缺失值概览、各样本总丰度、归一化前后箱线图 |
| 02 | PCA 得分图 + Scree、PLS-DA 得分图（含 LOO 准确率）|
| 03 | 火山图、显著代谢物 z-score 热图、Top 代谢物分组箱线图 |
| 04 | 代谢物类别富集条形图、各类别平均 log2FC |

表格 `results/tables/`：清洗后矩阵、PCA 坐标、PLS-DA VIP、差异代谢物统计表、类别富集表。

## 环境与复现

```
Python ≥ 3.10（开发于 Anaconda Python 3.13）
pandas, numpy, scipy, scikit-learn, matplotlib
```

中文图注依赖系统中文字体（Windows 自带 Microsoft YaHei）。随机步骤（箱线图抖动）已设 `seed=42`。

注意事项：
- 数据预处理用**半最小值填补 + 总量归一化 + log2**，是代谢组常规流程；若改用 QC-RLSC、PQN 或 Pareto 标度，结果细节会有差异。
- PLS-DA 在小样本（n=20）下易过拟合，故配 **LOO 交叉验证**评估，不单看得分图分离度。
- 类别富集为**化学类别**层面（非 KEGG 通路）：硅藻在 KEGG 中 ID 映射不全，类别富集对仅 33 个代谢物的小panel更稳健、可解释。

## 引用

- **scikit-learn** — Pedregosa et al., *JMLR* 2011
- **PLS-DA / VIP** — Wold et al., *Chemometr. Intell. Lab. Syst.* 2001
- **MetaboLights** — Yurekten et al., *Nucleic Acids Res.* 2024

## 数据来源数据集

本项目是对以下 MetaboLights 公共数据集的再分析：

> MetaboLights **MTBLS3177** — *Metabolic adaptation of diatoms to hypersalinity*.
> 三种硅藻（*Phaeodactylum tricornutum*、*Thalassiosira pseudonana*、*Skeletonema marinoi*）在高盐条件下的非靶向代谢组。
> https://www.ebi.ac.uk/metabolights/MTBLS3177

*本项目仅作方法学演示与公共数据再分析，与原数据提交者无隶属关系。*
