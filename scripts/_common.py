# -*- coding: utf-8 -*-
"""
_common.py —— 项目共享配置与工具函数
三角褐指藻盐胁迫代谢组分析 (MetaboLights MTBLS3177, GC-MS)

所有脚本从项目根目录运行，路径用 os.path.join 相对引用：
    cd metabolomics-diatom-salinity-MTBLS3177
    python scripts/00_setup_and_load.py
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

# ---------------------------------------------------------------- 路径
ROOT      = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR  = os.path.join(ROOT, "data")
FIG_DIR   = os.path.join(ROOT, "results", "figures")
TAB_DIR   = os.path.join(ROOT, "results", "tables")
for d in (DATA_DIR, FIG_DIR, TAB_DIR):
    os.makedirs(d, exist_ok=True)

# ---------------------------------------------------------------- 数据集常量
ACCESSION   = "MTBLS3177"
SPECIES     = "Phaeodactylum tricornutum"
SPECIES_TAG = "Pt"                       # MAF 样本列前缀
MAF_GCMS    = "m_MTBLS3177_GC-MS_positive__metabolite_profiling_v2_maf.tsv"
SAMPLE_FILE = "s_MTBLS3177.txt"

# 实验分组：盐度 35=正常海水(对照) vs 60=高盐胁迫
CONTROL, STRESS = "35", "60"
GROUP_LABEL = {"35": "Control(35)", "60": "HighSalt(60)"}

# MAF 固定注释列（其余为样本丰度列 + 3 个统计列）
ANNO_COLS = ['database_identifier','chemical_formula','smiles','inchi',
 'metabolite_identification','mass_to_charge','fragmentation','modifications',
 'charge','retention_time','taxid','species','database','database_version',
 'reliability','uri','search_engine','search_engine_score']
STAT_COLS = ['smallmolecule_abundance_sub','smallmolecule_abundance_stdev_sub',
 'smallmolecule_abundance_std_error_sub']

# ---------------------------------------------------------------- 绘图风格
plt.rcParams.update({
    "font.sans-serif": ["Microsoft YaHei", "DejaVu Sans"],  # 中文支持
    "axes.unicode_minus": False,
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.labelsize": 9,
    "figure.dpi": 110,
    "savefig.dpi": 300,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

# 调色板：对照=蓝绿, 高盐=橙红
PALETTE = {"35": "#2C7FB8", "60": "#E6550D",
           "Control(35)": "#2C7FB8", "HighSalt(60)": "#E6550D"}
TP_MARKERS = {"24": "o", "96": "^"}

def savefig(fig, name):
    """同时保存 .pdf 矢量 + .png 300ppi，对标 scRNA 项目风格。"""
    pdf = os.path.join(FIG_DIR, name + ".pdf")
    png = os.path.join(FIG_DIR, name + ".png")
    fig.savefig(pdf, bbox_inches="tight")
    fig.savefig(png, bbox_inches="tight", dpi=300)
    plt.close(fig)
    print(f"   [fig] {name}.pdf / .png")

def save_table(df, name, index=True):
    path = os.path.join(TAB_DIR, name + ".csv")
    df.to_csv(path, index=index, encoding="utf-8-sig")
    print(f"   [tab] {name}.csv  ({df.shape[0]}x{df.shape[1]})")
    return path

# ---------------------------------------------------------------- 数据加载
def load_sample_meta():
    """读样本表 -> 返回 {sample_name: {organism,salinity,timepoint,replicate}}"""
    s = pd.read_csv(os.path.join(DATA_DIR, SAMPLE_FILE), sep="\t", dtype=str)
    s = s.rename(columns={
        "Sample Name": "sample",
        "Characteristics[Organism]": "organism",
        "Factor Value[Salinity]": "salinity",
        "Factor Value[Timepoint]": "timepoint",
        "Factor Value[Replicate]": "replicate"})
    return s[["sample","organism","salinity","timepoint","replicate"]]

def load_pt_matrix():
    """
    读 GC-MS MAF -> 返回:
      X     : DataFrame 代谢物(行) x Pt样本(列), 数值丰度
      anno  : DataFrame 代谢物注释 (database_identifier, formula, ...)
      meta  : DataFrame Pt样本元数据 (sample, salinity, timepoint, replicate, group)
    """
    maf = pd.read_csv(os.path.join(DATA_DIR, MAF_GCMS), sep="\t", dtype=str)
    smeta = load_sample_meta().set_index("sample")
    org = smeta["organism"].to_dict()

    sample_cols = [c for c in maf.columns
                   if c not in ANNO_COLS and c not in STAT_COLS]
    pt_cols = [c for c in sample_cols if str(org.get(c, "")).startswith(SPECIES)]

    X = maf[pt_cols].apply(pd.to_numeric, errors="coerce")
    X.index = maf["metabolite_identification"].values
    X.index.name = "metabolite"

    anno = maf.loc[:, ["metabolite_identification","database_identifier",
                       "chemical_formula","mass_to_charge","retention_time"]].copy()
    anno = anno.rename(columns={"metabolite_identification":"metabolite"}).set_index("metabolite")

    meta = smeta.loc[pt_cols, ["organism","salinity","timepoint","replicate"]].copy()
    meta.index.name = "sample"
    meta["group"] = meta["salinity"].map(GROUP_LABEL)
    return X, anno, meta
