# -*- coding: utf-8 -*-
"""
_common.py —— 项目共享配置与工具函数 (Python 版)
三角褐指藻盐胁迫代谢组分析 (MetaboLights MTBLS3177, GC-MS + LC-MS)

脚本位于 scripts/python/，从项目根目录运行：
    cd 03_metabolomics-diatom-salinity-MTBLS3177
    python scripts/python/00_setup_and_load.py
或一键：
    python scripts/python/run_all.py
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ---------------------------------------------------------------- 路径
# 脚本在 scripts/python/ 下，根目录需上溯两级
ROOT      = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DATA_DIR  = os.path.join(ROOT, "data")
FIG_DIR   = os.path.join(ROOT, "results", "figures")
TAB_DIR   = os.path.join(ROOT, "results", "tables")
for d in (DATA_DIR, FIG_DIR, TAB_DIR):
    os.makedirs(d, exist_ok=True)

# ---------------------------------------------------------------- 数据集常量
ACCESSION   = "MTBLS3177"
SPECIES     = "Phaeodactylum tricornutum"
SPECIES_TAG = "Pt"
SAMPLE_FILE = "s_MTBLS3177.txt"

# 双平台 MAF 文件
MAF_FILES = {
    "GC-MS": "m_MTBLS3177_GC-MS_positive__metabolite_profiling_v2_maf.tsv",
    "LC-MS": "m_MTBLS3177_LC-MS_alternating_hilic_metabolite_profiling_v2_maf.tsv",
}
PLATFORMS = list(MAF_FILES.keys())

# 实验分组：盐度 35=正常海水(对照) vs 60=高盐胁迫；时间点 24h/96h
CONTROL, STRESS = "35", "60"
GROUP_LABEL = {"35": "对照(35)", "60": "高盐(60)"}
TIMEPOINTS = ["24", "96"]
TP_LABEL   = {"24": "24h", "96": "96h"}

# MAF 固定注释列
ANNO_COLS = ['database_identifier','chemical_formula','smiles','inchi',
 'metabolite_identification','mass_to_charge','fragmentation','modifications',
 'charge','retention_time','taxid','species','database','database_version',
 'reliability','uri','search_engine','search_engine_score']
STAT_COLS = ['smallmolecule_abundance_sub','smallmolecule_abundance_stdev_sub',
 'smallmolecule_abundance_std_error_sub']

# ---------------------------------------------------------------- 绘图风格
plt.rcParams.update({
    "font.sans-serif": ["Microsoft YaHei", "DejaVu Sans"],
    "axes.unicode_minus": False,
    "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
    "figure.dpi": 110, "savefig.dpi": 300,
    "axes.spines.top": False, "axes.spines.right": False,
})
PALETTE = {"35": "#2C7FB8", "60": "#E6550D",
           "对照(35)": "#2C7FB8", "高盐(60)": "#E6550D"}
TP_MARKERS = {"24": "o", "96": "^"}

def savefig(fig, name):
    """同时保存 .pdf 矢量 + .png 300ppi。"""
    fig.savefig(os.path.join(FIG_DIR, name + ".pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(FIG_DIR, name + ".png"), bbox_inches="tight", dpi=300)
    plt.close(fig)
    print(f"   [图] {name}.pdf / .png")

def save_table(df, name, index=True):
    path = os.path.join(TAB_DIR, name + ".csv")
    df.to_csv(path, index=index, encoding="utf-8-sig")
    print(f"   [表] {name}.csv  ({df.shape[0]}行 x {df.shape[1]}列)")
    return path

# ---------------------------------------------------------------- 数据加载
def load_sample_meta():
    """读样本表 -> sample/organism/salinity/timepoint/replicate"""
    s = pd.read_csv(os.path.join(DATA_DIR, SAMPLE_FILE), sep="\t", dtype=str)
    s = s.rename(columns={
        "Sample Name": "sample", "Characteristics[Organism]": "organism",
        "Factor Value[Salinity]": "salinity", "Factor Value[Timepoint]": "timepoint",
        "Factor Value[Replicate]": "replicate"})
    return s[["sample","organism","salinity","timepoint","replicate"]]

def _dedup_metabolites(X):
    """同名代谢物(不同加合物/RT)按行均值合并, 保证索引唯一。"""
    if X.index.duplicated().any():
        X = X.groupby(level=0).mean()
    return X

def load_platform(platform):
    """
    加载单个平台 (GC-MS / LC-MS) 的三角褐指藻数据。
    返回:
      X    : 代谢物(行) x Pt样本(列) 数值丰度 (已去重, 未删全空)
      anno : 代谢物注释
      meta : Pt 样本元数据 (含 group/tp_label)
    """
    maf = pd.read_csv(os.path.join(DATA_DIR, MAF_FILES[platform]), sep="\t", dtype=str)
    smeta = load_sample_meta().set_index("sample")
    org = smeta["organism"].to_dict()

    sample_cols = [c for c in maf.columns if c not in ANNO_COLS and c not in STAT_COLS]
    pt_cols = [c for c in sample_cols if str(org.get(c, "")).startswith(SPECIES)]

    X = maf[pt_cols].apply(pd.to_numeric, errors="coerce")
    X.index = maf["metabolite_identification"].values
    X.index.name = "metabolite"
    X = _dedup_metabolites(X)

    anno = (maf.loc[:, ["metabolite_identification","database_identifier",
                        "chemical_formula","mass_to_charge","retention_time"]]
            .rename(columns={"metabolite_identification":"metabolite"})
            .drop_duplicates("metabolite").set_index("metabolite"))

    meta = smeta.loc[pt_cols, ["organism","salinity","timepoint","replicate"]].copy()
    meta.index.name = "sample"
    meta["group"] = meta["salinity"].map(GROUP_LABEL)
    meta["tp_label"] = meta["timepoint"].map(TP_LABEL)
    return X, anno, meta
