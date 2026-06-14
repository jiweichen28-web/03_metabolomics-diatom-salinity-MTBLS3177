# -*- coding: utf-8 -*-
"""
01_clean_normalize.py
对 GC-MS 与 LC-MS 各自做清洗与标准化, 并出 QC 图。
流程: 删全空代谢物 -> 半最小值填补 -> 总量(TIC)归一化 -> log2 变换。

输出 (每个平台一套):
  results/tables/01_<平台>_clean_log2.csv      下游主入口
  results/figures/01_<平台>_QC_missingness.*
  results/figures/01_<平台>_QC_total_intensity.*
  results/figures/01_<平台>_QC_boxplot.*
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from _common import (load_platform, save_table, savefig, PALETTE, GROUP_LABEL,
                     PLATFORMS, CONTROL, STRESS)

def half_min_impute(X):
    Xf = X.copy()
    for m in Xf.index:
        row = Xf.loc[m]
        if row.isna().any() and row.notna().any():
            Xf.loc[m] = row.fillna(row.min(skipna=True) / 2.0)
    return Xf

def process(plat):
    print(f"--- 处理平台: {plat} ---")
    X, anno, meta = load_platform(plat)
    n0 = X.shape[0]
    X = X.loc[~X.isna().all(axis=1)]
    print(f"   删除全空代谢物: {n0} -> {X.shape[0]}")

    # QC1: 缺失概览
    miss = X.isna().sum(axis=1).sort_values(ascending=False)
    fig, ax = plt.subplots(figsize=(6, 3.2))
    ax.bar(range(len(miss)), miss.values, color="#7570B3")
    ax.set_xlabel("代谢物 (按缺失数排序)"); ax.set_ylabel("缺失样本数")
    ax.set_title(f"{plat} 缺失值概览 ({X.shape[0]} 代谢物 x {X.shape[1]} 样本)")
    savefig(fig, f"01_{plat}_QC_missingness")

    Xi = half_min_impute(X)
    print(f"   半最小值填补完成, 剩余缺失: {int(Xi.isna().sum().sum())}")

    # 总量归一化
    col_tot = Xi.sum(axis=0)
    Xn = Xi.mul(col_tot.median() / col_tot, axis=1)

    # QC2: 各样本总丰度
    colors = [PALETTE[meta.loc[c,"salinity"]] for c in col_tot.index]
    fig, ax = plt.subplots(figsize=(7, 3.2))
    ax.bar(range(len(col_tot)), col_tot.values, color=colors)
    ax.set_xticks(range(len(col_tot))); ax.set_xticklabels(col_tot.index, rotation=90, fontsize=6)
    ax.set_ylabel("总丰度 (归一化前)"); ax.set_title(f"{plat} 各样本总离子丰度")
    ax.legend(handles=[Patch(color=PALETTE[CONTROL], label=GROUP_LABEL[CONTROL]),
                       Patch(color=PALETTE[STRESS], label=GROUP_LABEL[STRESS])],
              fontsize=7, frameon=False)
    savefig(fig, f"01_{plat}_QC_total_intensity")

    Xlog = np.log2(Xn + 1)

    # QC3: 归一化前后箱线图
    fig, axes = plt.subplots(2, 1, figsize=(7.5, 6), sharex=True)
    for ax, mat, title in [(axes[0], np.log2(Xi+1), "归一化前 (log2)"),
                            (axes[1], Xlog, "归一化+log2 后")]:
        bp = ax.boxplot([mat[c].values for c in mat.columns], patch_artist=True,
                        showfliers=False, widths=0.6)
        for patch, c in zip(bp['boxes'], mat.columns):
            patch.set_facecolor(PALETTE[meta.loc[c,"salinity"]]); patch.set_alpha(0.7)
        ax.set_ylabel("log2 丰度"); ax.set_title(f"{plat} {title}")
    axes[1].set_xticks(range(1, len(Xlog.columns)+1))
    axes[1].set_xticklabels(Xlog.columns, rotation=90, fontsize=6)
    savefig(fig, f"01_{plat}_QC_boxplot")

    save_table(Xlog, f"01_{plat}_clean_log2")
    print(f"   {plat} 完成 -> 01_{plat}_clean_log2.csv ({Xlog.shape[0]}代谢物)\n")
    return Xlog

def main():
    print("=== 01 数据清洗与标准化 (双平台) ===")
    for plat in PLATFORMS:
        process(plat)
    print("01 完成。")

if __name__ == "__main__":
    main()
