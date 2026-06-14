# -*- coding: utf-8 -*-
"""
01_clean_normalize.py
数据清洗与标准化，并出 QC 图。代谢组标准预处理流程:
  1. 删除全空代谢物
  2. 缺失值填充 (每个代谢物用其非空最小值的 1/2, 即"半最小值"法)
  3. 总离子流(TIC/总丰度)归一化 —— 校正样本间上样量差异
  4. log2 变换 —— 压缩动态范围、近似正态
  5. (导出) Pareto 标度化版本供 PCA/PLS-DA 使用

输出:
  results/tables/01_pt_clean_log2.csv         清洗+归一化+log2 矩阵 (下游主入口)
  results/figures/01_QC_missingness.*         缺失值概览
  results/figures/01_QC_boxplot_before_after.* 归一化前后样本分布箱线图
  results/figures/01_QC_total_intensity.*      各样本总丰度
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from _common import (load_pt_matrix, save_table, savefig, PALETTE, GROUP_LABEL)

def half_min_impute(X):
    """每个代谢物(行)的缺失值用该行非空最小值的一半填充。"""
    Xf = X.copy()
    for m in Xf.index:
        row = Xf.loc[m]
        if row.isna().any() and row.notna().any():
            Xf.loc[m] = row.fillna(row.min(skipna=True) / 2.0)
    return Xf

def main():
    print("=== 01 数据清洗与标准化 ===")
    X, anno, meta = load_pt_matrix()
    n0 = X.shape[0]

    # 1. 删除全空代谢物
    X = X.loc[~X.isna().all(axis=1)]
    print(f"删除全空代谢物: {n0} -> {X.shape[0]}")

    # QC 图1: 缺失值概览
    miss = X.isna().sum(axis=1).sort_values(ascending=False)
    fig, ax = plt.subplots(figsize=(6, 3.2))
    ax.bar(range(len(miss)), miss.values, color="#7570B3")
    ax.set_xlabel("代谢物 (按缺失数排序)"); ax.set_ylabel("缺失样本数")
    ax.set_title(f"缺失值概览 (共 {X.shape[0]} 代谢物 x {X.shape[1]} 样本)")
    savefig(fig, "01_QC_missingness")

    # 2. 半最小值填充
    Xi = half_min_impute(X)
    print(f"缺失值填充(半最小值法)完成, 剩余缺失: {int(Xi.isna().sum().sum())}")

    # 3. 总丰度归一化 (按样本列缩放到统一中位数总量)
    col_tot = Xi.sum(axis=0)
    scale = col_tot.median() / col_tot
    Xn = Xi.mul(scale, axis=1)

    # QC 图2: 各样本总丰度 (归一化前)
    groups = meta.loc[Xn.columns, "salinity"]
    colors = [PALETTE[g] for g in groups]
    fig, ax = plt.subplots(figsize=(7, 3.2))
    ax.bar(range(len(col_tot)), col_tot.values, color=colors)
    ax.set_xticks(range(len(col_tot))); ax.set_xticklabels(col_tot.index, rotation=90, fontsize=6)
    ax.set_ylabel("总丰度 (归一化前)"); ax.set_title("各样本总离子丰度")
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=PALETTE['35'], label=GROUP_LABEL['35']),
                       Patch(color=PALETTE['60'], label=GROUP_LABEL['60'])],
              fontsize=7, frameon=False)
    savefig(fig, "01_QC_total_intensity")

    # 4. log2 变换
    Xlog = np.log2(Xn + 1)

    # QC 图3: 归一化前后箱线图对比
    fig, axes = plt.subplots(2, 1, figsize=(7.5, 6), sharex=True)
    for ax, mat, title in [(axes[0], np.log2(Xi + 1), "归一化前 (log2)"),
                            (axes[1], Xlog, "归一化+log2 后")]:
        bp = ax.boxplot([mat[c].values for c in mat.columns], patch_artist=True,
                        showfliers=False, widths=0.6)
        for patch, c in zip(bp['boxes'], mat.columns):
            patch.set_facecolor(PALETTE[meta.loc[c, "salinity"]]); patch.set_alpha(0.7)
        ax.set_ylabel("log2 丰度"); ax.set_title(title)
    axes[1].set_xticks(range(1, len(Xlog.columns)+1))
    axes[1].set_xticklabels(Xlog.columns, rotation=90, fontsize=6)
    savefig(fig, "01_QC_boxplot_before_after")

    # 落盘下游主入口
    save_table(Xlog, "01_pt_clean_log2")
    print("\n01 完成。下游分析入口: 01_pt_clean_log2.csv")

if __name__ == "__main__":
    main()
