# -*- coding: utf-8 -*-
"""
02_pca_plsda.py
多元统计：无监督 PCA + 有监督 PLS-DA，看高盐 vs 对照能否在代谢谱上分开。

  - PCA: 样本在主成分空间的天然聚集 (颜色=盐度, 形状=时间点)
  - PLS-DA: 以盐度为响应的判别分析 + 留一交叉验证(LOO)评估 + VIP 值
            (VIP>1 的代谢物在 03 中作为重要变量之一)

输出:
  results/figures/02_PCA_scores.*        PCA 得分图
  results/figures/02_PCA_scree.*         方差解释比
  results/figures/02_PLSDA_scores.*      PLS-DA 得分图 (含 LOO 准确率)
  results/tables/02_PLSDA_VIP.csv        各代谢物 VIP 值
  results/tables/02_PCA_scores.csv       PCA 坐标
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.cross_decomposition import PLSRegression
from sklearn.model_selection import LeaveOneOut
from _common import (save_table, savefig, PALETTE, TP_MARKERS, GROUP_LABEL,
                     TAB_DIR, CONTROL, STRESS)
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

def load_clean():
    X = pd.read_csv(os.path.join(TAB_DIR, "01_pt_clean_log2.csv"), index_col=0)
    meta = pd.read_csv(os.path.join(TAB_DIR, "00_sample_metadata.csv"), index_col=0, dtype=str)
    meta = meta.loc[X.columns]
    return X, meta

def vip_scores(pls, X, n_comp):
    """计算 PLS-DA 的 VIP (Variable Importance in Projection)。"""
    t = pls.x_scores_          # (n, A)
    w = pls.x_weights_         # (p, A)
    q = pls.y_loadings_        # (1, A)
    p_feat = w.shape[0]
    ssy = np.sum((t**2) * (q[0]**2), axis=0)   # 每个成分解释的 Y 方差
    total = np.sum(ssy)
    vips = np.zeros(p_feat)
    for i in range(p_feat):
        weight = np.array([(w[i, a] / np.linalg.norm(w[:, a]))**2 for a in range(n_comp)])
        vips[i] = np.sqrt(p_feat * np.sum(ssy * weight) / total)
    return vips

def main():
    print("=== 02 PCA / PLS-DA ===")
    X, meta = load_clean()
    # 样本 x 代谢物, 标准化(自动标度)
    Xs = StandardScaler().fit_transform(X.T.values)
    samples = X.columns
    sal = meta["salinity"].values
    tp = meta["timepoint"].values

    # ---------- PCA ----------
    pca = PCA(n_components=5).fit(Xs)
    scores = pca.transform(Xs)
    ev = pca.explained_variance_ratio_ * 100

    fig, ax = plt.subplots(figsize=(5.2, 4.4))
    for g in (CONTROL, STRESS):
        for t in ("24", "96"):
            m = (sal == g) & (tp == t)
            ax.scatter(scores[m,0], scores[m,1], c=PALETTE[g], marker=TP_MARKERS[t],
                       s=55, edgecolor="k", linewidth=0.4, alpha=0.85)
    ax.set_xlabel(f"PC1 ({ev[0]:.1f}%)"); ax.set_ylabel(f"PC2 ({ev[1]:.1f}%)")
    ax.set_title("PCA 得分图 — 三角褐指藻盐胁迫代谢谱")
    ax.axhline(0, color="grey", lw=0.5, ls="--"); ax.axvline(0, color="grey", lw=0.5, ls="--")
    leg1 = [Patch(color=PALETTE[g], label=GROUP_LABEL[g]) for g in (CONTROL, STRESS)]
    leg2 = [Line2D([0],[0], marker=TP_MARKERS[t], color='w', markerfacecolor='grey',
                   markeredgecolor='k', markersize=8, label=f"{t}h") for t in ("24","96")]
    ax.legend(handles=leg1+leg2, fontsize=7, frameon=False, loc="best")
    savefig(fig, "02_PCA_scores")

    # Scree
    fig, ax = plt.subplots(figsize=(4.2, 3.2))
    ax.bar(range(1, len(ev)+1), ev, color="#41B6C4")
    ax.plot(range(1, len(ev)+1), np.cumsum(ev), "-o", color="#E6550D", ms=4, label="累计")
    ax.set_xlabel("主成分"); ax.set_ylabel("方差解释 (%)"); ax.set_title("PCA Scree")
    ax.legend(fontsize=7, frameon=False)
    savefig(fig, "02_PCA_scree")

    sc_df = pd.DataFrame(scores[:, :3], index=samples, columns=["PC1","PC2","PC3"])
    sc_df["salinity"] = sal; sc_df["timepoint"] = tp
    save_table(sc_df, "02_PCA_scores")

    # ---------- PLS-DA ----------
    y = (sal == STRESS).astype(float)          # 高盐=1, 对照=0
    n_comp = 2
    pls = PLSRegression(n_components=n_comp).fit(Xs, y)
    t_sc = pls.x_scores_

    # LOO 交叉验证准确率
    loo = LeaveOneOut(); correct = 0
    for tr, te in loo.split(Xs):
        p = PLSRegression(n_components=n_comp).fit(Xs[tr], y[tr])
        pred = float(np.ravel(p.predict(Xs[te]))[0] > 0.5)
        correct += int(pred == y[te][0])
    acc = correct / len(y) * 100

    fig, ax = plt.subplots(figsize=(5.2, 4.4))
    for g in (CONTROL, STRESS):
        for t in ("24","96"):
            m = (sal==g) & (tp==t)
            ax.scatter(t_sc[m,0], t_sc[m,1], c=PALETTE[g], marker=TP_MARKERS[t],
                       s=55, edgecolor="k", linewidth=0.4, alpha=0.85)
    ax.set_xlabel("PLS 成分 1"); ax.set_ylabel("PLS 成分 2")
    ax.set_title(f"PLS-DA 得分图 (LOO 准确率 {acc:.0f}%)")
    ax.axhline(0, color="grey", lw=0.5, ls="--"); ax.axvline(0, color="grey", lw=0.5, ls="--")
    ax.legend(handles=leg1+leg2, fontsize=7, frameon=False, loc="best")
    savefig(fig, "02_PLSDA_scores")

    vip = vip_scores(pls, Xs, n_comp)
    vip_df = pd.DataFrame({"VIP": vip}, index=X.index).sort_values("VIP", ascending=False)
    save_table(vip_df, "02_PLSDA_VIP")
    print(f"PLS-DA LOO 交叉验证准确率: {acc:.1f}%")
    print(f"VIP>1 的代谢物数: {(vip_df['VIP']>1).sum()}")
    print("Top5 VIP:", list(vip_df.head().index))
    print("\n02 完成。")

if __name__ == "__main__":
    main()
