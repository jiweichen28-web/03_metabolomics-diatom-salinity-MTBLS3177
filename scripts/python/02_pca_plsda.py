# -*- coding: utf-8 -*-
"""
02_pca_plsda.py
对 GC-MS 与 LC-MS 各做无监督 PCA + 有监督 PLS-DA。
颜色 = 盐度(对照/高盐), 形状 = 时间点(24h圆/96h三角)。
PLS-DA 以盐度为响应, 留一交叉验证(LOO)评估, 输出 VIP。

输出 (每平台一套):
  results/figures/02_<平台>_PCA_scores.*
  results/figures/02_<平台>_PCA_scree.*
  results/figures/02_<平台>_PLSDA_scores.*
  results/tables/02_<平台>_PLSDA_VIP.csv
  results/tables/02_<平台>_PCA_scores.csv
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.cross_decomposition import PLSRegression
from sklearn.model_selection import LeaveOneOut
from _common import (save_table, savefig, PALETTE, TP_MARKERS, GROUP_LABEL,
                     TP_LABEL, TAB_DIR, PLATFORMS, CONTROL, STRESS, TIMEPOINTS)

def load_clean(plat):
    X = pd.read_csv(os.path.join(TAB_DIR, f"01_{plat}_clean_log2.csv"), index_col=0)
    meta = pd.read_csv(os.path.join(TAB_DIR, "00_sample_metadata.csv"), index_col=0, dtype=str)
    return X, meta.loc[X.columns]

def vip_scores(pls, n_comp):
    t, w, q = pls.x_scores_, pls.x_weights_, pls.y_loadings_
    p_feat = w.shape[0]
    ssy = np.sum((t**2) * (q[0]**2), axis=0); total = np.sum(ssy)
    vips = np.zeros(p_feat)
    for i in range(p_feat):
        weight = np.array([(w[i,a]/np.linalg.norm(w[:,a]))**2 for a in range(n_comp)])
        vips[i] = np.sqrt(p_feat * np.sum(ssy * weight) / total)
    return vips

def legend_handles():
    leg1 = [Patch(color=PALETTE[g], label=GROUP_LABEL[g]) for g in (CONTROL, STRESS)]
    leg2 = [Line2D([0],[0], marker=TP_MARKERS[t], color='w', markerfacecolor='grey',
            markeredgecolor='k', markersize=8, label=TP_LABEL[t]) for t in TIMEPOINTS]
    return leg1 + leg2

def scatter_groups(ax, xy, sal, tp):
    for g in (CONTROL, STRESS):
        for t in TIMEPOINTS:
            m = (sal==g) & (tp==t)
            ax.scatter(xy[m,0], xy[m,1], c=PALETTE[g], marker=TP_MARKERS[t],
                       s=55, edgecolor="k", linewidth=0.4, alpha=0.85)

def process(plat):
    print(f"--- 平台: {plat} ---")
    X, meta = load_clean(plat)
    Xs = StandardScaler().fit_transform(X.T.values)
    sal = meta["salinity"].values; tp = meta["timepoint"].values

    # PCA
    npc = min(5, Xs.shape[0]-1, Xs.shape[1])
    pca = PCA(n_components=npc).fit(Xs); scores = pca.transform(Xs)
    ev = pca.explained_variance_ratio_*100
    fig, ax = plt.subplots(figsize=(5.2,4.4))
    scatter_groups(ax, scores, sal, tp)
    ax.set_xlabel(f"PC1 ({ev[0]:.1f}%)"); ax.set_ylabel(f"PC2 ({ev[1]:.1f}%)")
    ax.set_title(f"{plat} PCA 得分图 — 颜色=盐度, 形状=时间点")
    ax.axhline(0,color="grey",lw=.5,ls="--"); ax.axvline(0,color="grey",lw=.5,ls="--")
    ax.legend(handles=legend_handles(), fontsize=7, frameon=False)
    savefig(fig, f"02_{plat}_PCA_scores")

    fig, ax = plt.subplots(figsize=(4.2,3.2))
    ax.bar(range(1,len(ev)+1), ev, color="#41B6C4")
    ax.plot(range(1,len(ev)+1), np.cumsum(ev), "-o", color="#E6550D", ms=4, label="累计")
    ax.set_xlabel("主成分"); ax.set_ylabel("方差解释 (%)"); ax.set_title(f"{plat} PCA Scree")
    ax.legend(fontsize=7, frameon=False)
    savefig(fig, f"02_{plat}_PCA_scree")

    sc_df = pd.DataFrame(scores[:,:3], index=X.columns, columns=["PC1","PC2","PC3"])
    sc_df["salinity"]=sal; sc_df["timepoint"]=tp
    save_table(sc_df, f"02_{plat}_PCA_scores")

    # PLS-DA
    y = (sal==STRESS).astype(float); n_comp=2
    pls = PLSRegression(n_components=n_comp).fit(Xs, y); t_sc = pls.x_scores_
    correct=0
    for tr,te in LeaveOneOut().split(Xs):
        p = PLSRegression(n_components=n_comp).fit(Xs[tr], y[tr])
        pred = float(np.ravel(p.predict(Xs[te]))[0] > 0.5)
        correct += int(pred==y[te][0])
    acc = correct/len(y)*100

    fig, ax = plt.subplots(figsize=(5.2,4.4))
    scatter_groups(ax, t_sc, sal, tp)
    ax.set_xlabel("PLS 成分 1"); ax.set_ylabel("PLS 成分 2")
    ax.set_title(f"{plat} PLS-DA 得分图 (LOO 准确率 {acc:.0f}%)")
    ax.axhline(0,color="grey",lw=.5,ls="--"); ax.axvline(0,color="grey",lw=.5,ls="--")
    ax.legend(handles=legend_handles(), fontsize=7, frameon=False)
    savefig(fig, f"02_{plat}_PLSDA_scores")

    vip_df = pd.DataFrame({"VIP": vip_scores(pls, n_comp)}, index=X.index).sort_values("VIP", ascending=False)
    save_table(vip_df, f"02_{plat}_PLSDA_VIP")
    print(f"   PLS-DA LOO 准确率: {acc:.1f}% | VIP>1: {(vip_df['VIP']>1).sum()} 个")
    print(f"   Top VIP: {list(vip_df.head(5).index)}\n")

def main():
    print("=== 02 PCA / PLS-DA (双平台, 含时间点) ===")
    for plat in PLATFORMS:
        process(plat)
    print("02 完成。")

if __name__ == "__main__":
    main()
