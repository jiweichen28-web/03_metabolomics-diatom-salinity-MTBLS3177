# -*- coding: utf-8 -*-
"""
03_diff_metabolites.py
差异代谢物分析: 高盐(60) vs 对照(35)。

统计:
  - 每个代谢物在两组的 log2 均值差 -> log2FC
  - 独立样本 t 检验 -> p 值 -> BH(FDR) 校正
  - 合并 02 的 VIP 值
判定显著: |log2FC| >= log2(1.5) 且 FDR < 0.05  (VIP>1 作为辅助标注)

输出:
  results/tables/03_diff_metabolites.csv    全部代谢物统计表 (含显著性标记)
  results/figures/03_volcano.*              火山图
  results/figures/03_heatmap.*              显著代谢物 z-score 热图
  results/figures/03_top_boxplots.*         Top 显著代谢物分组箱线图
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats
from _common import (save_table, savefig, PALETTE, GROUP_LABEL, TAB_DIR,
                     CONTROL, STRESS)

FC_THR = np.log2(1.5)      # 1.5 倍变化
FDR_THR = 0.05

def bh_fdr(p):
    p = np.asarray(p); n = len(p); order = np.argsort(p)
    ranked = np.empty(n); cummin = 1.0
    for i in range(n-1, -1, -1):
        idx = order[i]; val = p[idx] * n / (i+1)
        cummin = min(cummin, val); ranked[idx] = min(cummin, 1.0)
    return ranked

def main():
    print(f"=== 03 差异代谢物: {GROUP_LABEL[STRESS]} vs {GROUP_LABEL[CONTROL]} ===")
    X = pd.read_csv(os.path.join(TAB_DIR, "01_pt_clean_log2.csv"), index_col=0)
    meta = pd.read_csv(os.path.join(TAB_DIR, "00_sample_metadata.csv"), index_col=0, dtype=str)
    meta = meta.loc[X.columns]
    ctrl = meta.index[meta["salinity"]==CONTROL]
    strs = meta.index[meta["salinity"]==STRESS]
    print(f"对照 n={len(ctrl)}, 高盐 n={len(strs)}")

    rows = []
    for m in X.index:
        a = X.loc[m, strs].values.astype(float)   # 高盐
        b = X.loc[m, ctrl].values.astype(float)   # 对照
        log2fc = a.mean() - b.mean()              # 已是 log2 空间
        t, p = stats.ttest_ind(a, b, equal_var=False)
        rows.append((m, log2fc, t, p, a.mean(), b.mean()))
    res = pd.DataFrame(rows, columns=["metabolite","log2FC","t","pvalue","mean_stress","mean_ctrl"]).set_index("metabolite")
    res["FDR"] = bh_fdr(res["pvalue"].values)

    # 合并 VIP
    vip_path = os.path.join(TAB_DIR, "02_PLSDA_VIP.csv")
    if os.path.exists(vip_path):
        vip = pd.read_csv(vip_path, index_col=0)
        res = res.join(vip)

    # 显著性判定
    res["significant"] = (res["FDR"] < FDR_THR) & (res["log2FC"].abs() >= FC_THR)
    res["direction"] = np.where(res["log2FC"]>0, "up(高盐↑)", "down(高盐↓)")
    res.loc[~res["significant"], "direction"] = "ns"
    res = res.sort_values("FDR")
    save_table(res, "03_diff_metabolites")

    n_up = ((res["significant"]) & (res["log2FC"]>0)).sum()
    n_dn = ((res["significant"]) & (res["log2FC"]<0)).sum()
    print(f"显著差异代谢物: {res['significant'].sum()} (上调 {n_up}, 下调 {n_dn})")

    # ---------- 火山图 ----------
    fig, ax = plt.subplots(figsize=(5.4, 4.6))
    neglogp = -np.log10(res["pvalue"])
    col = np.where(res["significant"] & (res["log2FC"]>0), PALETTE[STRESS],
          np.where(res["significant"] & (res["log2FC"]<0), PALETTE[CONTROL], "#BDBDBD"))
    ax.scatter(res["log2FC"], neglogp, c=col, s=40, edgecolor="k", linewidth=0.3, alpha=0.85)
    ax.axvline(FC_THR, ls="--", c="grey", lw=0.6); ax.axvline(-FC_THR, ls="--", c="grey", lw=0.6)
    # FDR<0.05 对应的 p 阈值参考线
    if res["significant"].any():
        pthr = res.loc[res["significant"], "pvalue"].max()
        ax.axhline(-np.log10(pthr), ls="--", c="grey", lw=0.6)
    # 标注显著点
    for m, r in res[res["significant"]].iterrows():
        ax.annotate(m, (r["log2FC"], -np.log10(r["pvalue"])), fontsize=6,
                    xytext=(3,3), textcoords="offset points")
    ax.set_xlabel("log2 FC (高盐 / 对照)"); ax.set_ylabel("-log10 P")
    ax.set_title(f"火山图 — 高盐 vs 对照 (↑{n_up} ↓{n_dn})")
    savefig(fig, "03_volcano")

    # ---------- 热图 (显著代谢物 z-score) ----------
    sig = res.index[res["significant"]]
    if len(sig) >= 2:
        sub = X.loc[sig]
        z = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1), axis=0)
        # 列按盐度排序
        order = meta.sort_values(["salinity","timepoint"]).index
        z = z[order]
        fig, ax = plt.subplots(figsize=(8.5, max(3, 0.32*len(sig))))
        im = ax.imshow(z.values, aspect="auto", cmap="RdBu_r", vmin=-2, vmax=2)
        ax.set_yticks(range(len(sig))); ax.set_yticklabels(sig, fontsize=7)
        ax.set_xticks(range(len(order))); ax.set_xticklabels(order, rotation=90, fontsize=5)
        # 顶部分组色条
        for i, c in enumerate(order):
            ax.add_patch(plt.Rectangle((i-0.5, -1.2), 1, 0.8,
                         color=PALETTE[meta.loc[c,"salinity"]], clip_on=False))
        ax.set_title("显著差异代谢物热图 (z-score)")
        fig.colorbar(im, ax=ax, shrink=0.5, label="z-score")
        # 分组图例
        from matplotlib.patches import Patch as _Patch
        ax.legend(handles=[_Patch(color=PALETTE[CONTROL], label=GROUP_LABEL[CONTROL]),
                           _Patch(color=PALETTE[STRESS], label=GROUP_LABEL[STRESS])],
                  fontsize=7, frameon=False, ncol=2,
                  loc="lower center", bbox_to_anchor=(0.5, 1.04))
        savefig(fig, "03_heatmap")

    # ---------- Top 箱线图 ----------
    top = res.index[:min(6, res["significant"].sum() or 6)]
    if len(top) > 0:
        ncol = 3; nrow = int(np.ceil(len(top)/ncol))
        fig, axes = plt.subplots(nrow, ncol, figsize=(3*ncol, 2.6*nrow))
        axes = np.atleast_1d(axes).ravel()
        for i, m in enumerate(top):
            ax = axes[i]
            data = [X.loc[m, meta.index[meta['salinity']==g]].values for g in (CONTROL, STRESS)]
            bp = ax.boxplot(data, patch_artist=True, widths=0.6,
                            tick_labels=[GROUP_LABEL[CONTROL], GROUP_LABEL[STRESS]])
            for patch, g in zip(bp['boxes'], (CONTROL, STRESS)):
                patch.set_facecolor(PALETTE[g]); patch.set_alpha(0.7)
            # 散点
            for j, g in enumerate((CONTROL, STRESS), 1):
                yv = X.loc[m, meta.index[meta['salinity']==g]].values
                ax.scatter(np.random.normal(j, 0.05, len(yv)), yv, s=12, c="k", alpha=0.6, zorder=3)
            fdr = res.loc[m, "FDR"]
            ax.set_title(f"{m}\nFDR={fdr:.1e}", fontsize=8)
            ax.tick_params(axis='x', labelsize=7)
            ax.set_ylabel("log2 丰度", fontsize=7)
        for k in range(len(top), len(axes)): axes[k].axis("off")
        fig.tight_layout()
        savefig(fig, "03_top_boxplots")

    print("\n03 完成。")

if __name__ == "__main__":
    np.random.seed(42)
    main()
