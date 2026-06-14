# -*- coding: utf-8 -*-
"""
03_diff_metabolites.py
差异代谢物 + 双因素分析(纳入时间点)。对 GC-MS 与 LC-MS 各做:

  (1) 主对比: 高盐(60) vs 对照(35), 合并两时间点
      log2FC + Welch t 检验 + BH-FDR, 合并 VIP -> 火山图/热图/箱线图
  (2) 双因素 ANOVA: 每个代谢物 ~ 盐度 + 时间点 + 盐度:时间点(交互)
      看哪些代谢物的盐度效应依赖时间点
  (3) 分时间点对比: 24h 与 96h 各自做 高盐 vs 对照, 对比 log2FC 一致性

输出 (每平台):
  results/tables/03_<平台>_diff_main.csv         主对比统计表
  results/tables/03_<平台>_anova_2way.csv        双因素 ANOVA p 值表
  results/tables/03_<平台>_diff_byTime.csv       分时间点 log2FC/FDR
  results/figures/03_<平台>_volcano.*
  results/figures/03_<平台>_heatmap.*
  results/figures/03_<平台>_byTime_scatter.*     24h vs 96h 的 log2FC 散点
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from scipy import stats
import statsmodels.api as sm
from statsmodels.formula.api import ols
from _common import (save_table, savefig, PALETTE, GROUP_LABEL, TAB_DIR,
                     PLATFORMS, CONTROL, STRESS, TIMEPOINTS, TP_LABEL)

FC_THR = np.log2(1.5); FDR_THR = 0.05

def bh_fdr(p):
    p = np.asarray(p); n = len(p); order = np.argsort(p)
    ranked = np.empty(n); cummin = 1.0
    for i in range(n-1,-1,-1):
        idx = order[i]; cummin = min(cummin, p[idx]*n/(i+1)); ranked[idx] = min(cummin,1.0)
    return ranked

def load_clean(plat):
    X = pd.read_csv(os.path.join(TAB_DIR, f"01_{plat}_clean_log2.csv"), index_col=0)
    meta = pd.read_csv(os.path.join(TAB_DIR, "00_sample_metadata.csv"), index_col=0, dtype=str)
    return X, meta.loc[X.columns]

def diff_test(X, cols_a, cols_b):
    """a=高盐, b=对照; 返回 log2FC(a-b), p"""
    rows=[]
    for m in X.index:
        a = X.loc[m, cols_a].values.astype(float); b = X.loc[m, cols_b].values.astype(float)
        log2fc = a.mean()-b.mean()
        t,p = stats.ttest_ind(a,b,equal_var=False)
        rows.append((m, log2fc, p))
    return pd.DataFrame(rows, columns=["metabolite","log2FC","pvalue"]).set_index("metabolite")

def process(plat):
    print(f"--- 平台: {plat} ---")
    X, meta = load_clean(plat)
    ctrl = meta.index[meta["salinity"]==CONTROL]; strs = meta.index[meta["salinity"]==STRESS]

    # (1) 主对比
    res = diff_test(X, strs, ctrl)
    res["FDR"] = bh_fdr(res["pvalue"].values)
    vip_path = os.path.join(TAB_DIR, f"02_{plat}_PLSDA_VIP.csv")
    if os.path.exists(vip_path):
        res = res.join(pd.read_csv(vip_path, index_col=0))
    res["significant"] = (res["FDR"]<FDR_THR) & (res["log2FC"].abs()>=FC_THR)
    res["direction"] = np.where(res["significant"], np.where(res["log2FC"]>0,"up(高盐↑)","down(高盐↓)"), "ns")
    res = res.sort_values("FDR")
    save_table(res, f"03_{plat}_diff_main")
    n_up=((res.significant)&(res.log2FC>0)).sum(); n_dn=((res.significant)&(res.log2FC<0)).sum()
    print(f"   主对比显著: {res.significant.sum()} (↑{n_up} ↓{n_dn})")

    # 火山图
    fig, ax = plt.subplots(figsize=(5.4,4.6))
    col = np.where(res.significant&(res.log2FC>0), PALETTE[STRESS],
          np.where(res.significant&(res.log2FC<0), PALETTE[CONTROL], "#BDBDBD"))
    ax.scatter(res.log2FC, -np.log10(res.pvalue), c=col, s=40, edgecolor="k", linewidth=.3, alpha=.85)
    ax.axvline(FC_THR,ls="--",c="grey",lw=.6); ax.axvline(-FC_THR,ls="--",c="grey",lw=.6)
    if res.significant.any():
        ax.axhline(-np.log10(res.loc[res.significant,"pvalue"].max()),ls="--",c="grey",lw=.6)
    for m,r in res[res.significant].iterrows():
        ax.annotate(m,(r.log2FC,-np.log10(r.pvalue)),fontsize=6,xytext=(3,3),textcoords="offset points")
    ax.set_xlabel("log2 FC (高盐/对照)"); ax.set_ylabel("-log10 P")
    ax.set_title(f"{plat} 火山图 — 高盐 vs 对照 (↑{n_up} ↓{n_dn})")
    savefig(fig, f"03_{plat}_volcano")

    # 热图(显著代谢物)
    sig = res.index[res.significant]
    if len(sig)>=2:
        sub = X.loc[sig]; z = sub.sub(sub.mean(axis=1),axis=0).div(sub.std(axis=1),axis=0)
        order = meta.sort_values(["salinity","timepoint"]).index; z=z[order]
        fig, ax = plt.subplots(figsize=(8.5, max(3,0.32*len(sig))))
        im = ax.imshow(z.values, aspect="auto", cmap="RdBu_r", vmin=-2, vmax=2)
        ax.set_yticks(range(len(sig))); ax.set_yticklabels(sig, fontsize=7)
        ax.set_xticks(range(len(order))); ax.set_xticklabels(order, rotation=90, fontsize=5)
        for i,c in enumerate(order):
            ax.add_patch(plt.Rectangle((i-0.5,-1.2),1,0.8,color=PALETTE[meta.loc[c,"salinity"]],clip_on=False))
        ax.set_title(f"{plat} 显著差异代谢物热图 (z-score)")
        fig.colorbar(im, ax=ax, shrink=0.5, label="z-score")
        ax.legend(handles=[Patch(color=PALETTE[CONTROL],label=GROUP_LABEL[CONTROL]),
                           Patch(color=PALETTE[STRESS],label=GROUP_LABEL[STRESS])],
                  fontsize=7, frameon=False, ncol=2, loc="lower center", bbox_to_anchor=(0.5,1.04))
        savefig(fig, f"03_{plat}_heatmap")

    # (2) 双因素 ANOVA
    rows=[]
    long = X.T.join(meta[["salinity","timepoint"]])
    for m in X.index:
        d = long[[m,"salinity","timepoint"]].rename(columns={m:"y"})
        try:
            model = ols("y ~ C(salinity) + C(timepoint) + C(salinity):C(timepoint)", data=d).fit()
            aov = sm.stats.anova_lm(model, typ=2)
            rows.append((m, aov.loc["C(salinity)","PR(>F)"], aov.loc["C(timepoint)","PR(>F)"],
                         aov.loc["C(salinity):C(timepoint)","PR(>F)"]))
        except Exception:
            rows.append((m, np.nan, np.nan, np.nan))
    aov_df = pd.DataFrame(rows, columns=["metabolite","p_salinity","p_timepoint","p_interaction"]).set_index("metabolite")
    for c in ["salinity","timepoint","interaction"]:
        aov_df[f"FDR_{c}"] = bh_fdr(aov_df[f"p_{c}"].fillna(1).values)
    aov_df = aov_df.sort_values("p_salinity")
    save_table(aov_df, f"03_{plat}_anova_2way")
    n_sal=(aov_df.FDR_salinity<0.05).sum(); n_tp=(aov_df.FDR_timepoint<0.05).sum(); n_int=(aov_df.FDR_interaction<0.05).sum()
    print(f"   双因素ANOVA(FDR<0.05): 盐度主效应 {n_sal}, 时间主效应 {n_tp}, 交互 {n_int}")

    # (3) 分时间点对比
    by=[]
    for t in TIMEPOINTS:
        ct = meta.index[(meta.salinity==CONTROL)&(meta.timepoint==t)]
        st = meta.index[(meta.salinity==STRESS)&(meta.timepoint==t)]
        r = diff_test(X, st, ct); r["FDR"]=bh_fdr(r.pvalue.values)
        r = r.rename(columns={"log2FC":f"log2FC_{t}h","pvalue":f"p_{t}h","FDR":f"FDR_{t}h"})
        by.append(r)
    byt = pd.concat(by, axis=1)
    save_table(byt, f"03_{plat}_diff_byTime")

    # 24h vs 96h log2FC 散点
    fig, ax = plt.subplots(figsize=(4.8,4.6))
    x24, x96 = byt[f"log2FC_24h"], byt[f"log2FC_96h"]
    sig_any = (byt[f"FDR_24h"]<0.05) | (byt[f"FDR_96h"]<0.05)
    ax.scatter(x24[~sig_any], x96[~sig_any], c="#BDBDBD", s=35, edgecolor="k", linewidth=.3, alpha=.7)
    ax.scatter(x24[sig_any], x96[sig_any], c="#E6550D", s=45, edgecolor="k", linewidth=.4, alpha=.85)
    lim = np.nanmax(np.abs([x24.min(),x24.max(),x96.min(),x96.max()]))*1.1
    ax.plot([-lim,lim],[-lim,lim],ls="--",c="grey",lw=.6)
    ax.axhline(0,c="grey",lw=.4); ax.axvline(0,c="grey",lw=.4)
    for m in byt.index[sig_any]:
        ax.annotate(m,(x24[m],x96[m]),fontsize=6,xytext=(3,3),textcoords="offset points")
    ax.set_xlabel("log2FC @24h (高盐/对照)"); ax.set_ylabel("log2FC @96h (高盐/对照)")
    ax.set_title(f"{plat} 盐度效应的时间一致性")
    ax.set_xlim(-lim,lim); ax.set_ylim(-lim,lim)
    savefig(fig, f"03_{plat}_byTime_scatter")
    print()

def main():
    print("=== 03 差异代谢物 + 双因素分析 (双平台, 纳入时间点) ===")
    np.random.seed(42)
    for plat in PLATFORMS:
        process(plat)
    print("03 完成。")

if __name__ == "__main__":
    main()
