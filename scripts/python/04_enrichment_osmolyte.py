# -*- coding: utf-8 -*-
"""
04_enrichment_osmolyte.py
功能富集与渗透保护物质(osmolyte)专题, 合并 GC-MS + LC-MS。

  (A) 代谢物类别富集: 合并两平台显著代谢物, 按化学类别超几何检验
  (B) 类别水平盐胁迫响应: 各类别平均 log2FC
  (C) 渗透保护物质专题: 硅藻经典 osmolyte (脯氨酸/甘氨酸甜菜碱/四氢嘧啶/DMSP/糖类)
      在高盐下的丰度变化条形图 —— 本数据集的核心生物学故事

输出:
  results/tables/04_combined_significant.csv     两平台显著代谢物合并表
  results/tables/04_class_enrichment.csv
  results/figures/04_class_enrichment.*
  results/figures/04_class_log2fc.*
  results/figures/04_osmolyte_spotlight.*
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from scipy import stats
from _common import (save_table, savefig, TAB_DIR, PALETTE, PLATFORMS, STRESS, CONTROL)

# 代谢物 -> 化学类别 (覆盖 GC + LC 全部代谢物)
CLASS_MAP = {
    # 氨基酸 & 衍生物
    "L-threonine":"氨基酸","L-lysine":"氨基酸","L-phenylalanine":"氨基酸","L-tyrosine":"氨基酸",
    "L-methionine":"氨基酸","L-homoserine":"氨基酸","serine":"氨基酸","L-ornithine":"氨基酸",
    "L-asparagine":"氨基酸","L-proline":"氨基酸","L-isoleucine":"氨基酸","L-valine":"氨基酸",
    "4-hydroxyproline":"氨基酸","5-oxoproline":"氨基酸","pipecolic acid":"氨基酸",
    "L-tryptophan":"氨基酸","L-glutamine":"氨基酸","L-leucine":"氨基酸","L-arginine":"氨基酸",
    "L-methionine-(S)-S-oxide":"氨基酸","N(omega),N(omega)-dimethyl-L-arginine":"氨基酸",
    "L-arginine, methyl ester":"氨基酸",
    # 糖类
    "glucose":"糖类","mannose":"糖类","cellobiose":"糖类","sorbose":"糖类","fructose":"糖类",
    "D-erythrose":"糖类","allose":"糖类","sedoheptulose":"糖类","turanose":"糖类",
    "xylose":"糖类","ribose":"糖类","N-acetylglucosamine":"糖类",
    # 糖醇/多元醇
    "myo-inositol":"糖醇/多元醇","scyllo-inositol":"糖醇/多元醇",
    # 有机酸
    "citric acid":"有机酸","L-threonic acid":"有机酸","pyrrole-2-carboxylic acid":"有机酸",
    "cysteinolic acid":"有机酸",
    # 渗透保护物质(专属类别, 优先于上面归类)
    "ectoine":"渗透保护物质","glycine betaine":"渗透保护物质","L-proline betaine":"渗透保护物质",
    "S,S-dimethyl-beta-propiothetin":"渗透保护物质","N-gamma-Acetyldiaminobutyrate":"渗透保护物质",
    # 酰基肉碱
    "O-butanoyl-L-carnitine":"酰基肉碱","O-propanoyl-L-carnitine":"酰基肉碱",
    "O-acetyl-L-carnitine":"酰基肉碱","O-isovalerylcarnitine":"酰基肉碱",
    # 胺/核苷/脂肪酸酯
    "putrescine":"胺类","adenosine":"核苷",
    "methyl pentadecanoate":"脂肪酸酯","Methyl palmitate":"脂肪酸酯",
}
# 渗透保护物质专题(含已知 osmolyte, 跨两平台)
OSMOLYTES = ["ectoine","glycine betaine","L-proline betaine","S,S-dimethyl-beta-propiothetin",
             "L-proline","myo-inositol","scyllo-inositol","sedoheptulose","mannose","glucose"]

def hypergeom_p(k,K,n,N):
    return stats.hypergeom.sf(k-1,N,K,n) if k>0 else 1.0

def load_main(plat):
    return pd.read_csv(os.path.join(TAB_DIR, f"03_{plat}_diff_main.csv"), index_col=0)

def main():
    print("=== 04 类别富集 + 渗透保护物质专题 (GC+LC 合并) ===")
    # 合并两平台主对比 (同名代谢物以 FDR 更小者为准)
    frames=[]
    for plat in PLATFORMS:
        d = load_main(plat)[["log2FC","pvalue","FDR","significant","direction"]].copy()
        d["platform"]=plat; frames.append(d)
    comb = pd.concat(frames)
    comb = comb.sort_values("FDR").reset_index()
    comb_uni = comb.drop_duplicates("metabolite", keep="first").set_index("metabolite")
    comb_uni["class"] = [CLASS_MAP.get(m,"其他") for m in comb_uni.index]
    save_table(comb_uni, "04_combined_significant")
    print(f"   合并去重后代谢物: {len(comb_uni)} | 显著: {comb_uni.significant.sum()}")

    # (A) 类别富集
    N=len(comb_uni); sig_set=comb_uni.index[comb_uni.significant]; n=len(sig_set)
    rows=[]
    for c,grp in comb_uni.groupby("class"):
        K=len(grp); k=grp.index.isin(sig_set).sum()
        rows.append((c,K,k,k/K if K else 0, hypergeom_p(k,K,n,N)))
    enr=pd.DataFrame(rows,columns=["class","n_total","n_sig","sig_ratio","pvalue"]).sort_values("pvalue")
    save_table(enr,"04_class_enrichment",index=False)
    print("   类别富集 Top3:", list(enr.head(3)["class"]))

    fig,ax=plt.subplots(figsize=(6,3.8)); e=enr.sort_values("sig_ratio")
    colors=["#E6550D" if p<0.1 else "#9ECAE1" for p in e.pvalue]
    ax.barh(e["class"], e.sig_ratio, color=colors, edgecolor="k", linewidth=.4)
    for i,(_,r) in enumerate(e.iterrows()):
        ax.text(r.sig_ratio+.01, i, f"{int(r.n_sig)}/{int(r.n_total)}", va="center", fontsize=7)
    ax.set_xlabel("显著差异代谢物占比"); ax.set_title("代谢物类别富集 (橙: p<0.1, GC+LC 合并)")
    savefig(fig,"04_class_enrichment")

    # (B) 类别 log2FC
    cls_fc=comb_uni.groupby("class")["log2FC"].agg(["mean","sem","count"]).sort_values("mean")
    fig,ax=plt.subplots(figsize=(6,3.8))
    colors=["#E6550D" if v>0 else "#2C7FB8" for v in cls_fc["mean"]]
    ax.barh(cls_fc.index, cls_fc["mean"], xerr=cls_fc["sem"].fillna(0), color=colors,
            edgecolor="k", linewidth=.4, error_kw=dict(lw=.8))
    ax.axvline(0,color="k",lw=.6)
    for i,(_,r) in enumerate(cls_fc.iterrows()):
        ax.text(.02 if r["mean"]<0 else -.02, i, f"n={int(r['count'])}", va="center",
                ha="left" if r["mean"]<0 else "right", fontsize=7)
    ax.set_xlabel("平均 log2FC (高盐/对照)"); ax.set_title("各代谢物类别在盐胁迫下的整体响应")
    savefig(fig,"04_class_log2fc")
    print("   类别响应(上调): ", list(cls_fc[cls_fc["mean"]>0].index))

    # (C) 渗透保护物质专题
    osmo = comb_uni.loc[comb_uni.index.isin(OSMOLYTES)].sort_values("log2FC")
    if len(osmo):
        fig,ax=plt.subplots(figsize=(7.2, max(3,0.45*len(osmo))))
        colors=[PALETTE[STRESS] if v>0 else PALETTE[CONTROL] for v in osmo["log2FC"]]
        bars=ax.barh(range(len(osmo)), osmo["log2FC"], color=colors, edgecolor="k", linewidth=.4)
        ax.set_yticks(range(len(osmo)))
        ax.set_yticklabels([f"{m}" + (" *" if osmo.loc[m,"significant"] else "") for m in osmo.index], fontsize=8)
        ax.axvline(0,color="k",lw=.6)
        xlim = ax.get_xlim(); span = xlim[1]-xlim[0]
        ax.set_xlim(xlim[0]-0.05*span, xlim[1]+0.12*span)  # 留白放平台标签
        for i,m in enumerate(osmo.index):
            v = osmo.loc[m,"log2FC"]
            ax.text(v + (0.04*span if v>0 else -0.04*span), i, f"[{osmo.loc[m,'platform']}]",
                    va="center", ha="left" if v>0 else "right", fontsize=6, color="grey")
        ax.set_xlabel("log2FC (高盐/对照)")
        ax.set_title("渗透保护物质在高盐下的响应 (* = FDR<0.05)")
        savefig(fig,"04_osmolyte_spotlight")
        print(f"   渗透保护物质专题: {len(osmo)} 个, 其中 {int(osmo.significant.sum())} 个显著上调")
    print("\n04 完成。")

if __name__ == "__main__":
    main()
