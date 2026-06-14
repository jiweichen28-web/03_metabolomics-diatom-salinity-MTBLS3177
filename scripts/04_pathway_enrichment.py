# -*- coding: utf-8 -*-
"""
04_pathway_enrichment.py
功能富集 / 代谢物类别分析。

GC-MS 这 33 个代谢物多为初级代谢物(氨基酸/糖/有机酸/多元醇等)。
对非模式硅藻而言, KEGG 在线富集常因 ID 映射不全而不稳; 这里采用两层稳健分析:

  (A) 代谢物类别富集 (over-representation):
      把代谢物按化学类别归类(氨基酸/糖类/糖醇/有机酸/胺/核苷/脂肪酸酯),
      用超几何检验看"显著差异代谢物"在各类别是否过representation。
  (B) 类别水平丰度响应:
      每个类别在高盐 vs 对照的平均 log2FC, 看胁迫下哪类代谢整体上/下调。
      (印证盐胁迫经典响应: 渗透保护物质——氨基酸/糖/多元醇上调)

输出:
  results/tables/04_metabolite_classes.csv     代谢物->类别归类表
  results/tables/04_class_enrichment.csv        类别富集结果(超几何)
  results/figures/04_class_enrichment.*         富集条形图
  results/figures/04_class_log2fc.*             各类别平均 log2FC
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats
from _common import save_table, savefig, TAB_DIR, PALETTE, STRESS, CONTROL

# 代谢物 -> 化学类别 (基于本数据集 33 个代谢物人工归类)
CLASS_MAP = {
    # 氨基酸 & 衍生物
    "L-threonine":"氨基酸","L-lysine":"氨基酸","L-phenylalanine":"氨基酸","L-tyrosine":"氨基酸",
    "L-methionine":"氨基酸","L-homoserine":"氨基酸","serine":"氨基酸","L-ornithine":"氨基酸",
    "L-asparagine":"氨基酸","L-proline":"氨基酸","L-isoleucine":"氨基酸","L-valine":"氨基酸",
    "4-hydroxyproline":"氨基酸","5-oxoproline":"氨基酸","pipecolic acid":"氨基酸",
    # 糖类
    "glucose":"糖类","mannose":"糖类","cellobiose":"糖类","sorbose":"糖类","fructose":"糖类",
    "D-erythrose":"糖类","allose":"糖类","sedoheptulose":"糖类","turanose":"糖类",
    "xylose":"糖类","ribose":"糖类","N-acetylglucosamine":"糖类",
    # 糖醇/环多元醇
    "myo-inositol":"糖醇/多元醇","scyllo-inositol":"糖醇/多元醇",
    # 有机酸
    "citric acid":"有机酸","L-threonic acid":"有机酸","pyrrole-2-carboxylic acid":"有机酸",
    # 胺
    "putrescine":"胺类",
    # 核苷
    "adenosine":"核苷",
    # 脂肪酸酯
    "methyl pentadecanoate":"脂肪酸酯","Methyl palmitate":"脂肪酸酯",
}

def hypergeom_test(k, K, n, N):
    """超几何: 抽到>=k 的概率。k=类内显著数, K=类内总数, n=显著总数, N=背景总数"""
    return stats.hypergeom.sf(k-1, N, K, n)

def main():
    print("=== 04 代谢物类别富集 / 通路响应 ===")
    res = pd.read_csv(os.path.join(TAB_DIR, "03_diff_metabolites.csv"), index_col=0)
    X = pd.read_csv(os.path.join(TAB_DIR, "01_pt_clean_log2.csv"), index_col=0)
    meta = pd.read_csv(os.path.join(TAB_DIR, "00_sample_metadata.csv"), index_col=0, dtype=str)
    meta = meta.loc[X.columns]

    # 归类
    cls = pd.Series({m: CLASS_MAP.get(m, "其他") for m in res.index}, name="class")
    res2 = res.join(cls)
    save_table(res2[["class","log2FC","FDR","significant","direction"]], "04_metabolite_classes")

    # ---------- (A) 类别富集 (超几何) ----------
    N = len(res2)
    sig_set = res2.index[res2["significant"]]
    n = len(sig_set)
    rows = []
    for c, grp in res2.groupby("class"):
        K = len(grp); k = grp.index.isin(sig_set).sum()
        p = hypergeom_test(k, K, n, N) if k > 0 else 1.0
        rows.append((c, K, k, k/K if K else 0, p))
    enr = pd.DataFrame(rows, columns=["class","n_total","n_sig","sig_ratio","pvalue"])
    enr = enr.sort_values("pvalue")
    save_table(enr, "04_class_enrichment", index=False)
    print("类别富集 (按 p 值):")
    print(enr.to_string(index=False))

    # 富集条形图
    fig, ax = plt.subplots(figsize=(6, 3.6))
    e = enr.sort_values("sig_ratio")
    colors = ["#E6550D" if p < 0.1 else "#9ECAE1" for p in e["pvalue"]]
    ax.barh(e["class"], e["sig_ratio"], color=colors, edgecolor="k", linewidth=0.4)
    for i, (_, r) in enumerate(e.iterrows()):
        ax.text(r["sig_ratio"]+0.01, i, f"{int(r['n_sig'])}/{int(r['n_total'])}",
                va="center", fontsize=7)
    ax.set_xlabel("显著差异代谢物占比"); ax.set_title("代谢物类别富集 (橙色: p<0.1)")
    savefig(fig, "04_class_enrichment")

    # ---------- (B) 类别水平 log2FC ----------
    cls_fc = res2.groupby("class")["log2FC"].agg(["mean","sem","count"]).sort_values("mean")
    fig, ax = plt.subplots(figsize=(6, 3.6))
    colors = ["#E6550D" if v > 0 else "#2C7FB8" for v in cls_fc["mean"]]
    ax.barh(cls_fc.index, cls_fc["mean"], xerr=cls_fc["sem"].fillna(0),
            color=colors, edgecolor="k", linewidth=0.4, error_kw=dict(lw=0.8))
    ax.axvline(0, color="k", lw=0.6)
    for i, (_, r) in enumerate(cls_fc.iterrows()):
        ax.text(0.02 if r["mean"]<0 else -0.02, i, f"n={int(r['count'])}",
                va="center", ha="left" if r["mean"]<0 else "right", fontsize=7)
    ax.set_xlabel("平均 log2FC (高盐 / 对照)")
    ax.set_title("各代谢物类别在盐胁迫下的整体响应")
    savefig(fig, "04_class_log2fc")
    print("\n类别平均 log2FC:")
    print(cls_fc.round(3).to_string())
    print("\n04 完成。")

if __name__ == "__main__":
    main()
