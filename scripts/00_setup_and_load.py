# -*- coding: utf-8 -*-
"""
00_setup_and_load.py
读取 MetaboLights MTBLS3177 GC-MS 数据，抽取三角褐指藻(Pt)子集，
构建"代谢物 x 样本"表达矩阵，打印数据集概览并落盘原始矩阵。

输出:
  results/tables/00_pt_raw_matrix.csv      原始丰度矩阵 (代谢物 x 样本)
  results/tables/00_sample_metadata.csv    Pt 样本元数据
  results/tables/00_metabolite_annotation.csv  代谢物注释
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from _common import (load_pt_matrix, save_table, ACCESSION, SPECIES,
                     CONTROL, STRESS, GROUP_LABEL)

def main():
    print(f"=== 00 数据加载 | {ACCESSION} | {SPECIES} (GC-MS) ===")
    X, anno, meta = load_pt_matrix()

    print(f"\n原始矩阵: {X.shape[0]} 代谢物 x {X.shape[1]} 样本")
    print(f"分组(盐度): 对照={CONTROL}(正常海水)  胁迫={STRESS}(高盐)")
    print("\n样本设计 (盐度 x 时间点):")
    print(pd.crosstab(meta["salinity"], meta["timepoint"],
                      rownames=["salinity"], colnames=["timepoint"]))

    print(f"\n缺失情况: 全空代谢物 = {int((X.isna().all(axis=1)).sum())} 个")
    print(f"数值范围: {np.nanmin(X.values):.0f} ~ {np.nanmax(X.values):.3g} "
          f"(中位数 {np.nanmedian(X.values):.0f}) -> 跨数量级, 后续需 log 变换")

    print("\n已鉴定代谢物 (全部有名有 ChEBI):")
    for i, m in enumerate(X.index, 1):
        print(f"  {i:2d}. {m}")

    # 落盘
    print()
    save_table(X, "00_pt_raw_matrix")
    save_table(meta, "00_sample_metadata")
    save_table(anno, "00_metabolite_annotation")
    print("\n00 完成。")

if __name__ == "__main__":
    main()
