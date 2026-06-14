# -*- coding: utf-8 -*-
"""
00_setup_and_load.py
读取 MTBLS3177 双平台(GC-MS + LC-MS)数据, 抽取三角褐指藻子集,
构建各平台"代谢物 x 样本"丰度矩阵, 打印概览(含时间点设计)并落盘。

输出 (results/tables/):
  00_GC-MS_raw_matrix.csv / 00_LC-MS_raw_matrix.csv
  00_sample_metadata.csv
  00_GC-MS_annotation.csv / 00_LC-MS_annotation.csv
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from _common import (load_platform, save_table, ACCESSION, SPECIES,
                     PLATFORMS, CONTROL, STRESS, TIMEPOINTS)

def main():
    print(f"=== 00 数据加载 | {ACCESSION} | {SPECIES} ===")
    print(f"平台: {' + '.join(PLATFORMS)}    分组: 对照={CONTROL}(正常海水) vs 高盐={STRESS}")
    print(f"时间点: {' / '.join(t+'h' for t in TIMEPOINTS)}\n")

    meta_saved = False
    for plat in PLATFORMS:
        X, anno, meta = load_platform(plat)
        n_empty = int(X.isna().all(axis=1).sum())
        print(f"【{plat}】原始矩阵: {X.shape[0]} 代谢物 x {X.shape[1]} 样本  (全空 {n_empty} 个)")
        print(f"   样本设计 (盐度 x 时间点):")
        ct = pd.crosstab(meta["salinity"], meta["timepoint"])
        for sal in ct.index:
            cells = "  ".join(f"{tp}h={ct.loc[sal,tp]}" for tp in ct.columns)
            print(f"      盐度{sal}: {cells}")
        save_table(X, f"00_{plat}_raw_matrix")
        save_table(anno, f"00_{plat}_annotation")
        if not meta_saved:
            save_table(meta, "00_sample_metadata"); meta_saved = True
        print()

    print("00 完成。双平台数据已就绪。")

if __name__ == "__main__":
    main()
