# -*- coding: utf-8 -*-
"""
run_all.py —— 一键串跑 00 → 04 全流程。
    cd metabolomics-diatom-salinity-MTBLS3177
    python scripts/run_all.py
"""
import os, sys, runpy

HERE = os.path.dirname(os.path.abspath(__file__))
STEPS = [
    "00_setup_and_load.py",
    "01_clean_normalize.py",
    "02_pca_plsda.py",
    "03_diff_metabolites.py",
    "04_pathway_enrichment.py",
]

def main():
    for s in STEPS:
        path = os.path.join(HERE, s)
        print("\n" + "="*64 + f"\n>>> 运行 {s}\n" + "="*64)
        runpy.run_path(path, run_name="__main__")
    print("\n" + "="*64 + "\n全流程完成。图表见 results/figures/，表格见 results/tables/\n" + "="*64)

if __name__ == "__main__":
    main()
