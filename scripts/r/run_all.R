# run_all.R —— 一键串跑 R 版全流程 00 -> 04
# 从任意目录运行均可: Rscript scripts/r/run_all.R  或  Rscript /abs/path/scripts/r/run_all.R
.RUNALL_DIR <- (function(){a<-commandArgs(FALSE);f<-sub("^--file=","",a[grepl("^--file=",a)])
  if(length(f))return(dirname(normalizePath(f[1],winslash="/")))
  for(i in sys.nframe():1){o<-sys.frame(i)$ofile;if(!is.null(o))return(dirname(normalizePath(o,winslash="/")))};"."})()
.RUNALL_STEPS <- c("00_setup_and_load.R","01_clean_normalize.R","02_pca_plsda.R",
                   "03_diff_metabolites.R","04_enrichment_osmolyte.R")
for (.s in .RUNALL_STEPS) {
  cat("\n", strrep("=",60), "\n>>> 运行 ", .s, "\n", strrep("=",60), "\n", sep="")
  source(file.path(.RUNALL_DIR, .s), local=new.env())
}
cat("\n", strrep("=",60), "\n全流程完成。图: results/figures_r/  表: results/tables_r/\n",
    strrep("=",60), "\n", sep="")
