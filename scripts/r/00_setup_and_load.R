# 00_setup_and_load.R —— 双平台加载与概览, 落盘原始矩阵
# 从任意目录运行均可: Rscript scripts/r/00_setup_and_load.R
.this <- (function(){a<-commandArgs(FALSE);f<-sub("^--file=","",a[grepl("^--file=",a)])
  if(length(f))return(dirname(normalizePath(f[1],winslash="/")))
  for(i in sys.nframe():1){o<-sys.frame(i)$ofile;if(!is.null(o))return(dirname(normalizePath(o,winslash="/")))};"."})()
suppressWarnings(suppressMessages(source(file.path(.this, "_common.R"))))

cat("=== 00 数据加载 | MTBLS3177 | 三角褐指藻 (R 版) ===\n")
cat(sprintf("平台: %s    分组: 对照=35 vs 高盐=60    时间点: 24h/96h\n\n",
            paste(PLATFORMS, collapse=" + ")))

meta_saved <- FALSE
for (plat in PLATFORMS) {
  d <- load_platform(plat)
  n_empty <- sum(rowSums(!is.na(d$X))==0)
  cat(sprintf("【%s】原始: %d 代谢物 x %d 样本 (全空 %d)\n",
              plat, nrow(d$X), ncol(d$X), n_empty))
  write.csv(d$X, sprintf(
    "results/tables_r/00_%s_raw_matrix.csv", plat),
    fileEncoding="UTF-8")
  cat(sprintf("   [表] 00_%s_raw_matrix.csv\n", plat))
  if (!meta_saved) {
    write.csv(d$meta, "results/tables_r/00_sample_metadata.csv",
              row.names=FALSE, fileEncoding="UTF-8")
    cat("   [表] 00_sample_metadata.csv\n"); meta_saved <- TRUE
  }
}
cat("\n00 完成。双平台数据已就绪。\n")
