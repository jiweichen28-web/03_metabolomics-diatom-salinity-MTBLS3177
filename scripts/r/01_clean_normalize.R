# 01_clean_normalize.R —— 双平台清洗/归一化/log2 + QC 图(多页 cairo_pdf)
# 流程: 删全空 -> 半最小值填补 -> 总量归一化 -> log2
.this <- (function(){a<-commandArgs(FALSE);f<-sub("^--file=","",a[grepl("^--file=",a)])
  if(length(f))return(dirname(normalizePath(f[1],winslash="/")))
  for(i in sys.nframe():1){o<-sys.frame(i)$ofile;if(!is.null(o))return(dirname(normalizePath(o,winslash="/")))};"."})()
suppressWarnings(suppressMessages(source(file.path(.this, "_common.R"))))

cat("=== 01 数据清洗与标准化 (双平台, R 版) ===\n")
cairo_pdf("results/figures_r/01_QC.pdf",
          width=7, height=4, pointsize=8, bg="transparent", onefile=TRUE)

for (plat in PLATFORMS) {
  cat(sprintf("--- 平台: %s ---\n", plat))
  d <- load_platform(plat); X <- d$X; meta <- d$meta
  n0 <- nrow(X); X <- X[rowSums(!is.na(X))>0, , drop=FALSE]
  cat(sprintf("   删全空: %d -> %d\n", n0, nrow(X)))
  Xi <- half_min_impute(X)
  col_tot <- colSums(Xi); Xn <- sweep(Xi, 2, median(col_tot)/col_tot, "*")
  Xlog <- log2(Xn + 1)

  # QC: 各样本总丰度
  dt <- data.frame(sample=factor(colnames(Xi), levels=colnames(Xi)),
                   total=col_tot, salinity=meta[colnames(Xi),"salinity"])
  p1 <- ggplot(dt, aes(sample, total, fill=salinity)) +
    geom_col(color="black", linewidth=LW) +
    scale_fill_manual(values=COL_GRP, labels=LAB_GRP, name="分组") +
    labs(title=sprintf("%s 各样本总离子丰度", plat), x="样本", y="总丰度(归一化前)") +
    theme_pub_bw() +
    # 样本名过密, 缩至0.7倍并旋转避免重叠
    theme(axis.text.x=element_text(size=FONT_SIZE*0.7, color="black", face="plain", angle=90, hjust=1, vjust=0.5),
          legend.position="right")
  print(p1)

  # QC: 归一化+log2 后箱线图
  dl <- as.data.frame(Xlog); dl$met <- rownames(Xlog)
  dlong <- pivot_longer(dl, -met, names_to="sample", values_to="val")
  dlong$salinity <- meta[dlong$sample,"salinity"]
  dlong$sample <- factor(dlong$sample, levels=colnames(Xlog))
  p2 <- ggplot(dlong, aes(sample, val, fill=salinity)) +
    geom_boxplot(outlier.size=0.3, linewidth=LW) +
    scale_fill_manual(values=COL_GRP, labels=LAB_GRP, name="分组") +
    labs(title=sprintf("%s 归一化+log2 后样本分布", plat), x="样本", y="log2 丰度") +
    theme_pub_bw() +
    # 样本名过密, 缩至0.7倍
    theme(axis.text.x=element_text(size=FONT_SIZE*0.7, color="black", face="plain", angle=90, hjust=1, vjust=0.5),
          legend.position="right")
  print(p2)

  write.csv(Xlog, sprintf(
    "results/tables_r/01_%s_clean_log2.csv", plat),
    fileEncoding="UTF-8")
  cat(sprintf("   [表] 01_%s_clean_log2.csv (%d 代谢物)\n", plat, nrow(Xlog)))
}
invisible(dev.off())
cat("01 完成。QC 图 -> results/figures_r/01_QC.pdf\n")
