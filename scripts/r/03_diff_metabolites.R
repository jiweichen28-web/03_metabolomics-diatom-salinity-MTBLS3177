# 03_diff_metabolites.R —— 双平台差异代谢物 + 双因素ANOVA + 分时间点对比
.this <- (function(){a<-commandArgs(FALSE);f<-sub("^--file=","",a[grepl("^--file=",a)])
  if(length(f))return(dirname(normalizePath(f[1],winslash="/")))
  for(i in sys.nframe():1){o<-sys.frame(i)$ofile;if(!is.null(o))return(dirname(normalizePath(o,winslash="/")))};"."})()
suppressWarnings(suppressMessages({source(file.path(.this, "_common.R")); library(ggrepel)}))
FC_THR <- log2(1.5); FDR_THR <- 0.05
RT <- "."

# 单代谢物 Welch t 检验, 返回 log2FC(a-b) 与 p
diff_test <- function(X, a, b) {
  t(sapply(rownames(X), function(m) {
    va <- as.numeric(X[m,a]); vb <- as.numeric(X[m,b])
    fc <- mean(va)-mean(vb)
    p <- tryCatch(t.test(va, vb)$p.value, error=function(e) NA)
    c(log2FC=fc, pvalue=p)
  }))
}

cat("=== 03 差异代谢物 + 双因素分析 (双平台, R 版) ===\n")
cairo_pdf(sprintf("%s/results/figures_r/03_diff.pdf", RT),
          width=5.2, height=4.4, pointsize=8, bg="transparent", onefile=TRUE)

for (plat in PLATFORMS) {
  cat(sprintf("--- 平台: %s ---\n", plat))
  X <- as.matrix(read.csv(sprintf("%s/results/tables_r/01_%s_clean_log2.csv", RT, plat),
                          row.names=1, check.names=FALSE))
  meta <- read.csv(sprintf("%s/results/tables_r/00_sample_metadata.csv", RT), stringsAsFactors=FALSE)
  rownames(meta) <- meta$sample; meta <- meta[colnames(X),]
  ctrl <- meta$sample[meta$salinity==35]; strs <- meta$sample[meta$salinity==60]

  # (1) 主对比
  res <- as.data.frame(diff_test(X, strs, ctrl)); res$metabolite <- rownames(res)
  res$FDR <- bh_fdr(res$pvalue)
  vip <- read.csv(sprintf("%s/results/tables_r/02_%s_PLSDA_VIP.csv", RT, plat), stringsAsFactors=FALSE)
  res <- merge(res, vip, by="metabolite", all.x=TRUE)
  res$significant <- res$FDR<FDR_THR & abs(res$log2FC)>=FC_THR
  res$direction <- ifelse(!res$significant, "ns", ifelse(res$log2FC>0, "up(高盐↑)", "down(高盐↓)"))
  res <- res[order(res$FDR),]
  write.csv(res, sprintf("%s/results/tables_r/03_%s_diff_main.csv", RT, plat), row.names=FALSE, fileEncoding="UTF-8")
  n_up <- sum(res$significant & res$log2FC>0); n_dn <- sum(res$significant & res$log2FC<0)
  cat(sprintf("   主对比显著: %d (↑%d ↓%d)\n", sum(res$significant), n_up, n_dn))

  # 火山图
  res$col <- ifelse(res$significant & res$log2FC>0, "up",
             ifelse(res$significant & res$log2FC<0, "down", "ns"))
  p_v <- ggplot(res, aes(log2FC, -log10(pvalue))) +
    geom_vline(xintercept=c(-FC_THR,FC_THR), linetype="dashed", linewidth=LW, color="grey60") +
    geom_point(aes(fill=col), shape=21, size=2, stroke=LW*2, color="black", alpha=0.8) +
    scale_fill_manual(values=c(up=COL7[2], down=COL7[1], ns="grey70"),
                      labels=c(up="高盐↑", down="高盐↓", ns="无差异"), name="") +
    geom_text_repel(data=subset(res, significant), aes(label=metabolite),
                    size=PT, color="black", fontface="plain", family=CN_FONT, max.overlaps=20) +
    labs(title=sprintf("%s 火山图 — 高盐 vs 对照 (↑%d ↓%d)", plat, n_up, n_dn),
         x="log2 FC (高盐/对照)", y="-log10 P") +
    theme_pub_bw() + theme(legend.position="right")
  print(p_v)

  # (2) 双因素 ANOVA
  aov_res <- t(sapply(rownames(X), function(m) {
    d <- data.frame(y=as.numeric(X[m,]), sal=factor(meta$salinity), tp=factor(meta$timepoint))
    a <- tryCatch(summary(aov(y ~ sal*tp, data=d))[[1]], error=function(e) NULL)
    if (is.null(a)) return(c(p_sal=NA, p_tp=NA, p_int=NA))
    rownames(a) <- trimws(rownames(a))  # aov 行名带尾随空格, 须 trim
    c(p_sal=a["sal","Pr(>F)"], p_tp=a["tp","Pr(>F)"], p_int=a["sal:tp","Pr(>F)"])
  }))
  aov_df <- data.frame(metabolite=rownames(X), aov_res, row.names=NULL)
  aov_df$FDR_sal <- bh_fdr(aov_df$p_sal); aov_df$FDR_tp <- bh_fdr(aov_df$p_tp); aov_df$FDR_int <- bh_fdr(aov_df$p_int)
  aov_df <- aov_df[order(aov_df$p_sal),]
  write.csv(aov_df, sprintf("%s/results/tables_r/03_%s_anova_2way.csv", RT, plat), row.names=FALSE, fileEncoding="UTF-8")
  cat(sprintf("   双因素ANOVA(FDR<0.05): 盐度 %d, 时间 %d, 交互 %d\n",
              sum(aov_df$FDR_sal<0.05,na.rm=TRUE), sum(aov_df$FDR_tp<0.05,na.rm=TRUE),
              sum(aov_df$FDR_int<0.05,na.rm=TRUE)))

  # (3) 分时间点对比 + 一致性散点
  byt <- data.frame(metabolite=rownames(X))
  for (tt in c("24","96")) {
    ct <- meta$sample[meta$salinity==35 & meta$timepoint==tt]
    st <- meta$sample[meta$salinity==60 & meta$timepoint==tt]
    r <- as.data.frame(diff_test(X, st, ct)); r$FDR <- bh_fdr(r$pvalue)
    byt[[paste0("log2FC_",tt,"h")]] <- r$log2FC; byt[[paste0("FDR_",tt,"h")]] <- r$FDR
  }
  write.csv(byt, sprintf("%s/results/tables_r/03_%s_diff_byTime.csv", RT, plat), row.names=FALSE, fileEncoding="UTF-8")
  byt$sig <- byt$FDR_24h<0.05 | byt$FDR_96h<0.05
  lim <- max(abs(c(byt$log2FC_24h, byt$log2FC_96h)), na.rm=TRUE)*1.1
  p_t <- ggplot(byt, aes(log2FC_24h, log2FC_96h)) +
    geom_abline(slope=1, intercept=0, linetype="dashed", linewidth=LW, color="grey60") +
    geom_hline(yintercept=0, linewidth=LW, color="grey70") +
    geom_vline(xintercept=0, linewidth=LW, color="grey70") +
    geom_point(aes(fill=sig), shape=21, size=2, stroke=LW*2, color="black", alpha=0.8) +
    scale_fill_manual(values=c(`TRUE`=COL7[2], `FALSE`="grey70"),
                      labels=c(`TRUE`="任一时点显著", `FALSE`="无差异"), name="") +
    labs(title=sprintf("%s 盐度效应的时间一致性", plat),
         x="log2FC @24h (高盐/对照)", y="log2FC @96h (高盐/对照)") +
    xlim(-lim,lim) + ylim(-lim,lim) +
    theme_pub_bw() + theme(legend.position="right")
  print(p_t)
}
invisible(dev.off())
cat("03 完成。图 -> results/figures_r/03_diff.pdf\n")
