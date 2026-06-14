# 02_pca_plsda.R —— 双平台 PCA + 手写 PLS-DA(NIPALS) + VIP
# 颜色=盐度, 形状=时间点; PLS-DA 留一交叉验证
# Rscript scripts/r/02_pca_plsda.R
suppressWarnings(suppressMessages(source(
  "E:/Research/Bioinformatics/metabolomics-diatom-salinity-MTBLS3177/scripts/r/_common.R")))

cat("=== 02 PCA / PLS-DA (双平台, 含时间点, R 版) ===\n")
cairo_pdf("E:/Research/Bioinformatics/metabolomics-diatom-salinity-MTBLS3177/results/figures_r/02_PCA_PLSDA.pdf",
          width=5, height=4.2, pointsize=8, bg="transparent", onefile=TRUE)

for (plat in PLATFORMS) {
  cat(sprintf("--- 平台: %s ---\n", plat))
  X <- as.matrix(read.csv(sprintf(
    "E:/Research/Bioinformatics/metabolomics-diatom-salinity-MTBLS3177/results/tables_r/01_%s_clean_log2.csv", plat),
    row.names=1, check.names=FALSE))
  meta <- read.csv("E:/Research/Bioinformatics/metabolomics-diatom-salinity-MTBLS3177/results/tables_r/00_sample_metadata.csv",
                   stringsAsFactors=FALSE)
  rownames(meta) <- meta$sample; meta <- meta[colnames(X),]
  Xs <- scale(t(X))  # 样本 x 代谢物, 自动标度
  sal <- as.character(meta$salinity); tp <- as.character(meta$timepoint)

  # PCA
  pca <- prcomp(Xs, center=FALSE, scale.=FALSE)
  ev <- pca$sdev^2/sum(pca$sdev^2)*100
  ds <- data.frame(PC1=pca$x[,1], PC2=pca$x[,2], salinity=sal, timepoint=tp)
  p_pca <- ggplot(ds, aes(PC1, PC2, fill=salinity, shape=timepoint)) +
    geom_hline(yintercept=0, linewidth=LW, linetype="dashed", color="grey60") +
    geom_vline(xintercept=0, linewidth=LW, linetype="dashed", color="grey60") +
    geom_point(size=2, stroke=LW*2, color="black", alpha=0.8) +
    scale_fill_manual(values=COL_GRP, labels=LAB_GRP, name="盐度") +
    scale_shape_manual(values=SHP_TP, labels=LAB_TP, name="时间点") +
    guides(fill=guide_legend(override.aes=list(shape=21))) +
    labs(title=sprintf("%s PCA 得分图(颜色=盐度,形状=时间点)", plat),
         x=sprintf("PC1 (%.1f%%)", ev[1]), y=sprintf("PC2 (%.1f%%)", ev[2])) +
    theme_pub_bw() + theme(legend.position="right")
  print(p_pca)

  # PLS-DA (NIPALS)
  y <- as.numeric(sal==as.character(60)); ym <- mean(y)
  fit <- nipals_pls1(Xs, y-ym, ncomp=2)
  acc <- plsda_loo_acc(Xs, y, ncomp=2)
  dp <- data.frame(C1=fit$scores[,1], C2=fit$scores[,2], salinity=sal, timepoint=tp)
  p_pls <- ggplot(dp, aes(C1, C2, fill=salinity, shape=timepoint)) +
    geom_hline(yintercept=0, linewidth=LW, linetype="dashed", color="grey60") +
    geom_vline(xintercept=0, linewidth=LW, linetype="dashed", color="grey60") +
    geom_point(size=2, stroke=LW*2, color="black", alpha=0.8) +
    scale_fill_manual(values=COL_GRP, labels=LAB_GRP, name="盐度") +
    scale_shape_manual(values=SHP_TP, labels=LAB_TP, name="时间点") +
    guides(fill=guide_legend(override.aes=list(shape=21))) +
    labs(title=sprintf("%s PLS-DA 得分图 (LOO 准确率 %.0f%%)", plat, acc),
         x="PLS 成分 1", y="PLS 成分 2") +
    theme_pub_bw() + theme(legend.position="right")
  print(p_pls)

  vip <- data.frame(metabolite=colnames(Xs), VIP=pls_vip(fit))
  vip <- vip[order(-vip$VIP),]
  write.csv(vip, sprintf(
    "E:/Research/Bioinformatics/metabolomics-diatom-salinity-MTBLS3177/results/tables_r/02_%s_PLSDA_VIP.csv", plat),
    row.names=FALSE, fileEncoding="UTF-8")
  cat(sprintf("   PLS-DA LOO 准确率: %.1f%% | VIP>1: %d 个 | Top: %s\n",
              acc, sum(vip$VIP>1), paste(head(vip$metabolite,3), collapse=", ")))
}
invisible(dev.off())
cat("02 完成。图 -> results/figures_r/02_PCA_PLSDA.pdf\n")
