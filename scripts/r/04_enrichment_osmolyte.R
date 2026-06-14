# 04_enrichment_osmolyte.R —— 类别富集 + 渗透保护物质专题 (GC+LC 合并)
.this <- (function(){a<-commandArgs(FALSE);f<-sub("^--file=","",a[grepl("^--file=",a)])
  if(length(f))return(dirname(normalizePath(f[1],winslash="/")))
  for(i in sys.nframe():1){o<-sys.frame(i)$ofile;if(!is.null(o))return(dirname(normalizePath(o,winslash="/")))};"."})()
suppressWarnings(suppressMessages(source(file.path(.this, "_common.R"))))
RT <- "."

# 代谢物->类别 (覆盖 GC+LC)
CLASS_MAP <- c(
  "L-threonine"="氨基酸","L-lysine"="氨基酸","L-phenylalanine"="氨基酸","L-tyrosine"="氨基酸",
  "L-methionine"="氨基酸","L-homoserine"="氨基酸","serine"="氨基酸","L-ornithine"="氨基酸",
  "L-asparagine"="氨基酸","L-proline"="氨基酸","L-isoleucine"="氨基酸","L-valine"="氨基酸",
  "4-hydroxyproline"="氨基酸","5-oxoproline"="氨基酸","pipecolic acid"="氨基酸",
  "L-tryptophan"="氨基酸","L-glutamine"="氨基酸","L-leucine"="氨基酸","L-arginine"="氨基酸",
  "L-methionine-(S)-S-oxide"="氨基酸","N(omega),N(omega)-dimethyl-L-arginine"="氨基酸",
  "L-arginine, methyl ester"="氨基酸",
  "glucose"="糖类","mannose"="糖类","cellobiose"="糖类","sorbose"="糖类","fructose"="糖类",
  "D-erythrose"="糖类","allose"="糖类","sedoheptulose"="糖类","turanose"="糖类",
  "xylose"="糖类","ribose"="糖类","N-acetylglucosamine"="糖类",
  "myo-inositol"="糖醇/多元醇","scyllo-inositol"="糖醇/多元醇",
  "citric acid"="有机酸","L-threonic acid"="有机酸","pyrrole-2-carboxylic acid"="有机酸",
  "cysteinolic acid"="有机酸",
  "ectoine"="渗透保护物质","glycine betaine"="渗透保护物质","L-proline betaine"="渗透保护物质",
  "S,S-dimethyl-beta-propiothetin"="渗透保护物质","N-gamma-Acetyldiaminobutyrate"="渗透保护物质",
  "O-butanoyl-L-carnitine"="酰基肉碱","O-propanoyl-L-carnitine"="酰基肉碱",
  "O-acetyl-L-carnitine"="酰基肉碱","O-isovalerylcarnitine"="酰基肉碱",
  "putrescine"="胺类","adenosine"="核苷",
  "methyl pentadecanoate"="脂肪酸酯","Methyl palmitate"="脂肪酸酯")
OSMOLYTES <- c("ectoine","glycine betaine","L-proline betaine","S,S-dimethyl-beta-propiothetin",
               "L-proline","myo-inositol","scyllo-inositol","sedoheptulose","mannose","glucose")

cat("=== 04 类别富集 + 渗透保护物质专题 (GC+LC 合并, R 版) ===\n")

# 合并两平台主对比, 同名取 FDR 更小者
frames <- lapply(PLATFORMS, function(plat) {
  d <- read.csv(sprintf("%s/results/tables_r/03_%s_diff_main.csv", RT, plat), stringsAsFactors=FALSE)
  d$platform <- plat
  d[,c("metabolite","log2FC","pvalue","FDR","significant","direction","platform")]
})
comb <- do.call(rbind, frames); comb <- comb[order(comb$FDR),]
comb <- comb[!duplicated(comb$metabolite),]
comb$class <- ifelse(comb$metabolite %in% names(CLASS_MAP), CLASS_MAP[comb$metabolite], "其他")
write.csv(comb, sprintf("%s/results/tables_r/04_combined_significant.csv", RT), row.names=FALSE, fileEncoding="UTF-8")
cat(sprintf("   合并去重: %d 代谢物 | 显著: %d\n", nrow(comb), sum(comb$significant)))

# (A) 类别富集 超几何
N <- nrow(comb); sig_set <- comb$metabolite[comb$significant]; n <- length(sig_set)
cls <- unique(comb$class)
enr <- do.call(rbind, lapply(cls, function(c) {
  g <- comb[comb$class==c,]; K <- nrow(g); k <- sum(g$metabolite %in% sig_set)
  p <- if (k>0) phyper(k-1, K, N-K, n, lower.tail=FALSE) else 1
  data.frame(class=c, n_total=K, n_sig=k, sig_ratio=k/K, pvalue=p)
}))
enr <- enr[order(enr$pvalue),]
write.csv(enr, sprintf("%s/results/tables_r/04_class_enrichment.csv", RT), row.names=FALSE, fileEncoding="UTF-8")
cat(sprintf("   类别富集 Top3: %s\n", paste(head(enr$class,3), collapse=", ")))

cairo_pdf(sprintf("%s/results/figures_r/04_enrichment.pdf", RT),
          width=6, height=3.8, pointsize=8, bg="transparent", onefile=TRUE)

# 类别富集条形图
enr$class <- factor(enr$class, levels=enr$class[order(enr$sig_ratio)])
enr$sig_flag <- ifelse(enr$pvalue<0.1, "显著(p<0.1)", "不显著")
p_enr <- ggplot(enr, aes(sig_ratio, class, fill=sig_flag)) +
  geom_col(color="black", linewidth=LW) +
  geom_text(aes(label=sprintf("%d/%d", n_sig, n_total)), hjust=-0.2, size=PT, color="black", fontface="plain") +
  scale_fill_manual(values=c("显著(p<0.1)"=COL7[2], "不显著"=COL7[4]), name="") +
  scale_x_continuous(limits=c(0, max(enr$sig_ratio)*1.25), expand=c(0,0)) +
  labs(title="代谢物类别富集 (GC+LC 合并)", x="显著差异代谢物占比", y="") +
  theme_pub_bw() + theme(legend.position="right")
print(p_enr)

# (B) 类别 log2FC
cls_fc <- aggregate(log2FC ~ class, data=comb, FUN=function(z) c(mean=mean(z), n=length(z)))
cls_fc <- data.frame(class=cls_fc$class, mean=cls_fc$log2FC[,"mean"], n=cls_fc$log2FC[,"n"])
cls_fc <- cls_fc[order(cls_fc$mean),]; cls_fc$class <- factor(cls_fc$class, levels=cls_fc$class)
cls_fc$dir <- ifelse(cls_fc$mean>0, "上调", "下调")
p_fc <- ggplot(cls_fc, aes(mean, class, fill=dir)) +
  geom_col(color="black", linewidth=LW) +
  geom_vline(xintercept=0, linewidth=LW) +
  geom_text(aes(label=sprintf("n=%d", n)), size=PT, color="black", fontface="plain",
            hjust=ifelse(cls_fc$mean>0, 1.2, -0.2)) +
  scale_fill_manual(values=c("上调"=COL7[2], "下调"=COL7[1]), name="") +
  labs(title="各代谢物类别在盐胁迫下的整体响应", x="平均 log2FC (高盐/对照)", y="") +
  theme_pub_bw() + theme(legend.position="right")
print(p_fc)

# (C) 渗透保护物质专题
osmo <- comb[comb$metabolite %in% OSMOLYTES,]; osmo <- osmo[order(osmo$log2FC),]
osmo$label <- paste0(osmo$metabolite, ifelse(osmo$significant, " *", ""))
osmo$label <- factor(osmo$label, levels=osmo$label)
osmo$dir <- ifelse(osmo$log2FC>0, "高盐↑", "高盐↓")
p_os <- ggplot(osmo, aes(log2FC, label, fill=dir)) +
  geom_col(color="black", linewidth=LW) +
  geom_vline(xintercept=0, linewidth=LW) +
  geom_text(aes(label=sprintf("[%s]", platform)), size=PT*0.85, color="grey40", fontface="plain",
            hjust=ifelse(osmo$log2FC>0, -0.15, 1.15)) +
  scale_fill_manual(values=c("高盐↑"=COL7[2], "高盐↓"=COL7[1]), name="") +
  scale_x_continuous(limits=c(min(osmo$log2FC)*1.3-0.3, max(osmo$log2FC)*1.3)) +
  labs(title="渗透保护物质在高盐下的响应 (* = FDR<0.05)", x="log2FC (高盐/对照)", y="") +
  theme_pub_bw() + theme(legend.position="right")
print(p_os)

invisible(dev.off())
cat(sprintf("   渗透保护物质: %d 个, 显著上调 %d 个\n", nrow(osmo), sum(osmo$significant)))
cat("04 完成。图 -> results/figures_r/04_enrichment.pdf\n")
