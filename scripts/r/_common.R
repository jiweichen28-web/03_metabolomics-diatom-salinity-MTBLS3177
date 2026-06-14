# _common.R —— R 版共享配置与函数 (MTBLS3177 双平台代谢组)
# 严格遵循固定绘图规范: 8pt 字体, theme_pub_bw, cairo_pdf 多页, COL7 配色
# 路径全部相对项目根; 本文件自动定位项目根并 setwd, 故从任意目录运行均可:
#   Rscript scripts/r/00_setup_and_load.R   或   Rscript /abs/path/scripts/r/run_all.R

suppressMessages({library(ggplot2); library(dplyr); library(tidyr); library(pheatmap)})

# 自动定位项目根: 取本脚本(_common.R)路径 -> 上溯两级(scripts/r -> 根), 再 setwd
.find_proj_root <- function() {
  a <- commandArgs(FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])           # Rscript 直接运行
  if (length(f) == 0) {                                        # source() 运行
    for (i in sys.nframe():1) { of <- sys.frame(i)$ofile; if (!is.null(of)) { f <- of; break } }
  }
  if (length(f) == 0 || is.na(f[1]) || f[1] == "") return(NULL)
  d <- dirname(normalizePath(f[1], winslash="/", mustWork=FALSE))
  # f 可能是 _common.R(在 scripts/r) 或某个 0X 脚本(同在 scripts/r); 上溯两级即根
  normalizePath(file.path(d, "..", ".."), winslash="/", mustWork=FALSE)
}
.root <- .find_proj_root()
if (!is.null(.root) && dir.exists(file.path(.root, "data"))) setwd(.root)

# 顶部常量(字体/线宽换算系数, 两者不可互换)
FONT_SIZE <- 8
PT <- FONT_SIZE / 2.845    # geom 字体 pt -> mm
LW <- 0.5 / 2.1333         # 线宽 0.5pt -> linewidth

# 固定配色板
COL7 <- c("#00468A","#EC0000","#42B540","#0099B4","#925E9F","#FCAE91","#AC002A")
# 2组对比: 对照=深蓝, 高盐=正红
COL_GRP <- c("35"=COL7[1], "60"=COL7[2])
LAB_GRP <- c("35"="对照(35)", "60"="高盐(60)")
LAB_TP  <- c("24"="24h", "96"="96h")
SHP_TP  <- c("24"=21, "96"=24)   # 可填充形状: 圆/三角
PLATFORMS <- c("GC-MS","LC-MS")

# 中文字体: cairo_pdf 需显式指定 CJK 字体族, 否则中文显示为方框(tofu)
CN_FONT <- "SimHei"

# 主题模板, element_text 三属性写全防继承; family 指定中文字体
theme_pub_bw <- function() {
  theme_bw(base_size=FONT_SIZE) +
    theme(
      text         =element_text(size=FONT_SIZE, color="black", face="plain", family=CN_FONT),
      plot.title   =element_text(size=FONT_SIZE, color="black", face="plain", family=CN_FONT, hjust=0.5),
      plot.subtitle=element_text(size=FONT_SIZE, color="black", face="plain", family=CN_FONT, hjust=0.5),
      axis.title   =element_text(size=FONT_SIZE, color="black", face="plain", family=CN_FONT),
      axis.text    =element_text(size=FONT_SIZE, color="black", face="plain", family=CN_FONT),
      legend.title =element_text(size=FONT_SIZE, color="black", face="plain", family=CN_FONT),
      legend.text  =element_text(size=FONT_SIZE, color="black", face="plain", family=CN_FONT),
      strip.text   =element_text(size=FONT_SIZE, color="black", face="plain", family=CN_FONT),
      panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
      panel.border =element_rect(color="black", fill=NA, linewidth=LW),
      axis.line    =element_blank(),
      axis.ticks   =element_line(color="black", linewidth=LW),
      panel.background =element_rect(fill="transparent", color=NA),
      plot.background  =element_rect(fill="transparent", color=NA),
      legend.background=element_rect(fill="transparent", color=NA),
      legend.key   =element_rect(fill="transparent", color=NA))
}

# 读样本表, 返回 sample/organism/salinity/timepoint/replicate
load_sample_meta <- function() {
  s <- read.delim("data/s_MTBLS3177.txt",
                  check.names=FALSE, stringsAsFactors=FALSE)
  data.frame(sample=s[["Sample Name"]], organism=s[["Characteristics[Organism]"]],
             salinity=s[["Factor Value[Salinity]"]], timepoint=s[["Factor Value[Timepoint]"]],
             replicate=s[["Factor Value[Replicate]"]], stringsAsFactors=FALSE)
}

# MAF 固定注释列+统计列(其余为样本列)
.anno_cols <- c("database_identifier","chemical_formula","smiles","inchi",
  "metabolite_identification","mass_to_charge","fragmentation","modifications","charge",
  "retention_time","taxid","species","database","database_version","reliability","uri",
  "search_engine","search_engine_score")
.stat_cols <- c("smallmolecule_abundance_sub","smallmolecule_abundance_stdev_sub",
  "smallmolecule_abundance_std_error_sub")
.maf_file <- c("GC-MS"="m_MTBLS3177_GC-MS_positive__metabolite_profiling_v2_maf.tsv",
               "LC-MS"="m_MTBLS3177_LC-MS_alternating_hilic_metabolite_profiling_v2_maf.tsv")

# 加载单平台三角褐指藻矩阵, 同名代谢物按均值合并去重
load_platform <- function(plat) {
  maf <- read.delim(paste0("data/",
                    .maf_file[[plat]]), check.names=FALSE, stringsAsFactors=FALSE)
  sm <- load_sample_meta(); org <- setNames(sm$organism, sm$sample)
  cols <- setdiff(colnames(maf), c(.anno_cols, .stat_cols))
  pt <- cols[startsWith(ifelse(is.na(org[cols]),"",org[cols]), "Phaeodactylum")]
  X <- as.matrix(sapply(maf[,pt], function(z) suppressWarnings(as.numeric(z))))
  rownames(X) <- maf$metabolite_identification
  # 去重: 同名行取均值
  if (any(duplicated(rownames(X)))) {
    X <- t(sapply(split(seq_len(nrow(X)), rownames(X)),
                  function(idx) colMeans(X[idx,,drop=FALSE], na.rm=TRUE)))
  }
  meta <- sm[match(pt, sm$sample),]; rownames(meta) <- meta$sample
  meta$group <- LAB_GRP[meta$salinity]; meta$tp_label <- LAB_TP[meta$timepoint]
  list(X=X, meta=meta)
}

# 半最小值填补
half_min_impute <- function(X) {
  for (i in seq_len(nrow(X))) {
    r <- X[i,]
    if (any(is.na(r)) && any(!is.na(r))) X[i, is.na(r)] <- min(r, na.rm=TRUE)/2
  }
  X
}

# BH-FDR
bh_fdr <- function(p) p.adjust(p, method="BH")

# 手写 NIPALS PLS1 (无 ropls/mixOmics 依赖)
nipals_pls1 <- function(X, y, ncomp=2) {
  X <- as.matrix(X); y <- as.numeric(y); n <- nrow(X); p <- ncol(X)
  Xr <- X; yr <- y
  Tt <- matrix(0,n,ncomp); W <- matrix(0,p,ncomp); P <- matrix(0,p,ncomp); Q <- numeric(ncomp)
  for (a in 1:ncomp) {
    w <- t(Xr) %*% yr; w <- w/sqrt(sum(w^2))
    tt <- Xr %*% w; q <- sum(yr*tt)/sum(tt*tt); pp <- t(Xr) %*% tt/sum(tt*tt)
    Xr <- Xr - tt %*% t(pp); yr <- yr - q*tt
    Tt[,a] <- tt; W[,a] <- w; P[,a] <- pp; Q[a] <- q
  }
  list(scores=Tt, weights=W, loadings=P, q=Q, ncomp=ncomp)
}

# PLS VIP
pls_vip <- function(fit) {
  W <- fit$weights; Tt <- fit$scores; Q <- fit$q; p <- nrow(W); ncomp <- fit$ncomp
  ssy <- (Q^2)*colSums(Tt^2); total <- sum(ssy); vips <- numeric(p)
  for (i in 1:p) {
    wgt <- sapply(1:ncomp, function(a) (W[i,a]/sqrt(sum(W[,a]^2)))^2)
    vips[i] <- sqrt(p*sum(ssy*wgt)/total)
  }
  vips
}

# PLS 回归系数 -> 预测
pls_predict <- function(fit, Xnew) {
  B <- fit$weights %*% solve(t(fit$loadings) %*% fit$weights) %*% fit$q
  as.numeric(Xnew %*% B)
}

# 留一交叉验证准确率(盐度二分类)
plsda_loo_acc <- function(X, y, ncomp=2) {
  n <- nrow(X); correct <- 0
  for (i in 1:n) {
    mu <- colMeans(X[-i,]); sdv <- apply(X[-i,],2,sd); sdv[sdv==0] <- 1
    Xtr <- scale(X[-i,], center=mu, scale=sdv)
    ym <- mean(y[-i]); fit <- nipals_pls1(Xtr, y[-i]-ym, ncomp)
    xte <- (X[i,]-mu)/sdv
    pred <- as.numeric(pls_predict(fit, matrix(xte,1)) + ym > 0.5)
    correct <- correct + (pred == y[i])
  }
  correct/n*100
}
