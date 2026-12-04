# 61b_gse98422_score.R
# GSE98422 自建管线定稿：kallisto est_counts -> edgeR(filterByExpr+TMM+log2CPM) -> 秩次活动评分 -> 判别统计
# 与 37d_disease_specificity_scoring.R 完全同口径（样本内秩次比例，随机期望 0.5）
#
# 附加（本次新增，用于"不依赖对照的加固"）：
#   LN-LN 跨队列一致性：GSE98422 的 20 例 LN vs GSE112943 的 14 例 LN（期望 AUC≈0.5 表示分布重合）
#   对照-对照跨队列比较：GSE98422 的 7 例 healthy vs GSE112943 的 7 例 KC（实测"对照基线抬升"）
#
# 输出（先写 ASCII 路径再 cp 回 F 盘，规避中文路径 write.csv 的 UTF-8 报错）
set.seed(123)

# 注意：R 在 Windows 中文路径下 read.csv 会报 "unable to translate ... to UTF-8"。
# 因此输入统一从 ASCII 暂存目录读取（由 shell 事先 cp 过去），输出亦写 ASCII 目录后再 cp 回 F 盘。
BASE <- "C:/Users/Administrator/AppData/Local/Temp/gse98422_in"
OUT  <- "C:/Users/Administrator/AppData/Local/Temp/gse98422_out"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

suppressMessages(library(edgeR))

# ---------- 0. 签名 ----------
cand <- read.csv(file.path(BASE, "cand268.csv"), stringsAsFactors = FALSE)
genes268 <- as.character(cand$gene)
sig5 <- c("IFI44", "ISG20", "GATA3", "PARP12", "TGFBI")
cat("268 签名:", length(genes268), "| 5 基因:", paste(sig5, collapse = "/"), "\n")

# ---------- 1. 自建 edgeR 管线 ----------
cnt <- as.matrix(read.csv(file.path(BASE, "gse98422_gene_counts.csv"),
                          row.names = 1, check.names = FALSE))
map <- read.csv(file.path(BASE, "gse98422_sample_map.csv"), stringsAsFactors = FALSE)
cnt <- cnt[, map$gsm]
stopifnot(identical(colnames(cnt), map$gsm))
grp <- factor(map$group, levels = c("LN", "healthy"))
cat("counts:", nrow(cnt), "基因 x", ncol(cnt), "样本 | LN =", sum(grp == "LN"),
    "| healthy =", sum(grp == "healthy"), "\n")

y <- DGEList(counts = cnt, group = grp)
keep <- filterByExpr(y, group = grp)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y, method = "TMM")
lcpm <- cpm(y, log = TRUE, prior.count = 0.5)
cat("filterByExpr 后基因数:", nrow(lcpm), "\n")

# ---------- 2. 秩次活动评分（与 37d 同口径） ----------
activity_frac <- function(X, gs) {
  gs <- intersect(gs, rownames(X))
  if (length(gs) < 3) return(rep(NA_real_, ncol(X)))
  R <- apply(X, 2, function(v) rank(v, na.last = "keep") / sum(!is.na(v)))
  colMeans(R[gs, , drop = FALSE], na.rm = TRUE)
}

sc <- data.frame(
  gsm    = map$gsm,
  title  = map$title,
  group  = map$group,
  s268   = activity_frac(lcpm, genes268),
  s5     = activity_frac(lcpm, sig5),
  stringsAsFactors = FALSE
)

cov268 <- length(intersect(genes268, rownames(lcpm)))
cov5   <- length(intersect(sig5, rownames(lcpm)))
cat("覆盖率: 268 =", cov268, "/", length(genes268),
    " | 5 基因 =", cov5, "/", length(sig5), "\n")
miss268 <- sort(setdiff(genes268, rownames(lcpm)))
cat("268 缺失基因:", paste(miss268, collapse = ", "), "\n")

# ---------- 3. 判别统计 ----------
exact_mw <- function(x, yy) {
  wt <- suppressWarnings(wilcox.test(x, yy, exact = TRUE, conf.int = FALSE))
  U <- as.numeric(wt$statistic)
  auc <- U / (length(x) * length(yy))
  list(auc = auc, p = wt$p.value, delta = 2 * auc - 1)
}

boot_ci <- function(x, yy, B = 1000) {
  a <- numeric(B)
  for (b in 1:B) {
    xb <- sample(x, length(x), replace = TRUE)
    yb <- sample(yy, length(yy), replace = TRUE)
    a[b] <- mean(outer(xb, yb, ">")) + 0.5 * mean(outer(xb, yb, "=="))
  }
  quantile(a, c(0.025, 0.975), na.rm = TRUE)
}

row_stat <- function(cohort, score, case_lab, ctrl_lab) {
  s <- switch(score, s268 = sc$s268, s5 = sc$s5)
  x <- s[sc$group == case_lab]; yy <- s[sc$group == ctrl_lab]
  e <- exact_mw(x, yy); ci <- boot_ci(x, yy)
  data.frame(cohort = cohort, score = score,
             n_case = length(x), n_ctrl = length(yy),
             mean_case = mean(x), mean_ctrl = mean(yy),
             median_case = median(x), median_ctrl = median(yy),
             AUC = e$auc, ci_lo = ci[1], ci_hi = ci[2],
             cliff_delta = e$delta, p_exact = e$p, stringsAsFactors = FALSE)
}

stats_main <- rbind(
  row_stat("GSE98422_自建pipeline", "s268", "LN", "healthy"),
  row_stat("GSE98422_自建pipeline", "s5",   "LN", "healthy")
)
print(stats_main, digits = 4)

# ---------- 4. 不依赖对照的加固：跨队列一致性 ----------
g112 <- read.csv(file.path(BASE, "p1_gse112943_sample_scores.csv"), stringsAsFactors = FALSE)
x984_ln <- sc$s268[sc$group == "LN"]
x984_hc <- sc$s268[sc$group == "healthy"]
x112_ln <- g112$s268[g112$label == "LN"]
x112_kc <- g112$s268[g112$label == "KC"]
cat("GSE112943 样本框: LN =", length(x112_ln), "| KC =", length(x112_kc), "\n")

cross <- function(a, b, lab_a, lab_b) {
  e <- exact_mw(a, b)
  data.frame(comparison = paste0(lab_a, "_vs_", lab_b),
             n_a = length(a), n_b = length(b),
             median_a = median(a), median_b = median(b),
             mean_a = mean(a), mean_b = mean(b),
             AUC = e$auc, cliff_delta = e$delta, p_exact = e$p,
             stringsAsFactors = FALSE)
}

stats_cross <- rbind(
  cross(x984_ln, x112_ln, "GSE98422_LN", "GSE112943_LN"),     # 期望 ≈0.5 = 两组 LN 分布重合
  cross(x984_hc, x112_kc, "GSE98422_healthy", "GSE112943_KC"), # 对照基线是否抬升
  cross(x984_ln, x112_kc, "GSE98422_LN", "GSE112943_KC"),      # 交叉：98422 LN vs 112943 对照
  cross(x984_hc, x112_ln, "GSE98422_healthy", "GSE112943_LN")  # 交叉：98422 对照 vs 112943 LN
)
print(stats_cross, digits = 4)

# 单样本：GSE98422 的 LN 侧是否偏离随机期望 0.5
onesample <- data.frame(
  group = c("LN", "healthy"),
  n = c(length(x984_ln), length(x984_hc)),
  median = c(median(x984_ln), median(x984_hc)),
  mean = c(mean(x984_ln), mean(x984_hc)),
  p_vs_0.5 = c(
    suppressWarnings(wilcox.test(x984_ln, mu = 0.5, exact = FALSE))$p.value,
    suppressWarnings(wilcox.test(x984_hc, mu = 0.5, exact = FALSE))$p.value
  ), stringsAsFactors = FALSE
)
print(onesample, digits = 4)

# ---------- 5. 输出 ----------
write.csv(sc,        file.path(OUT, "gse98422_sample_scores.csv"), row.names = FALSE)
write.csv(stats_main, file.path(OUT, "gse98422_stats.csv"),        row.names = FALSE)
write.csv(stats_cross, file.path(OUT, "gse98422_cross_cohort.csv"), row.names = FALSE)
write.csv(onesample, file.path(OUT, "gse98422_onesample.csv"),     row.names = FALSE)
write.csv(data.frame(missing268 = miss268),
          file.path(OUT, "gse98422_missing268.csv"), row.names = FALSE)
cat("\nDONE ->", OUT, "\n")
sessionInfo()
