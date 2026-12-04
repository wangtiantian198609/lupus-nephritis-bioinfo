# 49_rank_biserial_effect_sizes.R
# Wilcoxon 组间比较效应量补算（P1 主论文 Methods 2.2 声明支撑）
# 依据: rank-biserial correlation r_rb = 2*AUC - 1（AUC 由 Wilcoxon W 统计量恒等导出）
# 输出: repro_smoke/rank_biserial_effect_sizes.csv
# 日期: 2026-10-09

suppressMessages({library(pROC)})

setwd(utils::shortPathName("F:/2026.8.16起博士课题返工"))
OUT <- "repro_smoke"
if (!dir.exists(OUT)) dir.create(OUT)

# ---------- 通用函数 ----------
# 两独立样本 Wilcoxon -> AUC + rank-biserial r
rb_twosample <- function(score, grp, pos = "LN") {
  s_pos <- score[grp == pos]; s_neg <- score[grp != pos]
  wt <- suppressWarnings(wilcox.test(s_pos, s_neg, exact = FALSE))
  W  <- as.numeric(wt$statistic)
  auc <- W / (length(s_pos) * length(s_neg))
  list(n_pos = length(s_pos), n_neg = length(s_neg),
       W = W, P = wt$p.value, AUC = auc, rank_biserial_r = 2 * auc - 1)
}

# 配对 Wilcoxon（符号秩）-> matched-pairs rank-biserial r = (W+ - W-) / (W+ + W-)
rb_paired <- function(x, y) {
  d <- x - y; d <- d[d != 0]
  r <- rank(abs(d))
  Wp <- sum(r[d > 0]); Wm <- sum(r[d < 0])
  list(n_pairs = length(d), W_plus = Wp, W_minus = Wm,
       rank_biserial_r = (Wp - Wm) / (Wp + Wm))
}

# ---------- 主验证集 GSE112943（14 LN vs 7 KC）----------
sc <- read.csv("p1_gse112943_sample_scores.csv", check.names = FALSE)
grp <- sc$label

res <- list()
for (sig in c("s268", "s5")) {
  r <- rb_twosample(sc[[sig]], grp, pos = "LN")
  res[[sig]] <- data.frame(
    comparison = sprintf("GSE112943 main validation (%s)", sig),
    signature  = sig,
    n_LN = r$n_pos, n_KC = r$n_neg,
    W = r$W, P = signif(r$P, 4),
    AUC = round(r$AUC, 4),
    rank_biserial_r = round(r$rank_biserial_r, 4)
  )
}
tab <- do.call(rbind, res)
print(tab)

write.csv(tab, file.path(OUT, "rank_biserial_effect_sizes.csv"), row.names = FALSE)
cat("Saved:", file.path(OUT, "rank_biserial_effect_sizes.csv"), "\n")
cat("Note: 其余 Wilcoxon 比较（五队列特异性、ssGSEA、配对纵向）可用 rb_twosample()/rb_paired() 同口径补算。\n")
