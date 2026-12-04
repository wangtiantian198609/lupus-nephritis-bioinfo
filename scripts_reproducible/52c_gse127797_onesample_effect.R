## 52c_gse127797_onesample_effect.R
## Purpose: GSE127797 单样本检验（41 例 LN 评分 vs 随机期望 0.5）的效应量
##   - matched-pairs rank-biserial r = (W+ - W-) / (W+ + W-)，与 Methods 2.2 声明公式一致
##     （R 的 wilcox.test(v, mu=0.5)$statistic = V = W+；W- = n(n+1)/2 - V）
##   - 中位评分 / 均值评分及其与 0.5 的差值；高于 0.5 的例数
##   - 中位数与均值的分层（此处即简单）bootstrap 95% CI（B=1000, seed=123）
## Input:  disease_specificity_scores.csv（旧工作区，与 F 盘副本字节一致）
## Output: repro_smoke/gse127797_onesample_effect.csv（ASCII 路径，后 cp 至 F 盘）

setwd("C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59")
sc <- read.csv("disease_specificity_scores.csv", check.names = FALSE)

d <- sc[sc$cohort == "GSE127797", ]
v <- d$s268[!is.na(d$s268)]
n <- length(v)

st <- suppressWarnings(wilcox.test(v, mu = 0.5))
V  <- as.numeric(st$statistic)          # = W+（正差值秩和）
tot <- n * (n + 1) / 2
Wm <- tot - V                            # W-
r  <- (V - Wm) / tot                     # matched-pairs rank-biserial r

boot_ci <- function(x, fun, B = 1000, seed = 123) {
  set.seed(seed); a <- numeric(B)
  for (b in seq_len(B)) a[b] <- fun(sample(x, length(x), replace = TRUE))
  quantile(a, c(0.025, 0.975), na.rm = TRUE)
}
med_ci <- boot_ci(v, median)
mean_ci <- boot_ci(v, mean)

res <- data.frame(
  cohort = "GSE127797", score = "s268", test = "one-sample Wilcoxon vs mu = 0.5",
  n = n,
  n_above_0.5 = sum(v > 0.5), pct_above_0.5 = round(100 * sum(v > 0.5) / n, 1),
  median_score = round(median(v), 4), median_delta_vs_0.5 = round(median(v) - 0.5, 4),
  median_CI_lo = round(med_ci[1], 4), median_CI_hi = round(med_ci[2], 4),
  mean_score = round(mean(v), 4), mean_delta_vs_0.5 = round(mean(v) - 0.5, 4),
  mean_CI_lo = round(mean_ci[1], 4), mean_CI_hi = round(mean_ci[2], 4),
  V_statistic = V, W_plus = V, W_minus = Wm,
  rank_biserial_r = round(r, 4),
  wilcox_p = signif(st$p.value, 4)
)
print(t(res))
write.csv(res, "repro_smoke/gse127797_onesample_effect.csv", row.names = FALSE)
cat("\nsaved: repro_smoke/gse127797_onesample_effect.csv\n")

## 附：5 基因签名同一检验（供 S1.15 表注与平行对照参考）
v5 <- d$s5[!is.na(d$s5)]
st5 <- suppressWarnings(wilcox.test(v5, mu = 0.5))
V5 <- as.numeric(st5$statistic); tot5 <- length(v5) * (length(v5) + 1) / 2
r5 <- (V5 - (tot5 - V5)) / tot5
res5 <- data.frame(cohort = "GSE127797", score = "s5", test = "one-sample Wilcoxon vs mu = 0.5",
  n = length(v5), n_above_0.5 = sum(v5 > 0.5),
  median_score = round(median(v5), 4), median_delta_vs_0.5 = round(median(v5) - 0.5, 4),
  mean_score = round(mean(v5), 4), mean_delta_vs_0.5 = round(mean(v5) - 0.5, 4),
  V_statistic = V5, rank_biserial_r = round(r5, 4), wilcox_p = signif(st5$p.value, 4))
cat("\n--- s5 (5-gene signature) ---\n")
print(t(res5))
write.csv(rbind(res[, c("cohort","score","n","median_score","median_delta_vs_0.5","mean_score","mean_delta_vs_0.5","rank_biserial_r","wilcox_p")],
                res5[, c("cohort","score","n","median_score","median_delta_vs_0.5","mean_score","mean_delta_vs_0.5","rank_biserial_r","wilcox_p")]),
          "repro_smoke/gse127797_onesample_effect_both.csv", row.names = FALSE)
cat("\nsaved: repro_smoke/gse127797_onesample_effect_both.csv\n")
cat("\nR version:", R.version.string, "\n")
