## 52d_SLE_vs_otherKD_composition.R
## Purpose: 回应"『SLE vs 其他肾病合并』是否包含 DN"——
##   1) 给出 GPL24120 子集内合并对照的确切病种构成与例数
##   2) 计算含 DN（88 例）与排除 DN（83 例）两种口径下的 AUC、分层 bootstrap 95% CI 与 Wilcoxon P
##      打分列同时给出 s268 与 s5（5 基因签名）
## 同口径：B = 1000，seed = 123，分层重采样，2.5%/97.5% 分位数
## Input:  disease_specificity_scores.csv（旧工作区）
## Output: repro_smoke/SLE_vs_otherKD_composition.csv（ASCII 路径，后 cp 至 F 盘）

setwd("C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59")
sc <- read.csv("disease_specificity_scores.csv", check.names = FALSE)
d  <- sc[sc$cohort == "GSE104948" & sc$platform == "GPL24120", ]

cat("=== GPL24120 子集病种构成 ===\n")
print(table(d$group))

auc_mw <- function(case, ctrl) {
  W <- suppressWarnings(wilcox.test(case, ctrl)$statistic)
  as.numeric(W) / (length(case) * length(ctrl))
}
boot_strat_auc <- function(case, ctrl, B = 1000, seed = 123) {
  set.seed(seed); a <- numeric(B)
  for (b in seq_len(B)) {
    a[b] <- auc_mw(sample(case, length(case), replace = TRUE),
                   sample(ctrl, length(ctrl), replace = TRUE))
  }
  quantile(a, c(0.025, 0.975), na.rm = TRUE)
}

kd_all <- c("IgAN", "MGN", "HTN", "MCD", "FSGS", "DN", "TMD", "FSGS_MCD", "RPGN")
kd_exDN <- setdiff(kd_all, "DN")

res <- data.frame()
for (score in c("s268", "s5")) {
  cs <- d[[score]][d$group == "SLE"]
  for (tag in c("with_DN", "excl_DN")) {
    grp <- if (tag == "with_DN") kd_all else kd_exDN
    ct  <- d[[score]][d$group %in% grp]
    obs <- auc_mw(cs, ct)
    ci  <- boot_strat_auc(cs, ct)
    pv  <- suppressWarnings(wilcox.test(cs, ct)$p.value)
    res <- rbind(res, data.frame(
      score = score, contrast = tag,
      ctrl_groups = paste(grp[d$group %in% grp][0 + 1:0], collapse = "") -> tmp,
      n_case = length(cs), n_ctrl = length(ct),
      AUC = round(obs, 4), CI_lo = round(ci[1], 4), CI_hi = round(ci[2], 4),
      wilcox_p = signif(pv, 4), row.names = NULL))
  }
}
## 补上对照组的实际病种串（上面 tmp 仅为占位）
fix <- function(score, tag) {
  grp <- if (tag == "with_DN") kd_all else kd_exDN
  tb  <- table(d$group[d$group %in% grp])
  paste(sprintf("%s%d", names(tb), as.integer(tb)), collapse = "+")
}
res$ctrl_composition <- mapply(fix, res$score, res$contrast)
res$ctrl_groups <- NULL
print(res, row.names = FALSE)

## 排除 DN 后的 AUC 变化量
for (score in c("s268", "s5")) {
  a1 <- res$AUC[res$score == score & res$contrast == "with_DN"]
  a2 <- res$AUC[res$score == score & res$contrast == "excl_DN"]
  cat(sprintf("%s: 含 DN = %.4f，排除 DN = %.4f，ΔAUC = %+.4f\n", score, a1, a2, a2 - a1))
}

write.csv(res, "repro_smoke/SLE_vs_otherKD_composition.csv", row.names = FALSE)
cat("\nsaved: repro_smoke/SLE_vs_otherKD_composition.csv\n")
cat("\nR version:", R.version.string, "\n")
