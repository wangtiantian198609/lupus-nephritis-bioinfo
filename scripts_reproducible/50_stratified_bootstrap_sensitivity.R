## 50_stratified_bootstrap_sensitivity.R
## 目的: 对 GSE112943 主验证 AUC 的 bootstrap CI 做重采样策略敏感性复算
##       混合(非分层) vs 分层(组内)重采样, B=1000, seed=123, 2.5%/97.5% 分位数
## 输入: p1_gse112943_sample_scores.csv (sample, label, s268, s5)
## 输出: repro_smoke/stratified_bootstrap_sensitivity.csv

setwd(utils::shortPathName("F:/2026.8.16起博士课题返工"))

d <- read.csv("p1_gse112943_sample_scores.csv", stringsAsFactors = FALSE)
grp <- ifelse(d$label == "LN", 1L, 0L)

auc_mw <- function(score, g) {
  s1 <- score[g == 1]; s0 <- score[g == 0]
  W <- suppressWarnings(wilcox.test(s1, s0)$statistic)
  as.numeric(W) / (length(s1) * length(s0))
}

boot_mixed <- function(score, g, B = 1000, seed = 123) {
  set.seed(seed)
  n <- length(g); a <- numeric(B)
  for (b in seq_len(B)) {
    idx <- sample(n, n, replace = TRUE)
    if (length(unique(g[idx])) < 2) { a[b] <- NA; next }
    a[b] <- auc_mw(score[idx], g[idx])
  }
  quantile(a, c(0.025, 0.975), na.rm = TRUE)
}

boot_strat <- function(score, g, B = 1000, seed = 123) {
  set.seed(seed)
  i1 <- which(g == 1); i0 <- which(g == 0); a <- numeric(B)
  for (b in seq_len(B)) {
    idx <- c(sample(i1, length(i1), replace = TRUE),
             sample(i0, length(i0), replace = TRUE))
    a[b] <- auc_mw(score[idx], g[idx])
  }
  quantile(a, c(0.025, 0.975), na.rm = TRUE)
}

res <- data.frame()
for (v in c("s268", "s5")) {
  sc <- d[[v]]
  obs <- auc_mw(sc, grp)
  m <- boot_mixed(sc, grp)
  s <- boot_strat(sc, grp)
  res <- rbind(res, data.frame(
    score = v, n_LN = sum(grp == 1), n_KC = sum(grp == 0),
    AUC_obs = round(obs, 4),
    mixed_CI_lo = round(m[1], 4), mixed_CI_hi = round(m[2], 4),
    strat_CI_lo = round(s[1], 4), strat_CI_hi = round(s[2], 4),
    row.names = NULL))
}
print(res)
write.csv(res, "repro_smoke/stratified_bootstrap_sensitivity.csv", row.names = FALSE)
cat("saved: repro_smoke/stratified_bootstrap_sensitivity.csv\n")
