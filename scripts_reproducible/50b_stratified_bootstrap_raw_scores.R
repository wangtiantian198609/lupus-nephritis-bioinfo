## 50b_stratified_bootstrap_raw_scores.R
## 目的: 原始打分口径 (S = mean(rank_up) - mean(rank_down)) 的 GSE112943 bootstrap CI
##       混合 vs 分层重采样成对比较 (B=1000, seed=123, 2.5%/97.5% 分位数)
##       打分函数与 14d_gse112943_validation.R 完全一致
## 输出: repro_smoke/stratified_bootstrap_raw_scores.csv

setwd("C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59")

X <- read.csv("geo_search/GSE112943_kidney21_gene_matrix.csv", row.names = 1, check.names = FALSE)
grp <- c(rep("KC", 7), rep("LN", 14))
stopifnot(all(colnames(X) == c(paste0("KC", 1:7), paste0("LN", 1:14))))

sig <- read.csv("repro_smoke/validation_signature_genes.csv", check.names = FALSE)
up   <- sig$gene[sig$logFC > 0]; up   <- up[up %in% rownames(X)]
down <- sig$gene[sig$logFC < 0]; down <- down[down %in% rownames(X)]
sig5 <- c("IFI44", "ISG20", "GATA3", "PARP12", "TGFBI")
sig5 <- intersect(sig5, rownames(X))

score_mat <- function(Xm, up_genes, down_genes) {
  apply(Xm, 2, function(x) {
    r <- rank(x)
    mu <- mean(r[rownames(Xm) %in% up_genes])
    if (length(down_genes) == 0) return(mu)
    mu - mean(r[rownames(Xm) %in% down_genes])
  })
}
s268_raw <- score_mat(X, up, down)
s5_raw   <- score_mat(X, sig5, character(0))

auc_mw <- function(score, g, pos = "LN") {
  s1 <- score[g == pos]; s0 <- score[g != pos]
  W <- suppressWarnings(wilcox.test(s1, s0)$statistic)
  as.numeric(W) / (length(s1) * length(s0))
}
boot_mixed <- function(score, g, B = 1000, seed = 123) {
  set.seed(seed); n <- length(g); a <- numeric(B)
  for (b in seq_len(B)) {
    idx <- sample(n, n, replace = TRUE)
    if (length(unique(g[idx])) < 2) { a[b] <- NA; next }
    a[b] <- auc_mw(score[idx], g[idx])
  }
  quantile(a, c(0.025, 0.975), na.rm = TRUE)
}
boot_strat <- function(score, g, B = 1000, seed = 123) {
  set.seed(seed); i1 <- which(g == "LN"); i0 <- which(g == "KC"); a <- numeric(B)
  for (b in seq_len(B)) {
    idx <- c(sample(i1, length(i1), replace = TRUE), sample(i0, length(i0), replace = TRUE))
    a[b] <- auc_mw(score[idx], g[idx])
  }
  quantile(a, c(0.025, 0.975), na.rm = TRUE)
}

res <- data.frame()
for (v in c("s268_raw", "s5_raw")) {
  sc <- get(v)
  m <- boot_mixed(sc, grp); s <- boot_strat(sc, grp)
  res <- rbind(res, data.frame(
    score = v, AUC_obs = round(auc_mw(sc, grp), 4),
    mixed_CI_lo = round(m[1], 4), mixed_CI_hi = round(m[2], 4),
    strat_CI_lo = round(s[1], 4), strat_CI_hi = round(s[2], 4), row.names = NULL))
}
print(res)
write.csv(res, "repro_smoke/stratified_bootstrap_raw_scores.csv", row.names = FALSE)
cat("saved: repro_smoke/stratified_bootstrap_raw_scores.csv\n")
