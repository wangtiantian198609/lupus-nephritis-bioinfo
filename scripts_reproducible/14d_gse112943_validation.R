# 14d_gse112943_validation.R
# GSE112943 (14 LN + 7 KidneyControl, GPL10558 whole-transcriptome) 独立验证
# 方法: 与 14c 完全一致的特征打分 (score_mat) + 随机基因负对照
# 关键区别: 本验证集同平台(GPL10558)、同组织(whole kidney), 无平台混杂 -> AUC 若高且随机对照通过, 即为真实生物学证据
suppressMessages({library(pROC)})

setwd("C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59")
GEO <- "geo_search"
OUT <- "repro_smoke"

# ---------- 1. 读数据 ----------
X <- read.csv(file.path(GEO, "GSE112943_kidney21_gene_matrix.csv"), row.names = 1, check.names = FALSE)
cat(sprintf("Matrix: %d genes x %d samples\n", nrow(X), ncol(X)))
stopifnot(ncol(X) == 21)
grp <- c(rep("KC", 7), rep("LN", 14))  # 列顺序: KC1-7, LN1-14
stopifnot(all(colnames(X) == c(paste0("KC", 1:7), paste0("LN", 1:14))))

sig <- read.csv("repro_smoke/validation_signature_genes.csv", check.names = FALSE)
up   <- sig$gene[sig$logFC > 0]
down <- sig$gene[sig$logFC < 0]
up   <- up[up %in% rownames(X)]
down <- down[down %in% rownames(X)]
cat(sprintf("Signature coverage: up %d/253, down %d/15 (total %d/268)\n",
            length(up), length(down), length(up) + length(down)))

# ---------- 2. 打分函数 (与 14c 相同: 样本内 rank) ----------
score_mat <- function(Xm, up_genes, down_genes) {
  apply(Xm, 2, function(x) {
    r <- rank(x)
    mean(r[rownames(Xm) %in% up_genes]) - mean(r[rownames(Xm) %in% down_genes])
  })
}

auc_mw <- function(score, grp, pos = "LN") {
  s_pos <- score[grp == pos]; s_neg <- score[grp != pos]
  W <- suppressWarnings(wilcox.test(s_pos, s_neg)$statistic)
  as.numeric(W) / (length(s_pos) * length(s_neg))
}

# ---------- 3. 观测打分 & AUC ----------
score_obs <- score_mat(X, up, down)
auc_obs  <- auc_mw(score_obs, grp)
cat(sprintf("\nObserved: AUC = %.4f (LN n=14 vs KC n=7)\n", auc_obs))
cat("Scores (KC first):", sprintf("%.2f", score_obs[grp == "KC"]), "\n")
cat("Scores (LN first):", sprintf("%.2f", score_obs[grp == "LN"]), "\n")
cat(sprintf("KC mean %.2f (sd %.2f) | LN mean %.2f (sd %.2f)\n",
            mean(score_obs[grp == "KC"]), sd(score_obs[grp == "KC"]),
            mean(score_obs[grp == "LN"]), sd(score_obs[grp == "LN"])))

# ---------- 4. 随机基因负对照 (保持真实标签, 随机等大小基因集) ----------
set.seed(20260818)
B <- 1000
n_up <- length(up); n_dn <- length(down)
auc_null <- numeric(B)
for (b in 1:B) {
  up_r   <- sample(rownames(X), n_up)
  down_r <- sample(rownames(X), n_dn)
  s_r <- score_mat(X, up_r, down_r)
  auc_null[b] <- auc_mw(s_r, grp)
}
p_perm <- mean(auc_null >= auc_obs)
z <- (auc_obs - mean(auc_null)) / sd(auc_null)
q95 <- quantile(auc_null, 0.95); q99 <- quantile(auc_null, 0.99)
cat(sprintf("\nNull (B=%d, same sample sizes, true labels): mean=%.4f sd=%.4f\n", B, mean(auc_null), sd(auc_null)))
cat(sprintf("Null 95%%=%.4f 99%%=%.4f | observed=%.4f | z=%.2f | p_perm=%.3f\n",
            q95, q99, auc_obs, z, p_perm))
cat(sprintf("Random sets with AUC>=0.90: %.1f%%\n",
            100 * mean(auc_null >= 0.90)))

# ---------- 5. 输出图 ----------
png(file.path(OUT, "gse112943_validation_null.png"), width = 900, height = 650, res = 110)
hist(auc_null, breaks = 40, col = "gray85", border = "gray60",
     main = "GSE112943 validation: random-gene null vs observed AUC\n(14 LN vs 7 KC, GPL10558 whole kidney)",
     xlab = "AUC", xlim = range(c(auc_null, auc_obs)))
abline(v = auc_obs, col = "red", lwd = 3)
abline(v = q95, col = "blue", lwd = 2, lty = 2)
abline(v = q99, col = "purple", lwd = 2, lty = 2)
legend("topright",
       c(sprintf("observed AUC=%.3f", auc_obs),
         sprintf("null 95%%=%.3f", q95), sprintf("null 99%%=%.3f", q99),
         sprintf("p_perm=%.3f", p_perm)),
       col = c("red", "blue", "purple", "black"), lwd = c(3, 2, 2, NA), lty = c(1, 2, 2, NA), cex = 0.9)
dev.off()
cat("saved:", file.path(OUT, "gse112943_validation_null.png"), "\n")

# ---------- 6. 结果落盘 ----------
res <- c(
  dataset = "GSE112943 (GPL10558 whole kidney)",
  samples = "14 LN + 7 KidneyControl = 21",
  coverage_total = sprintf("%d/268 (%.1f%%)", length(up) + length(down), 100 * (length(up) + length(down)) / 268),
  coverage_down = sprintf("%d/15 (%.1f%%)", length(down), 100 * length(down) / 15),
  auc_observed = sprintf("%.4f", auc_obs),
  null_mean = sprintf("%.4f", mean(auc_null)),
  null_sd = sprintf("%.4f", sd(auc_null)),
  null_q95 = sprintf("%.4f", q95),
  null_q99 = sprintf("%.4f", q99),
  z = sprintf("%.2f", z),
  p_perm = sprintf("%.3f", p_perm),
  pct_random_ge09 = sprintf("%.1f%%", 100 * mean(auc_null >= 0.90)),
  score_KC = paste(sprintf("%.2f", score_obs[grp == "KC"]), collapse = ","),
  score_LN = paste(sprintf("%.2f", score_obs[grp == "LN"]), collapse = ",")
)
writeLines(sprintf("%s = %s", names(res), res),
           file.path(OUT, "gse112943_validation_results.txt"))
# ---------- 7. 与 59 例跨平台验证集的对比图 ----------
png(file.path(OUT, "validation_evidence_comparison.png"), width = 1100, height = 700, res = 110)
par(mar = c(5, 5, 5, 2) + 0.1)
datasets <- c("59-case cross-platform\n(GPL24299 + GPL11670)", "GSE112943 same-platform\n(GPL10558 whole kidney)")
obs_auc  <- c(0.9959, auc_obs)
q95s     <- c(1.0000, as.numeric(q95))
p_perms  <- c(0.205, p_perm)
pct_ge09 <- c(35.2, 100 * mean(auc_null >= 0.90))

plot(1:2, obs_auc, pch = 19, col = c("red", "darkgreen"), cex = 4,
     ylim = c(0, 1.15), xlim = c(0.6, 2.4), xaxt = "n", xlab = "", ylab = "AUC",
     main = "Validation evidence comparison\n(random-gene null, true labels, B=1000)")
axis(1, at = 1:2, labels = datasets)
abline(h = 0.5, col = "gray", lty = 2)

# null 95% 分位
points(1:2, q95s, pch = 4, col = "blue", cex = 2.5, lwd = 2)
segments(1:2, 0.5, 1:2, q95s, col = "blue", lty = 2, lwd = 1.5)

# 数值标签
text(1, obs_auc[1] + 0.09, sprintf("obs = %.3f\nnull 95%% = %.3f\np_perm = %.3f\n%.1f%% random >=0.9",
            obs_auc[1], q95s[1], p_perms[1], pct_ge09[1]), cex = 0.95, col = "red")
text(2, obs_auc[2] + 0.09, sprintf("obs = %.3f\nnull 95%% = %.3f\np_perm = %.3f\n%.1f%% random >=0.9",
            obs_auc[2], q95s[2], p_perms[2], pct_ge09[2]), cex = 0.95, col = "darkgreen")

legend("bottomright", legend = c("observed AUC", "random-gene null 95% quantile"),
       pch = c(19, 4), col = c("black", "blue"), pt.cex = c(2, 1.5), cex = 0.95)
dev.off()
cat("saved:", file.path(OUT, "validation_evidence_comparison.png"), "\n")

cat("\n[GSE112943 validation complete]\n")
