# ============================================================
# 26c_tf_consistency_test.R
# TF 活性跨队列一致性的严格检验：
#   A. top-N 训练 TF 的方向一致率（强信号是否更可重复）
#   B. 置换检验：双显著 TF 的方向一致率是否显著高于随机
#   C. 一致性图（按显著性着色 + 双显著 TF 标注）
# ============================================================

set.seed(42)
tr <- read.csv("tf_limma_LN_vs_N.csv")
val <- read.csv("tf_val_limma_LN_vs_KC.csv")
common <- intersect(tr$TF, val$TF)
m <- merge(tr[, c("TF", "logFC", "adj.P.Val")],
           val[, c("TF", "logFC", "adj.P.Val")], by = "TF",
           suffixes = c("_train", "_val"))
m <- m[order(abs(m$logFC_train), decreasing = TRUE), ]

# A. top-N 分层
cat("[A] top-N 训练 TF 方向一致率\n")
for (N in c(30, 50, 100, 178)) {
  top <- head(m, N)
  cat(sprintf("  top %3d: 一致率 = %.1f%% (rho = %.3f)\n",
      N, 100 * mean(sign(top$logFC_train) == sign(top$logFC_val)),
      cor(top$logFC_train, top$logFC_val, method = "spearman")))
}

# B. 置换检验：双显著 TF
both <- m[m$adj.P.Val_train < 0.05 & m$adj.P.Val_val < 0.05, ]
obs <- mean(sign(both$logFC_train) == sign(both$logFC_val))
n_both <- nrow(both)
cat(sprintf("\n[B] 双显著 TF: n=%d, 观测一致率 = %.1f%%\n", n_both, 100 * obs))

B <- 10000
null <- numeric(B)
for (b in seq_len(B)) {
  # 随机抽 n_both 个 TF（保持训练集符号），模拟零假设
  idx <- sample(seq_len(nrow(m)), n_both)
  null[b] <- mean(sign(m$logFC_train[idx]) == sign(m$logFC_val[idx]))
}
p_perm <- mean(null >= obs)
cat(sprintf("  置换检验 (B=%d): p = %.4f, null 均值 = %.3f, null 95%% = %.3f\n",
    B, p_perm, mean(null), quantile(null, 0.95)))

# C. 图：一致性散点 + 双显著标注
png("tf_val_consistency_enrichment.png", width = 1600, height = 1500, res = 200)
par(mar = c(5, 5, 3, 2))
cols <- ifelse(m$adj.P.Val_train < 0.05 & m$adj.P.Val_val < 0.05, "#D85A30",
        ifelse(m$adj.P.Val_train < 0.05, "#1D9E75", "#B4B2A9"))
plot(m$logFC_train, m$logFC_val, pch = 20, col = cols,
  xlab = "Train set TF activity logFC (LN vs Normal)",
  ylab = "Validation set TF activity logFC (LN vs KC)",
  main = "Cross-cohort TF activity consistency (n=271 TFs)")
abline(h = 0, v = 0, lty = 2, col = "grey60")
# 标注核心 TF
lab <- c("IRF9", "STAT1", "STAT2", "RUNX1", "RUNX3", "SPI1", "IRF1",
         "PAX5", "SPIB", "POU2F2", "TBX21", "MAF", "BCL11A", "RELB",
         "IRF4", "BACH2", "JUN", "RELA", "FOS", "IKZF1")
lab <- intersect(lab, m$TF)
with(m[m$TF %in% lab, ], text(logFC_train, logFC_val, labels = TF, cex = 0.65, pos = 3, col = "#0C447C"))
legend("bottomright", bty = "n", pch = 20,
  legend = c(paste0("Both significant (", n_both, ")"),
             "Train significant only", "Not significant"),
  col = c("#D85A30", "#1D9E75", "#B4B2A9"))
text(par("usr")[1] + 0.05 * diff(par("usr")[1:2]),
     par("usr")[4] - 0.08 * diff(par("usr")[3:4]),
     labels = paste0("Both sig: n=", n_both, ", concordance=",
                     round(100 * obs, 1), "%, p_perm=", p_perm,
                     "\nAll: rho=", round(cor(m$logFC_train, m$logFC_val,
                       method = "spearman"), 3)),
     adj = 0, cex = 0.8)
dev.off()
cat("\n[C] 一致性富集图已保存\n")

# 输出双显著中方向不一致的 TF（需在论文中讨论）
mismatch <- both[sign(both$logFC_train) != sign(both$logFC_val), ]
mismatch <- mismatch[order(abs(mismatch$logFC_train), decreasing = TRUE), ]
cat("\n方向不一致 TF (top10):", paste(head(mismatch$TF, 10), collapse = ", "), "\n")
