# ============================================================
# 26d_tf_key_boxplots.R
# 关键 TF 活性箱线图：
#   A. LN vs Normal 核心 TF（ISGF3 复合物 + 髓系 + 亚型主调控）
#   B. C4 浆细胞型主调控 TF 在训练集五亚型中的活性
# ============================================================

suppressPackageStartupMessages(library(pheatmap))

act <- read.csv("tf_activity_55.csv", check.names = FALSE)
rownames(act) <- act$TF
act <- act[, -1]
act <- as.matrix(act)
group <- ifelse(grepl("LN", colnames(act)), "LN", "Normal")

core_tf <- c("IRF9", "STAT1", "STAT2", "IRF1", "RUNX1", "SPI1",
             "RELA", "JUN", "IKZF1", "BACH2")
core_tf <- intersect(core_tf, rownames(act))

png("tf_key_boxplots_LN_vs_N.png", width = 1800, height = 1200, res = 200)
par(mfrow = c(2, 5), mar = c(4, 4, 3, 1))
for (tf in core_tf) {
  x1 <- act[tf, group == "LN"]
  x2 <- act[tf, group == "Normal"]
  boxplot(list(LN = x1, Normal = x2), col = c("#F0997B", "#9FE1CB"),
    main = tf, ylab = "TF activity (NES)", outline = FALSE)
  p <- wilcox.test(x1, x2)$p.value
  mtext(sprintf("P=%.2g", p), side = 3, line = 0.2, cex = 0.7, col = "#185FA5")
}
dev.off()
cat("[A] 核心 TF 箱线图已保存:", paste(core_tf, collapse = ", "), "\n")

# B. 亚型箱线图：C4 主调控 TF 在五亚型的活性
cl <- read.csv("ccp_样本亚型分配.csv")
ln_samples <- colnames(act)[group == "LN"]
cl <- cl[cl$Sample %in% ln_samples, ]
cl <- cl[match(ln_samples, cl$Sample), ]
ln_act <- act[, ln_samples, drop = FALSE]

sub_tf <- c("PAX5", "SPIB", "POU2F2", "BCL11A", "MAF", "TBX21", "ARID3A")
sub_tf <- intersect(sub_tf, rownames(ln_act))

png("tf_key_boxplots_subtype.png", width = 1800, height = 1200, res = 200)
par(mfrow = c(2, 4), mar = c(4, 4, 3, 1))
for (tf in sub_tf) {
  vals <- split(ln_act[tf, ], factor(paste0("C", cl$Cluster)))
  boxplot(vals, col = c("#B4B2A9", "#EF9F27", "#B4B2A9", "#7F77DD", "#B4B2A9"),
    main = tf, ylab = "TF activity (NES)", outline = FALSE)
  p <- kruskal.test(ln_act[tf, ], factor(cl$Cluster))$p.value
  mtext(sprintf("KW P=%.2g", p), side = 3, line = 0.2, cex = 0.7, col = "#185FA5")
}
dev.off()
cat("[B] 亚型 TF 箱线图已保存:", paste(sub_tf, collapse = ", "), "\n")
