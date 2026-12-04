## ============================================================
## CCP 关键图重绘: CDF + delta area + consensus heatmap
## 脚本 25d: ccp_figures.R
## ============================================================
args <- commandArgs(trailingOnly = TRUE)
BASE <- ifelse(is.na(args[1]), "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59", args[1])

suppressMessages(library(ConsensusClusterPlus))
suppressMessages(library(pheatmap))
suppressMessages(library(RColorBrewer))

results <- readRDS(file.path(BASE, "ccp_results_k2to6.rds"))
cluster_tab <- read.csv(file.path(BASE, "ccp_样本亚型分配.csv"), stringsAsFactors = FALSE)
k_opt <- length(unique(cluster_tab$Cluster))
cat("最佳 k =", k_opt, "\n")

## ---- 1. CDF 曲线 (k=2..6) ----
png(file.path(BASE, "ccp_CDF曲线.png"), width = 1400, height = 900, res = 150)
cols <- brewer.pal(6, "Set1")
plot(NULL, xlim = c(0, 1), ylim = c(0, 1), xlab = "Consensus index", ylab = "CDF",
     main = "Consensus CDF (k=2..6)", cex.lab = 1.2, cex.axis = 1.1)
for (k in 2:6) {
  cm <- results[[k]]$consensusMatrix
  f <- ecdf(cm[lower.tri(cm)])
  x <- seq(0, 1, length.out = 200)
  lines(x, f(x), col = cols[k - 1], lwd = 2)
}
legend("topleft", paste0("k=", 2:6), col = cols, lwd = 2, cex = 0.9,
       bty = "n", bg = "white", box.col = NA, inset = c(0.02, 0.02))
dev.off()
cat("已保存: ccp_CDF曲线.png\n")

## ---- 2. delta area 曲线 ----
png(file.path(BASE, "ccp_delta_area曲线.png"), width = 1400, height = 900, res = 150)
areas <- sapply(2:6, function(k) {
  cm <- results[[k]]$consensusMatrix
  f <- ecdf(cm[lower.tri(cm)])
  x <- seq(0, 1, length.out = 500)
  y <- f(x)
  ## 梯形积分
  sum(diff(x) * (y[-1] + y[-length(y)]) / 2)
})
delta <- c(NA, diff(areas))
par(mar = c(5, 5, 4, 2) + 0.3)
plot(2:6, delta, type = "b", pch = 19, col = "darkred", lwd = 2, xaxt = "n",
     xlab = "k", ylab = "Delta area", main = "Delta Area (relative change in CDF area)")
axis(1, at = 2:6)
points(k_opt, delta[k_opt - 1], col = "red", pch = 19, cex = 2)
text(k_opt, delta[k_opt - 1], paste0("  k=", k_opt, " (selected)"), pos = 3, col = "red")
dev.off()
cat("已保存: ccp_delta_area曲线.png\n")

## ---- 3. 最佳 k 的 consensus matrix 热图 ----
cm <- results[[k_opt]]$consensusMatrix
## consensusMatrix 无行名/列名, 用 consensusClass 的 names 补充 (顺序一致)
cl <- results[[k_opt]]$consensusClass
rownames(cm) <- colnames(cm) <- names(cl)
clusters <- setNames(cluster_tab$Cluster, cluster_tab$Sample)
## 按 cm 的 rownames 对齐亚型
clusters_cm <- clusters[rownames(cm)]
ord <- order(clusters_cm)
cm_ord <- cm[ord, ord]
anno <- data.frame(Subtype = factor(paste0("C", clusters_cm[ord])))
rownames(anno) <- rownames(cm_ord)
anno_colors <- list(Subtype = c(
  "C1" = "#E64B35", "C2" = "#4DBBD5", "C3" = "#00A087",
  "C4" = "#3C5488", "C5" = "#F39B7F", "C6" = "#8491B4"
))
png(file.path(BASE, "ccp_consensus矩阵热图_k5.png"), width = 1400, height = 1200, res = 150)
pheatmap(cm_ord,
         annotation_col = anno, annotation_row = anno,
         annotation_colors = anno_colors,
         cluster_rows = FALSE, cluster_cols = FALSE,
         color = colorRampPalette(c("white", "#F7FBFF", "#2171B5"))(100),
         main = paste0("Consensus Matrix (k=", k_opt, ")"),
         show_colnames = TRUE, show_rownames = TRUE,
         fontsize = 8, fontsize_row = 7, fontsize_col = 7,
         angle_col = 45,
         legend = TRUE, border_color = NA)
dev.off()
cat("已保存: ccp_consensus矩阵热图_k5.png\n")

cat("\n=== CCP 关键图重绘完成 ===\n")
