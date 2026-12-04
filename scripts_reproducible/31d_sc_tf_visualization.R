# =============================================================================
# 31d_sc_tf_visualization.R — 单细胞 TF 活性可视化
# 输入: sc_tf_aucell_activity.csv, sc_tf_celltype_mean.csv, sc_tf_KW_celltype.csv,
#       sc_tf_bulk_sc_comparison.csv, Seurat 对象 (X/Y 坐标)
# 输出: sc_tf_heatmap_kw_top50.png (判别TF热图)
#       sc_tf_heatmap_bulk_sig.png (bulk差异TF热图, 按方向分组)
#       sc_tf_celltype_bulkcor_bar.png (细胞类型-bulk相关性条形图)
#       sc_tf_umap_key_tfs.png (关键TF UMAP overlay)
#       sc_tf_lineage_boxplot.png (关键TF谱系箱线图)
# =============================================================================
suppressPackageStartupMessages({
  library(Seurat); library(pheatmap); library(ggplot2)
})
setwd("C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59")
options(stringsAsFactors = FALSE)

obj <- readRDS("F:/2026.8.16起博士课题返工/AMP_SLE_seurat_with_scores.rds")
meta <- obj@meta.data
meta$lineage <- sub("^([A-Z]+).*", "\\1", meta$cell_type)
ct_levels <- sort(unique(meta$cell_type))

auc <- read.csv("sc_tf_aucell_activity.csv", row.names = 1)
ct_mean <- read.csv("sc_tf_celltype_mean.csv", row.names = 1)
kw_res <- read.csv("sc_tf_KW_celltype.csv")
comp <- read.csv("sc_tf_bulk_sc_comparison.csv")
lin_mean <- read.csv("sc_tf_lineage_mean.csv", row.names = 1)

# 细胞类型排序: 按谱系分组
lineage_of <- sub("^([A-Z]+).*", "\\1", ct_levels)
ct_sorted <- ct_levels[order(lineage_of, ct_levels)]
ann_row <- data.frame(lineage = sub("^([A-Z]+).*", "\\1", ct_sorted),
                      row.names = ct_sorted)
ann_colors <- list(lineage = c(
  CB = "#E41A1C", CD = "#377EB8", CE = "#4DAF4A", CM = "#984EA3", CT = "#FF7F00"))

# ---------- 图1: KW 判别 TF Top50 热图 ----------
top50 <- head(kw_res$TF, 50)
mat1 <- as.matrix(t(ct_mean[top50, ct_sorted]))  # celltype x TF (z-score by TF)
mat1z <- t(scale(t(mat1)))  # 不对: 先对每 TF z-score 再转置
# 正确: 每 TF (列) 跨细胞类型 z-score
mat1 <- as.matrix(ct_mean[top50, ct_sorted])
mat1z <- scale(mat1)  # 列中心化
rownames(mat1z) <- top50
png("sc_tf_heatmap_kw_top50.png", width = 1400, height = 1600, res = 150)
pheatmap(mat1z,
         cluster_cols = FALSE,  # 保持细胞类型排序
         annotation_col = ann_row, annotation_colors = ann_colors,
         color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
         border_color = NA, fontsize_row = 6, fontsize_col = 7,
         main = "Top 50 cell-type-discriminative TFs (AUCell activity, z-score)")
dev.off()
cat("图1完成: sc_tf_heatmap_kw_top50.png\n")

# ---------- 图2: bulk 差异 TF 热图 (按方向分组, 显著+KW显著) ----------
sig_both <- comp[!is.na(comp$KW_FDR) & comp$KW_FDR < 0.05, ]
cat("bulk显著且单细胞KW显著 TF:", nrow(sig_both), "\n")
# 上调取 NES 排序前40, 下调前40
up_tfs <- head(sig_both$TF[sig_both$bulk_dir == "up"][order(-sig_both$bulk_logFC[sig_both$bulk_dir == "up"])], 40)
dn_tfs <- head(sig_both$TF[sig_both$bulk_dir == "down"][order(sig_both$bulk_logFC[sig_both$bulk_dir == "down"])], 40)
sel_tfs <- c(up_tfs, dn_tfs)
if (length(sel_tfs) > 0) {
  mat2 <- as.matrix(ct_mean[sel_tfs, ct_sorted])
  mat2z <- scale(mat2); rownames(mat2z) <- sel_tfs
  ann_row2 <- data.frame(bulk_dir = c(rep("LN_up", length(up_tfs)), rep("LN_down", length(dn_tfs))),
                         row.names = sel_tfs)
  png("sc_tf_heatmap_bulk_sig.png", width = 1400, height = 1800, res = 150)
  pheatmap(mat2z,
           cluster_cols = FALSE,
           annotation_col = ann_row, annotation_row = ann_row2,
           annotation_colors = c(ann_colors, list(bulk_dir = c(LN_up = "#D6604D", LN_down = "#4393C3"))),
           color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
           border_color = NA, fontsize_row = 6, fontsize_col = 7,
           gaps_row = length(up_tfs),
           main = "Bulk LN differential TFs with scRNA KW significance (AUCell, z-score)")
  dev.off()
  cat("图2完成: sc_tf_heatmap_bulk_sig.png\n")
}

# ---------- 图3: 细胞类型-bulk 相关性条形图 ----------
ctcor <- read.csv("sc_tf_celltype_bulkcor.csv")
ctcor$lineage <- sub("^([A-Z]+).*", "\\1", ctcor$cell_type)
ctcor <- ctcor[order(ctcor$rho), ]
ctcor$cell_type <- factor(ctcor$cell_type, levels = ctcor$cell_type)
p3 <- ggplot(ctcor, aes(x = rho, y = cell_type, fill = rho)) +
  geom_col() +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  theme_bw(base_size = 11) +
  labs(title = "Spearman rho: cell-type TF activity vs bulk LN logFC",
       subtitle = "Higher rho = cell type's TF activity profile matches LN-upregulated TF program",
       x = "Spearman rho", y = NULL)
ggsave("sc_tf_celltype_bulkcor_bar.png", p3, width = 8, height = 7, dpi = 200)
cat("图3完成: sc_tf_celltype_bulkcor_bar.png\n")

# ---------- 图4: 关键 TF UMAP overlay ----------
key_tfs <- c("IRF9", "STAT2", "SPI1", "PAX5", "IRF7")
key_tfs <- key_tfs[key_tfs %in% rownames(auc)]
n <- length(key_tfs)
ncol_p <- 3; nrow_p <- ceiling(n / ncol_p)
png("sc_tf_umap_key_tfs.png", width = ncol_p * 4.2, height = nrow_p * 4, units = "in", res = 150)
par(mfrow = c(nrow_p, ncol_p), mar = c(3, 3, 2.5, 1))
for (tf in key_tfs) {
  v <- as.numeric(auc[tf, ])
  brk <- quantile(v, c(0.2, 0.8))
  vcol <- ifelse(v < brk[1], "#DEEBF7", ifelse(v > brk[2], "#08519C", "#6BAED6"))
  plot(meta$X, meta$Y, col = vcol, pch = 16, cex = 0.5,
       xlab = "", ylab = "", main = tf, axes = FALSE)
}
dev.off()
cat("图4完成: sc_tf_umap_key_tfs.png\n")

# ---------- 图5: 关键 TF 谱系箱线图 ----------
key5 <- c("IRF9", "STAT2", "SPI1", "PAX5", "RELB", "IRF7")
key5 <- key5[key5 %in% rownames(auc)]
df <- do.call(rbind, lapply(key5, function(tf) {
  data.frame(TF = tf, lineage = meta$lineage, AUC = as.numeric(auc[tf, ]))
}))
df$TF <- factor(df$TF, levels = key5)
p5 <- ggplot(df, aes(x = TF, y = AUC, fill = lineage)) +
  geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.3, linewidth = 0.3) +
  scale_fill_manual(values = c(CB = "#E41A1C", CD = "#377EB8", CE = "#4DAF4A",
                               CM = "#984EA3", CT = "#FF7F00")) +
  theme_bw(base_size = 11) +
  labs(title = "Key TF regulon activity by lineage (AUCell)",
       x = NULL, y = "AUCell AUC score")
ggsave("sc_tf_lineage_boxplot.png", p5, width = 10, height = 5, dpi = 200)
cat("图5完成: sc_tf_lineage_boxplot.png\n")

cat("\n=== 可视化全部完成 ===\n")
