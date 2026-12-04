## =====================================================================
## 22_amp_sle_singlecell_localization.R
## AMP-SLE 单细胞定位：268 签名 + 4 关键模块 AddModuleScore
## =====================================================================
suppressMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(pheatmap)
})

base <- "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"
sc_dir <- "F:/2026.3.16起博士课题攻关/肾小球训练集4加验证集1/肾小球22簇免疫分析6.26-27"

## ── 1. 加载 Seurat 对象 ─────────────────────────────────────
cat("===== 1. 加载 Seurat 对象 =====\n")
seu <- readRDS(file.path(sc_dir, "SLE_Broad_All22_Immune_Seurat_Final.rds"))
cat("维度:", nrow(seu), "基因 x", ncol(seu), "细胞\n")
cat("cell_type 分布:\n")
print(table(seu$cell_type))

## 设置 Idents 为 official cell_type
Idents(seu) <- "cell_type"

## 确保使用 log-normalized data（Seurat v5 standard）
DefaultAssay(seu) <- "RNA"

## ── 2. 准备基因集 ────────────────────────────────────────────
cat("\n===== 2. 准备基因集 =====\n")
## 268 签名
cand <- read.csv(file.path(base, "cand268.csv"))
sig_genes <- as.character(cand$gene)
sig_in <- intersect(sig_genes, rownames(seu))
cat("268签名:", length(sig_genes), "-> 在单细胞中:", length(sig_in),
    sprintf("(%.1f%%)\n", length(sig_in)/length(sig_genes)*100))

## up/down 分子集（从 limma 结果）
up_genes <- as.character(cand$gene[cand$logFC > 0])
dn_genes <- as.character(cand$gene[cand$logFC < 0])
up_in <- intersect(up_genes, rownames(seu))
dn_in <- intersect(dn_genes, rownames(seu))
cat("Up基因:", length(up_genes), "-> 在单细胞中:", length(up_in), "\n")
cat("Down基因:", length(dn_genes), "-> 在单细胞中:", length(dn_in), "\n")

## 4 关键模块
mod <- read.csv(file.path(base, "wgcna_module_kME.csv"))
key_mods <- c("turquoise", "brown", "red", "pink")
module_genes <- list()
for (mk in key_mods) {
  g <- as.character(mod$Gene_Symbol[mod$Module == mk])
  g_in <- intersect(g, rownames(seu))
  module_genes[[mk]] <- g_in
  cat(sprintf("模块 %s: %d -> %d (%.1f%%)\n", mk, length(g), length(g_in),
              length(g_in)/length(g)*100))
}

## ── 3. AddModuleScore ─────────────────────────────────────────
cat("\n===== 3. AddModuleScore =====\n")
## 组合所有基因集
all_sets <- list(
  Signature_268 = sig_in,
  Signature_UP  = up_in,
  Signature_DN  = dn_in,
  Module_turquoise = module_genes$turquoise,
  Module_brown     = module_genes$brown,
  Module_red       = module_genes$red,
  Module_pink      = module_genes$pink
)
cat("基因集大小:\n")
for (nm in names(all_sets)) cat(sprintf("  %s: %d\n", nm, length(all_sets[[nm]])))

## 运行 AddModuleScore
seu <- AddModuleScore(seu, features = all_sets, name = "AMP_", seed = 42)

## 获取得分列名（AddModuleScore 自动加数字后缀）
score_cols <- paste0("AMP_", 1:length(all_sets))
names(score_cols) <- names(all_sets)
cat("得分列名:", paste(score_cols, collapse=", "), "\n")

## 重命名为可读列名
for (i in seq_along(all_sets)) {
  old_name <- paste0("AMP_", i)
  new_name <- names(all_sets)[i]
  seu@meta.data[[new_name]] <- seu@meta.data[[old_name]]
}
cat("重命名完成\n")

## ── 4. 按细胞类型汇总得分 ─────────────────────────────────────
cat("\n===== 4. 按细胞类型汇总 =====\n")
score_names <- names(all_sets)
meta <- seu@meta.data
agg <- meta %>% group_by(cell_type) %>%
  summarise(across(all_of(score_names), list(mean = mean, median = median, sd = sd)), .groups = "drop")

## 简化：只保留 mean
mean_scores <- meta %>% group_by(cell_type) %>%
  summarise(across(all_of(score_names), mean), .groups = "drop") %>%
  as.data.frame()
cat("Mean scores by cell type:\n")
print(mean_scores)

## 写出
write.csv(mean_scores, file.path(base, "amp_sle_celltype_scores.csv"), row.names = FALSE)

## ── 5. 按大类汇总 ─────────────────────────────────────────────
cat("\n===== 5. 按大类汇总 =====\n")
## AMP-SLE 官方大类映射
## CM = Monocytes/Macrophages, CT = T cells, CB = B cells, CD = Dendritic, CE = Epithelial
big_class <- function(ct) {
  if (grepl("^CM", ct)) return("Macrophage/Mono")
  if (grepl("^CT", ct)) return("T cell")
  if (grepl("^CB", ct)) return("B cell/Plasma")
  if (grepl("^CD", ct)) return("DC")
  if (grepl("^CE", ct)) return("Epithelial/Endo")
  return("Other")
}
meta$big_class <- sapply(as.character(meta$cell_type), big_class)
big_scores <- meta %>% group_by(big_class) %>%
  summarise(across(all_of(score_names), mean), .groups = "drop") %>%
  as.data.frame()
cat("Mean scores by big class:\n")
print(big_scores)
write.csv(big_scores, file.path(base, "amp_sle_bigclass_scores.csv"), row.names = FALSE)

## ── 6. UMAP 可视化 ────────────────────────────────────────────
cat("\n===== 6. UMAP 可视化 =====\n")
## 6a. UMAP by cell_type
p1 <- DimPlot(seu, reduction = "umap", group.by = "cell_type", label = TRUE, label.size = 3) +
  ggtitle("AMP-SLE 22 Clusters") + theme(legend.position = "right")
ggsave(file.path(base, "AMP_SLE_UMAP_22clusters.png"), p1, width = 10, height = 8, dpi = 200)

## 6b. FeaturePlot for each score
for (nm in score_names) {
  p <- FeaturePlot(seu, features = nm, reduction = "umap") +
    ggtitle(nm) + theme(plot.title = element_text(hjust = 0.5, size = 12))
  ggsave(file.path(base, sprintf("AMP_SLE_UMAP_%s.png", nm)), p, width = 8, height = 7, dpi = 200)
  cat("  保存:", nm, "\n")
}

## ── 7. 小提琴图（按细胞类型）─────────────────────────────────
cat("\n===== 7. 小提琴图 =====\n")
for (nm in score_names) {
  p <- VlnPlot(seu, features = nm, group.by = "cell_type", pt.size = 0.1) +
    ggtitle(nm) + theme(plot.title = element_text(hjust = 0.5, size = 12),
                        axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
  ggsave(file.path(base, sprintf("AMP_SLE_VlnPlot_%s.png", nm)), p, width = 12, height = 6, dpi = 200)
  cat("  保存:", nm, "\n")
}

## ── 8. 热图（细胞类型 × 得分）───────────────────────────────
cat("\n===== 8. 热图 =====\n")
## 8a. 细胞类型 × 7 个得分
mat <- as.matrix(mean_scores[, score_names])
rownames(mat) <- mean_scores$cell_type
## 按 mean 排序
ord <- order(rowMeans(mat), decreasing = TRUE)
mat <- mat[ord, ]

## Z-score by column for visualization
mat_z <- t(scale(t(mat)))
bk <- seq(-2, 2, length.out = 100)

png(file.path(base, "amp_sle_heatmap_celltype.png"), width = 1200, height = 900, res = 150)
pheatmap(mat_z,
         cluster_rows = FALSE, cluster_cols = FALSE,
         color = colorRampPalette(c("#2166AC", "#67A9CF", "#F7F7F7", "#EF8A62", "#B2182B"))(100),
         breaks = bk,
         display_numbers = round(mat, 2),
         fontsize_number = 8,
         main = "268 Signature & 4 Module Scores by Cell Type",
         fontsize_row = 9, fontsize_col = 10)
dev.off()
cat("热图保存完成\n")

## 8b. 大类 × 7 个得分
mat2 <- as.matrix(big_scores[, score_names])
rownames(mat2) <- big_scores$big_class
mat2_z <- t(scale(t(mat2)))
bk2 <- seq(-2, 2, length.out = 100)

png(file.path(base, "amp_sle_heatmap_bigclass.png"), width = 1000, height = 600, res = 150)
pheatmap(mat2_z,
         cluster_rows = FALSE, cluster_cols = FALSE,
         color = colorRampPalette(c("#2166AC", "#67A9CF", "#F7F7F7", "#EF8A62", "#B2182B"))(100),
         breaks = bk2,
         display_numbers = round(mat2, 2),
         fontsize_number = 9,
         main = "Signature Scores by Major Cell Lineage",
         fontsize_row = 11, fontsize_col = 10)
dev.off()
cat("大类热图保存完成\n")

## ── 9. Kruskal-Wallis 检验（各细胞类型间差异）──────────────
cat("\n===== 9. 统计检验 =====\n")
kw_results <- data.frame(score = character(), kw_stat = numeric(), kw_p = numeric(), stringsAsFactors = FALSE)
for (nm in score_names) {
  kw <- kruskal.test(meta[[nm]] ~ as.factor(meta$cell_type))
  kw_results <- rbind(kw_results, data.frame(score = nm, kw_stat = kw$statistic, kw_p = kw$p.value))
}
kw_results$kw_FDR <- p.adjust(kw_results$kw_p, method = "BH")
cat("Kruskal-Wallis 检验:\n")
print(kw_results)
write.csv(kw_results, file.path(base, "amp_sle_kw_test.csv"), row.names = FALSE)

## ── 10. 大类间 Wilcoxon 检验（每个大类 vs 其余）────────────
cat("\n===== 10. 大类间 Wilcoxon =====\n")
wil_results <- list()
for (nm in score_names) {
  for (bc in unique(meta$big_class)) {
    in_group <- meta[[nm]][meta$big_class == bc]
    out_group <- meta[[nm]][meta$big_class != bc]
    if (length(in_group) > 5 && length(out_group) > 5) {
      wt <- wilcox.test(in_group, out_group)
      wil_results[[length(wil_results)+1]] <- data.frame(
        score = nm, big_class = bc,
        mean_in = mean(in_group), mean_out = mean(out_group),
        delta = mean(in_group) - mean(out_group),
        wilcox_p = wt$p.value
      )
    }
  }
}
wil_df <- do.call(rbind, wil_results)
wil_df$wilcox_FDR <- p.adjust(wil_df$wilcox_p, method = "BH")
wil_df <- wil_df[order(wil_df$score, -wil_df$delta), ]
cat("Wilcoxon 检验 (top 20):\n")
print(head(wil_df, 20))
write.csv(wil_df, file.path(base, "amp_sle_wilcox_test.csv"), row.names = FALSE)

## ── 11. 保存 Seurat 对象（含得分）──────────────────────────
cat("\n===== 11. 保存 Seurat 对象 =====\n")
saveRDS(seu, file.path(base, "AMP_SLE_seurat_with_scores.rds"))
cat("Seurat 对象已保存\n")

## ── 12. 汇总报告 ─────────────────────────────────────────────
cat("\n===== 12. 汇总报告 =====\n")
cat("\n## AMP-SLE 单细胞定位结果汇总\n\n")
cat("### 数据\n")
cat(sprintf("- Seurat对象: %d 基因 x %d 细胞, %d 个细胞类型\n", nrow(seu), ncol(seu), length(unique(seu$cell_type))))
cat(sprintf("- 268签名覆盖率: %d/%d (%.1f%%)\n", length(sig_in), length(sig_genes), length(sig_in)/length(sig_genes)*100))

cat("\n### 268签名得分最高的5个细胞类型:\n")
top5 <- mean_scores[order(-mean_scores$Signature_268), ]
for (i in 1:min(5, nrow(top5))) {
  cat(sprintf("  %s: %.4f\n", top5$cell_type[i], top5$Signature_268[i]))
}

cat("\n### 268签名得分最低的5个细胞类型:\n")
bot5 <- mean_scores[order(mean_scores$Signature_268), ]
for (i in 1:min(5, nrow(bot5))) {
  cat(sprintf("  %s: %.4f\n", bot5$cell_type[i], bot5$Signature_268[i]))
}

cat("\n### 各模块得分最高的细胞类型:\n")
for (mk in paste0("Module_", key_mods)) {
  best <- mean_scores$cell_type[which.max(mean_scores[[mk]])]
  best_val <- max(mean_scores[[mk]])
  cat(sprintf("  %s -> %s (%.4f)\n", mk, best, best_val))
}

cat("\n### 大类得分:\n")
for (i in 1:nrow(big_scores)) {
  cat(sprintf("  %s: 268=%.4f, turquoise=%.4f, brown=%.4f, red=%.4f, pink=%.4f\n",
              big_scores$big_class[i],
              big_scores$Signature_268[i],
              big_scores$Module_turquoise[i],
              big_scores$Module_brown[i],
              big_scores$Module_red[i],
              big_scores$Module_pink[i]))
}

cat("\n### Kruskal-Wallis (所有 p < 2.2e-16):\n")
for (i in 1:nrow(kw_results)) {
  cat(sprintf("  %s: p=%.2e, FDR=%.2e\n", kw_results$score[i], kw_results$kw_p[i], kw_results$kw_FDR[i]))
}

cat("\n===== 分析完成 =====\n")
