## ============================================================
## 亚型特征描述: 模块活性 + 免疫浸润 + RCD通路 差异
## 脚本 25b: subtype_characterization.R
## ============================================================
args <- commandArgs(trailingOnly = TRUE)
BASE <- ifelse(is.na(args[1]), "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59", args[1])
set.seed(2026)

suppressMessages(library(pheatmap))
suppressMessages(library(RColorBrewer))

cat("\n========================================\n")
cat("亚型特征描述\n")
cat("========================================\n")

## ---- 1. 读亚型分配 ----
cluster_tab <- read.csv(file.path(BASE, "ccp_样本亚型分配.csv"), stringsAsFactors = FALSE)
clusters <- setNames(cluster_tab$Cluster, cluster_tab$Sample)
ln_samples <- names(clusters)
cat("LN 样本: ", length(ln_samples), " 例, 亚型: ", paste(unique(clusters), collapse = ","), "\n")

## ---- 2. WGCNA 4 关键模块 eigengene ----
eg <- read.csv(file.path(BASE, "wgcna_eigengenes.csv"), stringsAsFactors = FALSE, check.names = FALSE)
rownames(eg) <- eg$Sample
mods <- c("MEturquoise", "MEbrown", "MEred", "MEpink")
mod_names <- c("turquoise(固有免疫)", "brown(代谢)", "red(足细胞)", "pink(干扰素)")
eg_ln <- eg[ln_samples, mods, drop = FALSE]
colnames(eg_ln) <- mod_names

## Kruskal-Wallis 检验
kw_module <- sapply(eg_ln, function(x) kruskal.test(x ~ factor(clusters))$p.value)
kw_module_adj <- p.adjust(kw_module, "BH")
cat("\n模块 eigengene 亚型差异 (KW):\n")
print(round(data.frame(KW_p = kw_module, FDR = kw_module_adj), 4))

## ---- 3. 免疫浸润 ssGSEA 分数 ----
imm <- read.csv(file.path(BASE, "免疫浸润_ssGSEA分数_训练集55例.csv"),
                stringsAsFactors = FALSE, check.names = FALSE, row.names = 1)
imm_ln <- imm[, ln_samples, drop = FALSE]
kw_imm <- apply(imm_ln, 1, function(x) kruskal.test(x ~ factor(clusters))$p.value)
kw_imm_adj <- p.adjust(kw_imm, "BH")
cat("\n免疫浸润亚型差异 (KW, FDR<0.05): ", sum(kw_imm_adj < 0.05), "/", length(kw_imm_adj), "\n")

## ---- 4. RCD 通路评分 ----
rcd <- read.csv(file.path(BASE, "RCD通路评分_训练集55例.csv"),
                stringsAsFactors = FALSE, check.names = FALSE, row.names = 1)
rcd_ln <- rcd[, ln_samples, drop = FALSE]
kw_rcd <- apply(rcd_ln, 1, function(x) kruskal.test(x ~ factor(clusters))$p.value)
kw_rcd_adj <- p.adjust(kw_rcd, "BH")
cat("\nRCD 通路亚型差异 (KW, FDR<0.05): ", sum(kw_rcd_adj < 0.05), "/", length(kw_rcd_adj), "\n")

## ---- 5. 汇总检验结果表 ----
test_tab <- rbind(
  data.frame(Feature = mod_names, Type = "Module_eigengene", KW_p = kw_module, FDR = kw_module_adj),
  data.frame(Feature = rownames(imm_ln), Type = "Immune_infiltration", KW_p = kw_imm, FDR = kw_imm_adj),
  data.frame(Feature = rownames(rcd_ln), Type = "RCD_pathway", KW_p = kw_rcd, FDR = kw_rcd_adj)
)
test_tab <- test_tab[order(test_tab$FDR), ]
write.csv(test_tab, file.path(BASE, "ccp_亚型特征_KW检验汇总.csv"), row.names = FALSE)
cat("\n已保存: ccp_亚型特征_KW检验汇总.csv\n")

## ---- 6. 亚型均值热图 ----
## 按亚型计算各特征均值
mk_mean <- function(mat) {
  ks <- sort(unique(clusters))
  sapply(ks, function(k) {
    s <- names(clusters)[clusters == k]
    rowMeans(mat[, s, drop = FALSE])
  })
}
mean_imm <- mk_mean(imm_ln)
mean_rcd <- mk_mean(rcd_ln)
mean_mod <- mk_mean(t(eg_ln))  ## 转置: 行=样本, 列=特征 -> 行=特征

## 综合热图 (分块)
all_mean <- rbind(mean_mod, mean_imm, mean_rcd)
colnames(all_mean) <- paste0("C", sort(unique(clusters)))
## z-score 每行
all_z <- t(scale(t(all_mean)))

anno_row <- data.frame(Category = c(
  rep("WGCNA module", nrow(mean_mod)),
  rep("Immune infiltration", nrow(mean_imm)),
  rep("RCD pathway", nrow(mean_rcd))
))
rownames(anno_row) <- rownames(all_z)
anno_row_colors <- list(Category = c(
  "WGCNA module" = "#E64B35",
  "Immune infiltration" = "#4DBBD5",
  "RCD pathway" = "#00A087"
))

png(file.path(BASE, "ccp_亚型特征_综合热图.png"), width = 1400, height = 2600, res = 150)
pheatmap(
  all_z,
  annotation_row = anno_row,
  annotation_colors = anno_row_colors,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_colnames = TRUE,
  fontsize_row = 8,
  fontsize_col = 10,
  color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
  breaks = seq(-2, 2, length.out = 101),
  main = "Subtype Characteristics (row z-score)",
  legend = TRUE,
  treeheight_row = 60,
  treeheight_col = 40
)
dev.off()
cat("已保存: ccp_亚型特征_综合热图.png\n")

## ---- 7. 模块活性箱线图 ----
png(file.path(BASE, "ccp_模块活性_箱线图.png"), width = 1800, height = 900, res = 150)
par(mfrow = c(1, 4), mar = c(4, 4, 3, 1) + 0.3, cex.axis = 0.8)
for (i in seq_along(mod_names)) {
  x <- eg_ln[, i]
  cols <- brewer.pal(max(3, length(unique(clusters))), "Set1")[factor(clusters)]
  boxplot(x ~ factor(clusters),
          main = paste0(mod_names[i], "\n(KW p=", format.pval(kw_module[i], digits = 2), ")"),
          ylab = "Eigengene", col = brewer.pal(max(3, length(unique(clusters))), "Set1"),
          border = "gray30", outline = FALSE, cex.main = 0.9)
  stripchart(x ~ factor(clusters), vertical = TRUE, method = "jitter",
             add = TRUE, pch = 21, bg = cols, cex = 0.9)
}
par(mfrow = c(1, 1))
dev.off()
cat("已保存: ccp_模块活性_箱线图.png\n")

## ---- 8. 亚型标志基因 (每亚型 vs 其余, limma) ----
suppressMessages(library(limma))
train_raw <- read.csv(file.path(BASE, "train55_combat.csv"), stringsAsFactors = FALSE, check.names = FALSE)
rn <- train_raw[[1]]
train_raw <- train_raw[, -(1:2)]
rownames(train_raw) <- rn
train_mat <- as.matrix(train_raw)
ln_mat <- train_mat[, ln_samples, drop = FALSE]

marker_list <- list()
for (k in sort(unique(clusters))) {
  grp <- ifelse(clusters == k, paste0("C", k), "Rest")
  grp <- factor(grp, levels = c("Rest", paste0("C", k)))
  design <- model.matrix(~ grp)
  fit <- eBayes(lmFit(ln_mat, design))
  tt <- topTable(fit, coef = 2, number = 100, sort.by = "p")
  tt$Gene <- rownames(tt)
  tt$Cluster <- paste0("C", k)
  marker_list[[paste0("C", k)]] <- tt
  cat("C", k, " 标志基因 (FDR<0.05 & logFC>1): ",
      sum(tt$adj.P.Val < 0.05 & tt$logFC > 1), "\n", sep = "")
}
marker_all <- do.call(rbind, marker_list)
write.csv(marker_all, file.path(BASE, "ccp_亚型标志基因_每亚型vs其余.csv"), row.names = FALSE)
cat("\n已保存: ccp_亚型标志基因_每亚型vs其余.csv\n")

cat("\n=== 亚型特征描述完成 ===\n")
