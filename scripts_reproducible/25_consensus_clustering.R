## ============================================================
## 阶段: ConsensusClusterPlus 分子分型
## 32例 LN 样本 × 268 候选基因 无监督共识聚类
## 脚本 25: consensus_clustering.R
## ============================================================
args <- commandArgs(trailingOnly = TRUE)
BASE <- ifelse(is.na(args[1]), "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59", args[1])
set.seed(2026)

suppressMessages(library(ConsensusClusterPlus))
suppressMessages(library(pheatmap))
suppressMessages(library(RColorBrewer))

cat("\n========================================\n")
cat("ConsensusClusterPlus 分子分型 (32例 LN)\n")
cat("========================================\n")

## ---- 1. 读取数据 ----
cand <- read.csv(file.path(BASE, "cand268.csv"), stringsAsFactors = FALSE)
gene268 <- cand$gene
cat("268 候选基因: ", length(gene268), "\n")

train_raw <- read.csv(file.path(BASE, "train55_combat.csv"), stringsAsFactors = FALSE, check.names = FALSE)
rn <- train_raw[[1]]
train_raw <- train_raw[, -(1:2)]
rownames(train_raw) <- rn
train_mat <- as.matrix(train_raw)

## LN 样本
ln_idx <- grepl("LN", colnames(train_mat))
ln_mat <- train_mat[, ln_idx]
cat("LN 样本: ", ncol(ln_mat), " 例\n")

## 268 基因匹配
genes_in <- gene268[gene268 %in% rownames(ln_mat)]
cat("268 基因在 LN 矩阵中匹配: ", length(genes_in), "/", length(gene268), "\n")
ln_mat <- ln_mat[genes_in, , drop = FALSE]

## z-score 标准化 (每基因跨样本)
ln_scale <- t(scale(t(ln_mat)))
bad <- rowSums(is.na(ln_scale)) > 0
if (any(bad)) {
  cat("零方差基因剔除: ", sum(bad), "\n")
  ln_scale <- ln_scale[!bad, , drop = FALSE]
}
cat("最终聚类矩阵: ", nrow(ln_scale), " 基因 x ", ncol(ln_scale), " 样本\n")

## ---- 2. ConsensusClusterPlus (k=2..6) ----
ccp_dir <- file.path(BASE, "ccp_out")
if (dir.exists(ccp_dir)) unlink(ccp_dir, recursive = TRUE)

results <- ConsensusClusterPlus(
  ln_scale,
  maxK = 6,
  reps = 1000,
  pItem = 0.8,
  pFeature = 1,
  clusterAlg = "km",
  distance = "euclidean",
  seed = 2026,
  plot = "png",
  verbose = TRUE,
  title = ccp_dir
)
cat("\nCCP 聚类完成 (k=2..6)\n")

## ---- 3. 选择最佳 k: PAC 指标 ----
## PAC: 在 (0.1, 0.9) 区间内 CDF 的比例面积, 越小越稳定
pac_values <- sapply(2:6, function(k) {
  cm <- results[[k]]$consensusMatrix
  f <- ecdf(cm[lower.tri(cm)])
  f(0.9) - f(0.1)
})
pac_df <- data.frame(k = 2:6, PAC = pac_values)
pac_df$deltaPAC <- c(NA, diff(pac_values))
write.csv(pac_df, file.path(BASE, "ccp_PAC_k选择表.csv"), row.names = FALSE)
cat("\nPAC 表:\n")
print(pac_df)

## 选 k: 最小 PAC 且 deltaPAC 趋缓
k_opt <- pac_df$k[which.min(pac_df$PAC)]
cat("\n候选 k (最小 PAC): k =", k_opt, "\n")
## 若最小 PAC 的 k 是边界 (maxK), 且最后一段 deltaPAC 很小 (<0.01),
## 说明增加 k 不带来额外稳定性, 回退到第二小 PAC
if (k_opt == max(pac_df$k)) {
  last_delta <- pac_df$deltaPAC[nrow(pac_df)]
  if (!is.na(last_delta) && abs(last_delta) < 0.01) {
    pac_rank <- order(pac_df$PAC)
    k_opt <- pac_df$k[pac_rank[2]]
    cat("k=maxK 为边界且 deltaPAC 趋缓, 回退到第二小 PAC: k =", k_opt, "\n")
  } else {
    cat("注意: k=maxK 为边界且 deltaPAC 未趋缓, 保留 k =", k_opt, "\n")
  }
}

## 输出每个 k 的样本数分布 (辅助决策)
cat("\n各 k 亚型样本数分布:\n")
for (kk in 2:6) {
  cat("  k=", kk, ": ", paste(table(results[[kk]]$consensusClass), collapse = " / "), "\n", sep = "")
}

## ---- 4. 最佳 k 的样本分配 ----
clusters <- results[[k_opt]]$consensusClass
cluster_tab <- data.frame(Sample = names(clusters), Cluster = clusters)
cluster_tab <- cluster_tab[order(cluster_tab$Cluster), ]
write.csv(cluster_tab, file.path(BASE, "ccp_样本亚型分配.csv"), row.names = FALSE)
cat("\nk=", k_opt, " 各亚型样本数:\n", sep = "")
print(table(clusters))

## ---- 5. 268 签名热图 (按亚型分组) ----
## 样本顺序按亚型
sample_order <- cluster_tab$Sample
heat_mat <- ln_scale[, sample_order, drop = FALSE]
heat_mat2 <- heat_mat  ## 行也标准化便于显示
heat_mat2 <- t(scale(t(heat_mat2)))

anno <- data.frame(Subtype = factor(paste0("C", clusters[sample_order])))
rownames(anno) <- sample_order
anno_colors <- list(Subtype = c(
  "C1" = "#E64B35", "C2" = "#4DBBD5", "C3" = "#00A087",
  "C4" = "#3C5488", "C5" = "#F39B7F", "C6" = "#8491B4"
))

## 减少基因标签 (每 20 个标 1 个, 用 labels_row 而非 show_rownames)
labels_row <- rownames(heat_mat2)
labels_row[seq_len(length(labels_row)) %% 20 != 1] <- ""

png(file.path(BASE, "ccp_亚型热图_268签名.png"), width = 1200, height = 2400, res = 150)
pheatmap(
  heat_mat2,
  annotation_col = anno,
  annotation_colors = anno_colors,
  cluster_cols = FALSE,
  cluster_rows = TRUE,
  show_colnames = TRUE,
  show_rownames = TRUE,
  labels_row = labels_row,
  fontsize_row = 5,
  fontsize_col = 6,
  angle_col = 45,
  color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
  breaks = seq(-2, 2, length.out = 101),
  main = paste0("268-gene Signature by Subtype (k=", k_opt, ")"),
  legend = TRUE
)
dev.off()
cat("已保存: ccp_亚型热图_268签名.png\n")

## ---- 6. 亚型间差异表达 (limma) ----
suppressMessages(library(limma))
cl_fac <- factor(clusters)
cl_levels <- levels(cl_fac)
design <- model.matrix(~ 0 + cl_fac)
colnames(design) <- paste0("C", cl_levels)
fit <- lmFit(ln_mat[, names(clusters)], design)
## 两两比较构建 contrast 矩阵
pairs <- combn(cl_levels, 2)
contrast_list <- lapply(seq_len(ncol(pairs)), function(i) {
  makeContrasts(contrasts = paste0("C", pairs[1, i], "-C", pairs[2, i]), levels = design)
})
contrasts <- do.call(cbind, contrast_list)
colnames(contrasts) <- paste0("C", pairs[1, ], "_vs_C", pairs[2, ])
fit2 <- contrasts.fit(fit, contrasts)
fit2 <- eBayes(fit2)
## 每对比较输出 top 差异基因
all_de <- list()
for (i in seq_len(ncol(contrasts))) {
  tt <- topTable(fit2, coef = i, number = 50, sort.by = "p")
  all_de[[colnames(contrasts)[i]]] <- tt
}
## 汇总: 每对比较的 top20
de_summary <- data.frame()
for (i in seq_len(ncol(contrasts))) {
  tt <- topTable(fit2, coef = i, number = 20)
  de_summary <- rbind(de_summary, data.frame(
    Contrast = colnames(contrasts)[i],
    Gene = rownames(tt),
    logFC = tt$logFC,
    adj.P.Val = tt$adj.P.Val
  ))
}
write.csv(de_summary, file.path(BASE, "ccp_亚型间差异表达_top20.csv"), row.names = FALSE)
cat("已保存: ccp_亚型间差异表达_top20.csv\n")

## ---- 7. 亚型间 F 检验 (ANOVA) ----
## 对每个基因做 ANOVA, 找亚型间显著差异基因
f_pval <- apply(ln_mat[, names(clusters)], 1, function(x) {
  summary(aov(x ~ factor(clusters)))[[1]]$`Pr(>F)`[1]
})
f_adj <- p.adjust(f_pval, method = "BH")
de_genes <- names(f_adj)[f_adj < 0.05]
cat("\nANOVA FDR<0.05 亚型间差异基因: ", length(de_genes), "\n")
anova_df <- data.frame(Gene = names(f_adj), anova_F_pval = f_pval, anova_FDR = f_adj)
anova_df <- anova_df[order(anova_df$anova_F_pval), ]
write.csv(anova_df, file.path(BASE, "ccp_亚型间ANOVA_全基因.csv"), row.names = FALSE)

## ---- 8. 保存聚类对象 ----
saveRDS(results, file.path(BASE, "ccp_results_k2to6.rds"))
cat("\n已保存: ccp_results_k2to6.rds\n")
cat("\n=== ConsensusClusterPlus 分子分型完成 ===\n")
