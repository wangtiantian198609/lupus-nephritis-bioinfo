# =============================================================================
# 31c_decoupler_aucell.R — decoupleR AUCell 单细胞 TF 活性分析
# 路径1: DoRothEA regulon (ABC级) + AUCell 打分 → cell-type-resolved TF activity
# 输入: AMP_SLE_seurat_with_scores.rds (22447 genes x 2838 cells x 22 clusters)
#       dorothea_hs.rda (DoRothEA regulon), tf_limma_LN_vs_N.csv (bulk aREA差异TF)
# 输出: sc_tf_aucell_activity.csv (TF x cell), sc_tf_celltype_mean.csv,
#       sc_tf_KW_celltype.csv, sc_tf_bulk_sc_comparison.csv, 热图/箱线图
# =============================================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(decoupleR)
  library(pheatmap)
})
setwd("C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59")
options(stringsAsFactors = FALSE)

cat("=== Step 1: 加载 Seurat 对象与表达矩阵 ===\n")
obj <- readRDS("F:/2026.8.16起博士课题返工/AMP_SLE_seurat_with_scores.rds")
mat <- as.matrix(GetAssayData(obj, assay = "RNA", layer = "data"))
meta <- obj@meta.data
cat("表达矩阵:", paste(dim(mat), collapse = " x "), "\n")
cat("细胞类型数:", length(unique(meta$cell_type)), "\n")

# 主要细胞谱系分组
meta$lineage <- sub("^([A-Z]+).*", "\\1", meta$cell_type)
cat("谱系分组:\n"); print(table(meta$lineage))

cat("\n=== Step 2: 加载 DoRothEA regulon (ABC级) ===\n")
e <- new.env(); load("dorothea_hs.rda", envir = e)
reg <- e$dorothea_hs
reg <- reg[reg$confidence %in% c("A", "B", "C"), c("tf", "target", "mor")]
colnames(reg) <- c("source", "target", "mor")
cat("ABC级 regulon:", length(unique(reg$source)), "TFs,", nrow(reg), "edges\n")

# 过滤: 靶基因须在表达矩阵中; TF 至少保留10个靶基因
reg <- reg[reg$target %in% rownames(mat), ]
tf_size <- table(reg$source)
keep_tfs <- names(tf_size)[tf_size >= 10]
reg <- reg[reg$source %in% keep_tfs, ]
reg$source <- factor(reg$source)
cat("过滤后:", length(unique(reg$source)), "TFs,", nrow(reg), "edges\n")

cat("\n=== Step 3: AUCell 打分 (直接调用, 等价于 decoupleR::run_aucell) ===\n")
# 注: decoupleR::run_aucell 在 Windows 上硬编码 MulticoreParam 导致 doMC 报错,
# 此处复现其逻辑: abs(mat) + minsize=5 + aucMaxRank=5% + 串行执行
suppressPackageStartupMessages(library(AUCell))
t0 <- Sys.time()
mat_abs <- abs(mat)
gene_sets <- split(reg$target, reg$source)          # 每个TF的靶基因集合
gene_sets <- gene_sets[sapply(gene_sets, length) >= 5]
rankings <- AUCell::AUCell_buildRankings(exprMat = mat_abs, plotStats = FALSE,
                                         verbose = FALSE,
                                         BPPARAM = BiocParallel::SerialParam())
aucell_obj <- AUCell::AUCell_calcAUC(geneSets = gene_sets, rankings = rankings,
                                     nCores = 1, verbose = FALSE,
                                     aucMaxRank = ceiling(0.05 * nrow(rankings)))
auc <- as.matrix(AUCell::getAUC(aucell_obj))       # TF(行) x cell(列)
cat("耗时:", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), "s\n")
cat("AUC矩阵:", paste(dim(auc), collapse = " x "), "\n")
stopifnot(colnames(auc) == rownames(meta))  # 对齐校验

write.csv(auc, "sc_tf_aucell_activity.csv")

cat("\n=== Step 4: 按细胞类型聚合 ===\n")
ct_levels <- sort(unique(meta$cell_type))
ct_mean <- sapply(ct_levels, function(ct) rowMeans(auc[, meta$cell_type == ct, drop = FALSE]))
ct_mean <- as.data.frame(ct_mean)
write.csv(ct_mean, "sc_tf_celltype_mean.csv")
cat("细胞类型均值矩阵:", paste(dim(ct_mean), collapse = " x "), "\n")

# 谱系级聚合
lin_levels <- sort(unique(meta$lineage))
lin_mean <- sapply(lin_levels, function(l) rowMeans(auc[, meta$lineage == l, drop = FALSE]))
lin_mean <- as.data.frame(lin_mean)
write.csv(lin_mean, "sc_tf_lineage_mean.csv")

cat("\n=== Step 5: 每个TF跨细胞类型的 KW 检验 ===\n")
kw_res <- do.call(rbind, lapply(rownames(auc), function(tf) {
  x <- as.numeric(auc[tf, ])
  kt <- kruskal.test(x ~ meta$cell_type)
  c(TF = tf, KW_stat = unname(kt$statistic), p.value = kt$p.value)
}))
kw_res <- as.data.frame(kw_res)
kw_res$KW_stat <- as.numeric(kw_res$KW_stat)
kw_res$p.value <- as.numeric(kw_res$p.value)
kw_res$FDR <- p.adjust(kw_res$p.value, method = "BH")
kw_res <- kw_res[order(kw_res$p.value), ]
write.csv(kw_res, "sc_tf_KW_celltype.csv", row.names = FALSE)
cat("显著 (FDR<0.05):", sum(kw_res$FDR < 0.05), "/", nrow(kw_res), "TFs\n")
cat("Top 15 细胞类型判别 TFs:\n")
print(head(kw_res, 15))

cat("\n=== Step 6: 与 bulk aREA 差异 TF 交叉对比 ===\n")
bulk <- read.csv("tf_limma_LN_vs_N.csv")
bulk_sig <- subset(bulk, adj.P.Val < 0.05)
cat("bulk 显著 TF (FDR<0.05):", nrow(bulk_sig), "(上调", sum(bulk_sig$logFC > 0), "/下调", sum(bulk_sig$logFC < 0), ")\n")

# 每个 bulk 显著 TF 在单细胞中的最高活性细胞类型
common_tfs <- intersect(bulk_sig$TF, rownames(ct_mean))
cat("单细胞可测的 bulk 显著 TF:", length(common_tfs), "\n")

comp <- do.call(rbind, lapply(common_tfs, function(tf) {
  v <- as.numeric(ct_mean[tf, ]); names(v) <- colnames(ct_mean)
  top2 <- names(sort(v, decreasing = TRUE))[1:2]
  data.frame(
    TF = tf,
    bulk_logFC = bulk_sig$logFC[bulk_sig$TF == tf],
    bulk_adjP = bulk_sig$adj.P.Val[bulk_sig$TF == tf],
    bulk_dir = ifelse(bulk_sig$logFC[bulk_sig$TF == tf] > 0, "up", "down"),
    sc_max_celltype = top2[1],
    sc_max_AUC = unname(v[top2[1]]),
    sc_2nd_celltype = top2[2],
    sc_allcell_mean = mean(v),
    KW_FDR = ifelse(tf %in% kw_res$TF, kw_res$FDR[kw_res$TF == tf], NA)
  )
}))
write.csv(comp, "sc_tf_bulk_sc_comparison.csv", row.names = FALSE)

# 上/下调 TF 的最高活性细胞类型分布
cat("\nbulk 上调 TF 的最高活性细胞类型分布 (Top 10):\n")
print(sort(table(comp$sc_max_celltype[comp$bulk_dir == "up"]), decreasing = TRUE)[1:10])
cat("\nbulk 下调 TF 的最高活性细胞类型分布 (Top 10):\n")
print(sort(table(comp$sc_max_celltype[comp$bulk_dir == "down"]), decreasing = TRUE)[1:10])

cat("\n=== Step 7: 每个细胞类型的 TF 活性谱与 bulk logFC 的相关性 ===\n")
# 用全部 common TFs 的 bulk logFC 向量 vs 各细胞类型平均 AUC 向量
bulk_all_common <- bulk[bulk$TF %in% rownames(ct_mean), ]
m <- merge(bulk_all_common[, c("TF", "logFC")], ct_mean, by.x = "TF", by.y = "row.names")
rownames(m) <- m$TF; m$TF <- NULL
ct_cor <- sapply(ct_levels, function(ct) cor(m$logFC, m[[ct]], method = "spearman"))
ct_cor <- sort(ct_cor, decreasing = TRUE)
cat("各细胞类型 vs bulk LN logFC (Spearman):\n")
print(round(ct_cor, 3))
write.csv(data.frame(cell_type = names(ct_cor), rho = ct_cor), "sc_tf_celltype_bulkcor.csv", row.names = FALSE)

# 谱系级相关性
ml <- merge(bulk_all_common[, c("TF", "logFC")], lin_mean, by.x = "TF", by.y = "row.names")
rownames(ml) <- ml$TF; ml$TF <- NULL
lin_cor <- sapply(lin_levels, function(l) cor(ml$logFC, ml[[l]], method = "spearman"))
cat("\n谱系级 vs bulk logFC (Spearman):\n")
print(round(sort(lin_cor, decreasing = TRUE), 3))

cat("\n=== Step 8: 关键 TF 组的谱系分布 ===\n")
key_sets <- list(
  ISGF3_IFN = c("IRF9", "STAT2", "STAT1", "IRF7", "IRF1"),
  Myeloid = c("SPI1", "RUNX1", "RELA", "JUN", "FOS", "RUNX3"),
  Bcell_C4 = c("PAX5", "SPIB", "POU2F2", "BCL11A", "MAF", "TBX21", "RELB"),
  TopDifferential = head(kw_res$TF, 12)
)
for (nm in names(key_sets)) {
  tf_avail <- intersect(key_sets[[nm]], rownames(lin_mean))
  cat("\n[", nm, "] 可测:", length(tf_avail), "/", length(key_sets[[nm]]), "\n")
  if (length(tf_avail) > 0) print(round(lin_mean[tf_avail, ], 3))
}

cat("\n=== 全部完成 ===\n")
