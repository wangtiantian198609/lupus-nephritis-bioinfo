## ============================================================
## 亚型验证: 训练集 centroid → GSE112943 分配亚型
## 脚本 25c: subtype_validation.R
## ============================================================
args <- commandArgs(trailingOnly = TRUE)
BASE <- ifelse(is.na(args[1]), "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59", args[1])
set.seed(2026)

suppressMessages(library(pheatmap))
suppressMessages(library(RColorBrewer))

cat("\n========================================\n")
cat("亚型验证 (GSE112943 14例 LN)\n")
cat("========================================\n")

## ---- 1. 读训练集亚型分配 ----
cluster_tab <- read.csv(file.path(BASE, "ccp_样本亚型分配.csv"), stringsAsFactors = FALSE)
clusters <- setNames(cluster_tab$Cluster, cluster_tab$Sample)
ln_samples <- names(clusters)

## ---- 2. 训练集 268 基因表达 (LN), 构建亚型 centroid ----
cand <- read.csv(file.path(BASE, "cand268.csv"), stringsAsFactors = FALSE)
gene268 <- cand$gene

train_raw <- read.csv(file.path(BASE, "train55_combat.csv"), stringsAsFactors = FALSE, check.names = FALSE)
rn <- train_raw[[1]]
train_raw <- train_raw[, -(1:2)]
rownames(train_raw) <- rn
train_mat <- as.matrix(train_raw)
ln_mat <- train_mat[, ln_samples, drop = FALSE]

genes_in <- gene268[gene268 %in% rownames(ln_mat)]
cat("训练集 268 基因匹配: ", length(genes_in), "\n")
ln_mat <- ln_mat[genes_in, , drop = FALSE]

## 样本内秩次 (跨平台可比)
rank_in_sample <- function(mat) apply(mat, 2, rank)
ln_rank <- rank_in_sample(ln_mat)

## 亚型 centroid: 每个亚型各基因的平均秩次
ks <- sort(unique(clusters))
centroid <- sapply(ks, function(k) {
  s <- names(clusters)[clusters == k]
  rowMeans(ln_rank[, s, drop = FALSE])
})
colnames(centroid) <- paste0("C", ks)
rownames(centroid) <- rownames(ln_rank)
cat("亚型 centroid 构建完成: ", nrow(centroid), " 基因 x ", ncol(centroid), " 亚型\n")

## ---- 3. 验证集 14 例 LN ----
val_file <- file.path(BASE, "GSE112943_kidney21_gene_matrix.csv")
if (!file.exists(val_file)) val_file <- file.path(BASE, "geo_search", "GSE112943_kidney21_gene_matrix.csv")
val_raw <- read.csv(val_file, stringsAsFactors = FALSE, check.names = FALSE)
colnames(val_raw)[1] <- "gene"
rownames(val_raw) <- val_raw[[1]]
val_raw <- val_raw[, -1]
val_mat <- as.matrix(val_raw)
val_ln_idx <- grepl("LN", colnames(val_mat))
val_ln <- val_mat[, val_ln_idx, drop = FALSE]
cat("验证集 LN 样本: ", ncol(val_ln), " 例\n")

## 268 基因交集
common_genes <- intersect(genes_in, rownames(val_ln))
cat("268 基因在验证集中找到: ", length(common_genes), "/", length(genes_in), "\n")
val_ln <- val_ln[common_genes, , drop = FALSE]
val_rank <- rank_in_sample(val_ln)
centroid <- centroid[common_genes, , drop = FALSE]  ## 同步裁剪

## ---- 4. 分配亚型: 样本秩次谱 vs centroid 秩次谱 (Spearman) ----
## 对每个验证集样本, 计算与各亚型 centroid 的相关
assign_mat <- cor(val_rank, centroid, method = "spearman")
val_assign <- apply(assign_mat, 1, function(x) names(which.max(x)))
val_score <- apply(assign_mat, 1, max)
assign_df <- data.frame(
  Sample = names(val_assign),
  Assigned_Subtype = val_assign,
  Max_Spearman = round(val_score, 3)
)
## 输出相关矩阵
assign_full <- as.data.frame(round(assign_mat, 3))
assign_full$Sample <- rownames(assign_full)
assign_full <- assign_full[, c("Sample", paste0("C", ks))]
write.csv(assign_full, file.path(BASE, "ccp_验证集_样本亚型相关矩阵.csv"), row.names = FALSE)
write.csv(assign_df, file.path(BASE, "ccp_验证集_亚型分配.csv"), row.names = FALSE)
cat("\n验证集亚型分配:\n")
print(table(val_assign))
cat("\n")

## ---- 5. 验证集各亚型特征一致性 ----
## 免疫浸润分数 (验证集 21 例, 取 LN)
imm_val <- read.csv(file.path(BASE, "免疫浸润_ssGSEA分数_验证集21例.csv"),
                    stringsAsFactors = FALSE, check.names = FALSE, row.names = 1)
imm_val_ln <- imm_val[, names(val_assign), drop = FALSE]

## RCD 评分 (验证集 21 例, 取 LN)
rcd_val <- read.csv(file.path(BASE, "RCD通路评分_验证集21例.csv"),
                    stringsAsFactors = FALSE, check.names = FALSE, row.names = 1)
rcd_val_ln <- rcd_val[, names(val_assign), drop = FALSE]

## 验证集各亚型的免疫浸润均值
imm_val_mean <- sapply(ks, function(k) {
  s <- names(val_assign)[val_assign == paste0("C", k)]
  if (length(s) == 0) return(rep(NA, nrow(imm_val_ln)))
  rowMeans(imm_val_ln[, s, drop = FALSE])
})
colnames(imm_val_mean) <- paste0("C", ks)
rownames(imm_val_mean) <- rownames(imm_val_ln)

rcd_val_mean <- sapply(ks, function(k) {
  s <- names(val_assign)[val_assign == paste0("C", k)]
  if (length(s) == 0) return(rep(NA, nrow(rcd_val_ln)))
  rowMeans(rcd_val_ln[, s, drop = FALSE])
})
colnames(rcd_val_mean) <- paste0("C", ks)
rownames(rcd_val_mean) <- rownames(rcd_val_ln)

## 训练集各亚型均值 (方向参照)
imm_tr <- read.csv(file.path(BASE, "免疫浸润_ssGSEA分数_训练集55例.csv"),
                   stringsAsFactors = FALSE, check.names = FALSE, row.names = 1)
imm_tr_ln <- imm_tr[, ln_samples, drop = FALSE]
imm_tr_mean <- sapply(ks, function(k) {
  s <- names(clusters)[clusters == k]
  rowMeans(imm_tr_ln[, s, drop = FALSE])
})
colnames(imm_tr_mean) <- paste0("C", ks)

rcd_tr <- read.csv(file.path(BASE, "RCD通路评分_训练集55例.csv"),
                   stringsAsFactors = FALSE, check.names = FALSE, row.names = 1)
rcd_tr_ln <- rcd_tr[, ln_samples, drop = FALSE]
rcd_tr_mean <- sapply(ks, function(k) {
  s <- names(clusters)[clusters == k]
  rowMeans(rcd_tr_ln[, s, drop = FALSE])
})
colnames(rcd_tr_mean) <- paste0("C", ks)

## 保存验证集亚型特征均值
write.csv(cbind(imm_val_mean, Cohort = "Validation"), file.path(BASE, "ccp_验证集_免疫浸润亚型均值.csv"))
write.csv(cbind(rcd_val_mean, Cohort = "Validation"), file.path(BASE, "ccp_验证集_RCD亚型均值.csv"))

## ---- 6. 验证集特征热图 ----
## 免疫浸润 z-score 热图 (验证集, 按亚型)
imm_z <- t(scale(t(imm_val_mean)))
## 移除全 NA 列
imm_z <- imm_z[, colSums(is.na(imm_z)) < nrow(imm_z), drop = FALSE]
png(file.path(BASE, "ccp_验证集_免疫浸润亚型热图.png"), width = 1000, height = 1600, res = 150)
pheatmap(imm_z, cluster_rows = TRUE, cluster_cols = TRUE,
         color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
         breaks = seq(-2, 2, length.out = 101),
         main = "Validation Set: Immune Infiltration by Assigned Subtype",
         fontsize_row = 7, fontsize_col = 10, legend = TRUE)
dev.off()
cat("已保存: ccp_验证集_免疫浸润亚型热图.png\n")

## RCD z-score 热图
rcd_z <- t(scale(t(rcd_val_mean)))
rcd_z <- rcd_z[, colSums(is.na(rcd_z)) < nrow(rcd_z), drop = FALSE]
png(file.path(BASE, "ccp_验证集_RCD亚型热图.png"), width = 900, height = 900, res = 150)
pheatmap(rcd_z, cluster_rows = TRUE, cluster_cols = TRUE,
         color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
         breaks = seq(-2, 2, length.out = 101),
         main = "Validation Set: RCD Pathways by Assigned Subtype",
         fontsize_row = 9, fontsize_col = 10, legend = TRUE)
dev.off()
cat("已保存: ccp_验证集_RCD亚型热图.png\n")

## ---- 7. 方向一致性检验 ----
## 训练集 vs 验证集: 各亚型免疫浸润 z-score 模式相关性
consistency <- data.frame()
for (k in ks) {
  ck <- paste0("C", k)
  tr_z <- scale(imm_tr_mean[, ck])
  va_z <- scale(imm_val_mean[, ck])
  ok <- !is.na(va_z)
  r <- cor(tr_z[ok], va_z[ok])
  consistency <- rbind(consistency, data.frame(Subtype = ck, Immune_pattern_cor = round(r, 3)))
}
write.csv(consistency, file.path(BASE, "ccp_验证集_免疫模式一致性.csv"), row.names = FALSE)
cat("\n训练集 vs 验证集免疫浸润模式一致性:\n")
print(consistency)

cat("\n=== 亚型验证完成 ===\n")
