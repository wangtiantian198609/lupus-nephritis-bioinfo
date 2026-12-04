## ============================================================
## 15b_merge96_sensitivity.R
## 并入版敏感性分析: 训练集55例(GPL14663) + GSE127797 41LN(GPL24299) = 96例
## 目的: 回答"原验证集的 GSE127797 41LN 能否并入训练集"
## 方法: 与 55 例版完全相同的流程(ComBat + limma方案A + WGCNA), 仅扩大样本
## 对比: DEG重叠 / 模块结构 / 候选基因重叠 / 基因显著性(GS)一致性
## ============================================================
## 用法: Rscript 15b_merge96_sensitivity.R [数据目录]
## 输入: train55_raw.csv, GSE127797_GPL24299_41LNglom_expr_dedup.csv
##       limma_degA.csv(55例DEG), cand268.csv(55例候选)
##       WGCNA_gene_module_kME_GS.csv, WGCNA_module_trait_summary.csv
## 输出: merge96_raw.csv, merge96_combat.csv, deg96.csv, cand96.csv
##       wgcna96_module_summary.csv, wgcna96_gene_module_GS.csv
##       merge96_sensitivity_results.txt, sensitivity_GS55_vs_GS96.png
## ============================================================
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) setwd(args[1])
suppressPackageStartupMessages({library(sva); library(limma); library(WGCNA)})
options(stringsAsFactors = FALSE)
set.seed(1)
allowWGCNAThreads(4)

sink("merge96_sensitivity_results.txt", split = TRUE)
cat("========== 并入版敏感性分析 (55例 + 41LN = 96例) ==========\n")
cat("时间:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

## ========== 1. 数据合并 ==========
cat("=== 1. 数据合并 ===\n")
d1 <- read.csv("train55_raw.csv", check.names = FALSE)                    # 55例 (GPL14663)
d2 <- read.csv("GSE127797_GPL24299_41LNglom_expr_dedup.csv", check.names = FALSE)  # 41LN (GPL24299)
names(d1)[1] <- "Gene_Symbol"; names(d2)[1] <- "Gene_Symbol"
common <- intersect(d1$Gene_Symbol, d2$Gene_Symbol)
cat(sprintf("基因: 55例版=%d, 41LN=%d, 交集=%d\n", nrow(d1), nrow(d2), length(common)))
idx1 <- match(common, d1$Gene_Symbol); idx2 <- match(common, d2$Gene_Symbol)
gn <- ifelse(is.na(d1$Gene_Name[idx1]), d2$Gene_Name[idx2], d1$Gene_Name[idx1])
m <- data.frame(Gene_Symbol = common, Gene_Name = gn,
                d1[idx1, -(1:2)], d2[idx2, -(1:2)], check.names = FALSE)
write.csv(m, "merge96_raw.csv", row.names = FALSE, fileEncoding = "UTF-8")
cat(sprintf("merge96_raw.csv: %d基因 x %d样本\n", nrow(m), ncol(m) - 2))

## ========== 2. ComBat ==========
cat("\n=== 2. ComBat (batch=数据集, ref.batch=GSE32591, mod=~disease) ===\n")
sym <- m$Gene_Symbol
exprs <- as.matrix(m[, -(1:2)]); storage.mode(exprs) <- "double"
batch   <- c(rep("GSE32591", 46), rep("GSE37463", 9), rep("GSE127797", 41))
disease <- factor(c(rep("LN", 32), rep("Normal", 23), rep("LN", 41)), levels = c("Normal", "LN"))
mod <- model.matrix(~ disease)
print(table(batch, disease))
combat <- ComBat(dat = exprs, batch = batch, mod = mod, ref.batch = "GSE32591", par.prior = TRUE)
rownames(combat) <- sym   # 关键: 确保行名为基因符号(否则WGCNA列名变成行号)
cat("ComBat done:", dim(combat), "\n")
write.csv(data.frame(Gene_Symbol = sym, Gene_Name = m$Gene_Name, combat, check.names = FALSE),
          "merge96_combat.csv", row.names = FALSE, fileEncoding = "UTF-8")

## ========== 3. limma 方案A ==========
cat("\n=== 3. limma (ComBat后 ~ disease) ===\n")
eA <- as.matrix(combat); rownames(eA) <- sym
fA <- eBayes(lmFit(eA, mod))
tA <- topTable(fA, number = Inf, adjust.method = "BH"); tA$gene <- rownames(tA)
deg96 <- tA[, c("gene", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val")]
write.csv(deg96, "deg96.csv", row.names = FALSE, fileEncoding = "UTF-8")
deg96_sig <- deg96[deg96$adj.P.Val < 0.05 & abs(deg96$logFC) >= 1, ]
cat(sprintf("96例版显著DEG: %d (up=%d down=%d)\n", nrow(deg96_sig),
            sum(deg96_sig$logFC > 0), sum(deg96_sig$logFC < 0)))

## ========== 4. WGCNA ==========
cat("\n=== 4. WGCNA (MAD top5000, signed hybrid, minModuleSize=30) ===\n")
X <- t(combat); rownames(X) <- colnames(combat)
trait <- data.frame(LN = as.numeric(disease == "LN")); rownames(trait) <- rownames(X)
mads <- apply(X, 2, mad)
keep <- names(sort(mads, decreasing = TRUE))[1:5000]
Xf <- X[, keep]
cat("MAD top5000:", ncol(Xf), "genes;", nrow(Xf), "samples\n")
gsg <- goodSamplesGenes(Xf); cat("goodSamplesGenes:", gsg$allOK, "\n")
sft <- pickSoftThreshold(Xf, networkType = "signed hybrid", powerVector = 1:20, verbose = 0)
sp <- sft$powerEstimate; if (is.na(sp)) sp <- 6
cat("soft power (自动选择):", sp, "\n")
net <- blockwiseModules(Xf, power = sp, networkType = "signed hybrid",
                        TOMType = "signed", minModuleSize = 30,
                        reassignThreshold = 0, mergeCutHeight = 0.25,
                        numericLabels = TRUE, pamRespectsDendro = FALSE,
                        maxBlockSize = 6000, verbose = 0)
moduleColors <- labels2colors(net$colors)
cat("模块数:", length(unique(moduleColors)), "\n")
print(table(moduleColors))
MEs <- orderMEs(moduleEigengenes(Xf, moduleColors)$eigengenes)
moduleTraitCor <- cor(MEs, trait$LN, use = "p")
moduleTraitP <- corPvalueStudent(moduleTraitCor, nrow(Xf))
modTab96 <- data.frame(Module = unique(moduleColors), Size = as.integer(table(moduleColors)))
mm <- match(modTab96$Module, sub("^ME", "", colnames(MEs)))
modTab96$cor_LN <- moduleTraitCor[mm]; modTab96$p_LN <- moduleTraitP[mm]
modTab96 <- modTab96[order(-abs(modTab96$cor_LN)), ]
write.csv(modTab96, "wgcna96_module_summary.csv", row.names = FALSE, fileEncoding = "UTF-8")
cat("=== 96例版模块-疾病相关表 ===\n"); print(modTab96, row.names = FALSE)

## GS96: 每个基因与 LN 的相关
GS96 <- as.numeric(cor(Xf, trait$LN, use = "p"))
GS96p <- corPvalueStudent(GS96, nrow(Xf))
geneInfo96 <- data.frame(Gene_Symbol = colnames(Xf), Module = moduleColors,
                         GS_LN = GS96, GS_p = GS96p)
write.csv(geneInfo96, "wgcna96_gene_module_GS.csv", row.names = FALSE, fileEncoding = "UTF-8")

## ========== 5. 对比: 55例版 vs 96例版 ==========
cat("\n========== 5. 55例版 vs 96例版 对比 ==========\n")

## 5a. DEG 对比
deg55 <- read.csv("limma_degA.csv")
deg55_sig <- deg55[deg55$adj.P.Val < 0.05 & abs(deg55$logFC) >= 1, ]
mrg <- merge(deg96[, c("gene", "logFC")], deg55[, c("gene", "logFC")], by = "gene", suffixes = c("_96", "_55"))
cat("\n[5a] DEG 对比\n")
cat(sprintf("  显著DEG: 96例版=%d (up=%d down=%d) | 55例版=%d (up=%d down=%d)\n",
            nrow(deg96_sig), sum(deg96_sig$logFC > 0), sum(deg96_sig$logFC < 0),
            nrow(deg55_sig), sum(deg55_sig$logFC > 0), sum(deg55_sig$logFC < 0)))
cat(sprintf("  DEG交集=%d, Jaccard=%.3f\n",
            length(intersect(deg96_sig$gene, deg55_sig$gene)),
            length(intersect(deg96_sig$gene, deg55_sig$gene)) /
              length(union(deg96_sig$gene, deg55_sig$gene))))
cat(sprintf("  全体基因 logFC 相关(96 vs 55): Pearson r=%.4f (n=%d)\n",
            cor(mrg$logFC_96, mrg$logFC_55), nrow(mrg)))
both <- intersect(deg96_sig$gene, deg55_sig$gene)
fc96 <- deg96$logFC[match(both, deg96$gene)]; fc55 <- deg55$logFC[match(both, deg55$gene)]
cat(sprintf("  交集DEG 方向一致率: %.1f%% (%d/%d)\n",
            100 * mean(sign(fc96) == sign(fc55)), sum(sign(fc96) == sign(fc55)), length(both)))

## 5b. 模块结构对比
cat("\n[5b] WGCNA 模块结构\n")
ref_mod <- read.csv("WGCNA_module_trait_summary.csv")
cat(sprintf("  模块数: 55例版=%d | 96例版=%d\n", nrow(ref_mod), nrow(modTab96)))
cat("  55例版模块表:\n"); print(ref_mod[, c("Module", "Size", "cor_LN", "p_LN")], row.names = FALSE)

## 5c. 55例版关键模块基因集在96例版的状态
cat("\n[5c] 55例版关键模块基因集 (turquoise/red/pink) 在96例版中的状态\n")
key55 <- c("turquoise", "red", "pink")
gi55 <- read.csv("WGCNA_gene_module_kME_GS.csv", check.names = FALSE)
gi55 <- gi55[gi55$Gene_Symbol %in% colnames(Xf), ]
gs55 <- gi55$GS_LN; names(gs55) <- gi55$Gene_Symbol
gs96v <- GS96[match(gi55$Gene_Symbol, colnames(Xf))]
cc <- complete.cases(gs55, gs96v)
cat(sprintf("  基因显著性 GS 一致性 (n=%d): Pearson r=%.4f, Spearman r=%.4f\n",
            sum(cc), cor(gs55[cc], gs96v[cc]), cor(gs55[cc], gs96v[cc], method = "spearman")))
for (km in key55) {
  gs <- intersect(gi55$Gene_Symbol[gi55$Module == km], colnames(Xf))
  g96 <- GS96[match(gs, colnames(Xf))]
  tt <- table(moduleColors[match(gs, colnames(Xf))])
  tt <- sort(tt, decreasing = TRUE)[1:3]
  cat(sprintf("  %-9s (n=%d): 96例版 mean GS=%.3f, |GS|>=0.3 占比=%.1f%%, 主要落点模块: %s\n",
              km, length(gs), mean(g96), 100 * mean(abs(g96) >= 0.3),
              paste(names(tt), as.integer(tt), sep = "=", collapse = ", ")))
}

## 5d. 候选基因对比 (DEG ∩ 关键模块)
cat("\n[5d] 候选基因 (DEG ∩ 关键模块) 对比\n")
keymods96 <- modTab96$Module[abs(modTab96$cor_LN) >= 0.4 & modTab96$p_LN < 0.05]
cat("  96例版关键模块 (|cor|>=0.4 & p<0.05):", paste(keymods96, collapse = ", "), "\n")
mod_keep96 <- colnames(Xf)[moduleColors %in% keymods96]
cand96 <- deg96_sig[deg96_sig$gene %in% mod_keep96, ]
up96 <- cand96$gene[cand96$logFC > 0]; down96 <- cand96$gene[cand96$logFC < 0]
write.csv(cand96[, c("gene", "logFC", "adj.P.Val")], "cand96.csv", row.names = FALSE, fileEncoding = "UTF-8")
cand55 <- read.csv("cand268.csv")
up55 <- cand55$gene[cand55$logFC > 0]; down55 <- cand55$gene[cand55$logFC < 0]
cat(sprintf("  候选基因: 96例版=%d (up=%d down=%d) | 55例版(268)=%d (up=%d down=%d)\n",
            nrow(cand96), length(up96), length(down96), nrow(cand55), length(up55), length(down55)))
nI <- length(intersect(cand96$gene, cand55$gene))
cat(sprintf("  候选交集=%d (%.1f%% of 268), up∩=%d, down∩=%d, Jaccard=%.3f\n",
            nI, 100 * nI / nrow(cand55),
            length(intersect(up96, up55)), length(intersect(down96, down55)),
            nI / length(union(cand96$gene, cand55$gene))))
bothC <- intersect(cand96$gene, cand55$gene)
if (length(bothC) > 0) {
  cat(sprintf("  交集候选方向一致率: %.1f%%\n",
              100 * mean(sign(cand96$logFC[match(bothC, cand96$gene)]) ==
                           sign(cand55$logFC[match(bothC, cand55$gene)]))))
}
cat("  55例版候选但96例版未入选(前20):",
    paste(head(setdiff(cand55$gene, cand96$gene), 20), collapse = ", "), "\n")
cat("  96例版新增候选(前20):",
    paste(head(setdiff(cand96$gene, cand55$gene), 20), collapse = ", "), "\n")

## ========== 6. 图: GS55 vs GS96 ==========
cat("\n=== 6. 输出对比图 ===\n")
png("sensitivity_GS55_vs_GS96.png", width = 900, height = 850, res = 130)
par(mar = c(4.5, 4.5, 3, 1))
isCand <- gi55$Gene_Symbol %in% cand55$gene
cols <- ifelse(isCand, "#D64541", "#B0B0B0")
plot(gs55, gs96v, col = cols, pch = 16, cex = ifelse(isCand, 1.2, 0.5),
     xlab = "Gene significance GS (55例版)", ylab = "Gene significance GS (96例并入版)",
     main = "基因-疾病相关性: 55例 vs 96例并入版 (红=268候选)")
abline(0, 1, col = "#888888", lty = 2)
abline(h = 0, v = 0, col = "#CCCCCC", lty = 3)
rr <- cor(gs55[cc], gs96v[cc])
text(par("usr")[1] + 0.05 * diff(par("usr")[1:2]), par("usr")[4] - 0.05 * diff(par("usr")[3:4]),
     sprintf("Pearson r = %.3f", rr), adj = c(0, 1), cex = 1.1)
legend("bottomright", c("268候选基因", "其余基因"), pch = 16,
       col = c("#D64541", "#B0B0B0"), cex = 0.9, bty = "n")
dev.off()
cat("图已写出: sensitivity_GS55_vs_GS96.png\n")

cat("\n========== 完成 ==========\n")
sink()
