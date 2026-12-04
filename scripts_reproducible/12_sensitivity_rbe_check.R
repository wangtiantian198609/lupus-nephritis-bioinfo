# 漏洞1: 敏感性分析 GSE32591 46例单独 limma vs 55例方案A
# 漏洞3: ComBat vs limma::removeBatchEffect PCA 对比
# 用法: Rscript 12_sensitivity_rbe_check.R [数据目录]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) setwd(args[1])
suppressPackageStartupMessages({library(limma); library(vegan)})

raw <- read.csv("train55_raw.csv",     check.names = FALSE)
cor <- read.csv("train55_combat.csv",  check.names = FALSE)
sym <- as.character(raw[[1]])   # 第一列即Gene_Symbol (列名带BOM, 用位置取)
batch   <- factor(c(rep("GSE32591", 46), rep("GSE37463", 9)))
disease <- factor(c(rep("LN", 32), rep("Normal", 14), rep("Normal", 9)), levels = c("Normal", "LN"))
stopifnot(ncol(raw) == ncol(cor), length(disease) == ncol(raw) - 2)

cat("========== 漏洞1: 敏感性分析 GSE32591 46例单独 limma ==========\n")
# 方案A结果 (55例, ComBat后) 重新计算
eA <- as.matrix(cor[, 3:ncol(cor)]); rownames(eA) <- sym; storage.mode(eA) <- "double"
fA <- eBayes(lmFit(eA, model.matrix(~ disease)))
tA <- topTable(fA, number = Inf, adjust.method = "BH"); tA$gene <- rownames(tA)

# 仅 GSE32591 的 46 例 (32 LN vs 14 Normal, 单一平台无批次问题)
eS <- eA[, 1:46]
dS <- disease[1:46]
cat(sprintf("GSE32591子集: LN=%d Normal=%d\n", sum(dS=="LN"), sum(dS=="Normal")))
fS <- eBayes(lmFit(eS, model.matrix(~ dS)))
tS <- topTable(fS, number = Inf, adjust.method = "BH"); tS$gene <- rownames(tS)

m <- merge(tA[, c("gene","logFC")], tS[, c("gene","logFC")], by = "gene", suffixes = c("_A55","_S46"))
cat(sprintf("logFC 相关 (55例方案A vs GSE32591单独46例): Pearson r = %.4f (n=%d)\n",
            cor(m$logFC_A55, m$logFC_S46), nrow(m)))

sigA <- tA$gene[tA$adj.P.Val < 0.05 & abs(tA$logFC) >= 1]
sigS <- tS$gene[tS$adj.P.Val < 0.05 & abs(tS$logFC) >= 1]
ov <- intersect(sigA, sigS)
cat(sprintf("DEG (adj.P<0.05 & |logFC|>=1): 55例方案A=%d  GSE32591单独=%d  重叠=%d\n",
            length(sigA), length(sigS), length(ov)))
cat(sprintf("  55例方案A DEG 在46例中复现率 = %d/%d = %.1f%%\n",
            length(ov), length(sigA), 100*length(ov)/length(sigA)))
cat(sprintf("  Jaccard = %.3f\n", length(ov)/length(union(sigA, sigS))))

topA20 <- head(tA$gene, 20); topS20 <- head(tS$gene, 20)
cat(sprintf("top20 (按P) 重叠 = %d/20\n", length(intersect(topA20, topS20))))
cat("55例方案A top20:", paste(topA20, collapse = ", "), "\n")
cat("GSE32591单独 top20:", paste(topS20, collapse = ", "), "\n")

# 方向一致性
mm <- merge(tA[, c("gene","logFC")], tS[, c("gene","logFC")], by = "gene", suffixes = c(".A",".S"))
sameDir <- sum(sign(mm$logFC.A) == sign(mm$logFC.S))
cat(sprintf("全基因 logFC 方向一致: %d/%d (%.1f%%)\n", sameDir, nrow(mm), 100*sameDir/nrow(mm)))
# 55例方案A的显著DEG在46例中的方向一致率
sigBoth <- mm[mm$gene %in% sigA, ]
cat(sprintf("方案A的%d个DEG在46例分析中方向一致: %d (%.1f%%)\n",
            nrow(sigBoth), sum(sign(sigBoth$logFC.A)==sign(sigBoth$logFC.S)),
            100*mean(sign(sigBoth$logFC.A)==sign(sigBoth$logFC.S))))

write.csv(tS[, c("gene","logFC","AveExpr","t","P.Value","adj.P.Val")],
          "limma_DEG_sens46.csv", row.names = FALSE, fileEncoding = "UTF-8")

cat("\n========== 漏洞3: ComBat vs removeBatchEffect PCA 对比 ==========\n")
eR <- as.matrix(raw[, 3:ncol(raw)]); rownames(eR) <- sym; storage.mode(eR) <- "double"
# removeBatchEffect: 保留疾病差异, 去除批次
eRBE <- removeBatchEffect(eR, batch = batch, design = model.matrix(~ disease))

pca <- function(X) {
  pc <- prcomp(X, center = TRUE, scale. = FALSE)
  list(PC1 = pc$x[,1], PC2 = pc$x[,2],
       v1 = summary(pc)$importance[2, 1], v2 = summary(pc)$importance[2, 2])
}
pC <- pca(t(eA));  pR <- pca(t(eRBE)); pW <- pca(t(eR))  # ComBat / RBE / 原始

cat(sprintf("PC1-PC2 空间样本坐标相关 (ComBat vs RBE): PC1 r=%.4f  PC2 r=%.4f\n",
            cor(pC$PC1, pR$PC1), cor(pC$PC2, pR$PC2)))
for (nm in c("原始", "ComBat", "removeBatchEffect")) {
  M  <- if (nm=="原始") eR else if (nm=="ComBat") eA else eRBE
  pp <- pca(t(M)); X <- t(M)
  a1 <- adonis2(X ~ batch,          permutations = 999)
  a2 <- adonis2(X ~ disease,        permutations = 999)
  a3 <- adonis2(X ~ batch + disease, by = "margin", permutations = 999)
  cat(sprintf("[%s] PC1方差占比=%.1f%% | adonis: batch R2=%.3f disease R2=%.3f | 边际: batch=%.3f disease=%.3f\n",
              nm, 100*pp$v1, a1$R2[1], a2$R2[1], a3$R2[1], a3$R2[2]))
}
# PC1与疾病/批次的相关
for (nm in c("ComBat", "removeBatchEffect")) {
  pp <- if (nm=="ComBat") pC else pR
  cat(sprintf("[%s] PC1~疾病 ANOVA R2=%.3f p=%.2e ; PC1~批次 R2=%.3f p=%.3f\n", nm,
              summary(lm(pp$PC1 ~ disease))$r.squared, summary(aov(pp$PC1 ~ disease))[[1]][1,5],
              summary(lm(pp$PC1 ~ batch))$r.squared, summary(aov(pp$PC1 ~ batch))[[1]][1,5]))
}

# PCA 三联图
png("combat_vs_rbe_pca.png", width = 2100, height = 700, res = 130)
par(mfrow = c(1, 3), mar = c(4, 4, 3, 1))
draw <- function(pp, ttl) {
  plot(pp$PC1, pp$PC2, pch = ifelse(disease=="LN", 16, 17),
       col  = ifelse(disease=="LN", "#D7301F", "#2166AC"),
       xlab = sprintf("PC1 (%.1f%%)", 100*pp$v1),
       ylab = sprintf("PC2 (%.1f%%)", 100*pp$v2),
       main = ttl, cex = 1.1, cex.lab = 1.0)
  points(pp$PC1[batch=="GSE37463"], pp$PC2[batch=="GSE37463"], cex = 1.6)
  abline(h=0, v=0, col="grey85", lty=3)
  legend("topleft", bty = "n", cex = 0.85,
         legend = c("LN (GSE32591)", "Normal (GSE32591)", "Normal (GSE37463, 加圈)"),
         col = c("#D7301F", "#2166AC", "#000000"), pch = c(16, 17, 1))
}
draw(pW, "原始 (未校正)")
draw(pC, "ComBat (ref=GSE32591)")
draw(pR, "limma::removeBatchEffect")
dev.off()
cat("\n图已保存: combat_vs_rbe_pca.png\n")

saveRDS(eRBE, "train55_removeBatchEffect.rds")
cat("removeBatchEffect矩阵已保存: train55_removeBatchEffect.rds\n")
