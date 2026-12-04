# WGCNA on 55-sample training set (ComBat-corrected)
# Output: module assignment, module-trait correlation, hub genes
# 用法: Rscript 13_wgcna_train55.R [数据目录]

library(WGCNA)
options(stringsAsFactors = FALSE)
allowWGCNAThreads(4)
set.seed(1)   # for reproducibility (blockwiseModules pamStage)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) setwd(args[1])

# ---------- 1. Load data ----------
dat <- read.csv("train55_combat.csv", check.names = FALSE)
genes <- dat$Gene_Symbol
expr <- as.matrix(dat[, -(1:2)])
rownames(expr) <- genes
X <- t(expr)  # samples x genes

cat("Input:", nrow(X), "samples x", ncol(X), "genes\n")

# Trait: LN = 1 (first 32 cols), Normal = 0
trait <- data.frame(LN = c(rep(1, 32), rep(0, 23)))
rownames(trait) <- rownames(X)

# ---------- 2. Filter genes by MAD (top 5000) ----------
mads <- apply(X, 2, mad)
keep <- names(sort(mads, decreasing = TRUE))[1:5000]
Xf <- X[, keep]
cat("After MAD filtering (top 5000):", ncol(Xf), "genes\n")

gsg <- goodSamplesGenes(Xf)
cat("goodSamplesGenes OK:", gsg$allOK, "\n")

# ---------- 3. Sample clustering / outlier check ----------
sampleTree <- hclust(dist(Xf), method = "average")
png("WGCNA_sample_cluster.png", width = 1200, height = 600, res = 110)
par(mar = c(1, 5, 3, 1))
plot(sampleTree, main = "Sample clustering (55 samples)", sub = "", xlab = "",
     cex = 0.55, cex.main = 1.3)
dev.off()
cl <- cutree(sampleTree, h = 150)  # detect gross outliers
cat("Samples in clusters at h=150:", length(unique(cl)), "sizes:", table(cl), "\n")

# ---------- 4. Soft threshold ----------
sft <- pickSoftThreshold(Xf, networkType = "signed hybrid",
                         powerVector = 1:20, verbose = 0)
sp <- sft$powerEstimate
if (is.na(sp)) sp <- 6
cat("Chosen soft power:", sp, "\n")

png("WGCNA_soft_threshold.png", width = 1200, height = 550, res = 110)
par(mfrow = c(1, 2), mar = c(4.5, 5, 3, 1))
cex1 <- 0.8
plot(sft$fitIndices$Power, -sign(sft$fitIndices$slope) * sft$fitIndices$SFT.R.sq,
     xlab = "Soft Threshold (power)", ylab = "Scale Free Topology Model Fit (signed R^2)",
     type = "n", main = "Scale independence")
text(sft$fitIndices$Power, -sign(sft$fitIndices$slope) * sft$fitIndices$SFT.R.sq,
     labels = sft$fitIndices$Power, cex = cex1, col = "red")
abline(h = 0.85, col = "red", lty = 2)
plot(sft$fitIndices$Power, sft$fitIndices$mean.k.,
     xlab = "Soft Threshold (power)", ylab = "Mean Connectivity",
     type = "n", main = "Mean connectivity")
text(sft$fitIndices$Power, sft$fitIndices$mean.k., labels = sft$fitIndices$Power, cex = cex1, col = "red")
dev.off()

# ---------- 5. Build network & modules ----------
net <- blockwiseModules(Xf, power = sp, networkType = "signed hybrid",
                        TOMType = "signed", minModuleSize = 30,
                        reassignThreshold = 0, mergeCutHeight = 0.25,
                        numericLabels = TRUE, pamRespectsDendro = FALSE,
                        maxBlockSize = 6000, verbose = 0)
moduleColors <- labels2colors(net$colors)
cat("Modules identified:", length(unique(net$colors)), "\n")
print(table(moduleColors))

# Module dendrogram
png("WGCNA_gene_dendro.png", width = 1400, height = 600, res = 110)
plotDendroAndColors(net$dendrograms[[1]], moduleColors[net$blockGenes[[1]]],
                    "Module", dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05, main = "Gene dendrogram & module colors")
dev.off()

# ---------- 6. Module-trait correlation ----------
MEs <- orderMEs(moduleEigengenes(Xf, moduleColors)$eigengenes)
moduleTraitCor <- cor(MEs, trait, use = "p")
moduleTraitP <- corPvalueStudent(moduleTraitCor, nrow(Xf))

png("WGCNA_module_trait_heatmap.png", width = 800, height = 700, res = 110)
textMat <- paste(signif(moduleTraitCor, 2), "\n(", signif(moduleTraitP, 1), ")", sep = "")
dim(textMat) <- dim(moduleTraitCor)
labeledHeatmap(Matrix = moduleTraitCor, xLabels = colnames(trait),
               yLabels = colnames(MEs), ySymbols = colnames(MEs),
               colorLabels = FALSE, colors = blueWhiteRed(50),
               textMatrix = textMat, setStdMargins = FALSE,
               cex.text = 0.7, zlim = c(-1, 1),
               main = "Module-trait relationships (LN vs Normal)")
dev.off()

# ---------- 7. Gene stats: kME (MM) & GS ----------
kME <- signedKME(Xf, MEs)
geneInfo <- data.frame(Gene_Symbol = colnames(Xf), Module = moduleColors,
                       stringsAsFactors = FALSE)
for (m in colnames(MEs)) {
  geneInfo[[paste0("kME_", sub("^ME", "", m))]] <- kME[colnames(Xf), paste0("kME", sub("^ME", "", m))]
}
# Gene significance = cor(gene, trait)
GS.LN <- as.numeric(cor(Xf, trait$LN, use = "p"))
geneInfo$GS_LN <- GS.LN
geneInfo$GS_p <- corPvalueStudent(GS.LN, nrow(Xf))
write.csv(geneInfo, "WGCNA_gene_module_kME_GS.csv", row.names = FALSE, fileEncoding = "UTF-8")

# ---------- 8. Module summary + hub genes ----------
modTab <- data.frame()
hubList <- list()
for (cc in unique(moduleColors)) {
  idx <- moduleColors == cc
  me <- sub("ME", "", grep(paste0("^ME", cc, "$"), colnames(MEs), value = TRUE))
  r <- moduleTraitCor[paste0("ME", cc), "LN"]
  p <- moduleTraitP[paste0("ME", cc), "LN"]
  subG <- geneInfo[idx, ]
  subG$kSelf <- subG[[paste0("kME_", cc)]]
  hubs <- subG[order(-abs(subG$kSelf)), ]
  hubStr <- paste(head(hubs$Gene_Symbol, 10), collapse = ",")
  modTab <- rbind(modTab, data.frame(Module = cc, Size = sum(idx),
                                     cor_LN = round(r, 3), p_LN = signif(p, 3),
                                     TopHubGenes = hubStr))
  hubList[[cc]] <- data.frame(Module = cc, hubs[, c("Gene_Symbol", "kSelf", "GS_LN", "GS_p")][1:30, ])
}
modTab <- modTab[order(-abs(modTab$cor_LN)), ]
write.csv(modTab, "WGCNA_module_trait_summary.csv", row.names = FALSE, fileEncoding = "UTF-8")
hubAll <- do.call(rbind, hubList)
write.csv(hubAll, "WGCNA_hub_top30.csv", row.names = FALSE, fileEncoding = "UTF-8")

# ---------- 9. Save MEs for downstream ----------
meDF <- data.frame(Sample = rownames(Xf), MEs, LN = trait$LN)
write.csv(meDF, "WGCNA_module_eigengenes.csv", row.names = FALSE, fileEncoding = "UTF-8")

# Save key R objects for later steps
save(Xf, moduleColors, MEs, trait, geneInfo, kME, net, file = "wgcna_train55.RData")

cat("\n=== Module-trait summary ===\n")
print(modTab)
cat("\nDone.\n")
