# Statistical evidence: adonis variance partitioning + limma dual-track + canonical LN gene check
# 用法: Rscript 11_adonis_limma_evidence.R [数据目录]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) setwd(args[1])
suppressPackageStartupMessages({library(vegan); library(limma)})

raw <- read.csv("train55_raw.csv",    check.names = FALSE)  # = 训练集_GSE32591_46例+GSE37463GPL14663_9正常_55例.csv
cor <- read.csv("train55_combat.csv", check.names = FALSE)  # = 训练集55例_ComBat批次校正后.csv
sym <- raw$Gene_Symbol
Xr <- t(as.matrix(raw[, 3:ncol(raw)])); Xc <- t(as.matrix(cor[, 3:ncol(cor)]))
storage.mode(Xr) <- "double"; storage.mode(Xc) <- "double"
batch   <- factor(c(rep("GSE32591", 46), rep("GSE37463", 9)))
disease <- factor(c(rep("LN", 32), rep("Normal", 23)), levels = c("Normal", "LN"))

cat("========== 1) adonis 方差分解 (Euclidean, 999 perm) ==========\n")
for (nm in c("校正前(raw)", "校正后(ComBat)")) {
  X <- if (nm == "校正前(raw)") Xr else Xc
  a1 <- adonis2(X ~ batch,         data = NULL, by = "margin", permutations = 999)
  a2 <- adonis2(X ~ disease,       by = "margin", permutations = 999)
  a3 <- adonis2(X ~ batch + disease, by = "margin", permutations = 999)
  cat(sprintf("\n[%s]\n", nm))
  cat(sprintf("  batch 单独      R2=%.3f  p=%.3f\n", a1$R2[1], a1$`Pr(>F)`[1]))
  cat(sprintf("  disease 单独    R2=%.3f  p=%.3f\n", a2$R2[1], a2$`Pr(>F)`[1]))
  cat(sprintf("  联合模型边际R2:  batch=%.3f  disease=%s\n", a3$R2[1],
      sprintf("%.3f", a3$R2[2])))
}

cat("\n========== 2) limma 双轨 DEG 一致性 ==========\n")
# 方案A: ComBat校正后 ~ disease
eA <- as.matrix(cor[, 3:ncol(cor)]); rownames(eA) <- sym
dA <- model.matrix(~ disease)
fA <- eBayes(lmFit(eA, dA))
tA <- topTable(fA, number = Inf, adjust.method = "BH"); tA$gene <- rownames(tA)
# 方案B: 原始 ~ batch + disease
eB <- as.matrix(raw[, 3:ncol(raw)]); rownames(eB) <- sym
dB <- model.matrix(~ batch + disease)
fB <- eBayes(lmFit(eB, dB))
tB <- topTable(fB, number = Inf, coef = "diseaseLN", adjust.method = "BH"); tB$gene <- rownames(tB)

m <- merge(tA[, c("gene","logFC")], tB[, c("gene","logFC")], by = "gene", suffixes = c("_A","_B"))
cat(sprintf("logFC 相关 (方案A vs 方案B): Pearson r = %.4f  (n=%d)\n",
            cor(m$logFC_A, m$logFC_B), nrow(m)))
sigA <- tA$gene[tA$adj.P.Val < 0.05 & abs(tA$logFC) >= 1]
sigB <- tB$gene[tB$adj.P.Val < 0.05 & abs(tB$logFC) >= 1]
cat(sprintf("DEG (adj.P<0.05 & |logFC|>=1): 方案A=%d  方案B=%d  重叠=%d  Jaccard=%.3f\n",
            length(sigA), length(sigB), length(intersect(sigA,sigB)),
            length(intersect(sigA,sigB)) / length(union(sigA,sigB))))
topA <- tA$gene[tA$adj.P.Val < 0.05 & abs(tA$logFC) >= 1]
cat("方案A top10 (按P):", paste(head(tA$gene, 10), collapse=", "), "\n")
cat("方案B top10 (按P):", paste(head(tB$gene, 10), collapse=", "), "\n")

cat("\n========== 3) 经典LN金标准基因方向检验 (方案A) ==========\n")
canonical <- c(IFNG="up", CXCL10="up", CXCL9="up", MX1="up", ISG15="up", OAS1="up",
               LY6E="up", IFI44L="up", STAT1="up", IRF7="up",
               LCN2="up", CEACAM8="up", ELANE="up", DEFA4="up", MPO="up",
               C1QA="up", C1QB="up", C1QC="up", FCGR2A="up", JCHAIN="up")
hit <- 0; tot <- 0
for (g in names(canonical)) {
  if (g %in% tA$gene) {
    row <- tA[tA$gene == g, ]
    d <- ifelse(row$logFC > 0, "up", "down")
    ok <- d == canonical[g]; tot <- tot + 1; hit <- hit + ok
    cat(sprintf("  %-8s logFC=%+.2f adjP=%.2e  预期%s  %s\n",
                g, row$logFC, row$adj.P.Val, canonical[g], ifelse(ok,"OK","X")))
  } else cat(sprintf("  %-8s 不在矩阵\n", g))
}
cat(sprintf("方向一致: %d/%d\n", hit, tot))

# save DE tables (ASCII 名; 中文正式名由 99_rename_outputs.py 生成)
write.csv(tA[, c("gene","logFC","AveExpr","t","P.Value","adj.P.Val")],
          "limma_degA.csv", row.names = FALSE, fileEncoding = "UTF-8")
write.csv(tB[, c("gene","logFC","AveExpr","t","P.Value","adj.P.Val")],
          "limma_degB.csv", row.names = FALSE, fileEncoding = "UTF-8")
cat("\nDEG tables saved (limma_degA.csv / limma_degB.csv).\n")
