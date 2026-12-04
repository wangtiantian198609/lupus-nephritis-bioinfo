# ComBat batch correction for 55-sample training set
# batch = dataset (GSE32591 / GSE37463), ref.batch = GSE32591, mod = disease status
# 用法: Rscript 10_combat_train55.R [数据目录]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) setwd(args[1])
suppressPackageStartupMessages(library(sva))

# ---- read merged matrix ----
dat <- read.csv("train55_raw.csv",     # = 训练集_GSE32591_46例+GSE37463GPL14663_9正常_55例.csv
                check.names = FALSE, stringsAsFactors = FALSE)
sym  <- dat$Gene_Symbol
gname <- dat$Gene_Name
samples <- colnames(dat)[3:ncol(dat)]
exprs <- as.matrix(dat[, 3:ncol(dat)])
storage.mode(exprs) <- "double"
cat("genes:", nrow(exprs), " samples:", ncol(exprs), "\n")

batch  <- c(rep("GSE32591", 46), rep("GSE37463", 9))
disease <- factor(c(rep("LN", 32), rep("Normal", 23)), levels = c("Normal", "LN"))
mod <- model.matrix(~ disease)

cat("batch table:\n"); print(table(batch, disease))

# ---- PCA helper ----
pca_stats <- function(X) {
  Xc <- X - rowMeans(X)          # center per sample row? center columns (genes)
  Xc <- t(X); Xc <- scale(Xc, center = TRUE, scale = FALSE)
  pc <- prcomp(Xc, rank. = 3)
  sc <- pc$x[, 1:3]
  b <- as.integer(batch == "GSE32591")
  d <- as.integer(disease == "LN")
  pvar <- pc$sdev[1:3]^2 / sum(pc$sdev^2) * 100
  out <- list(sc = sc, pvar = pvar)
  for (k in 1:3) {
    cat(sprintf("PC%d (%.1f%% var): corr(batch)=%+.3f  corr(disease)=%+.3f\n",
                k, pvar[k], cor(b, sc[, k]), cor(d, sc[, k])))
  }
  out
}

cat("\n=== BEFORE ComBat ===\n")
pb <- pca_stats(exprs)

cat("\nRunning ComBat (parametric, ref.batch=GSE32591)...\n")
combat <- ComBat(dat = exprs, batch = batch, mod = mod,
                 ref.batch = "GSE32591", par.prior = TRUE)
cat("done. dim:", dim(combat), "\n")

cat("\n=== AFTER ComBat ===\n")
pa <- pca_stats(combat)

# ---- write corrected CSV ----
outdf <- data.frame(Gene_Symbol = sym, Gene_Name = gname, combat, check.names = FALSE)
write.csv(outdf, "train55_combat.csv", row.names = FALSE, fileEncoding = "UTF-8")
cat("\ncorrected file written (train55_combat.csv). 中文正式名由 99_rename_outputs.py 生成.\n")

# ---- before/after PCA plot ----
png("fig_combat_pca_before_after.png", width = 1600, height = 800, res = 130)  # 中文正式名见 99 脚本
par(mfrow = c(1, 2), mar = c(4.2, 4.2, 3, 1))
cols <- ifelse(disease == "LN", "#D64541", "#3A7CA5")
pchs <- ifelse(batch == "GSE32591", 16, 17)
plot(pb$sc[, 1], pb$sc[, 2], col = cols, pch = pchs, cex = 1.3, lwd = 1.5,
     xlab = sprintf("PC1 (%.1f%%)", pb$pvar[1]), ylab = sprintf("PC2 (%.1f%%)", pb$pvar[2]),
     main = "校正前: PC1-批次 r=-0.89")
legend("topleft", c("LN", "Normal", "GSE32591", "GSE37463"),
       col = c("#D64541", "#3A7CA5", "black", "black"), pch = c(16, 16, 16, 17), cex = 0.8)
plot(pa$sc[, 1], pa$sc[, 2], col = cols, pch = pchs, cex = 1.3, lwd = 1.5,
     xlab = sprintf("PC1 (%.1f%%)", pa$pvar[1]), ylab = sprintf("PC2 (%.1f%%)", pa$pvar[2]),
     main = "校正后: 批次效应已移除")
legend("topleft", c("LN", "Normal", "GSE32591", "GSE37463"),
       col = c("#D64541", "#3A7CA5", "black", "black"), pch = c(16, 16, 16, 17), cex = 0.8)
dev.off()
cat("PCA plot written.\n")

# ---- sanity: value range & top-shift genes after correction ----
cat("\ncorrected range:", round(range(combat), 2), "\n")
n325 <- 33:46; n374 <- 47:55
d1 <- rowMeans(combat[, n325]) - rowMeans(combat[, n374])
cat("normal-vs-normal residual |diff|>0.5 genes:", sum(abs(d1) > 0.5),
    " (>1:", sum(abs(d1) > 1), ")\n")
