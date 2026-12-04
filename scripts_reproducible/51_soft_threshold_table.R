## 51_soft_threshold_table.R
## 目的: 输出 pickSoftThreshold 考察范围表 (powerVector = 1:20 的 fitIndices) 供补充材料
## 与脚本 13 完全同参: signed hybrid, MAD top5000, train55_combat.csv
## 输出: F:/2026.8.16起博士课题返工/repro_smoke/soft_threshold_fitindices_train55.csv

setwd("C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59")
suppressMessages(library(WGCNA))
allowWGCNAThreads()

dat <- read.csv("train55_combat.csv", check.names = FALSE)
genes <- dat$Gene_Symbol
expr <- as.matrix(dat[, -(1:2)])
rownames(expr) <- genes
X <- t(expr)  # samples x genes
mads <- apply(X, 2, mad)
keep <- names(sort(mads, decreasing = TRUE))[1:5000]
Xf <- X[, keep]

set.seed(1)
sft <- pickSoftThreshold(Xf, networkType = "signed hybrid",
                         powerVector = 1:20, verbose = 0)
fi <- sft$fitIndices
colnames(fi) <- c("Power", "SFT.R.sq", "slope", "truncated.R.sq", "mean.k", "median.k", "max.k")
print(fi, row.names = FALSE)
cat("Chosen power estimate:", sft$powerEstimate, "\n")

write.csv(fi, utils::shortPathName("F:/2026.8.16起博士课题返工/repro_smoke/soft_threshold_fitindices_train55.csv"),
          row.names = FALSE)
cat("saved: F:/2026.8.16起博士课题返工/repro_smoke/soft_threshold_fitindices_train55.csv\n")
