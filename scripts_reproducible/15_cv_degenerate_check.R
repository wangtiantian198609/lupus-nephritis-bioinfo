## cv_degenerate_check.R: 5折CV预测值退化检查 (min 与 1se 双标准)
## 用法: Rscript 15_cv_degenerate_check.R [数据目录]
## 注意: 本脚本为快速诊断(检查预测概率是否退化、min/1se 是否一致), 模块取自全集 WGCNA,
##       属于"半泄露"快速检查, 不作为正式性能估计。正式无泄露 5 折 CV 见 14 脚本(折内重跑 WGCNA)。
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) setwd(args[1])
suppressMessages(library(glmnet)); suppressMessages(library(limma))
set.seed(42)
combat <- read.csv("train55_combat.csv", row.names = 1, check.names = FALSE)
combat <- combat[, !colnames(combat) %in% c("Gene_Name")]
lab_tr <- as.integer(grepl("LN", colnames(combat)))
load("wgcna_train55.RData")
stopifnot(all(colnames(Xf) %in% rownames(combat)))
stopifnot(length(moduleColors) == ncol(Xf))
keymods <- c("turquoise", "red", "pink")
mod_keep <- colnames(Xf)[moduleColors %in% keymods]

deg_in_fold <- function(X, lab) {
  design <- model.matrix(~ factor(lab))
  fit <- eBayes(lmFit(X, design))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
  tt$gene <- rownames(X)
  tt[tt$adj.P.Val < 0.05 & abs(tt$logFC) >= 1, ]
}
auc_mw <- function(s, l) {
  s1 <- s[l == 1]; s0 <- s[l == 0]
  r <- rank(c(s1, s0))
  (sum(r[1:length(s1)]) - length(s1) * (length(s1) + 1) / 2) / (length(s1) * length(s0))
}
folds <- 5
idx1 <- sample(which(lab_tr == 1)); idx0 <- sample(which(lab_tr == 0))
foldid <- integer(55)
foldid[idx1] <- rep(1:5, length.out = 32); foldid[idx0] <- rep(1:5, length.out = 23)
pred_min <- numeric(55); pred_1se <- numeric(55)
ncoef <- integer(5)
for (k in 1:5) {
  tr <- foldid != k; te <- foldid == k
  dk <- deg_in_fold(combat[, tr], lab_tr[tr])
  sk <- dk[dk$gene %in% mod_keep, ]
  gk <- c(sk$gene[sk$logFC > 0], sk$gene[sk$logFC < 0])
  set.seed(42 + k)
  cf <- cv.glmnet(t(as.matrix(combat[gk, tr])), lab_tr[tr], family = "binomial", alpha = 1, nfolds = 5)
  pred_min[te] <- predict(cf, t(as.matrix(combat[gk, te])), s = "lambda.min", type = "response")[, 1]
  pred_1se[te] <- predict(cf, t(as.matrix(combat[gk, te])), s = "lambda.1se", type = "response")[, 1]
  ncoef[k] <- length(coef(cf, s = "lambda.min")@x)
}
cat("=== 退化检查 ===\n")
cat("pred_min : range=", paste(round(range(pred_min), 4), collapse = "~"),
    "| LN均值=", round(mean(pred_min[lab_tr == 1]), 4),
    "| N均值=", round(mean(pred_min[lab_tr == 0]), 4), "\n")
cat("pred_1se : range=", paste(round(range(pred_1se), 4), collapse = "~"),
    "| LN均值=", round(mean(pred_1se[lab_tr == 1]), 4),
    "| N均值=", round(mean(pred_1se[lab_tr == 0]), 4), "\n")
cat("pooled AUC (lambda.min) =", round(auc_mw(pred_min, lab_tr), 4),
    "| pooled AUC (lambda.1se) =", round(auc_mw(pred_1se, lab_tr), 4), "\n")
cat("lambda.min 非零系数数 per fold:", paste(ncoef, collapse = ", "), "\n")
cat("正确分类个数(min):", sum((pred_min > 0.5) == (lab_tr == 1)), "/55\n")
