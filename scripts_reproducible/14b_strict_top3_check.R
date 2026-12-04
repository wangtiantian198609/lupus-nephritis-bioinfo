## 14b_strict_top3_check.R (临时敏感性检验, 不纳入正式流水线)
## 严格无泄露 5 折 CV 的收紧版: 折内 WGCNA 仅取 |cor_LN| 最大的 3 个关键模块
suppressMessages(library(glmnet))
suppressMessages(library(limma))
suppressMessages(library(WGCNA))
set.seed(42)
combat <- read.csv("train55_combat.csv", row.names = 1, check.names = FALSE)
combat <- combat[, !colnames(combat) %in% c("Gene_Name", "Gene_name", "gene_name")]
lab_tr <- as.integer(grepl("LN", colnames(combat)))

auc_mw <- function(score, lab) {
  s1 <- score[lab == 1]; s0 <- score[lab == 0]
  n1 <- length(s1); n0 <- length(s0)
  if (n1 == 0 || n0 == 0) return(NA)
  r <- rank(c(s1, s0))
  (sum(r[1:n1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
deg_in_fold <- function(X, lab) {
  design <- model.matrix(~ factor(lab))
  fit <- eBayes(lmFit(X, design))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
  tt$gene <- rownames(X)
  tt[tt$adj.P.Val < 0.05 & abs(tt$logFC) >= 1, ]
}
wgcna_in_fold_top3 <- function(Xtr, labtr, seed_k) {
  X <- t(Xtr)
  mads <- apply(X, 2, mad)
  keep <- names(sort(mads, decreasing = TRUE))[1:min(5000, ncol(X))]
  Xf <- X[, keep]
  trait <- data.frame(LN = as.integer(labtr))
  set.seed(seed_k)
  net <- blockwiseModules(Xf, power = 6, networkType = "signed hybrid",
                          TOMType = "signed", minModuleSize = 30,
                          reassignThreshold = 0, mergeCutHeight = 0.25,
                          numericLabels = TRUE, pamRespectsDendro = FALSE,
                          maxBlockSize = 6000, verbose = 0)
  cols <- labels2colors(net$colors)
  MEs <- moduleEigengenes(Xf, cols)$eigengenes
  mods <- setdiff(unique(cols), "grey")
  r <- vapply(mods, function(m) cor(MEs[[paste0("ME", m)]], trait$LN, use = "p"), numeric(1))
  pv <- vapply(mods, function(m) corPvalueStudent(r[m], nrow(Xf)), numeric(1))
  ord <- order(-abs(r))
  keepmods <- mods[ord][1:min(3, length(mods))]   # 收紧: 仅 |cor| 最大 3 模块
  list(genes = colnames(Xf)[cols %in% keepmods], mods = keepmods,
       cor = r[keepmods], p = pv[keepmods])
}

ytr <- lab_tr
folds <- 5
idx1 <- sample(which(ytr == 1)); idx0 <- sample(which(ytr == 0))
foldid <- integer(55)
foldid[idx1] <- rep(1:folds, length.out = length(idx1))
foldid[idx0] <- rep(1:folds, length.out = length(idx0))
cv_auc <- numeric(folds); pred_all <- numeric(55); ncoef_all <- integer(folds)
for (k in 1:folds) {
  tr <- foldid != k; te <- foldid == k
  degk <- deg_in_fold(combat[, tr], ytr[tr])
  wk <- wgcna_in_fold_top3(combat[, tr], ytr[tr], seed_k = 100 + k)
  sigk <- degk[degk$gene %in% wk$genes, ]
  gk <- c(sigk$gene[sigk$logFC > 0], sigk$gene[sigk$logFC < 0])
  if (length(gk) < 3) { cv_auc[k] <- NA; pred_all[te] <- NA; cat("skip fold", k, "\n"); next }
  set.seed(42 + k)
  cfit <- cv.glmnet(t(as.matrix(combat[gk, tr])), ytr[tr], family = "binomial",
                    alpha = 1, nfolds = 3)
  p <- predict(cfit, t(as.matrix(combat[gk, te])), s = "lambda.min", type = "response")[, 1]
  pred_all[te] <- p
  cv_auc[k] <- auc_mw(p, ytr[te])
  ncoef_all[k] <- sum(coef(cfit, s = "lambda.min")@x != 0)
  cat(sprintf("fold %d: DEG=%d, top3模块=%s(%d基因), 交集=%d, AUC=%.3f, 非零系数=%d\n",
              k, nrow(degk), paste(sprintf("%s(%.2f)", wk$mods, wk$cor), collapse = "/"),
              length(wk$genes), nrow(sigk), cv_auc[k], ncoef_all[k]))
}
ok <- !is.na(pred_all)
cat(sprintf("STRICT-TOP3 5折AUC: %s | 均值=%.3f±%.3f | 合并AUC=%.4f\n",
            paste(sprintf("%.3f", cv_auc), collapse = ", "),
            mean(cv_auc, na.rm = TRUE), sd(cv_auc, na.rm = TRUE),
            auc_mw(pred_all[ok], ytr[ok])))
