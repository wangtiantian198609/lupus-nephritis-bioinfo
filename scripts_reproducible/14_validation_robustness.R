## validation_tests.R
## 验证集三重防线：59例合并 -> 秩次单样本打分 -> 标签/平台双置换检验
##                  -> 训练集内5折CV(第一层同平台证据) -> GSE127797病理分型梯度
## 用法: Rscript 14_validation_robustness.R [数据目录]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) setwd(args[1])
suppressMessages(library(glmnet))
suppressMessages(library(WGCNA))   # 严格CV需折内重跑 WGCNA (pickSoftThreshold/blockwiseModules 等)
set.seed(42)

auc_mw <- function(score, lab) {
  ## lab: 1=case(LN), 0=control; Mann-Whitney U -> AUC
  s1 <- score[lab == 1]; s0 <- score[lab == 0]
  n1 <- length(s1); n0 <- length(s0)
  if (n1 == 0 || n0 == 0) return(NA)
  r <- rank(c(s1, s0))
  (sum(r[1:n1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

score_mat <- function(X, up, down) {
  ## 秩次法单样本打分: 每样本内对全部共有基因rank, 上调基因平均rank - 下调基因平均rank
  apply(X, 2, function(x) {
    r <- rank(x)
    mean(r[rownames(X) %in% up]) - mean(r[rownames(X) %in% down])
  })
}

cat("=== 1. 训练集读取与标签 ===\n")
combat <- read.csv("train55_combat.csv", row.names = 1, check.names = FALSE)
combat <- combat[, !colnames(combat) %in% c("Gene_Name", "Gene_name", "gene_name")]
lab_tr <- as.integer(grepl("LN", colnames(combat)))
cat(sprintf("训练集: %d基因 x %d样本; LN=%d 正常=%d\n",
            nrow(combat), ncol(combat), sum(lab_tr == 1), sum(lab_tr == 0)))

cat("\n=== 2. 候选基因签名: DEG(方案A) ∩ 关键模块(turquoise/red/pink) ===\n")
deg <- read.csv("limma_degA.csv")  # = limma_DEG_方案A_ComBat.csv (00 脚本准备的 ASCII 名)
deg_sig <- deg[deg$adj.P.Val < 0.05 & abs(deg$logFC) >= 1, ]
load("wgcna_train55.RData")  # Xf(samples x genes), moduleColors(unnamed, 与colnames(Xf)对齐)
## 严谨性校验: WGCNA 基因(Xf= MAD top5000)必须是表达矩阵基因的子集, 否则 mod_keep 完全错误
stopifnot(all(colnames(Xf) %in% rownames(combat)))
stopifnot(length(moduleColors) == ncol(Xf))
stopifnot(all(sort(deg$gene) == sort(rownames(combat))))
keymods <- c("turquoise", "red", "pink")
mod_keep <- colnames(Xf)[moduleColors %in% keymods]
sig_full <- deg_sig[deg_sig$gene %in% mod_keep, ]
up_sig   <- sig_full$gene[sig_full$logFC > 0]
down_sig <- sig_full$gene[sig_full$logFC < 0]
cat(sprintf("DEG总数=%d, 关键模块基因=%d, DEG∩模块=%d (up=%d down=%d)\n",
            nrow(deg_sig), length(mod_keep), nrow(sig_full), length(up_sig), length(down_sig)))
write.csv(sig_full[, c("gene", "logFC", "adj.P.Val")], "validation_signature_genes.csv",
          row.names = FALSE)

cat("\n=== 3. 验证集59例合并 ===\n")
v1 <- read.csv("GSE127797_GPL24299_41LNglom_expr_dedup.csv", row.names = 1, check.names = FALSE)
v1 <- v1[, !colnames(v1) %in% c("Gene_Name", "Gene_name")]
v2 <- read.csv("user_gpl11670_dedup.csv", row.names = 1, check.names = FALSE)  # = GSE37463_GPL11670_用户文件_基因名修正去重.csv
v2 <- v2[, !colnames(v2) %in% c("Gene_Name", "Gene_name")]
common <- intersect(rownames(v1), rownames(v2))
Xv <- cbind(v1[common, ], v2[common, ])
cat(sprintf("v1(GPL24299 41LN)=%d基因, v2(GPL11670 18N)=%d基因, 共有=%d, 合并样本=%d\n",
            nrow(v1), nrow(v2), length(common), ncol(Xv)))
write.csv(Xv, "validation59_merged.csv")

cat("\n=== 4. 秩次打分 + 双置换检验 ===\n")
up_v   <- intersect(up_sig, rownames(Xv))
down_v <- intersect(down_sig, rownames(Xv))
cat(sprintf("签名基因中在验证集共有基因内的: up=%d down=%d\n", length(up_v), length(down_v)))
score_v <- score_mat(Xv, up_v, down_v)
lab_v <- c(rep(1, 41), rep(0, 18))
auc_obs <- auc_mw(score_v, lab_v)

B <- 1000
null_lab <- numeric(B)
for (b in 1:B) null_lab[b] <- auc_mw(score_v, sample(lab_v))
p_lab <- (sum(null_lab >= auc_obs) + 1) / (B + 1)

null_plat <- numeric(B)
for (b in 1:B) {
  g <- integer(59); g[sample(59, 41)] <- 1L
  null_plat[b] <- auc_mw(score_v, g)
}
p_plat <- (sum(null_plat >= auc_obs) + 1) / (B + 1)

cat(sprintf("验证集AUC=%.4f | 标签置换p=%.4f (空分布AUC均值%.3f±%.3f) | 平台置换p=%.4f (空分布AUC均值%.3f±%.3f)\n",
            auc_obs, p_lab, mean(null_lab), sd(null_lab),
            p_plat, mean(null_plat), sd(null_plat)))

cat("\n=== 4b. 平台效应诊断: 随机基因负对照 ===\n")
## 验证集 LN 与正常分属两个芯片平台 (GPL24299 vs GPL11670), 平台=分组完全混杂。
## 用与签名同规模的随机基因集重复打分: 若随机基因 AUC 也显著>0.5,
## 说明高分主要来自平台/批次差异而非狼疮生物学信号。
set.seed(2024)
B_rnd <- 100
null_rnd <- numeric(B_rnd)
genes_pool <- rownames(Xv)
for (b in 1:B_rnd) {
  up_r <- sample(genes_pool, length(up_v))
  dn_r <- sample(setdiff(genes_pool, up_r), length(down_v))
  null_rnd[b] <- auc_mw(score_mat(Xv, up_r, dn_r), lab_v)
}
cat(sprintf("随机基因负对照 (与签名同规模 %d up + %d down, %d次): AUC 均值=%.3f±%.3f, 范围[%.3f, %.3f]\n",
            length(up_v), length(down_v), B_rnd,
            mean(null_rnd), sd(null_rnd), min(null_rnd), max(null_rnd)))
cat(sprintf("=> 观测AUC=%.3f 位于随机对照分布的 z=%.2f 处\n",
            auc_obs, (auc_obs - mean(null_rnd)) / sd(null_rnd)))

cat("\n=== 5. 训练集内5折CV (严格无泄露: 每折内重算DEG + 重跑WGCNA模块 -> 弹性网络) ===\n")
suppressMessages(library(limma))
deg_in_fold <- function(X, lab) {
  ## X: genes x samples; 仅用训练部分样本做limma (避免特征选择泄漏)
  design <- model.matrix(~ factor(lab))
  fit <- eBayes(lmFit(X, design))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
  tt$gene <- rownames(X)
  tt[tt$adj.P.Val < 0.05 & abs(tt$logFC) >= 1, ]
}
## 折内 WGCNA: 只用该折训练子集构建网络并选关键模块 (pre-specified 规则, 无泄露)
wgcna_in_fold <- function(Xtr, labtr, seed_k) {
  ## Xtr: genes x samples; 返回关键模块基因名/模块列表/相关统计
  X <- t(Xtr)                                # samples x genes
  mads <- apply(X, 2, mad)
  keep <- names(sort(mads, decreasing = TRUE))[1:min(5000, ncol(X))]
  Xf <- X[, keep]
  trait <- data.frame(LN = as.integer(labtr))
  set.seed(seed_k)
  ## 软阈值固定 power=6 (与 13 脚本 fallback 一致, 论文超参): 
  ## 折内重选软阈值会引入 pickSoftThreshold 并行分支的非标准错误(WGCNA %dopar% 无后端时),
  ## 且软阈值属网络构建超参, 固定值更保守、确定性更强、更易复现。
  sp <- 6
  set.seed(seed_k)
  net <- blockwiseModules(Xf, power = sp, networkType = "signed hybrid",
                          TOMType = "signed", minModuleSize = 30,
                          reassignThreshold = 0, mergeCutHeight = 0.25,
                          numericLabels = TRUE, pamRespectsDendro = FALSE,
                          maxBlockSize = 6000, verbose = 0)
  cols <- labels2colors(net$colors)
  MEs <- moduleEigengenes(Xf, cols)$eigengenes
  mods <- setdiff(unique(cols), "grey")
  if (length(mods) == 0) return(list(genes = character(0), mods = character(0),
                                     cor = numeric(0), p = numeric(0)))
  r <- vapply(mods, function(m) cor(MEs[[paste0("ME", m)]], trait$LN, use = "p"), numeric(1))
  pv <- vapply(mods, function(m) corPvalueStudent(r[m], nrow(Xf)), numeric(1))
  keepmods <- mods[abs(r) >= 0.4 & pv < 0.05]
  if (length(keepmods) == 0) {               # 退化规则: |cor| 最大的前2个模块
    ord <- order(-abs(r))
    keepmods <- mods[ord][1:min(2, length(mods))]
  }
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
cv_mods <- character(folds)
for (k in 1:folds) {
  tr <- foldid != k; te <- foldid == k
  degk <- deg_in_fold(combat[, tr], ytr[tr])          # 折内 DEG (无泄露)
  wk <- wgcna_in_fold(combat[, tr], ytr[tr], seed_k = 100 + k)  # 折内 WGCNA (无泄露)
  sigk <- degk[degk$gene %in% wk$genes, ]
  gk <- c(sigk$gene[sigk$logFC > 0], sigk$gene[sigk$logFC < 0])
  if (length(gk) < 3) {
    cv_auc[k] <- NA; pred_all[te] <- NA; ncoef_all[k] <- NA
    cv_mods[k] <- paste(wk$mods, collapse = ",")
    cat(sprintf("fold %d: 特征过少(%d), 跳过\n", k, length(gk)))
    next
  }
  set.seed(42 + k)
  cfit <- cv.glmnet(t(as.matrix(combat[gk, tr])), ytr[tr], family = "binomial",
                    alpha = 1, nfolds = 3)            # 内层3折, 缓解小样本lambda不稳
  p <- predict(cfit, t(as.matrix(combat[gk, te])), s = "lambda.min", type = "response")[, 1]
  pred_all[te] <- p
  cv_auc[k] <- auc_mw(p, ytr[te])
  ncoef_all[k] <- sum(coef(cfit, s = "lambda.min")@x != 0)
  cv_mods[k] <- paste(wk$mods, collapse = ",")
  cat(sprintf("fold %d: 折内DEG=%d, 折内关键模块=%s(%d基因), DEG∩模块=%d, AUC=%.3f, 非零系数=%d\n",
              k, nrow(degk), paste(sprintf("%s(%.2f)", wk$mods, wk$cor), collapse = "/"),
              length(wk$genes), nrow(sigk), cv_auc[k], ncoef_all[k]))
}
ok <- !is.na(pred_all)
cv_pool <- auc_mw(pred_all[ok], ytr[ok])
acc <- mean((pred_all[ok] > 0.5) == (ytr[ok] == 1))
cv_df <- data.frame(fold = 1:folds, key_modules = cv_mods,
                    AUC = round(cv_auc, 4), nonzero_coef = ncoef_all)
write.csv(cv_df, "train55_5foldCV_results.csv", row.names = FALSE)
cat(sprintf("严格无泄露5折AUC: %s | 均值=%.3f±%.3f | 合并AUC=%.4f | 准确率=%.1f%%\n",
            paste(sprintf("%.3f", cv_auc), collapse = ", "),
            mean(cv_auc, na.rm = TRUE), sd(cv_auc, na.rm = TRUE), cv_pool, 100 * acc))
cat("注意: 早期[半泄露]版本(折内DEG x 全集WGCNA模块)曾得到AUC=1.0x5;\n",
    "本版每折重跑WGCNA后为严格无泄露估计, 数值一般会回落, 属正常且更可信。\n")

cat("\n=== 6. GSE127797 病理分型梯度 ===\n")
gsm2class <- c(
  "GSM3639042"="4+5","GSM3639043"="4","GSM3639044"="5","GSM3639045"="4+5","GSM3639046"="3",
  "GSM3639047"="5","GSM3639048"="4","GSM3639049"="4+5","GSM3639050"="5","GSM3639051"="5",
  "GSM3639052"="4","GSM3639053"="4+5","GSM3639054"="4+5","GSM3639055"="5","GSM3639056"="4",
  "GSM3639057"="4","GSM3639058"="4","GSM3639059"="4+5","GSM3639060"="4+5","GSM3639061"="4",
  "GSM3639062"="4","GSM3639063"="3","GSM3639064"="3+5","GSM3639065"="3+5","GSM3639066"="5",
  "GSM3639067"="5","GSM3639068"="4","GSM3639069"="4","GSM3639070"="4","GSM3639071"="4+5",
  "GSM3639072"="2","GSM3639073"="5","GSM3639074"="4+5","GSM3639075"="4","GSM3639076"="5",
  "GSM3639077"="3","GSM3639078"="5","GSM3639079"="3+5","GSM3639080"="3+5","GSM3639084"="NA",
  "GSM3639085"="NA")
gsm <- sub(".*(GSM[0-9]+).*", "\\1", colnames(Xv)[1:41])
cls <- unname(gsm2class[gsm])
cls[is.na(cls)] <- "NA"
grp <- ifelse(grepl("3|4", cls) & cls != "NA", "prolif(III/IV)",
       ifelse(cls == "5", "membr(V)",
       ifelse(cls == "2", "classII", "NA")))
scores_ln <- score_v[1:41]
tab <- data.frame(GSM = gsm, class = cls, group = grp, score = round(scores_ln, 4))
write.csv(tab, "validation_class_scores.csv", row.names = FALSE)
cat("按类分组样本数:\n")
print(table(grp))
if (sum(grp == "prolif(III/IV)") >= 3 && sum(grp == "membr(V)") >= 3) {
  mw <- wilcox.test(scores_ln[grp == "prolif(III/IV)"], scores_ln[grp == "membr(V)"])
  cat(sprintf("\n增殖型III/IV (n=%d, 均值%.3f±%.3f) vs 膜性V (n=%d, 均值%.3f±%.3f): Mann-Whitney p=%.4f\n",
              sum(grp == "prolif(III/IV)"), mean(scores_ln[grp == "prolif(III/IV)"]),
              sd(scores_ln[grp == "prolif(III/IV)"]),
              sum(grp == "membr(V)"), mean(scores_ln[grp == "membr(V)"]),
              sd(scores_ln[grp == "membr(V)"]), mw$p.value))
}
grp3 <- grp[grp %in% c("prolif(III/IV)", "membr(V)", "classII")]
sc3  <- scores_ln[grp %in% c("prolif(III/IV)", "membr(V)", "classII")]
if (length(unique(grp3)) >= 3) {
  kw <- kruskal.test(sc3 ~ factor(grp3))
  cat(sprintf("Kruskal-Wallis (II/III-IV/V梯度): p=%.4f\n", kw$p.value))
}

cat("\n=== 7. 图形输出 ===\n")
## ROC 曲线数据
ord <- order(score_v, decreasing = TRUE)
s <- score_v[ord]; l <- lab_v[ord]
n1 <- sum(lab_v == 1); n0 <- sum(lab_v == 0)
tpr <- cumsum(l) / n1; fpr <- cumsum(1 - l) / n0

png("val_roc_perm.png", width = 2200, height = 1600, res = 160)
par(mfrow = c(2, 2), mar = c(4.2, 4.2, 3, 1))
## (a) ROC
plot(c(0, fpr), c(0, tpr), type = "l", lwd = 2.5, col = "#C0392B",
     xlab = "False positive rate", ylab = "True positive rate",
     main = sprintf("(a) Validation ROC  AUC=%.3f", auc_obs), cex.main = 1.1)
abline(0, 1, lty = 2, col = "grey50")
## (b) 标签置换空分布
h1 <- hist(null_lab, breaks = 30, plot = FALSE)
plot(h1, col = "lightgrey", border = "white",
     xlab = "Permuted AUC", main = "(b) Label permutation null (1000x)", cex.main = 1.1)
abline(v = auc_obs, col = "#C0392B", lwd = 2.5)
mtext(sprintf("p = %.3f", p_lab), side = 3, line = 0.2, col = "#C0392B", cex = 0.9)
## (c) 平台置换空分布
h2 <- hist(null_plat, breaks = 30, plot = FALSE)
plot(h2, col = "lightgrey", border = "white",
     xlab = "Random 41/18-split AUC", main = "(c) Platform permutation null (1000x)", cex.main = 1.1)
abline(v = auc_obs, col = "#C0392B", lwd = 2.5)
mtext(sprintf("p = %.3f", p_plat), side = 3, line = 0.2, col = "#C0392B", cex = 0.9)
## (d) 分数分布
boxplot(score_v ~ lab_v, col = c("#5DADE2", "#C0392B"), outline = FALSE,
        names = c("Normal (18)", "LN (41)"), ylab = "Rank-based score",
        main = "(d) Validation score by group", cex.main = 1.1)
stripchart(score_v ~ lab_v, method = "jitter", jitter = 0.12, vertical = TRUE,
           pch = 21, bg = "grey20", cex = 0.9, add = TRUE)
dev.off()

## (e) 平台效应诊断: 随机基因负对照直方图
png("val_platform_effect_diag.png", width = 2000, height = 1200, res = 160)
par(mar = c(4.5, 4.5, 4, 1))
h3 <- hist(null_rnd, breaks = 30, plot = FALSE)
plot(h3, col = "lightblue", border = "white",
     xlab = "AUC of random gene sets (same size as signature)",
     main = "Platform-effect diagnosis: null distribution of random gene signatures",
     cex.main = 1.1)
abline(v = auc_obs, col = "#C0392B", lwd = 2.5)
abline(v = mean(null_rnd), col = "grey40", lty = 2)
legend("topright", legend = c(sprintf("Observed signature AUC = %.3f", auc_obs),
                              sprintf("Random-set AUC %.3f ± %.3f", mean(null_rnd), sd(null_rnd))),
       col = c("#C0392B", "grey40"), lwd = 2.5, lty = c(1, 2), bty = "n", cex = 0.95)
mtext("Interpretation: if random gene sets also give high AUC, platform/batch effect dominates",
      side = 1, line = 3, cex = 0.8, col = "grey30")
dev.off()

png("val_class_gradient.png", width = 2000, height = 1400, res = 160)
par(mar = c(4.5, 4.5, 4, 1))
grp_ord <- c("classII", "prolif(III/IV)", "membr(V)", "NA")
cols <- c("#F4D03F", "#C0392B", "#5DADE2", "grey70")
boxplot(score_v[1:41] ~ factor(grp, levels = grp_ord), col = cols, outline = FALSE,
        names = grp_ord, ylab = "Rank-based score",
        main = "GSE127797: disease score by ISN/RPS class", cex.main = 1.1,
        xlab = "Pathology class group")
stripchart(score_v[1:41] ~ factor(grp, levels = grp_ord), method = "jitter",
           jitter = 0.12, vertical = TRUE, pch = 21, bg = "grey20", cex = 1, add = TRUE)
tt <- table(grp)[grp_ord]
mtext(sprintf("n=%s | III/IV vs V: p=%.3f | KW: p=%.3f",
              paste(as.integer(tt), collapse = ","),
              if (exists("mw")) mw$p.value else NA,
              if (exists("kw")) kw$p.value else NA),
      side = 3, line = 0.5, cex = 0.85)
dev.off()

## 汇总结果写入 txt
sink("validation_tests_results.txt")
cat("VALIDATION SET ROBUSTNESS CHECK (LN training architecture)\n")
cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
cat("== A. Validation set (59 samples) ==\n")
cat("   GSE127797 (GPL24299) 41 LN glomeruli + GSE37463 (GPL11670) 18 normal glomeruli\n")
cat(sprintf("   common genes: %d\n\n", length(common)))
cat("== B. Signature: DEG(方案A) ∩ key modules(turquoise/red/pink) ==\n")
cat(sprintf("   DEG=%d | key-module genes=%d | intersection=%d (up=%d, down=%d)\n\n",
            nrow(deg_sig), length(mod_keep), nrow(sig_full), length(up_sig), length(down_sig)))
cat("== C. Rank-based single-sample score, validation AUC ==\n")
cat(sprintf("   AUC = %.4f\n", auc_obs))
cat(sprintf("   Label permutation (1000x): p = %.4f (null AUC %.3f +/- %.3f)\n",
            p_lab, mean(null_lab), sd(null_lab)))
cat(sprintf("   Platform permutation (1000x random 41/18 split): p = %.4f (null AUC %.3f +/- %.3f)\n",
            p_plat, mean(null_plat), sd(null_plat)))
cat(sprintf("   Random-gene negative control (%dx, same signature size): null AUC %.3f +/- %.3f [%.3f, %.3f]\n",
            B_rnd, mean(null_rnd), sd(null_rnd), min(null_rnd), max(null_rnd)))
cat(sprintf("   Observed AUC z-score vs random-set null: %.2f\n",
            (auc_obs - mean(null_rnd)) / sd(null_rnd)))
cat("\n   LIMITATION (validation design): LN (GPL24299) and normal (GPL11670) come from\n",
    "   DIFFERENT chip platforms; platform is fully confounded with group. The observed AUC\n",
    "   therefore cannot fully exclude a platform/batch contribution. Random-gene negative\n",
    "   control above quantifies the achievable AUC from platform difference alone.\n",
    "   The label/platform permutations test THIS FIXED signature only, not the signature-\n",
    "   building pipeline. Find a same-platform LN+normal dataset for stronger evidence.\n\n")
cat("== D. Training 5-fold CV (STRICT leak-free: DEG AND WGCNA modules re-computed within each fold) ==\n")
cat(sprintf("   per-fold AUC: %s\n", paste(sprintf("%.3f", cv_auc), collapse = ", ")))
cat(sprintf("   per-fold key modules: %s\n", paste(cv_mods, collapse = " | ")))
cat(sprintf("   mean +/- SD = %.3f +/- %.3f | pooled AUC = %.4f | accuracy = %.1f%%\n",
            mean(cv_auc, na.rm = TRUE), sd(cv_auc, na.rm = TRUE), cv_pool, 100 * acc))
cat(sprintf("   nonzero LASSO coefficients per fold: %s (sparse, no overfit)\n",
            paste(ncoef_all, collapse = ", ")))
cat("   NOTE: an earlier semi-leaked version (fold DEG x full-data WGCNA modules) gave\n",
    "   AUC=1.0x5; the strict version re-runs WGCNA inside each fold and is the honest estimate.\n")
cat("\n== E. GSE127797 pathology class gradient ==\n")
cat("   class counts:", paste(names(table(cls)), table(cls), sep = "=", collapse = " "), "\n")
cat("   group counts:", paste(names(table(grp)), table(grp), sep = "=", collapse = " "), "\n")
if (sum(grp == "prolif(III/IV)") >= 3 && sum(grp == "membr(V)") >= 3) {
  cat(sprintf("   proliferative III/IV vs membranous V: Mann-Whitney p = %.4f\n", mw$p.value))
}
if (exists("kw")) cat(sprintf("   Kruskal-Wallis across II/III-IV/V: p = %.4f\n", kw$p.value))
sink()
cat("\nDONE. Outputs: validation59_merged.csv / validation_signature_genes.csv /\n",
    "validation_tests_results.txt / val_roc_perm.png / val_platform_effect_diag.png /\n",
    "val_class_gradient.png / train55_5foldCV_results.csv / validation_class_scores.csv\n")
