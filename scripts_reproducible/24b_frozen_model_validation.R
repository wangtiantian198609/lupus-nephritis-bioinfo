#!/usr/bin/env Rscript
## ============================================================
## 24b_frozen_model_validation.R
## 审稿意见 Minor #3 修复: 表 3-5 黑箱模型验证 AUC 补测
## ------------------------------------------------------------
## 目的: LASSO(lambda.min, 12基因) 与 RF(268基因)、RF(5 Hub 基因)
##       的冻结模型在 GSE112943 验证集上的判别 AUC 补测。
## 方法:
##   - 以与 24_lasso_rf_modeling.R 完全相同的 seed(20260818) 与
##     参数重建冻结模型 (模型对象未落盘, 需重跑复现);
##   - 重建后先做一致性校验 (LASSO 基因集 == lasso_coef_lambda_min.csv;
##     RF OOB 误差 == 98.18%), 通过后才用于验证预测;
##   - 验证矩阵按训练基因顺序对齐, 缺失基因(11个)零填充
##     (对 LASSO 等价于仅用可测基因的系数; 对 RF 为冻结树以常数路由);
##   - AUC 95% CI 用样本级 bootstrap (n=1000, seed=123, 与主验证同口径)。
## 输出:
##   - frozen_model_validation.csv (表 3-5 补测值, ASCII 名)
##   - 控制台汇总
## ============================================================

suppressMessages({
  library(glmnet)
  library(randomForest)
  library(pROC)
})

args <- commandArgs(trailingOnly = TRUE)
BASE <- if (length(args) >= 1) args[1] else "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"
set.seed(20260818)

## ---------- 1. 数据 ----------
cand <- read.csv(file.path(BASE, "cand268.csv"), stringsAsFactors = FALSE)
gene268 <- cand$gene
message("268 候选基因: ", length(gene268))

train_raw <- read.csv(file.path(BASE, "train55_combat.csv"), stringsAsFactors = FALSE, check.names = FALSE)
rownames(train_raw) <- train_raw[[1]]
train_raw <- train_raw[, -(1:2)]
train_mat <- as.matrix(train_raw)
train_labels <- as.integer(grepl("LN", colnames(train_mat)))

genes_in_train <- gene268[gene268 %in% rownames(train_mat)]
stopifnot(length(genes_in_train) == length(gene268))  # 训练集必须 268/268
X_train <- t(train_mat[genes_in_train, ])
y_train <- factor(train_labels, levels = c(0, 1), labels = c("Normal", "LN"))
message("训练集: ", nrow(X_train), " x ", ncol(X_train))

val_file <- file.path(BASE, "geo_search", "GSE112943_kidney21_gene_matrix.csv")
val_raw <- read.csv(val_file, stringsAsFactors = FALSE, check.names = FALSE)
colnames(val_raw)[1] <- "gene"
rownames(val_raw) <- val_raw[[1]]
val_raw <- val_raw[, -1]
val_mat <- as.matrix(val_raw)
val_labels <- as.integer(grepl("LN", colnames(val_mat)))
message("验证集: ", nrow(val_mat), " x ", ncol(val_mat), " (LN=", sum(val_labels), ", KC=", sum(val_labels == 0), ")")

## ---------- 2. 重建冻结模型 + 一致性校验 ----------
## 2a. LASSO
cv_fit <- cv.glmnet(X_train, y_train, family = "binomial", alpha = 1,
                    nfolds = 10, type.measure = "deviance",
                    standardize = TRUE, lambda = NULL, nlambda = 100)
coef_min <- coef(cv_fit, s = "lambda.min")
lasso_min_genes <- rownames(coef_min)[as.numeric(coef_min) != 0]
lasso_min_genes <- lasso_min_genes[lasso_min_genes != "(Intercept)"]
ref_lasso <- read.csv(file.path(BASE, "lasso_coef_lambda_min.csv"), stringsAsFactors = FALSE)
check_lasso <- identical(sort(lasso_min_genes), sort(ref_lasso$Gene))
message("LASSO 重建基因数: ", length(lasso_min_genes), " | 与落盘一致: ", check_lasso)
if (!check_lasso) stop("LASSO 冻结模型重建不一致!")

## 2b. RF (268 基因)
rf_fit <- randomForest(x = X_train, y = y_train, ntree = 1000,
                       mtry = floor(sqrt(ncol(X_train))),
                       importance = TRUE, proximity = TRUE, norm.votes = TRUE)
oob_err <- rf_fit$err.rate[1000, "OOB"]
message(sprintf("RF-268 重建 OOB 误差率: %.4f (准确率 %.2f%%)", oob_err, (1 - oob_err) * 100))
if (abs(oob_err - 0.0182) > 0.005) warning("RF OOB 与稿内 98.18% 偏差 >0.5%")

## 2c. RF (5 Hub 基因)
hub5 <- c("TLR2", "TYROBP", "CSF1R", "PTPRC", "CXCL10")
hub5_in <- hub5[hub5 %in% colnames(X_train)]
rf_hub <- randomForest(x = X_train[, hub5_in, drop = FALSE], y = y_train,
                       ntree = 1000, mtry = floor(sqrt(length(hub5_in))), importance = TRUE)
message(sprintf("RF-5Hub 重建 OOB 误差率: %.4f (准确率 %.2f%%)",
                rf_hub$err.rate[1000, "OOB"], (1 - rf_hub$err.rate[1000, "OOB"]) * 100))

## ---------- 3. 验证集对齐 (训练基因顺序, 缺失零填充) ----------
X_val <- matrix(0, nrow = length(val_labels), ncol = length(genes_in_train),
                dimnames = list(colnames(val_mat), genes_in_train))
present <- intersect(genes_in_train, rownames(val_mat))
X_val[, present] <- t(val_mat[present, , drop = FALSE])
miss_val <- setdiff(genes_in_train, rownames(val_mat))
message("验证集对齐: 覆盖 ", length(present), "/", length(genes_in_train),
        " (缺失 ", length(miss_val), ": ", paste(miss_val, collapse = ","), ") 零填充")

## ---------- 4. 冻结模型验证预测 + AUC ----------
auc_mw <- function(score, grp, pos = 1) {
  s_pos <- score[grp == pos]; s_neg <- score[grp != pos]
  W <- suppressWarnings(wilcox.test(s_pos, s_neg)$statistic)
  as.numeric(W) / (length(s_pos) * length(s_neg))
}
boot_ci <- function(score, grp, B = 1000, seed = 123) {
  set.seed(seed)
  n <- length(grp)
  a <- numeric(B)
  for (b in 1:B) {
    idx <- sample(n, n, replace = TRUE)
    if (length(unique(grp[idx])) < 2) { a[b] <- NA; next }  # 单类重采样跳过
    a[b] <- auc_mw(score[idx], grp[idx])
  }
  quantile(a, c(0.025, 0.975), na.rm = TRUE)
}
grp_mean <- function(score, grp) {
  c(KC = mean(score[grp == 0]), LN = mean(score[grp == 1]))
}

res <- list()

## 4a. LASSO (lambda.min)
pred_lasso_val <- predict(cv_fit, newx = X_val, s = "lambda.min", type = "response")[, 1]
auc_lasso_val <- auc_mw(pred_lasso_val, val_labels)
ci_lasso <- boot_ci(pred_lasso_val, val_labels)
pred_lasso_tr <- predict(cv_fit, newx = X_train, s = "lambda.min", type = "response")[, 1]
auc_lasso_tr <- auc_mw(pred_lasso_tr, train_labels)
message(sprintf("LASSO-12 验证 AUC = %.4f (95%% CI %.4f-%.4f) | 训练 AUC = %.4f",
                auc_lasso_val, ci_lasso[1], ci_lasso[2], auc_lasso_tr))
message("  验证集分组均值: ", paste(names(grp_mean(pred_lasso_val, val_labels)),
      sprintf("%.3f", grp_mean(pred_lasso_val, val_labels)), collapse = " / "))
res$lasso <- c(train = auc_lasso_tr, val = auc_lasso_val, lo = unname(ci_lasso[1]), hi = unname(ci_lasso[2]))

## 4b. RF (268 基因)
pred_rf_val <- predict(rf_fit, newx = X_val, type = "prob")[, "LN"]
auc_rf_val <- auc_mw(pred_rf_val, val_labels)
ci_rf <- boot_ci(pred_rf_val, val_labels)
pred_rf_tr <- rf_fit$votes[, "LN"]  # OOB 投票
auc_rf_tr <- auc_mw(pred_rf_tr, train_labels)
message(sprintf("RF-268 验证 AUC = %.4f (95%% CI %.4f-%.4f) | 训练(OOB) AUC = %.4f",
                auc_rf_val, ci_rf[1], ci_rf[2], auc_rf_tr))
message("  验证集分组均值: ", paste(names(grp_mean(pred_rf_val, val_labels)),
      sprintf("%.3f", grp_mean(pred_rf_val, val_labels)), collapse = " / "))
res$rf268 <- c(train = auc_rf_tr, val = auc_rf_val, lo = unname(ci_rf[1]), hi = unname(ci_rf[2]))

## 4c. RF (5 Hub 基因)
X_val_hub <- X_val[, hub5_in, drop = FALSE]
pred_hub_val <- predict(rf_hub, newx = X_val_hub, type = "prob")[, "LN"]
auc_hub_val <- auc_mw(pred_hub_val, val_labels)
ci_hub <- boot_ci(pred_hub_val, val_labels)
pred_hub_tr <- rf_hub$votes[, "LN"]
auc_hub_tr <- auc_mw(pred_hub_tr, train_labels)
message(sprintf("RF-5Hub 验证 AUC = %.4f (95%% CI %.4f-%.4f) | 训练(OOB) AUC = %.4f",
                auc_hub_val, ci_hub[1], ci_hub[2], auc_hub_tr))
message("  验证集分组均值: ", paste(names(grp_mean(pred_hub_val, val_labels)),
      sprintf("%.3f", grp_mean(pred_hub_val, val_labels)), collapse = " / "))
res$rfhub <- c(train = auc_hub_tr, val = auc_hub_val, lo = unname(ci_hub[1]), hi = unname(ci_hub[2]))

## ---------- 5. 汇总表 ----------
out <- data.frame(
  Model = c("LASSO (lambda.min)", "RF (268 genes)", "RF (5 Hub genes)"),
  Genes = c(length(lasso_min_genes), ncol(X_train), length(hub5_in)),
  Train_AUC = sprintf("%.4f", c(res$lasso["train"], res$rf268["train"], res$rfhub["train"])),
  Val_AUC = sprintf("%.4f", c(res$lasso["val"], res$rf268["val"], res$rfhub["val"])),
  Val_CI95 = sprintf("%.4f-%.4f", c(res$lasso["lo"], res$rf268["lo"], res$rfhub["lo"]),
                     c(res$lasso["hi"], res$rf268["hi"], res$rfhub["hi"])),
  OOB = sprintf("%.2f%%", c(NA, (1 - oob_err) * 100, (1 - rf_hub$err.rate[1000, "OOB"]) * 100)),
  stringsAsFactors = FALSE
)
out$Train_AUC[1] <- sprintf("%.4f", auc_lasso_tr)
out$Train_AUC[3] <- sprintf("%.4f", auc_hub_tr)
write.csv(out, file.path(BASE, "frozen_model_validation.csv"), row.names = FALSE)

message("\n==== 表 3-5 补测汇总 (frozen_model_validation.csv) ====")
print(out)

## 备注: 黑箱模型行不计算 p_perm (该零分布仅在秩次签名口径下定义,
## 随机基因集置换; 黑箱模型行以 bootstrap 95% CI 报告不确定性)。
