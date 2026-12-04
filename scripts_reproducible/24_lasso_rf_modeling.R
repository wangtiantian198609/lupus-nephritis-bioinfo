#!/usr/bin/env Rscript
## ============================================================
## 24_lasso_rf_modeling.R
## 阶段四: LASSO 回归 + 随机森林 特征选择 → 最终 signature → GSE112943 验证
##
## 输入:
##   - cand268.csv (268 候选基因: gene, logFC, adj.P.Val)
##   - train55_combat.csv (训练集表达矩阵: Gene_Symbol + Gene_Name + 55 samples)
##   - geo_search/GSE112943_kidney21_gene_matrix.csv (验证集: KC1-7, LN1-14)
##
## 输出 (全部 ASCII 名, 后续 Python 重命名为中文):
##   - lasso_cv_result.csv       (LASSO CV 结果: lambda, nonzero count, deviance)
##   - lasso_coef_lambda_min.csv  (lambda.min 非零系数)
##   - lasso_coef_lambda_1se.csv  (lambda.1se 非零系数)
##   - rf_importance.csv          (RF MeanDecreaseGini 全排序)
##   - rf_oob_error.txt           (OOB 误差率)
##   - rf_hub5_model.csv          (5 Hub 基因 RF 模型结果)
##   - final_signature.csv        (LASSO ∩ RF Top20 最终 signature)
##   - final_sig_validation.csv   (验证集打分 + AUC + 置换检验)
##   - lasso_cv_curve.png         (LASSO CV 曲线 + 系数路径)
##   - rf_importance_plot.png     (RF Top20 重要性条形图)
##   - final_sig_roc.png          (最终 signature 验证集 ROC + 置换分布)
##   - stage4_summary.txt         (汇总报告)
## ============================================================

suppressMessages({
  library(glmnet)
  library(randomForest)
  library(pROC)
})

args <- commandArgs(trailingOnly = TRUE)
BASE <- if (length(args) >= 1) args[1] else "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"
set.seed(20260818)

## ============================================================
## ---- 1. 读取数据 ----
## ============================================================
message("\n========================================")
message("阶段四: LASSO + 随机森林建模")
message("========================================\n")

cand <- read.csv(file.path(BASE, "cand268.csv"), stringsAsFactors = FALSE)
gene268 <- cand$gene
gene_up   <- cand$gene[cand$logFC > 0]   ## 上调 (LN 中高表达)
gene_down <- cand$gene[cand$logFC < 0]   ## 下调 (LN 中低表达)
message("268 候选基因: up=", length(gene_up), ", down=", length(gene_down))

## 训练集矩阵
train_raw <- read.csv(file.path(BASE, "train55_combat.csv"), stringsAsFactors = FALSE, check.names = FALSE)
rownames(train_raw) <- train_raw[[1]]
train_raw <- train_raw[, -(1:2)]  ## 去掉 Gene_Symbol 和 Gene_Name 列
train_mat <- as.matrix(train_raw)
train_labels <- as.integer(grepl("LN", colnames(train_mat)))
message("训练集: ", nrow(train_mat), " 基因 x ", ncol(train_mat), " 样本 (LN=", sum(train_labels), ", N=", sum(train_labels == 0), ")")

## 提取 268 基因的表达子矩阵
genes_in_train <- gene268[gene268 %in% rownames(train_mat)]
message("268 基因在训练集中找到: ", length(genes_in_train), "/", length(gene268))
if (length(genes_in_train) < length(gene268)) {
  missing <- setdiff(gene268, rownames(train_mat))
  message("  缺失: ", paste(head(missing, 10), collapse=", "), " ...")
}
X_train <- t(train_mat[genes_in_train, ])  ## 55 samples x 268 genes
y_train <- factor(train_labels, levels = c(0, 1), labels = c("Normal", "LN"))
message("LASSO/RF 输入矩阵: ", nrow(X_train), " 样本 x ", ncol(X_train), " 基因")

## 验证集矩阵
val_file <- file.path(BASE, "GSE112943_kidney21_gene_matrix.csv")
if (!file.exists(val_file)) val_file <- file.path(BASE, "geo_search", "GSE112943_kidney21_gene_matrix.csv")
val_raw <- read.csv(val_file, stringsAsFactors = FALSE, check.names = FALSE)
colnames(val_raw)[1] <- "gene"
rownames(val_raw) <- val_raw[[1]]
val_raw <- val_raw[, -1]
val_mat <- as.matrix(val_raw)
val_labels <- as.integer(grepl("LN", colnames(val_mat)))
message("验证集: ", nrow(val_mat), " 基因 x ", ncol(val_mat), " 样本 (LN=", sum(val_labels), ", KC=", sum(val_labels == 0), ")")

## ============================================================
## ---- 2. LASSO 回归 (10 折 CV) ----
## ============================================================
message("\n=== 2. LASSO 回归 (10-fold CV, deviance) ===")

## glmnet 默认标准化 (standardize=TRUE)
## 10-fold CV with deviance (binomial cross-entropy)
## 注: type.measure="auc" 需每折 >=10 样本, 55/10=5.5 不满足, 故用 deviance
cv_fit <- cv.glmnet(
  X_train, y_train,
  family = "binomial",
  alpha = 1,
  nfolds = 10,
  type.measure = "deviance",
  standardize = TRUE,
  lambda = NULL,
  nlambda = 100
)

lambda_min <- cv_fit$lambda.min
lambda_1se <- cv_fit$lambda.1se
message("lambda.min = ", sprintf("%.6f", lambda_min), " (CV deviance = ", sprintf("%.4f", min(cv_fit$cvm)), ")")
message("lambda.1se = ", sprintf("%.6f", lambda_1se), " (更稀疏模型)")

## 提取非零系数
coef_min <- coef(cv_fit, s = "lambda.min")
coef_1se <- coef(cv_fit, s = "lambda.1se")

lasso_min_genes <- rownames(coef_min)[as.numeric(coef_min) != 0]
lasso_min_genes <- lasso_min_genes[lasso_min_genes != "(Intercept)"]
lasso_1se_genes <- rownames(coef_1se)[as.numeric(coef_1se) != 0]
lasso_1se_genes <- lasso_1se_genes[lasso_1se_genes != "(Intercept)"]

message("lambda.min 非零基因: ", length(lasso_min_genes))
message("lambda.1se 非零基因: ", length(lasso_1se_genes))

## 系数表
lasso_min_df <- data.frame(
  Gene = lasso_min_genes,
  Coefficient = as.numeric(coef_min[lasso_min_genes, ]),
  Direction = ifelse(as.numeric(coef_min[lasso_min_genes, ]) > 0, "Up", "Down"),
  logFC = cand$logFC[match(lasso_min_genes, cand$gene)],
  adj_P = cand$adj.P.Val[match(lasso_min_genes, cand$gene)],
  stringsAsFactors = FALSE
)
lasso_min_df <- lasso_min_df[order(-abs(lasso_min_df$Coefficient)), ]

lasso_1se_df <- data.frame(
  Gene = lasso_1se_genes,
  Coefficient = as.numeric(coef_1se[lasso_1se_genes, ]),
  Direction = ifelse(as.numeric(coef_1se[lasso_1se_genes, ]) > 0, "Up", "Down"),
  logFC = cand$logFC[match(lasso_1se_genes, cand$gene)],
  adj_P = cand$adj.P.Val[match(lasso_1se_genes, cand$gene)],
  stringsAsFactors = FALSE
)
lasso_1se_df <- lasso_1se_df[order(-abs(lasso_1se_df$Coefficient)), ]

write.csv(lasso_min_df, file.path(BASE, "lasso_coef_lambda_min.csv"), row.names = FALSE)
write.csv(lasso_1se_df, file.path(BASE, "lasso_coef_lambda_1se.csv"), row.names = FALSE)

## CV 曲线 + 系数路径图
png(file.path(BASE, "lasso_cv_curve.png"), width = 1800, height = 900, res = 150)
par(mfrow = c(1, 2))
plot(cv_fit, main = "LASSO 10-fold CV (Deviance)")
abline(v = log(lambda_min), col = "red", lty = 2, lwd = 1.5)
abline(v = log(lambda_1se), col = "blue", lty = 2, lwd = 1.5)
legend("bottomright", c(sprintf("lambda.min=%.4f", lambda_min), sprintf("lambda.1se=%.4f", lambda_1se)),
       col = c("red", "blue"), lty = 2, lwd = 1.5, cex = 0.8)

## 系数路径
plot(cv_fit$glmnet.fit, xvar = "lambda", main = "LASSO Coefficient Path")
abline(v = log(lambda_min), col = "red", lty = 2, lwd = 1)
abline(v = log(lambda_1se), col = "blue", lty = 2, lwd = 1)
par(mfrow = c(1, 1))
dev.off()
message("已保存: lasso_cv_curve.png")

## ============================================================
## ---- 3. 随机森林 ----
## ============================================================
message("\n=== 3. 随机森林分类 ===")

## 全 268 基因 RF
p <- ncol(X_train)
mtry_default <- floor(sqrt(p))
message("RF 参数: ntree=1000, mtry=", mtry_default, " (sqrt(", p, "))")

rf_fit <- randomForest(
  x = X_train,
  y = y_train,
  ntree = 1000,
  mtry = mtry_default,
  importance = TRUE,
  proximity = TRUE,
  norm.votes = TRUE
)

oob_error <- rf_fit$err.rate[1000, "OOB"]
message("RF OOB 误差率: ", sprintf("%.4f", oob_error), " (准确率: ", sprintf("%.2f%%", (1 - oob_error) * 100), ")")

## 特征重要性
rf_imp <- importance(rf_fit, type = 2)  ## MeanDecreaseGini
rf_imp_df <- data.frame(
  Gene = rownames(rf_imp),
  MeanDecreaseGini = rf_imp[, "MeanDecreaseGini"],
  stringsAsFactors = FALSE
)
rf_imp_df <- rf_imp_df[order(-rf_imp_df$MeanDecreaseGini), ]
rf_imp_df$Rank <- seq_len(nrow(rf_imp_df))

write.csv(rf_imp_df, file.path(BASE, "rf_importance.csv"), row.names = FALSE)
writeLines(sprintf("RF OOB Error: %.4f\nAccuracy: %.2f%%\nGenes: %d\nntree: 1000\nmtry: %d",
                   oob_error, (1 - oob_error) * 100, p, mtry_default),
           file.path(BASE, "rf_oob_error.txt"))

rf_top20 <- rf_imp_df$Gene[1:20]
message("RF Top 20 基因: ", paste(rf_top20, collapse = ", "))

## RF Top 20 重要性条形图
png(file.path(BASE, "rf_importance_plot.png"), width = 1200, height = 1000, res = 150)
par(mar = c(5, 8, 4, 2))
barplot(rev(rf_imp_df$MeanDecreaseGini[1:20]),
        names.arg = rev(rf_top20),
        horiz = TRUE, las = 1, col = "steelblue",
        main = "Random Forest Top 20 (MeanDecreaseGini)",
        xlab = "Mean Decrease Gini")
par(mar = c(5, 4, 4, 2))
dev.off()
message("已保存: rf_importance_plot.png")

## OOB error vs ntree 曲线
png(file.path(BASE, "rf_oob_curve.png"), width = 1000, height = 700, res = 150)
plot(rf_fit$err.rate[, "OOB"], type = "l", col = "red", lwd = 2,
     main = "RF OOB Error vs ntree",
     xlab = "ntree", ylab = "OOB Error Rate")
lines(rf_fit$err.rate[, "Normal"], col = "blue", lwd = 1.5)
lines(rf_fit$err.rate[, "LN"], col = "darkgreen", lwd = 1.5)
legend("topright", c("OOB", "Normal", "LN"), col = c("red", "blue", "darkgreen"), lwd = 2)
dev.off()

## ---- 5 Hub 基因精简 RF ----
hub5 <- c("TLR2", "TYROBP", "CSF1R", "PTPRC", "CXCL10")
hub5_in <- hub5[hub5 %in% colnames(X_train)]
message("\n5 Hub 基因 RF: ", length(hub5_in), " 在训练集中")

if (length(hub5_in) >= 3) {
  rf_hub <- randomForest(
    x = X_train[, hub5_in, drop = FALSE],
    y = y_train,
    ntree = 1000,
    mtry = floor(sqrt(length(hub5_in))),
    importance = TRUE
  )
  oob_hub <- rf_hub$err.rate[1000, "OOB"]
  imp_hub <- importance(rf_hub, type = 2)
  hub_df <- data.frame(
    Gene = rownames(imp_hub),
    MeanDecreaseGini = imp_hub[, "MeanDecreaseGini"],
    stringsAsFactors = FALSE
  )
  hub_df <- hub_df[order(-hub_df$MeanDecreaseGini), ]
  hub_df$OOB_Error <- sprintf("%.4f", oob_hub)
  write.csv(hub_df, file.path(BASE, "rf_hub5_model.csv"), row.names = FALSE)
  message("5 Hub RF OOB: ", sprintf("%.4f", oob_hub), " (准确率: ", sprintf("%.2f%%", (1 - oob_hub) * 100), ")")
}

## ============================================================
## ---- 4. 最终 signature: LASSO ∩ RF Top20 ----
## ============================================================
message("\n=== 4. 最终 Signature 构建 ===")

## 策略:
## (a) LASSO.min ∩ RF Top20
## (b) LASSO.1se ∩ RF Top20
## (c) 取 (a) 为主 signature; 若 (a) 太小 (<5), 补充 (b) 并集

sig_inter_min <- intersect(lasso_min_genes, rf_top20)
sig_inter_1se <- intersect(lasso_1se_genes, rf_top20)

message("LASSO.min ∩ RF Top20: ", length(sig_inter_min), " 基因")
message("  -> ", paste(sig_inter_min, collapse = ", "))
message("LASSO.1se ∩ RF Top20: ", length(sig_inter_1se), " 基因")
message("  -> ", paste(sig_inter_1se, collapse = ", "))

## 选择主 signature
if (length(sig_inter_min) >= 5) {
  final_sig <- sig_inter_min
  sig_strategy <- "LASSO.min ∩ RF Top20"
} else if (length(sig_inter_1se) >= 3) {
  final_sig <- unique(c(sig_inter_min, sig_inter_1se))
  sig_strategy <- "LASSO.min ∪ LASSO.1se ∩ RF Top20"
} else {
  ## 如果交集太小, 取 LASSO.min ∪ RF Top10
  final_sig <- unique(c(lasso_min_genes, rf_imp_df$Gene[1:10]))
  sig_strategy <- "LASSO.min ∪ RF Top10 (交集过小, 改用并集)"
}
message("最终 signature: ", length(final_sig), " 基因 (策略: ", sig_strategy, ")")

## 构建 signature 表
final_sig_df <- data.frame(
  Gene = final_sig,
  In_LASSO_min = final_sig %in% lasso_min_genes,
  In_LASSO_1se = final_sig %in% lasso_1se_genes,
  In_RF_Top20 = final_sig %in% rf_top20,
  LASSO_Coef = ifelse(final_sig %in% lasso_min_genes,
                      lasso_min_df$Coefficient[match(final_sig, lasso_min_df$Gene)], NA),
  RF_Gini = rf_imp_df$MeanDecreaseGini[match(final_sig, rf_imp_df$Gene)],
  RF_Rank = rf_imp_df$Rank[match(final_sig, rf_imp_df$Gene)],
  logFC = cand$logFC[match(final_sig, cand$gene)],
  adj_P = cand$adj.P.Val[match(final_sig, cand$gene)],
  Direction = ifelse(cand$logFC[match(final_sig, cand$gene)] > 0, "Up", "Down"),
  stringsAsFactors = FALSE
)
final_sig_df <- final_sig_df[order(-abs(final_sig_df$LASSO_Coef)), ]
write.csv(final_sig_df, file.path(BASE, "final_signature.csv"), row.names = FALSE)

## signature 方向
sig_up <- final_sig[cand$logFC[match(final_sig, cand$gene)] > 0]
sig_down <- final_sig[cand$logFC[match(final_sig, cand$gene)] < 0]
message("  上调: ", length(sig_up), ", 下调: ", length(sig_down))

## ============================================================
## ---- 5. 验证集打分 (与 14d 相同的秩次法) ----
## ============================================================
message("\n=== 5. GSE112943 验证集秩次打分 ===")

## 匹配验证集
sig_in_val <- final_sig[final_sig %in% rownames(val_mat)]
sig_up_val   <- sig_up[sig_up %in% rownames(val_mat)]
sig_down_val <- sig_down[sig_down %in% rownames(val_mat)]
message("最终 signature 在验证集覆盖: ", length(sig_in_val), "/", length(final_sig),
        " (up=", length(sig_up_val), ", down=", length(sig_down_val), ")")

## 秩次打分函数 (与 14d 一致, 增加空集处理)
score_mat <- function(Xm, up_genes, down_genes) {
  apply(Xm, 2, function(x) {
    r <- rank(x)
    s_up <- if (length(up_genes) > 0) mean(r[rownames(Xm) %in% up_genes]) else 0
    s_down <- if (length(down_genes) > 0) mean(r[rownames(Xm) %in% down_genes]) else 0
    s_up - s_down
  })
}

auc_mw <- function(score, grp, pos = 1) {
  s_pos <- score[grp == pos]; s_neg <- score[grp != pos]
  W <- suppressWarnings(wilcox.test(s_pos, s_neg)$statistic)
  as.numeric(W) / (length(s_pos) * length(s_neg))
}

## 观测打分
score_obs <- score_mat(val_mat, sig_up_val, sig_down_val)
auc_obs <- auc_mw(score_obs, val_labels)

## pROC ROC 曲线
roc_obj <- roc(val_labels, score_obs, quiet = TRUE)
ci_obj <- ci.auc(roc_obj)

message("最终 signature AUC = ", sprintf("%.4f", auc_obs), " (95% CI: ", sprintf("%.4f-%.4f", ci_obj[1], ci_obj[3]), ")")
message("  KC 分数: ", paste(sprintf("%.1f", score_obs[val_labels == 0]), collapse = " "))
message("  LN 分数: ", paste(sprintf("%.1f", score_obs[val_labels == 1]), collapse = " "))
message("  KC mean=", sprintf("%.2f", mean(score_obs[val_labels == 0])),
        " | LN mean=", sprintf("%.2f", mean(score_obs[val_labels == 1])))

## 置换检验 (随机基因负对照, 保持标签)
set.seed(20260818)
B <- 1000
n_up <- length(sig_up_val)
n_dn <- length(sig_down_val)
auc_null <- numeric(B)

for (b in 1:B) {
  up_r <- sample(rownames(val_mat), n_up)
  down_r <- sample(rownames(val_mat), n_dn)
  s_r <- score_mat(val_mat, up_r, down_r)
  auc_null[b] <- auc_mw(s_r, val_labels)
}

p_perm <- mean(auc_null >= auc_obs)
z_score <- (auc_obs - mean(auc_null)) / sd(auc_null)
q95 <- quantile(auc_null, 0.95)
q99 <- quantile(auc_null, 0.99)

message("\n置换检验 (B=", B, "):")
message("  Null: mean=", sprintf("%.4f", mean(auc_null)), ", sd=", sprintf("%.4f", sd(auc_null)))
message("  Null 95%=", sprintf("%.4f", q95), ", 99%=", sprintf("%.4f", q99))
message("  z=", sprintf("%.2f", z_score), ", p_perm=", sprintf("%.4f", p_perm))

## 对比 268 签名 (已知 AUC=0.9898)
message("\n  对比: 268 完整签名 AUC=0.9898 (p_perm=0.018)")
message("  精简后 ", length(final_sig), " 基因 AUC=", sprintf("%.4f", auc_obs), " (p_perm=", sprintf("%.4f", p_perm), ")")

## 验证结果表
val_result <- data.frame(
  Metric = c("Signature size", "Genes in validation", "Up genes (val)", "Down genes (val)",
             "AUC", "AUC 95% CI lower", "AUC 95% CI upper", "p_perm (1000 random)",
             "Null mean", "Null SD", "Null 95%", "Null 99%", "Z-score",
             "268-sig AUC (reference)", "268-sig p_perm (reference)",
             "Strategy"),
  Value = c(length(final_sig), length(sig_in_val), length(sig_up_val), length(sig_down_val),
            sprintf("%.4f", auc_obs), sprintf("%.4f", ci_obj[1]), sprintf("%.4f", ci_obj[3]),
            sprintf("%.4f", p_perm),
            sprintf("%.4f", mean(auc_null)), sprintf("%.4f", sd(auc_null)),
            sprintf("%.4f", q95), sprintf("%.4f", q99), sprintf("%.2f", z_score),
            "0.9898", "0.018", sig_strategy),
  stringsAsFactors = FALSE
)
write.csv(val_result, file.path(BASE, "final_sig_validation.csv"), row.names = FALSE)

## ROC + 置换分布图
png(file.path(BASE, "final_sig_roc.png"), width = 1600, height = 700, res = 150)
par(mfrow = c(1, 2))

## 左: ROC 曲线
plot(roc_obj, col = "red", lwd = 3, main = sprintf("Final Signature (%d genes)\nGSE112943: AUC=%.4f", length(final_sig), auc_obs),
     xlab = "1 - Specificity", ylab = "Sensitivity")
abline(a = 0, b = 1, col = "gray50", lty = 2)
legend("bottomright", sprintf("AUC=%.4f (95%% CI: %.4f-%.4f)\np_perm=%.4f", auc_obs, ci_obj[1], ci_obj[3], p_perm),
       col = "red", lwd = 3, cex = 0.9)

## 右: 置换分布
hist(auc_null, breaks = 40, col = "gray85", border = "gray60",
     main = sprintf("Permutation Null (B=%d)\nRandom gene sets of same size", B),
     xlab = "AUC", xlim = range(c(auc_null, auc_obs)))
abline(v = auc_obs, col = "red", lwd = 3)
abline(v = q95, col = "blue", lwd = 2, lty = 2)
abline(v = q99, col = "purple", lwd = 2, lty = 2)
legend("topright",
       c(sprintf("observed=%.3f", auc_obs),
         sprintf("null 95%%=%.3f", q95),
         sprintf("null 99%%=%.3f", q99),
         sprintf("p_perm=%.4f", p_perm)),
       col = c("red", "blue", "purple", "black"), lwd = c(3, 2, 2, NA), lty = c(1, 2, 2, NA), cex = 0.85)
par(mfrow = c(1, 1))
dev.off()
message("已保存: final_sig_roc.png")

## ============================================================
## ---- 6. 训练集内 signature AUC (内部一致性) ----
## ============================================================
message("\n=== 6. 训练集内 signature AUC ===")

sig_up_train <- sig_up[sig_up %in% rownames(train_mat)]
sig_down_train <- sig_down[sig_down %in% rownames(train_mat)]
score_train <- score_mat(train_mat, sig_up_train, sig_down_train)
auc_train <- auc_mw(score_train, train_labels)
roc_train <- roc(train_labels, score_train, quiet = TRUE)

message("训练集 signature AUC = ", sprintf("%.4f", auc_train))

## LASSO 模型在训练集的预测 AUC (CV 内)
pred_lasso <- predict(cv_fit, newx = X_train, s = "lambda.min", type = "response")[, 1]
roc_lasso <- roc(train_labels, pred_lasso, quiet = TRUE)
message("LASSO (lambda.min) 训练集预测 AUC = ", sprintf("%.4f", auc(roc_lasso)))

## RF 训练集 OOB 预测
pred_rf <- rf_fit$votes[, "LN"]
roc_rf <- roc(train_labels, pred_rf, quiet = TRUE)
message("RF OOB 投票 AUC = ", sprintf("%.4f", auc(roc_rf)))

## ============================================================
## ---- 7. 汇总报告 ----
## ============================================================
message("\n=== 7. 汇总报告 ===")

summary_lines <- c(
  "============================================================",
  "阶段四: LASSO + 随机森林建模 汇总报告",
  "============================================================",
  "",
  sprintf("时间: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  sprintf("种子: 20260818"),
  "",
  "--- 1. 输入数据 ---",
  sprintf("训练集: 55 samples (32 LN + 23 Normal), %d genes", length(genes_in_train)),
  sprintf("验证集: 21 samples (14 LN + 7 KC), GPL10558 whole kidney"),
  sprintf("候选基因: 268 (up=%d, down=%d)", length(gene_up), length(gene_down)),
  "",
  "--- 2. LASSO 回归 ---",
  sprintf("lambda.min = %.6f (CV deviance = %.4f)", lambda_min, min(cv_fit$cvm)),
  sprintf("lambda.1se = %.6f (更稀疏)", lambda_1se),
  sprintf("lambda.min 非零基因: %d", length(lasso_min_genes)),
  sprintf("lambda.1se 非零基因: %d", length(lasso_1se_genes)),
  sprintf("Top 10 (by |coef|): %s", paste(lasso_min_df$Gene[1:min(10, nrow(lasso_min_df))], collapse=", ")),
  "",
  "--- 3. 随机森林 ---",
  sprintf("ntree=1000, mtry=%d (sqrt(%d))", mtry_default, p),
  sprintf("OOB Error: %.4f (Accuracy: %.2f%%)", oob_error, (1-oob_error)*100),
  sprintf("Top 10 (MeanDecreaseGini): %s", paste(rf_top20[1:10], collapse=", ")),
  "",
  "--- 4. 最终 Signature ---",
  sprintf("策略: %s", sig_strategy),
  sprintf("基因数: %d (up=%d, down=%d)", length(final_sig), length(sig_up), length(sig_down)),
  sprintf("基因列表: %s", paste(final_sig, collapse=", ")),
  "",
  "--- 5. 验证集 (GSE112943) ---",
  sprintf("覆盖率: %d/%d (%.1f%%)", length(sig_in_val), length(final_sig), 100*length(sig_in_val)/length(final_sig)),
  sprintf("AUC = %.4f (95%% CI: %.4f-%.4f)", auc_obs, ci_obj[1], ci_obj[3]),
  sprintf("置换检验 p_perm = %.4f (B=1000, z=%.2f)", p_perm, z_score),
  sprintf("Null: mean=%.4f, sd=%.4f, 95%%=%.4f, 99%%=%.4f", mean(auc_null), sd(auc_null), q95, q99),
  "",
  "--- 6. 模型对比 ---",
  sprintf("训练集 signature AUC = %.4f", auc_train),
  sprintf("LASSO (lambda.min) 训练 AUC = %.4f", auc(roc_lasso)),
  sprintf("RF OOB 投票 AUC = %.4f", auc(roc_rf)),
  sprintf("验证集 final sig AUC = %.4f", auc_obs),
  sprintf("验证集 268-sig AUC = 0.9898 (reference)"),
  "",
  "--- 7. 结论 ---",
  sprintf("精简后 %d 基因 signature 在独立验证集保持 AUC=%.4f (p_perm=%.4f)",
          length(final_sig), auc_obs, p_perm),
  ifelse(auc_obs >= 0.85,
         "精简后判别力保持在优秀水平, 说明少数核心基因即可捕获 LN 分子特征",
         "精简后判别力有所下降, 建议保留更多基因"),
  "",
  "============================================================"
)

writeLines(summary_lines, file.path(BASE, "stage4_summary.txt"))
cat(summary_lines, sep = "\n")

message("\n========================================")
message("阶段四完成! 所有产物已保存.")
message("========================================")
