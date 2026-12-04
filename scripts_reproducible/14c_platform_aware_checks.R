## ============================================================
## 16_platform_aware_checks.R
## 平台-aware 检验补充（回应审查：普通标签置换无法区分"疾病信号 vs 平台效应"）
##
## A. 等价性演示: 原脚本中的"平台置换"(随机抽41个样本标LN) 与标签置换(打乱标签)
##    在数学上同分布 —— 它并没有打乱"平台-组别"配对, 只是标签重排的别名,
##    空分布中心在 0.5, 不能模拟"所有区分能力来自平台"的空模型。
## B. 真正的平台空模型: 固定真实标签(即保持 GPL24299=LN / GPL11670=N 共线结构),
##    仅把打分基因换成与签名同规模的随机基因 (B=1000)。
##    → 报告 95%/99% 分位、观测AUC百分位、>=0.9 占比、p_perm
##    判据: 若观测AUC <= null 的 95% 分位 → 不能排除平台效应单独解释高AUC。
## C. 正面证据: per-platform per-gene z-score 标准化后再合并重打分
##    → AUC 若仍 ~0.996, 说明结论对平台尺度稳健; 若显著下降, 平台贡献不可忽视。
##    另附 shift-scale 变体演示 rank 打分的单调不变性。
## ============================================================

suppressMessages({library(limma)})

## ---------- 基础函数 (与 14 脚本一致) ----------
score_mat <- function(X, up, down) {
  apply(X, 2, function(x) {
    r <- rank(x)
    mean(r[rownames(X) %in% up]) - mean(r[rownames(X) %in% down])
  })
}
auc_mw <- function(s, lab) {
  r <- rank(s)
  n1 <- sum(lab == 1); n2 <- sum(lab == 0)
  U <- sum(r[lab == 1]) - n1 * (n1 + 1) / 2
  U / (n1 * n2)
}

sink("platform_aware_checks_results.txt", split = TRUE)
cat("======================================================\n")
cat("平台-aware 检验报告 (16_platform_aware_checks.R)\n")
cat("验证集 59 例: 41 LN (GPL24299) + 18 N (GPL11670), 平台=分组完全共线\n")
cat("======================================================\n")

## ---------- 数据加载 (14 脚本产物) ----------
Xv <- read.csv("validation59_merged.csv", row.names = 1, check.names = FALSE)
sig <- read.csv("validation_signature_genes.csv")
up_sig   <- sig$gene[sig$logFC > 0]
down_sig <- sig$gene[sig$logFC < 0]
up_v   <- intersect(up_sig, rownames(Xv))
down_v <- intersect(down_sig, rownames(Xv))
lab_v <- c(rep(1, 41), rep(0, 18))
score_v <- score_mat(Xv, up_v, down_v)
auc_obs <- auc_mw(score_v, lab_v)
cat(sprintf("\n签名: up=%d down=%d | 观测AUC = %.4f\n", length(up_v), length(down_v), auc_obs))

## ============================================================
## A. 等价性演示: "平台置换"(随机41/18标签) vs 标签置换(打乱标签)
## ============================================================
cat("\n--- A. 等价性演示: 原'平台置换'只是标签重排的别名 ---\n")
set.seed(7)
B_A <- 2000
null_lab  <- numeric(B_A)
null_plat <- numeric(B_A)
for (b in 1:B_A) {
  null_lab[b]  <- auc_mw(score_v, sample(lab_v))
  g <- integer(59); g[sample(59, 41)] <- 1L
  null_plat[b] <- auc_mw(score_v, g)
}
cat(sprintf("标签置换:   null AUC 均值=%.4f SD=%.4f 范围[%.3f, %.3f]\n",
            mean(null_lab), sd(null_lab), min(null_lab), max(null_lab)))
cat(sprintf("所谓'平台置换': null AUC 均值=%.4f SD=%.4f 范围[%.3f, %.3f]\n",
            mean(null_plat), sd(null_plat), min(null_plat), max(null_plat)))
cat(sprintf("两分布相关系数=%.4f, 均值差=%.5f\n",
            cor(null_lab, null_plat), abs(mean(null_lab) - mean(null_plat))))
cat("=> 结论: 二者同分布 (等价操作)。该检验的空模型是'标签随机', AUC 中心~0.5,\n")
cat("   并未打乱平台-组别配对, 不能模拟'所有区分能力来自平台'的空模型。\n")
cat("   若用此检验判断, 观测AUC=0.9959 将得到极小 p —— 这是虚假的安全感。\n")

## ============================================================
## B. 真正的平台空模型: 固定真实标签 + 随机基因 (B=1000)
## ============================================================
cat("\n--- B. 平台空模型: 固定真实标签(平台=组别), 随机基因负对照 B=1000 ---\n")
set.seed(2024)
B_rnd <- 1000
null_rnd <- numeric(B_rnd)
genes_pool <- rownames(Xv)
for (b in 1:B_rnd) {
  up_r <- sample(genes_pool, length(up_v))
  dn_r <- sample(setdiff(genes_pool, up_r), length(down_v))
  null_rnd[b] <- auc_mw(score_mat(Xv, up_r, dn_r), lab_v)
}
q95 <- as.numeric(quantile(null_rnd, 0.95))
q99 <- as.numeric(quantile(null_rnd, 0.99))
p_obs <- (sum(null_rnd >= auc_obs) + 1) / (B_rnd + 1)
obs_pctile <- mean(null_rnd <= auc_obs) * 100
frac_ge09  <- mean(null_rnd >= 0.9) * 100
z <- (auc_obs - mean(null_rnd)) / sd(null_rnd)
cat(sprintf("随机基因 null: 均值=%.3f SD=%.3f 范围[%.3f, %.3f]\n",
            mean(null_rnd), sd(null_rnd), min(null_rnd), max(null_rnd)))
cat(sprintf("95%% 分位 = %.3f | 99%% 分位 = %.3f\n", q95, q99))
cat(sprintf("观测AUC = %.4f | z = %.2f | 位于 null 第 %.1f 百分位 | p_perm = %.4f\n",
            auc_obs, z, obs_pctile, p_obs))
cat(sprintf("随机基因集达到 AUC>=0.9 的比例 = %.1f%%\n", frac_ge09))
if (auc_obs > q95) {
  cat("判定: 观测AUC > null 95%分位 → 区分能力不能由平台效应单独解释 (但注意 p_perm 与随机负对照口径)\n")
} else {
  cat("判定: 观测AUC 未超过 null 95%分位 → 不能排除'平台效应单独即可解释高AUC'\n")
  cat("     即: 该验证集区分能力存在被平台差异主导的风险, 外部验证证据强度有限\n")
}

## 直方图
png("val_platform_permutation_null.png", width = 900, height = 600, res = 110)
h <- hist(null_rnd, breaks = 40, col = "steelblue", border = "white",
          main = "Platform-aware null: random gene sets under TRUE labels (B=1000)",
          xlab = "AUC of random gene sets", cex.lab = 1.2)
abline(v = auc_obs, col = "red", lwd = 3)
abline(v = q95, col = "darkorange", lwd = 2, lty = 2)
abline(v = q99, col = "purple", lwd = 2, lty = 2)
legend("topright", legend = c(sprintf("Observed AUC=%.4f", auc_obs),
                              sprintf("null 95%%=%.3f", q95),
                              sprintf("null 99%%=%.3f", q99)),
       col = c("red", "darkorange", "purple"), lwd = c(3, 2, 2), lty = c(1, 2, 2))
dev.off()
cat("已输出: val_platform_permutation_null.png\n")

## ============================================================
## C. 正面证据: per-platform per-gene z-score 标准化后重打分
## ============================================================
cat("\n--- C. per-platform 标准化敏感性 ---\n")
v1 <- read.csv("GSE127797_GPL24299_41LNglom_expr_dedup.csv", row.names = 1, check.names = FALSE)
v1 <- v1[, !colnames(v1) %in% c("Gene_Name", "Gene_name")]
v2 <- read.csv("user_gpl11670_dedup.csv", row.names = 1, check.names = FALSE)
v2 <- v2[, !colnames(v2) %in% c("Gene_Name", "Gene_name")]
common <- intersect(rownames(v1), rownames(v2))

zs <- function(X) {
  ## 每个平台内部, 每个基因跨样本 z-score (尺度可比化)
  m <- rowMeans(X); s <- apply(X, 1, sd)
  out <- sweep(sweep(X, 1, m, "-"), 1, ifelse(s == 0, 1, s), "/")
  out[is.na(out)] <- 0
  out
}
Xv_zs <- cbind(zs(v1[common, ]), zs(v2[common, ]))
score_zs <- score_mat(Xv_zs, up_v, down_v)
auc_zs <- auc_mw(score_zs, lab_v)
cat(sprintf("per-platform z-score 后重打分: AUC = %.4f (原始 %.4f)\n", auc_zs, auc_obs))
cat(sprintf("AUC 变化 = %+.4f\n", auc_zs - auc_obs))

## shift-scale 变体: 两平台整体平移/缩放对齐 (单调变换, rank 不变性演示)
v2c <- v2[common, ]
shift <- median(as.matrix(v1[common, ])) - median(as.matrix(v2c))
v2_shift <- v2c + shift
Xv_ss <- cbind(v1[common, ], v2_shift)
score_ss <- score_mat(Xv_ss, up_v, down_v)
auc_ss <- auc_mw(score_ss, lab_v)
cat(sprintf("shift 对齐中位数后重打分: AUC = %.4f (应与原始完全一致, 验证 rank 单调不变)\n", auc_ss))

if (auc_zs >= auc_obs - 0.01) {
  cat("=> 结论: 平台尺度标准化后 AUC 基本不变 → 验证结论对平台整体尺度稳健\n")
} else {
  cat("=> 结论: 平台尺度标准化后 AUC 明显下降 → 平台尺度对高 AUC 有实质贡献\n")
}

cat("\n--- 综合解读 ---\n")
cat("1) 标签置换/原'平台置换'回答: 真实标签区分是否显著优于随机标签 → 是 (p~0.001)\n")
cat("   但该结论在'仅平台效应'的假说下同样成立, 不能区分疾病 vs 平台。\n")
cat("2) 平台空模型(随机基因负对照)回答: 无疾病关联的随机基因在平台共线结构下\n")
cat("   能否复制高 AUC → 若能, 平台可单独解释, 观测 AUC 不构成疾病证据。\n")
cat("3) per-platform z-score 回答: 消除平台尺度后结论是否不变 → 见上。\n")
cat("4) 终极判据: 上述检验只能'证伪', 不能'证实'疾病信号;\n")
cat("   平台=分组完全共线的结构下, 唯一干净的外部证据 = 同平台 LN+正常数据集。\n")
sink()
cat("\nDONE. 报告: platform_aware_checks_results.txt | 图: val_platform_permutation_null.png\n")
