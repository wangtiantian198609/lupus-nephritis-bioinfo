# ============================================================
# 26b_tf_validation.R
# TF 活性跨队列验证：GSE112943 (GPL10558 全肾, 14 LN + 7 KC)
#
# 与 26 脚本相同的 DoRothEA regulon + aREA 流程，推断验证集 TF
# 活性；将训练集显著差异 TF 的 logFC 方向与验证集对比，
# 评估 TF 调控程序的跨队列可重复性。
#
# 输入：
#   geo_search/dorothea_hs.rda
#   geo_search/GSE112943_kidney21_gene_matrix.csv
#   tf_limma_LN_vs_N.csv              训练集差异 TF (26 脚本输出)
# 输出：
#   tf_val_activity_21.csv            验证集 TF 活性矩阵 (NES)
#   tf_val_limma_LN_vs_KC.csv         验证集差异 TF
#   tf_val_consistency.csv            训练集×验证集方向一致性汇总
#   tf_val_consistency.png            一致性散点图
# ============================================================

suppressPackageStartupMessages({
  library(limma)
})

# ---------- 1. regulon ----------
load("geo_search/dorothea_hs.rda")
reg <- dorothea_hs[dorothea_hs$confidence %in% c("A", "B", "C"), ]
regulon <- lapply(split(reg, reg$tf), function(d) setNames(d$mor, d$target))
cat("[1] regulon:", length(regulon), "TFs\n")

# ---------- 2. 验证集矩阵 ----------
expr <- read.csv("geo_search/GSE112943_kidney21_gene_matrix.csv",
  check.names = FALSE, stringsAsFactors = FALSE)
gnames <- sub("^\ufeff", "", expr[[1]])   # 去 BOM
expr <- expr[, -1]
rownames(expr) <- gnames
expr <- as.matrix(expr)
expr <- expr[!is.na(rownames(expr)) & rownames(expr) != "", , drop = FALSE]
cat("[2] 验证集矩阵:", nrow(expr), "genes x", ncol(expr), "samples\n")

group <- ifelse(grepl("^LN", colnames(expr)), "LN", "KC")
cat("    分组: LN =", sum(group == "LN"), ", KC =", sum(group == "KC"), "\n")

# ---------- 3. aREA TF 活性 ----------
R <- apply(expr, 2, function(x) rank(x) / length(x))
tf_names <- names(regulon)
W <- matrix(NA_real_, nrow = length(tf_names), ncol = ncol(expr),
            dimnames = list(tf_names, colnames(expr)))
n_hit <- integer(length(tf_names)); names(n_hit) <- tf_names

for (tf in tf_names) {
  mor <- regulon[[tf]]
  tg <- intersect(names(mor), rownames(R))
  n_hit[tf] <- length(tg)
  if (length(tg) < 5) next
  mor <- mor[tg]
  w <- mor / sum(abs(mor))
  idx <- match(tg, rownames(R))
  W[tf, ] <- colSums(w * R[idx, , drop = FALSE])
}
keep <- n_hit >= 5
W <- W[keep, , drop = FALSE]
nes <- t(scale(t(W)))
nes[is.na(nes)] <- 0
cat("[3] 验证集 TF 活性:", nrow(nes), "TFs x", ncol(nes), "samples\n")

out_act <- data.frame(TF = rownames(nes), nes, check.names = FALSE)
write.csv(out_act, "tf_val_activity_21.csv", row.names = FALSE)

# ---------- 4. LN vs KC 差异 TF ----------
design <- model.matrix(~ factor(group, levels = c("KC", "LN")))
colnames(design) <- c("Intercept", "LN")
fit <- eBayes(lmFit(nes, design))
tt_val <- topTable(fit, coef = "LN", number = Inf, sort.by = "none")
tt_val <- data.frame(TF = rownames(tt_val), tt_val, check.names = FALSE)
tt_val <- tt_val[order(tt_val$adj.P.Val), ]
write.csv(tt_val, "tf_val_limma_LN_vs_KC.csv", row.names = FALSE)
cat("    验证集显著差异 TF (FDR<0.05):", sum(tt_val$adj.P.Val < 0.05), "\n")

# ---------- 5. 方向一致性 ----------
tr <- read.csv("tf_limma_LN_vs_N.csv")
common <- intersect(tr$TF, tt_val$TF)
cat("[4] 两队列共有 TF:", length(common), "\n")

tr_sig <- tr[tr$adj.P.Val < 0.05, ]
tr_sig <- tr_sig[tr_sig$TF %in% common, ]
val_sig <- tt_val[tt_val$adj.P.Val < 0.05, ]
val_sig <- val_sig[val_sig$TF %in% common, ]

# 全共有 TF 的相关
m <- merge(tr[, c("TF", "logFC")], tt_val[, c("TF", "logFC")], by = "TF")
colnames(m)[2:3] <- c("logFC_train", "logFC_val")
r_all <- cor(m$logFC_train, m$logFC_val, method = "spearman")
dir_all <- mean(sign(m$logFC_train) == sign(m$logFC_val))

# 训练集显著 TF 子集
m2 <- merge(tr_sig[, c("TF", "logFC", "adj.P.Val")],
            tt_val[, c("TF", "logFC")], by = "TF")
colnames(m2)[2:4] <- c("logFC_train", "FDR_train", "logFC_val")
r_sig <- cor(m2$logFC_train, m2$logFC_val, method = "spearman")
dir_sig <- mean(sign(m2$logFC_train) == sign(m2$logFC_val))

# 双显著 TF
m3 <- merge(tr[tr$adj.P.Val < 0.05, c("TF", "logFC")],
            tt_val[tt_val$adj.P.Val < 0.05, c("TF", "logFC")], by = "TF")
colnames(m3)[2:3] <- c("logFC_train", "logFC_val")
n_both <- nrow(m3)
r_both <- if (n_both >= 3) cor(m3$logFC_train, m3$logFC_val, method = "spearman") else NA
dir_both <- if (n_both >= 1) mean(sign(m3$logFC_train) == sign(m3$logFC_val)) else NA

cons <- data.frame(
  Comparison = c("All common TFs", "Train-significant TFs", "Both significant"),
  n = c(nrow(m), nrow(m2), n_both),
  Spearman_rho = c(r_all, r_sig, r_both),
  Direction_concordance = c(dir_all, dir_sig, dir_both)
)
write.csv(cons, "tf_val_consistency.csv", row.names = FALSE)
cat("    全共有:", nrow(m), "TF, rho =", round(r_all, 3),
    ", 方向一致 =", round(dir_all * 100, 1), "%\n")
cat("    训练显著:", nrow(m2), "TF, rho =", round(r_sig, 3),
    ", 方向一致 =", round(dir_sig * 100, 1), "%\n")
if (n_both > 0) {
  cat("    双显著:", n_both, "TF, rho =", round(r_both, 3),
      ", 方向一致 =", round(dir_both * 100, 1), "%\n")
}

# 一致性散点图
png("tf_val_consistency.png", width = 1600, height = 1500, res = 200)
par(mar = c(5, 5, 3, 2))
cols <- ifelse(m$TF %in% tr_sig$TF & m$TF %in% val_sig$TF, "#D85A30",
        ifelse(m$TF %in% tr_sig$TF, "#1D9E75", "#B4B2A9"))
plot(m$logFC_train, m$logFC_val, pch = 20, col = cols,
  xlab = "Train set logFC (LN vs Normal)",
  ylab = "Validation set logFC (LN vs KC)",
  main = "TF activity: cross-cohort consistency")
abline(h = 0, v = 0, lty = 2, col = "grey60")
abline(lm(m$logFC_val ~ m$logFC_train), col = "#185FA5", lwd = 1.5)
legend("topleft", bty = "n", pch = 20,
  legend = c(paste0("Both significant (", n_both, ")"),
             paste0("Train significant (", nrow(m2), ")"),
             "Not significant"),
  col = c("#D85A30", "#1D9E75", "#B4B2A9"))
text(par("usr")[1] + 0.1 * diff(par("usr")[1:2]),
     par("usr")[4] - 0.1 * diff(par("usr")[3:4]),
     labels = paste0("Spearman rho = ", round(r_all, 3),
                     "\nDirection concordance = ", round(dir_all * 100, 1), "%"),
     adj = 0, cex = 0.8)
dev.off()
cat("[5] 一致性图已保存\n")

# 验证集显著 TF top15
cat("\n===== 验证集 LN vs KC 差异 TF top15 =====\n")
print(head(tt_val[, c("TF", "logFC", "adj.P.Val")], 15))
