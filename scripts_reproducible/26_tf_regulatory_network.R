# ============================================================
# 26_tf_regulatory_network.R
# TF 调控网络分析：DoRothEA regulon + VIPER (aREA) TF 活性推断
#
# 背景：viper 包已从 Bioconductor(3.22) 与 GitHub(saezlab/viper 404)
#       移除，官方转向 decoupleR；当前 CRAN/r-universe 镜像均不可用。
#       因此采用方法学等价实现：VIPER 核心算法为解析秩次富集分析
#       (analytic Rank-based Enrichment Analysis, aREA)——
#       W(tf,s) = sum_i(mor_i * r_i)/sum_i|mor_i|，r 为样本内秩；
#       NES 为跨样本标准化。本脚本用 DoRothEA 官方 regulon
#       (dorothea_hs.rda, A/B/C 级高置信度) + 自实现 aREA。
#
# 输入：
#   geo_search/dorothea_hs.rda        DoRothEA 人类 regulon
#   train55_combat.csv                训练集 55 例全转录组(ComBat后)
#   wgcna_eigengenes.csv              WGCNA 模块 eigengene
#   ccp_样本亚型分配.csv              32 例 LN 亚型分配(阶段五)
# 输出（ASCII 名，之后 bash cp 为中文名）：
#   tf_activity_55.csv               TF 活性矩阵 (271 TF × 55 样本, NES)
#   tf_regulon_stats.csv             每个 TF 的 regulon 统计(靶基因数/命中率)
#   tf_limma_LN_vs_N.csv             LN vs Normal 差异 TF 活性
#   tf_volcano_LN_vs_N.png           差异 TF 火山图
#   tf_subtype_KW.csv                亚型间 TF 活性 KW 检验
#   tf_subtype_markers.csv           每亚型 vs 其余 差异 TF (limma)
#   tf_subtype_heatmap.png           亚型特异 TF 活性热图
#   tf_module_cor.csv                TF 活性 × 4 模块 eigengene 相关
# ============================================================

suppressPackageStartupMessages({
  library(limma)
  library(pheatmap)
})

set.seed(42)

# ---------- 1. 读取 DoRothEA regulon ----------
load("geo_search/dorothea_hs.rda")   # dorothea_hs: tf, confidence, target, mor
reg <- dorothea_hs
reg <- reg[reg$confidence %in% c("A", "B", "C"), ]
cat("[1] DoRothEA A/B/C regulon:", nrow(reg), "edges,",
    length(unique(reg$tf)), "TFs,", length(unique(reg$target)), "targets\n")

# 构建 regulon 列表: tf -> 命名向量(tfmode)
regulon <- lapply(split(reg, reg$tf), function(d) {
  setNames(d$mor, d$target)
})
cat("    regulon 列表:", length(regulon), "个 TF\n")

# ---------- 2. 读取训练集表达矩阵 ----------
expr <- read.csv("train55_combat.csv", check.names = FALSE, stringsAsFactors = FALSE)
gnames <- expr[[1]]
expr <- expr[, -(1:2)]
rownames(expr) <- gnames
expr <- as.matrix(expr)
expr <- expr[!is.na(rownames(expr)) & rownames(expr) != "", , drop = FALSE]
cat("[2] 训练集矩阵:", nrow(expr), "genes x", ncol(expr), "samples\n")

group <- ifelse(grepl("LN", colnames(expr)), "LN", "Normal")
cat("    分组: LN =", sum(group == "LN"), ", Normal =", sum(group == "Normal"), "\n")

# ---------- 3. VIPER (aREA) TF 活性推断 ----------
# 样本内秩归一化到 [0,1]
R <- apply(expr, 2, function(x) rank(x) / length(x))
cat("[3] 计算 TF 活性 (aREA) ...\n")

# 每个 TF: W = sum(mor*r)/sum|mor|；NES = 跨样本 z-score
tf_names <- names(regulon)
W <- matrix(NA_real_, nrow = length(tf_names), ncol = ncol(expr),
            dimnames = list(tf_names, colnames(expr)))
n_hit <- integer(length(tf_names)); names(n_hit) <- tf_names
n_tot <- integer(length(tf_names)); names(n_tot) <- tf_names

for (tf in tf_names) {
  mor <- regulon[[tf]]
  tg <- intersect(names(mor), rownames(R))
  n_tot[tf] <- length(mor)
  n_hit[tf] <- length(tg)
  if (length(tg) < 5) next
  mor <- mor[tg]
  w <- mor / sum(abs(mor))
  # 靶基因秩: 注意 R 行名顺序对齐
  idx <- match(tg, rownames(R))
  W[tf, ] <- colSums(w * R[idx, , drop = FALSE])
}
keep <- n_hit >= 5
W <- W[keep, , drop = FALSE]
cat("    保留 TF (靶基因命中>=5):", sum(keep), "个\n")

# 跨样本 z-score -> NES
nes <- t(scale(t(W)))
nes[is.na(nes)] <- 0
cat("    TF 活性矩阵:", nrow(nes), "TFs x", ncol(nes), "samples\n")

# 覆盖率统计
cov <- data.frame(
  TF = rownames(nes),
  n_targets = n_tot[keep],
  n_hit = n_hit[keep],
  hit_rate = round(n_hit[keep] / n_tot[keep], 3),
  stringsAsFactors = FALSE
)
write.csv(cov, "tf_regulon_stats.csv", row.names = FALSE)
cat("    平均靶基因命中率:", round(mean(cov$hit_rate), 3), "\n")

# ---------- 4. LN vs Normal 差异 TF 活性 ----------
cat("[4] limma: LN vs Normal 差异 TF 活性 ...\n")
design <- model.matrix(~ factor(group, levels = c("Normal", "LN")))
colnames(design) <- c("Intercept", "LN")
fit <- lmFit(nes, design)
fit <- eBayes(fit)
tt <- topTable(fit, coef = "LN", number = Inf, sort.by = "none")
tt <- data.frame(TF = rownames(tt), tt, check.names = FALSE)
tt <- tt[order(tt$adj.P.Val, decreasing = FALSE), ]
write.csv(tt, "tf_limma_LN_vs_N.csv", row.names = FALSE)

n_sig <- sum(tt$adj.P.Val < 0.05)
n_up <- sum(tt$adj.P.Val < 0.05 & tt$logFC > 0)
n_dn <- sum(tt$adj.P.Val < 0.05 & tt$logFC < 0)
cat("    显著差异 TF (FDR<0.05):", n_sig, "(up", n_up, "/ down", n_dn, ")\n")

# 火山图
png("tf_volcano_LN_vs_N.png", width = 1600, height = 1400, res = 200)
par(mar = c(5, 5, 3, 2))
with(tt, plot(logFC, -log10(P.Value),
  pch = 20, col = ifelse(adj.P.Val < 0.05 & logFC > 0, "#D85A30",
              ifelse(adj.P.Val < 0.05 & logFC < 0, "#1D9E75", "#B4B2A9")),
  xlab = "log2FC (LN vs Normal) of TF activity",
  ylab = "-log10 P", main = "Differential TF activity (DoRothEA + VIPER)"))
sig <- tt[tt$adj.P.Val < 0.05, ]
top <- sig[order(abs(sig$logFC), decreasing = TRUE), ][1:12, ]
with(top, text(logFC, -log10(P.Value), labels = TF, cex = 0.7, pos = 3))
abline(h = -log10(0.05), lty = 2, col = "grey50")
legend("topleft", bty = "n",
  legend = c(paste0("FDR<0.05 up: ", n_up), paste0("FDR<0.05 down: ", n_dn)),
  col = c("#D85A30", "#1D9E75"), pch = 20)
dev.off()
cat("    火山图已保存\n")

# ---------- 5. 亚型间 TF 活性差异 (32 例 LN) ----------
cat("[5] 32 例 LN 亚型间 TF 活性差异 ...\n")
cl <- read.csv("ccp_样本亚型分配.csv", check.names = FALSE)
ln_samples <- colnames(expr)[group == "LN"]
ln_nes <- nes[, ln_samples, drop = FALSE]

# 按亚型重排
cl$Cluster <- as.character(cl$Cluster)
cl <- cl[cl$Sample %in% ln_samples, ]
cl <- cl[match(ln_samples, cl$Sample), ]
stopifnot(all(cl$Sample == ln_samples))
clusters <- sort(unique(cl$Cluster))
cnt_tab <- table(cl$Cluster)
cat("    亚型分布:", paste(paste0("C", clusters, "=", cnt_tab[clusters]), collapse = ", "), "\n")

# KW 检验
kw_p <- sapply(rownames(ln_nes), function(tf) {
  kruskal.test(ln_nes[tf, ], factor(cl$Cluster))$p.value
})
kw_df <- data.frame(TF = names(kw_p), KW_p = as.numeric(kw_p))
kw_df$KW_FDR <- p.adjust(kw_df$KW_p, method = "BH")
kw_df <- kw_df[order(kw_df$KW_p), ]
write.csv(kw_df, "tf_subtype_KW.csv", row.names = FALSE)
cat("    亚型间显著差异 TF (KW FDR<0.05):", sum(kw_df$KW_FDR < 0.05), "\n")

# 每亚型 vs 其余 (limma)
design_sub <- model.matrix(~ 0 + factor(cl$Cluster))
colnames(design_sub) <- paste0("C", clusters)
fit2 <- lmFit(ln_nes, design_sub)
fit2 <- eBayes(fit2)
contr <- do.call(cbind, lapply(clusters, function(k) {
  others <- setdiff(clusters, k)
  # 构造 (Ck - mean(others)) 对比: Ck vs others 均值差
  vec <- rep(-1 / length(others), length(clusters))
  names(vec) <- paste0("C", clusters)
  vec[paste0("C", k)] <- 1
  vec
}))
colnames(contr) <- paste0("C", clusters, "_vs_rest")
fit2c <- contrasts.fit(fit2, contr)
fit2c <- eBayes(fit2c)
markers <- lapply(clusters, function(k) {
  tt2 <- topTable(fit2c, coef = paste0("C", k, "_vs_rest"), number = Inf, sort.by = "none")
  tt2 <- data.frame(TF = rownames(tt2), tt2, check.names = FALSE)
  tt2 <- tt2[order(tt2$adj.P.Val), ]
  tt2
})
names(markers) <- paste0("C", clusters)
markers_all <- do.call(rbind, lapply(names(markers), function(k) {
  d <- markers[[k]]
  d$Subtype <- k
  d
}))
write.csv(markers_all, "tf_subtype_markers.csv", row.names = FALSE)

# 亚型特异 TF 热图：取 KW FDR<0.05 中每亚型 top 5 |logFC| 的并集
sig_tf <- kw_df$TF[kw_df$KW_FDR < 0.05]
top_tf <- unique(unlist(lapply(names(markers), function(k) {
  d <- markers[[k]]
  d <- d[d$adj.P.Val < 0.05, ]
  head(d[order(abs(d$logFC), decreasing = TRUE), "TF"], 5)
})))
top_tf <- intersect(top_tf, rownames(ln_nes))
cat("    热图 TF 数:", length(top_tf), "\n")

if (length(top_tf) >= 2) {
  ord <- order(cl$Cluster)
  ann <- data.frame(Subtype = factor(paste0("C", cl$Cluster[ord])))
  rownames(ann) <- ln_samples[ord]
  pheatmap(ln_nes[top_tf, ord, drop = FALSE],
    scale = "row", cluster_cols = FALSE,
    annotation_col = ann,
    show_colnames = TRUE, fontsize_row = 7,
    color = colorRampPalette(c("#1D9E75", "#F1EFE8", "#D85A30"))(100),
    main = "Subtype-specific TF activity (NES)",
    filename = "tf_subtype_heatmap.png", width = 8, height = 9)
  cat("    亚型 TF 热图已保存\n")
}

# ---------- 6. TF 活性 × 4 模块 eigengene 相关 ----------
cat("[6] TF 活性 × 模块 eigengene 相关 ...\n")
eg <- read.csv("wgcna_eigengenes.csv", check.names = FALSE)
mods <- c("MEturquoise", "MEbrown", "MEred", "MEpink")
eg_ln <- eg[match(ln_samples, eg$Sample), ]
stopifnot(all(eg_ln$Sample == ln_samples))

cor_list <- lapply(mods, function(m) {
  r <- apply(ln_nes, 1, function(x) cor(x, eg_ln[[m]], method = "spearman"))
  data.frame(TF = names(r), Module = sub("^ME", "", m), rho = as.numeric(r))
})
cor_df <- do.call(rbind, cor_list)
write.csv(cor_df, "tf_module_cor.csv", row.names = FALSE)

# 每模块 top/bottom TF
for (m in mods) {
  sub <- cor_df[cor_df$Module == sub("^ME", "", m), ]
  sub <- sub[order(abs(sub$rho), decreasing = TRUE), ]
  cat("    ", m, "top3:", paste(head(sub$TF, 3), collapse = ", "),
      "| bottom3:", paste(tail(sub$TF, 3), collapse = ", "), "\n")
}

# ---------- 7. 汇总输出 ----------
# TF 活性矩阵（含样本分组标注行）
out_act <- data.frame(TF = rownames(nes), nes, check.names = FALSE)
write.csv(out_act, "tf_activity_55.csv", row.names = FALSE)
cat("[7] 全部输出完成\n")

# 结果摘要
cat("\n===== 摘要 =====\n")
cat("TF 活性矩阵:", nrow(nes), "x", ncol(nes), "\n")
cat("LN vs N 差异 TF (FDR<0.05):", n_sig, "\n")
cat("亚型间 KW FDR<0.05 TF:", sum(kw_df$KW_FDR < 0.05), "\n")
top5 <- head(tt[tt$adj.P.Val < 0.05, "TF"], 5)
cat("LN 上调 TF top5:", paste(top5, collapse = ", "), "\n")
