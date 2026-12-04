# 14e_tissue_composition_check.R
# GSE112943 加固分析 (whole kidney vs 训练集肾小球分离的组织差异辩护)
#  A. 组织成分确认: 肾小球/小管/内皮标志基因在 21 例中的可检出性 -> 全肾混合成立
#  B. 稀释敏感性: 剔除小管富集结构基因后 268 签名重打分 -> AUC 保持则判别力不依赖小管组分
#  附带: 268 签名与组织标志基因的重叠检查 (肾小球标志是否在签名内)
suppressMessages({library(pROC)})

setwd("C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59")
GEO <- "geo_search"
OUT <- "repro_smoke"

# ---------- 0. 读数据 (与 14d 完全一致) ----------
X <- read.csv(file.path(GEO, "GSE112943_kidney21_gene_matrix.csv"), row.names = 1, check.names = FALSE)
stopifnot(ncol(X) == 21)
grp <- c(rep("KC", 7), rep("LN", 14))
stopifnot(all(colnames(X) == c(paste0("KC", 1:7), paste0("LN", 1:14))))
Xm <- as.matrix(X)

sig <- read.csv("repro_smoke/validation_signature_genes.csv", check.names = FALSE)
up   <- sig$gene[sig$logFC > 0]
down <- sig$gene[sig$logFC < 0]
up   <- up[up %in% rownames(X)]
down <- down[down %in% rownames(X)]

score_mat <- function(Xm2, upg, dng) {
  apply(Xm2, 2, function(x) {
    r <- rank(x)
    m_up <- mean(r[rownames(Xm2) %in% upg])
    m_dn <- if (length(dng) == 0) 0 else mean(r[rownames(Xm2) %in% dng])
    m_up - m_dn
  })
}
auc_mw <- function(s, g, pos = "LN") {
  sp <- s[g == pos]; sn <- s[g != pos]
  W <- suppressWarnings(wilcox.test(sp, sn)$statistic)
  as.numeric(W) / (length(sp) * length(sn))
}

# ---------- A. 组织成分确认 ----------
glom <- c("NPHS1","NPHS2","PODXL","WT1","SYNPO","SYNPO2","PLCE1","PLA2R1","CD2AP","PTPRO","KIRREL")
tub  <- c("UMOD","LRP2","CUBN","SLC22A6","SLC34A1","SLC12A1","SLC12A3","AQP2","SLC5A2","SLC13A1","AQP1","SLC3A1","HNF4A","SLC7A13")
endo <- c("PECAM1","KDR","FLT1","CD34")

med  <- apply(Xm, 1, median)
medpct <- 100 * rank(med) / length(med)   # 中位表达的跨基因秩百分位 (0-100, 越大越高)
th10 <- as.numeric(quantile(as.vector(Xm), 0.10))
detect <- function(g) mean(Xm[g, , drop = FALSE] > th10)   # 21 例中高于全矩阵 10% 分位的比例

mark_tab <- rbind(
  data.frame(type = "glomerular", gene = glom),
  data.frame(type = "tubular",    gene = tub),
  data.frame(type = "endothelial", gene = endo)
)
mark_tab <- mark_tab[mark_tab$gene %in% rownames(X), ]
mark_tab$medpct <- round(medpct[mark_tab$gene], 1)
mark_tab$detect <- round(100 * sapply(mark_tab$gene, detect), 0)

cat("==== A. 组织标志基因在 GSE112943 (whole kidney) 中的表达 ====\n")
cat(sprintf("%-12s %-6s %8s %8s\n", "type", "gene", "medpct", "detect%"))
for (i in seq_len(nrow(mark_tab))) {
  cat(sprintf("%-12s %-6s %7.1f%% %7.0f%%\n",
              mark_tab$type[i], mark_tab$gene[i], mark_tab$medpct[i], mark_tab$detect[i]))
}
cat(sprintf("\n> 解读: medpct=中位表达秩百分位(越高表达越高)。小管标志应位于高表达区(全肾占大头),\n"))
cat(sprintf("> 肾小球标志应可检出(信号在芯片动态范围内), 内皮标志中等。若成立 -> 全肾混合成立。\n"))

# ---------- B. 稀释敏感性: 剔除小管结构基因后重打分 ----------
tub_all <- c("UMOD","LRP2","CUBN","SLC22A6","SLC22A8","SLC22A2","SLC22A11","SLC34A1",
             "SLC12A1","SLC12A3","AQP1","AQP2","AQP3","SLC5A2","SLC13A1","SLC3A1",
             "SLC7A13","SLC6A19","SLC6A20","SLC27A2","GATM","GSTA1","GSTA2","ALDOB",
             "PCK1","FABP1","KCNJ1","ATP6V0A4","SLC26A4","SLC4A1","HNF4A","SLC12A7",
             "SLC5A1","SLC5A8")
tub_all <- tub_all[tub_all %in% rownames(X)]

ov_tub_up   <- intersect(up, tub_all)
ov_tub_down <- intersect(down, tub_all)
cat("\n==== B. 稀释敏感性: 268 签名 vs 小管结构标志 ====\n")
cat(sprintf("小管结构标志基因集: %d 个 (矩阵内)\n", length(tub_all)))
cat(sprintf("签名中与小管标志重叠: up %d 个, down %d 个 (共 %d)\n",
            length(ov_tub_up), length(ov_tub_down), length(ov_tub_up) + length(ov_tub_down)))
if (length(ov_tub_up) + length(ov_tub_down) > 0) {
  cat("重叠基因:", paste(c(ov_tub_up, ov_tub_down), collapse = ", "), "\n")
}

# 肾小球标志与签名重叠 (附带检查)
ov_glom_up   <- intersect(up, glom)
ov_glom_down <- intersect(down, glom)
cat(sprintf("签名中与肾小球标志重叠: up %d 个, down %d 个 -> %s\n",
            length(ov_glom_up), length(ov_glom_down),
            paste(c(ov_glom_up, ov_glom_down), collapse = ", ")))

# 完整签名打分
up_c <- setdiff(up, tub_all); down_c <- setdiff(down, tub_all)
score_full <- score_mat(Xm, up, down)
score_red  <- score_mat(Xm, up_c, down_c)
auc_full <- auc_mw(score_full, grp)
auc_red  <- auc_mw(score_red, grp)
cat(sprintf("\n完整签名 (up %d + down %d): AUC = %.4f\n", length(up), length(down), auc_full))
cat(sprintf("剔除小管后 (up %d + down %d): AUC = %.4f\n", length(up_c), length(down_c), auc_red))
cat(sprintf("AUC 变化: %+.4f\n", auc_red - auc_full))

# 剔除小管后签名的随机基因负对照 (B=1000, 固定真实标签)
set.seed(20260818)
B <- 1000
n_up <- length(up_c); n_dn <- length(down_c)
auc_null_red <- numeric(B)
for (b in 1:B) {
  up_r <- sample(rownames(X), n_up); down_r <- sample(rownames(X), n_dn)
  auc_null_red[b] <- auc_mw(score_mat(Xm, up_r, down_r), grp)
}
p_perm_red <- mean(auc_null_red >= auc_red)
q95_red <- quantile(auc_null_red, 0.95)
cat(sprintf("剔除小管版随机基因 null: mean=%.4f sd=%.4f 95%%=%.4f p_perm=%.3f\n",
            mean(auc_null_red), sd(auc_null_red), q95_red, p_perm_red))

# ---------- C. 反向对照: 纯组织标志伪签名 ----------
# 小管标志伪签名: 若小管组分驱动判别, 则 34 个小管结构基因本身应能区分 LN vs KC (预期 AUC ~0.5)
# 肾小球标志伪签名: 若全肾中肾小球信号可检测且随疾病变化, 则应有中等区分力 (预期 AUC > 0.6)
auc_tub_pseudo  <- auc_mw(score_mat(Xm, tub_all, character(0)), grp)
auc_glom_pseudo <- auc_mw(score_mat(Xm, glom, character(0)), grp)
cat("\n==== C. 反向对照: 纯组织标志伪签名 ====\n")
cat(sprintf("小管标志伪签名 (n=%d): AUC = %.4f  (预期 ~0.5 -> 小管组分无区分力)\n", length(tub_all), auc_tub_pseudo))
cat(sprintf("肾小球标志伪签名 (n=%d): AUC = %.4f  (预期 >0.6 -> 肾小球信号在全肾可检测且随病变化)\n", length(glom), auc_glom_pseudo))
# 小管伪签名的随机负对照 (检验其 AUC 是否在 null 内)
set.seed(20260818)
auc_null_tubp <- numeric(B)
for (b in 1:B) {
  g_r <- sample(rownames(X), length(tub_all))
  auc_null_tubp[b] <- auc_mw(score_mat(Xm, g_r, character(0)), grp)
}
p_perm_tubp <- mean(auc_null_tubp >= auc_tub_pseudo)
cat(sprintf("小管伪签名 vs 随机基因 null: mean=%.4f 95%%=%.4f p_perm=%.3f\n",
            mean(auc_null_tubp), quantile(auc_null_tubp, 0.95), p_perm_tubp))

# ---------- D. 图 ----------
png(file.path(OUT, "tissue_marker_expression.png"), width = 1200, height = 680, res = 110)
par(mfrow = c(1, 2), mar = c(9, 4, 4, 2) + 0.1)
cols <- c(glomerular = "#A32D2D", tubular = "#185FA5", endothelial = "#0F6E56")
mk <- mark_tab[order(mark_tab$medpct), ]
barplot(mk$medpct, las = 2, col = cols[mk$type], border = NA,
        ylab = "median expression rank percentile (%)",
        main = "A. 组织标志基因可检出性\n(GSE112943 whole kidney, n=21)",
        names.arg = mk$gene, cex.names = 0.7)
legend("topleft", legend = c("glomerular", "tubular", "endothelial"),
       fill = cols, cex = 0.85, bty = "n")

aucs <- c(auc_full, auc_red, auc_tub_pseudo, auc_glom_pseudo)
names_auc <- c(sprintf("full sig\n(%d)", length(up) + length(down)),
               sprintf("minus tubular\n(%d)", length(up_c) + length(down_c)),
               sprintf("tubular markers\nonly (%d)", length(tub_all)),
               sprintf("glomerular markers\nonly (%d)", length(glom)))
bp <- barplot(aucs, names.arg = names_auc,
              col = c("gray60", "#185FA5", "#B4B2A9", "#A32D2D"), border = NA, ylim = c(0, 1.12),
              ylab = "AUC (14 LN vs 7 KC)",
              main = "B. 稀释敏感性 + 反向对照")
abline(h = 0.5, lty = 2, col = "gray")
text(bp, aucs + 0.04, sprintf("%.3f", aucs), cex = 1.0)
text(bp[2], 0.12, sprintf("p_perm=%.3f", p_perm_red), cex = 0.8, col = "#185FA5")
text(bp[3], 0.12, sprintf("p_perm=%.3f", p_perm_tubp), cex = 0.8, col = "#444441")
dev.off()
cat("saved:", file.path(OUT, "tissue_marker_expression.png"), "\n")

# ---------- D. 结果落盘 ----------
res <- c(
  dataset = "GSE112943 (GPL10558 whole kidney, 14 LN + 7 KC)",
  n_genes_matrix = as.character(nrow(X)),
  glom_markers_medpct = paste(sprintf("%s=%.1f%%", mark_tab$gene[mark_tab$type == "glomerular"],
                                      mark_tab$medpct[mark_tab$type == "glomerular"]), collapse = "; "),
  tub_markers_medpct = paste(sprintf("%s=%.1f%%", mark_tab$gene[mark_tab$type == "tubular"],
                                     mark_tab$medpct[mark_tab$type == "tubular"]), collapse = "; "),
  endo_markers_medpct = paste(sprintf("%s=%.1f%%", mark_tab$gene[mark_tab$type == "endothelial"],
                                      mark_tab$medpct[mark_tab$type == "endothelial"]), collapse = "; "),
  tub_marker_set_size = as.character(length(tub_all)),
  sig_overlap_tub = sprintf("up %d + down %d = %d", length(ov_tub_up), length(ov_tub_down),
                            length(ov_tub_up) + length(ov_tub_down)),
  sig_overlap_glom = sprintf("up %d + down %d = %d (%s)", length(ov_glom_up), length(ov_glom_down),
                             length(ov_glom_up) + length(ov_glom_down),
                             paste(c(ov_glom_up, ov_glom_down), collapse = ",")),
  auc_full = sprintf("%.4f (%d up + %d down)", auc_full, length(up), length(down)),
  auc_removed_tubular = sprintf("%.4f (%d up + %d down)", auc_red, length(up_c), length(down_c)),
  auc_change = sprintf("%+.4f", auc_red - auc_full),
  p_perm_removed = sprintf("%.3f", p_perm_red),
  null95_removed = sprintf("%.4f", q95_red),
  auc_tubular_pseudo = sprintf("%.4f", auc_tub_pseudo),
  auc_glomerular_pseudo = sprintf("%.4f", auc_glom_pseudo),
  p_perm_tubular_pseudo = sprintf("%.3f", p_perm_tubp)
)
writeLines(sprintf("%s = %s", names(res), res),
           file.path(OUT, "tissue_composition_check.txt"))

cat("\n[tissue composition & dilution sensitivity check complete]\n")
