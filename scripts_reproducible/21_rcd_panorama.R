# ============================================================
# 21_rcd_panorama.R
# 泛程序性细胞死亡（RCD）全景评分
# 8 条通路：铁死亡/焦亡/铜死亡/双硫死亡/坏死性凋亡/细胞衰老/自噬/凋亡
# 方法：GSVA 通路活性评分（训练集 + 验证集），LN vs 对照差异，
#       训练集内通路评分 × 4 关键模块 eigengene Spearman 关联
# 基因集来源：FerrDb/文献共识核心基因（见脚本内注释）
# ============================================================
suppressMessages({ library(GSVA); library(pheatmap) })
set.seed(42)
base <- "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"

# ---------- 1. 读表达矩阵 ----------
tr <- read.csv(file.path(base, "train55_combat.csv"), check.names = FALSE, stringsAsFactors = FALSE)
rownames(tr) <- tr$Gene_Symbol
Xtr <- as.matrix(tr[, -(1:2)])
Xtr <- Xtr[!is.na(rownames(Xtr)) & rownames(Xtr) != "", , drop = FALSE]
val <- read.csv(file.path(base, "geo_search/GSE112943_kidney21_gene_matrix.csv"),
                check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
rownames(val) <- val$gene
Xval <- as.matrix(val[, -1])
grp_tr <- ifelse(grepl("_LN_", colnames(Xtr)), "LN", "Normal")
grp_val <- ifelse(startsWith(colnames(Xval), "LN"), "LN", "Control")

# ---------- 2. RCD 通路基因集（文献核心基因） ----------
rcd <- list(
  Ferroptosis = c("GPX4","SLC7A11","ACSL4","TFRC","NCOA4","FDFT1","ALOX15","HSPB1",
                  "GCLC","GCLM","NFE2L2","HMOX1","SLC11A2","STEAP3","CISD1","FTL","FTH1",
                  "ALOX12","LPCAT3","PEBP1","SLC3A2","DPP4","GGT1","CHAC1","SLC40A1",
                  "CYBB","NOX1","NOX4","PTGS2","AIFM2","SLC7A11","NFS1","ISCU","FDXR","GPX2"),
  Pyroptosis = c("GSDMA","GSDMB","GSDMC","GSDMD","GSDME","CASP1","CASP3","CASP4","CASP5",
                 "CASP6","CASP8","IL1B","IL18","NLRP1","NLRP3","NLRC4","AIM2","PYCARD","NAIP",
                 "IL33","HMGB1","TNF","IRF1","IRF2","GBP1","GBP2","GBP5","ELANE","CTSB","CTSC",
                 "GZMB","GZMA","TIRAP","MYD88","NFKB1","RELA"),
  Cuproptosis = c("FDX1","LIAS","LIPT1","DLD","DLAT","PDHA1","PDHB","MTF1","GLS","CDKN2A",
                  "SLC31A1","ATP7A","ATP7B"),
  Disulfidptosis = c("SLC7A11","SLC3A2","RPN1","NCKAP1","GYS1","NDUFS1","MYH9","ACTB","ACTN4",
                     "FLNA","MYH10","IQGAP1","TLN1","VCL","CAP1","CDC42","RAC1","TPM1","TPM2",
                     "TPM3","TPM4","PFN1","CFL1","ARPC2","ARPC3","ARPC4","ARPC5","ACTR2","ACTR3"),
  Necroptosis = c("RIPK1","RIPK3","MLKL","FADD","TRADD","TNFRSF1A","TNFRSF1B","TNF","CASP8",
                  "CFLAR","BID","CYLD","TNFAIP3","SPATA2","ZBP1","TICAM1","TLR3","TLR4","IL1A",
                  "IL6","PELI1","IKBKG","CHMP2A","CHMP4B","CHMP6","VPS4A","VPS4B","PDCD6IP"),
  Senescence = c("CDKN1A","CDKN2A","CDKN2B","TP53","RB1","E2F1","E2F2","CCNE1","CCNA2","CCNB1",
                 "CCNB2","CDK1","CDK2","CDK4","CDK6","IL6","CXCL8","SERPINE1","GLB1","IGFBP3",
                 "IGFBP7","MMP1","MMP3","MMP9","MMP10","TGFB1","LMNB1","HMGA1","HMGA2","MKI67",
                 "BIRC5","CDC25C","PLK1","AURKA","AURKB","FOXM1","CENPF","TOP2A","UBE2C","BUB1"),
  Autophagy = c("ATG3","ATG5","ATG7","ATG9A","ATG10","ATG12","ATG13","ATG14","ATG16L1","BECN1",
                "BCL2","MAP1LC3A","MAP1LC3B","GABARAP","GABARAPL1","ULK1","ULK2","PIK3C3","PIK3R4",
                "SQSTM1","LAMP1","LAMP2","CTSB","CTSD","UVRAG","RUBCN","WIPI1","WIPI2","WDR45",
                "ATG4B","ATG4C","ATG4D"),
  Apoptosis = c("BCL2","BAX","BAK1","BOK","BCL2L1","BCL2L11","MCL1","BAD","BID","BIK","HRK",
                "PMAIP1","BBC3","CASP2","CASP3","CASP6","CASP7","CASP8","CASP9","CASP10","FAS",
                "FASLG","TNFRSF10A","TNFRSF10B","TNFRSF1A","FADD","TRADD","TP53","APAF1","CYCS",
                "DIABLO","HTRA2","XIAP","BIRC2","BIRC3","BIRC5","CFLAR","PARP1","DFFA","ENDOG")
)
rcd <- lapply(rcd, function(g) unique(g[g %in% rownames(Xtr) | g %in% rownames(Xval)]))
cat("RCD 基因集覆盖（矩阵内基因数）:\n"); print(sapply(rcd, length))

# ---------- 3. GSVA 通路活性评分 ----------
run_gsva <- function(X, gs) {
  if ("gsvaParam" %in% ls("package:GSVA")) {
    gsva(gsvaParam(X, gs, kcdf = "Gaussian"), verbose = FALSE)
  } else {
    gsva(X, gs, method = "gsva", kcdf = "Gaussian", verbose = FALSE)
  }
}
G_tr  <- run_gsva(Xtr,  rcd)
G_val <- run_gsva(Xval, rcd)
cat("GSVA 训练集:", dim(G_tr), " 验证集:", dim(G_val), "\n")
write.csv(G_tr,  file.path(base, "rcd_scores_train55.csv"))
write.csv(G_val, file.path(base, "rcd_scores_val21.csv"))

# ---------- 4. 差异检验 ----------
diff_test <- function(S, grp, lab) {
  g1 <- names(grp)[grp == "LN"]; g0 <- names(grp)[grp != "LN"]
  out <- do.call(rbind, lapply(rownames(S), function(pw) {
    x <- S[pw, g1]; y <- S[pw, g0]
    w <- suppressWarnings(wilcox.test(x, y))
    data.frame(pathway = pw, mean_LN = mean(x), sd_LN = sd(x),
               mean_ctrl = mean(y), sd_ctrl = sd(y),
               delta = mean(x) - mean(y), p = w$p.value, stringsAsFactors = FALSE)
  }))
  out$FDR <- p.adjust(out$p, method = "BH")
  out$cohort <- lab
  out
}
D_tr  <- diff_test(G_tr,  setNames(grp_tr,  colnames(G_tr)),  "Training")
D_val <- diff_test(G_val, setNames(grp_val, colnames(G_val)), "Validation")
D_all <- rbind(D_tr, D_val)
write.csv(D_all, file.path(base, "rcd_diff_test_both_cohorts.csv"), row.names = FALSE)
cat("=== 训练集 RCD 通路差异 ===\n"); print(D_tr[, c("pathway","delta","p","FDR")], row.names = FALSE)
cat("=== 验证集 RCD 通路差异 ===\n"); print(D_val[, c("pathway","delta","p","FDR")], row.names = FALSE)

# ---------- 5. 训练集：RCD 通路 × 4 关键模块 eigengene 关联 ----------
ME <- read.csv(file.path(base, "wgcna_eigengenes.csv"), check.names = FALSE)
rownames(ME) <- ME$Sample
key_mods <- c("MEturquoise","MEbrown","MEred","MEpink")
cor_df <- expand.grid(pathway = rownames(G_tr), module = key_mods, stringsAsFactors = FALSE)
cor_df$rho <- NA; cor_df$p <- NA
for (i in seq_len(nrow(cor_df))) {
  a <- as.numeric(G_tr[cor_df$pathway[i], rownames(ME)])
  b <- as.numeric(ME[, cor_df$module[i]])
  ct <- suppressWarnings(cor.test(a, b, method = "spearman"))
  cor_df$rho[i] <- ct$estimate; cor_df$p[i] <- ct$p.value
}
cor_df$FDR <- p.adjust(cor_df$p, method = "BH")
write.csv(cor_df, file.path(base, "rcd_module_association.csv"), row.names = FALSE)
cat("=== RCD × 模块 Spearman（FDR<0.05 显著） ===\n")
print(cor_df[cor_df$FDR < 0.05, ], row.names = FALSE)

# ---------- 6. 图：RCD 差异柱状图 ----------
png(file.path(base, "rcd_diff_both_cohorts.png"), width = 1600, height = 1000, res = 150)
par(mar = c(9, 4, 3, 1))
d <- D_all$delta; names(d) <- paste(D_all$pathway, D_all$cohort, sep = " | ")
cols <- ifelse(D_all$FDR < 0.05, "#E64B35", ifelse(D_all$p < 0.1, "#F39B7F", "#BEBEBE"))
barplot(d, las = 2, col = cols, cex.names = 0.7, ylab = "GSVA delta (LN - control)",
        main = "Pan-RCD pathway activity: LN vs control\n(red: FDR<0.05; pink: p<0.1; grey: ns)")
abline(h = 0)
legend("topright", legend = c("FDR<0.05","p<0.1","ns"), fill = c("#E64B35","#F39B7F","#BEBEBE"), cex = 0.8)
dev.off()

# ---------- 7. 图：RCD × 模块关联热图 ----------
mat <- reshape2::acast(cor_df, pathway ~ module, value.var = "rho")
pheatmap(mat, cluster_rows = FALSE, cluster_cols = FALSE,
         color = colorRampPalette(c("#2166AC","white","#B2182B"))(100),
         display_numbers = matrix(sprintf("%.2f", mat), nrow(mat)),
         main = "RCD pathway x WGCNA module (Spearman rho, training cohort)",
         filename = file.path(base, "rcd_module_heatmap.png"), width = 6, height = 5)

cat("\nDONE: 21_rcd_panorama.R 完成\n")
