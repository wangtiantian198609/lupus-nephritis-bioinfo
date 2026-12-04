# ============================================================
# 20_immune_infiltration.R
# 双队列免疫浸润反卷积（ssGSEA，签名为 MSigDB C8 细胞类型基因集）
# 训练集 55 例（GPL14663 肾小球）+ 验证集 GSE112943 21 例（GPL10558 全肾）
# 输出：ssGSEA 分数矩阵、LN vs 对照差异检验、免疫景观热图、双队列对比
# ============================================================
suppressMessages({
  library(msigdbr)
  library(GSVA)
  library(pheatmap)
})
set.seed(42)

base <- "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"

# ---------- 1. 读表达矩阵 ----------
tr <- read.csv(file.path(base, "train55_combat.csv"), check.names = FALSE,
               stringsAsFactors = FALSE)
rownames(tr) <- tr$Gene_Symbol
Xtr <- as.matrix(tr[, -(1:2)])                     # 基因 × 55 样本
Xtr <- Xtr[!is.na(rownames(Xtr)) & rownames(Xtr) != "", , drop = FALSE]

val <- read.csv(file.path(base, "geo_search/GSE112943_kidney21_gene_matrix.csv"),
                check.names = FALSE, stringsAsFactors = FALSE,
                fileEncoding = "UTF-8-BOM")
rownames(val) <- val$gene
Xval <- as.matrix(val[, -1])                      # 基因 × 21 样本

cat("训练集:", nrow(Xtr), "基因 x", ncol(Xtr), "样本\n")
cat("验证集:", nrow(Xval), "基因 x", ncol(Xval), "样本\n")

# ---------- 2. 分组 ----------
grp_tr <- ifelse(grepl("_LN_", colnames(Xtr)), "LN", "Normal")
grp_val <- ifelse(startsWith(colnames(Xval), "LN"), "LN", "Control")
cat("训练集分组:", table(grp_tr), "\n")
cat("验证集分组:", table(grp_val), "\n")

# ---------- 3. MSigDB C8 细胞类型签名单 ----------
sel_map <- c(
  "B cells"                     = "HAY_BONE_MARROW_FOLLICULAR_B_CELL",
  "Plasma cells"                = "HAY_BONE_MARROW_PLASMA_CELL",
  "CD8 T cells"                 = "HAY_BONE_MARROW_CD8_T_CELL",
  "Naive T cells"               = "HAY_BONE_MARROW_NAIVE_T_CELL",
  "NK cells"                    = "HAY_BONE_MARROW_NK_CELLS",
  "Monocytes"                   = "HAY_BONE_MARROW_MONOCYTE",
  "Dendritic cells"             = "HAY_BONE_MARROW_DENDRITIC_CELL",
  "Eosinophils"                 = "HAY_BONE_MARROW_EOSINOPHIL",
  "Neutrophils"                 = "HAY_BONE_MARROW_NEUTROPHIL",
  "Treg cells"                  = "HE_LIM_SUN_FETAL_LUNG_C4_TREG_CELL",
  "Th17 cells"                  = "HE_LIM_SUN_FETAL_LUNG_C4_TH17_CELL",
  "CD4 T cells"                 = "TRAVAGLINI_LUNG_CD4_MEMORY_EFFECTOR_T_CELL",
  "CD8 memory/effector T cells" = "TRAVAGLINI_LUNG_CD8_MEMORY_EFFECTOR_T_CELL",
  "Macrophages"                 = "TRAVAGLINI_LUNG_MACROPHAGE_CELL",
  "Classical monocytes"         = "TRAVAGLINI_LUNG_CLASSICAL_MONOCYTE_CELL",
  "Non-classical monocytes"     = "TRAVAGLINI_LUNG_NONCLASSICAL_MONOCYTE_CELL",
  "Myeloid DC type 1"           = "TRAVAGLINI_LUNG_MYELOID_DENDRITIC_TYPE_1_CELL",
  "Plasmacytoid DC"             = "TRAVAGLINI_LUNG_PLASMACYTOID_DENDRITIC_CELL",
  "NKT cells"                   = "TRAVAGLINI_LUNG_NATURAL_KILLER_T_CELL",
  "Mast cells"                  = "JONES_OVARY_MAST_CELL",
  "Kidney-resident macrophages" = "LAKE_ADULT_KIDNEY_C30_IMMUNE_CELLS_MACROPHAGES"
)

c8 <- msigdbr(species = "Homo sapiens", collection = "C8")
gsets <- list()
for (nm in names(sel_map)) {
  g <- unique(c8$gene_symbol[c8$gs_name == sel_map[[nm]]])
  g <- g[g %in% rownames(Xtr) | g %in% rownames(Xval)]
  gsets[[nm]] <- g
}
n_genes <- sapply(gsets, length)
cat("签名单基因数:\n"); print(n_genes)

# ---------- 4. ssGSEA 打分 ----------
# GSVA 新版 API；若旧版则回退
run_ssgsea <- function(X, gs) {
  if ("ssgseaParam" %in% ls("package:GSVA")) {
    res <- gsva(ssgseaParam(X, gs), verbose = FALSE)
  } else {
    res <- gsva(X, gs, method = "ssgsea", verbose = FALSE)
  }
  res
}
S_tr  <- run_ssgsea(Xtr,  gsets)
S_val <- run_ssgsea(Xval, gsets)
cat("ssGSEA 训练集分数矩阵:", dim(S_tr), " 验证集:", dim(S_val), "\n")

write.csv(S_tr,  file.path(base, "immune_scores_train55.csv"))
write.csv(S_val, file.path(base, "immune_scores_val21.csv"))

# ---------- 5. 差异检验（Wilcoxon + BH） ----------
diff_test <- function(S, grp, lab) {
  g1 <- names(grp)[grp == "LN"]; g0 <- names(grp)[grp != "LN"]
  out <- do.call(rbind, lapply(rownames(S), function(ct) {
    x <- S[ct, g1]; y <- S[ct, g0]
    w <- suppressWarnings(wilcox.test(x, y))
    data.frame(celltype = ct, mean_LN = mean(x), sd_LN = sd(x),
               mean_ctrl = mean(y), sd_ctrl = sd(y),
               delta = mean(x) - mean(y),
               p = w$p.value, stringsAsFactors = FALSE)
  }))
  out$FDR <- p.adjust(out$p, method = "BH")
  out$direction <- ifelse(out$delta > 0, "up_in_LN", "down_in_LN")
  out$cohort <- lab
  out
}
D_tr  <- diff_test(S_tr,  setNames(grp_tr,  colnames(S_tr)),  "Training (glomerulus)")
D_val <- diff_test(S_val, setNames(grp_val, colnames(S_val)), "Validation (whole kidney)")
D_all <- rbind(D_tr, D_val)
write.csv(D_all, file.path(base, "immune_diff_test_both_cohorts.csv"), row.names = FALSE)

cat("=== 训练集显著（FDR<0.05）免疫细胞 ===\n")
print(D_tr[D_tr$FDR < 0.05, c("celltype","delta","p","FDR","direction")])
cat("=== 验证集显著（p<0.1，小样本提示性）免疫细胞 ===\n")
print(D_val[D_val$p < 0.1, c("celltype","delta","p","FDR","direction")])

# ---------- 6. 双队列方向一致性 ----------
sig_tr <- D_tr[D_tr$FDR < 0.05, c("celltype","direction")]
cat("\n双队列方向一致性: 训练集显著细胞类型中，验证集同向比例 =",
    mean(sig_tr$direction == D_val$direction[match(sig_tr$celltype, D_val$celltype)]), "\n")

# ---------- 7. 热图 ----------
ann_tr <- data.frame(Group = factor(grp_tr, levels = c("Normal","LN")),
                     row.names = colnames(Xtr))
ann_cols_tr <- list(Group = c(Normal = "#4DBBD5", LN = "#E64B35"))
pheatmap(S_tr, scale = "row", cluster_cols = TRUE, cluster_rows = TRUE,
         annotation_col = ann_tr, annotation_colors = ann_cols_tr,
         color = colorRampPalette(c("#2166AC","white","#B2182B"))(100),
         main = "Immune infiltration - Training cohort (glomerulus)",
         filename = file.path(base, "immune_heatmap_train55.png"),
         width = 10, height = 7)

ann_val <- data.frame(Group = factor(grp_val, levels = c("Control","LN")),
                      row.names = colnames(Xval))
ann_cols_val <- list(Group = c(Control = "#4DBBD5", LN = "#E64B35"))
pheatmap(S_val, scale = "row", cluster_cols = TRUE, cluster_rows = TRUE,
         annotation_col = ann_val, annotation_colors = ann_cols_val,
         color = colorRampPalette(c("#2166AC","white","#B2182B"))(100),
         main = "Immune infiltration - Validation cohort (whole kidney)",
         filename = file.path(base, "immune_heatmap_val21.png"),
         width = 8, height = 7)

# ---------- 8. 双队列差异对比柱状图 ----------
png(file.path(base, "immune_diff_both_cohorts.png"), width = 2200, height = 1100, res = 150)
par(mar = c(10, 4, 3, 1))
d <- D_all$delta
names(d) <- paste(D_all$celltype, D_all$cohort, sep = " | ")
cols <- ifelse(D_all$FDR < 0.05, "#E64B35",
        ifelse(D_all$p < 0.1, "#F39B7F", "#BEBEBE"))
barplot(d, las = 2, col = cols, cex.names = 0.55,
        ylab = "Delta ssGSEA score (LN - control)",
        main = "Immune cell infiltration: LN vs control, both cohorts\n(red: FDR<0.05; pink: p<0.1; grey: ns)")
abline(h = 0)
legend("topright", legend = c("FDR<0.05","p<0.1","ns"), fill = c("#E64B35","#F39B7F","#BEBEBE"), cex = 0.8)
dev.off()

cat("\nDONE: 20_immune_infiltration.R 完成\n")
