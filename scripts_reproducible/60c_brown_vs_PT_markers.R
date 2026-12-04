## =====================================================================
## 60c_brown_vs_PT_markers.R  （修正版：正确读取基因表达）
## 在 PT 细胞内部：brown 是"分化程度轴"还是"损伤/去分化轴"？
## =====================================================================
suppressMessages({ library(Seurat); library(dplyr); library(tidyr) })

base <- "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"
seu <- readRDS(file.path(base, "AMP_SLE_21cluster_with_scores.rds"))
DefaultAssay(seu) <- "RNA"
pt <- subset(seu, subset = cell_type_fine == "Tubular_Epi")
cat("PT cells =", ncol(pt), " ; 全部基因 =", nrow(pt), "\n\n")

markers <- c("GPX3","GATM","ASS1","AK4","PDZK1IP1","GLYAT","SLC34A1","LRP2","CUBN","ALDOB",
             "UMOD","FBP1","PDK4","PC","OGDHL","HPD","PRODH2","CDH16","FXYD2",
             "VCAM1","HAVCR1","LCN2","SPP1","CD44","NGFR","KRT7","SOX9","FN1")
present <- intersect(markers, rownames(pt))
absent  <- setdiff(markers, rownames(pt))
cat("在对象中:", paste(present, collapse=", "), "\n")
cat("不在对象中:", paste(absent, collapse=", "), "\n\n")

meta_cols <- c("Module_brown","Module_turquoise","Signature_268","Signature_DN",
               "nFeature_RNA","percent.mt","orig.ident")
df <- FetchData(pt, vars = c(meta_cols, present))

cat("===== brown 与各标记基因的 Spearman 相关（PT 细胞内，n =", nrow(df), "）=====\n")
res <- data.frame()
for (v in present) {
  x <- df[[v]]; y <- df$Module_brown
  ok <- is.finite(x) & is.finite(y)
  frac_expr <- mean(x[ok] > 0)
  if (sum(ok) < 30 || frac_expr < 0.10) {
    res <- rbind(res, data.frame(gene = v, pct_expr = round(frac_expr*100,1),
                                 rho = NA, p = NA, note = "表达率过低"))
    next
  }
  ct <- suppressWarnings(cor.test(y[ok], x[ok], method = "spearman"))
  res <- rbind(res, data.frame(gene = v, pct_expr = round(frac_expr*100,1),
                               rho = round(unname(ct$estimate), 3), p = signif(ct$p.value,3), note = ""))
}
res <- res[order(-abs(ifelse(is.na(res$rho), 0, res$rho))), ]
print(res, row.names = FALSE)

cat("\n===== brown 基因本身在 PT 细胞内的表达率（自检：brown 是否真的在这些细胞里表达）=====\n")
brown_genes <- read.csv(file.path(base, "wgcna_module_kME.csv"))
bg <- as.character(brown_genes$Gene_Symbol[brown_genes$Module == "brown"])
bg_in <- intersect(bg, rownames(pt))
cat("brown 模块基因:", length(bg), "-> 对象中:", length(bg_in),
    sprintf("(%.1f%%)\n", length(bg_in)/length(bg)*100))
ex <- FetchData(pt, vars = bg_in[1:min(40, length(bg_in))])
pct <- round(colMeans(ex > 0)*100, 1)
cat("\n前 40 个 brown 基因在 PT 细胞中的表达率(%):\n")
print(sort(pct, decreasing = TRUE))

cat("\n===== 对照：brown 基因在非上皮细胞中的表达率 =====\n")
immune <- subset(seu, subset = cell_type_fine != "Tubular_Epi")
ex2 <- FetchData(immune, vars = bg_in[1:min(40, length(bg_in))])
pct2 <- round(colMeans(ex2 > 0)*100, 1)
cm <- data.frame(gene = names(pct), PT_pct = as.numeric(pct),
                 immune_pct = as.numeric(pct2[names(pct)]))
cm$delta <- cm$PT_pct - cm$immune_pct
print(head(cm[order(-cm$delta), ], 20), row.names = FALSE)

cat("\n===== 完成 =====\n")
