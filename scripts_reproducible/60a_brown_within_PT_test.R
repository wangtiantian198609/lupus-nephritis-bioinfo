## =====================================================================
## 60a_brown_within_PT_test.R
## 判定性检验：brown 是"小管细胞的疾病程序"还是"小管组织的构成假象"？
##   策略：把分析限制在 Tubular_Epi 细胞内部，比较 LN vs 非 LN 的 brown 得分
##   若组内无差异 -> bulk 信号 = 组织构成（tubular mass）代理 -> 独立价值崩塌
## =====================================================================
suppressMessages({ library(Seurat); library(dplyr) })

base <- "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"
seu <- readRDS(file.path(base, "AMP_SLE_21cluster_with_scores.rds"))
cat("dim:", nrow(seu), "genes x", ncol(seu), "cells\n\n")

md <- seu@meta.data
cat("===== meta.data 列 =====\n")
print(colnames(md))

cat("\n===== 低基数分类列的取值 =====\n")
for (cn in colnames(md)) {
  v <- md[[cn]]
  if (is.factor(v) || is.character(v) || is.logical(v)) {
    u <- unique(as.character(v))
    if (length(u) <= 25) cat(sprintf("  [%s] n_lvl=%d : %s\n", cn, length(u), paste(u, collapse=" | ")))
  }
}

cat("\n===== 得分列是否存在 =====\n")
sc <- grep("^(Module_brown|Module_turquoise|Signature_268)$", colnames(md), value = TRUE)
print(sc)

if (length(sc) == 0) {
  cat("\n未找到已重命名得分列，列出所有含 Module/Signature/AMP 的列：\n")
  print(grep("Module|Signature|AMP", colnames(md), value = TRUE))
}
cat("\n===== 完成 =====\n")
