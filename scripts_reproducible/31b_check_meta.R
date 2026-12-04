# 快速检查 Seurat 对象 metadata
suppressPackageStartupMessages(library(Seurat))
obj <- readRDS("F:/2026.8.16起博士课题返工/AMP_SLE_seurat_with_scores.rds")
cat("dim:", paste(dim(obj), collapse=" x "), "\n")
cat("meta cols:", paste(colnames(obj@meta.data), collapse=", "), "\n")
for (col in colnames(obj@meta.data)) {
  vals <- unique(obj@meta.data[[col]])
  if (length(vals) <= 30) {
    cat("\n[", col, "] ", length(vals), " levels:\n", paste(head(vals, 25), collapse=", "), "\n")
  } else {
    cat("\n[", col, "] ", length(vals), " unique values (numeric?)\n")
  }
}
