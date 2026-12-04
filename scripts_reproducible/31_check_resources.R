# 31_check_resources.R — 检查 DoRothEA regulon 与 bulk aREA 结果结构
setwd("C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59")

# 1. DoRothEA regulon
e <- new.env()
load("dorothea_hs.rda", envir = e)
cat("=== dorothea_hs.rda objects ===\n")
print(ls(e))
for (obj in ls(e)) {
  x <- get(obj, envir = e)
  cat("\n---", obj, "--- class:", paste(class(x), collapse=","), "\n")
  if (is.data.frame(x)) {
    cat("dim:", paste(dim(x), collapse=" x "), "\n")
    print(head(x, 3))
    cat("cols:", paste(colnames(x), collapse=", "), "\n")
    if ("confidence" %in% colnames(x)) {
      cat("\nconfidence levels:\n"); print(table(x$confidence))
      cat("TFs total:", length(unique(x$tf)), "\n")
      cat("TFs A-level:", length(unique(x$tf[x$confidence == "A"])), "\n")
      cat("TFs AB-level:", length(unique(x$tf[x$confidence %in% c("A","B")])), "\n")
      cat("TFs ABC-level:", length(unique(x$tf[x$confidence %in% c("A","B","C")])), "\n")
    }
  }
}

# 2. bulk aREA results
cat("\n\n=== tf_regulon_stats.csv ===\n")
tf_stats <- read.csv("tf_regulon_stats.csv")
cat("dim:", paste(dim(tf_stats), collapse=" x "), "\n")
cat("cols:", paste(colnames(tf_stats), collapse=", "), "\n")
print(head(tf_stats, 5))
cat("\nRows:", nrow(tf_stats), " TFs:", length(unique(tf_stats$tf)), "\n")
if ("pval" %in% colnames(tf_stats)) {
  sig <- subset(tf_stats, pval < 0.05)
  cat("Significant (p<0.05) rows:", nrow(sig), " TFs:", length(unique(sig$tf)), "\n")
  if ("NES" %in% colnames(sig)) {
    up <- unique(sig$tf[sig$NES > 0]); dn <- unique(sig$tf[sig$NES < 0])
    cat("Up TFs:", length(up), " Down TFs:", length(dn), "\n")
    cat("Top 15 up:", paste(head(sort(unique(sig$NES), decreasing=TRUE), 15), "\n"))
  }
}
