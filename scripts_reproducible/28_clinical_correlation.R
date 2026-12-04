## ============================================================================
## 脚本 28: 临床相关分析 —— ISN/RPS 病理分级 × 分子特征
## NephroSeq 临床关联: Berthier 2012 病理分型 / eGFR 对接
## ============================================================================
## 输入:
##   - clinical_GSE127797_ISN_RPS.csv (ISN/RPS class per sample)
##   - GSE127797_GPL24299_41LNglom_expr.csv (expression matrix, 41 LN glomerular)
##   - cand268.csv (268 signature genes)
##   - wgcna_module_kME.csv (module assignments)
##   - 分子分型_样本亚型分配.csv (CCP subtypes for training set)
##   - train55_combat.csv (training set for centroid calculation)
##
## 输出:
##   - clinical_ISN_RPS_correlation_results.csv (all statistical tests)
##   - clinical_ISN_RPS_boxplots.png (key genes by class)
##   - clinical_ISN_RPS_heatmap.png (molecular features × ISN/RPS)
##   - clinical_ISN_RPS_summary.txt (text summary)
## ============================================================================

## ---- 0. Setup ----
rm(list = ls())
setwd("C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59")

# Read clinical data
clin <- read.csv("clinical_GSE127797_ISN_RPS.csv", stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
cat("Clinical samples:", nrow(clin), "\n")

# Parse ISN/RPS class into numeric and grouped variables
parse_isn <- function(cls) {
  # Map: 2->2, 3->3, 3+5->3.5, 4->4, 4+5->4.5, 5->5, NA->NA
  num <- rep(NA_real_, length(cls))
  num[cls == "2"] <- 2
  num[cls == "3"] <- 3
  num[cls == "3+5"] <- 3.5
  num[cls == "4"] <- 4
  num[cls == "4+5"] <- 4.5
  num[cls == "5"] <- 5
  return(num)
}

clin$ISN_numeric <- parse_isn(clin$ISN_RPS_class)
clin$ISN_group <- ifelse(grepl("^[345]", clin$ISN_RPS_class), "Proliferative",
                         ifelse(clin$ISN_RPS_class == "5", "Non-proliferative", NA))
clin$ISN_group <- ifelse(grepl("[345]", clin$ISN_RPS_class) & clin$ISN_RPS_class != "5",
                         "Proliferative", ifelse(clin$ISN_RPS_class == "5", "Non-proliferative", NA))
# Simplify: any class containing 3 or 4 = proliferative; pure 5 = non-proliferative
clin$ISN_group <- ifelse(grepl("[34]", clin$ISN_RPS_class), "Proliferative",
                         ifelse(clin$ISN_RPS_class == "5", "Non-prolif", NA))
# Class IV vs rest
clin$ISN_IV <- ifelse(grepl("^4", clin$ISN_RPS_class), "Class_IV", "Other")

cat("\nISN/RPS class distribution:\n")
print(table(clin$ISN_RPS_class, useNA = "ifany"))
cat("\nISN group distribution:\n")
print(table(clin$ISN_group, useNA = "ifany"))
cat("\nISN IV vs rest:\n")
print(table(clin$ISN_IV, useNA = "ifany"))

## ---- 1. Read expression matrix ----
expr_raw <- read.csv("GSE127797_GPL24299_41LNglom_expr.csv", stringsAsFactors = FALSE,
                     fileEncoding = "UTF-8-BOM", check.names = FALSE)
cat("\nExpression matrix:", nrow(expr_raw), "genes x", ncol(expr_raw)-3, "samples\n")

# Extract GSM IDs from column names
col_names <- colnames(expr_raw)
gsm_cols <- grep("GSM", col_names)
expr_gsms <- gsub(".*\\((GSM\\d+)\\).*", "\\1", col_names[gsm_cols])
cat("GSM IDs found:", length(expr_gsms), "\n")

# Build expression matrix (genes x samples)
gene_symbols <- expr_raw$Gene_Symbol
expr_mat <- as.matrix(expr_raw[, gsm_cols])
rownames(expr_mat) <- gene_symbols
colnames(expr_mat) <- expr_gsms
mode(expr_mat) <- "numeric"

# Remove duplicate gene symbols (keep max variance)
if (any(duplicated(gene_symbols))) {
  gene_vars <- apply(expr_mat, 1, var, na.rm = TRUE)
  expr_mat <- expr_mat[order(-gene_vars), ]
  expr_mat <- expr_mat[!duplicated(rownames(expr_mat)), ]
}
cat("Unique genes after dedup:", nrow(expr_mat), "\n")

## ---- 2. Read 268 signature and 5-gene signature ----
cand <- read.csv("cand268.csv", stringsAsFactors = FALSE)
cat("\n268 signature genes:", nrow(cand), "\n")
up_genes <- cand$gene[cand$logFC > 0]
down_genes <- cand$gene[cand$logFC < 0]
cat("  Up:", length(up_genes), " Down:", length(down_genes), "\n")

sig5 <- c("IFI44", "ISG20", "GATA3", "PARP12", "TGFBI")
hub5 <- c("PTPRC", "TYROBP", "TLR2", "CSF1R", "CXCL10")

## ---- 3. Calculate molecular features ----
# Match clinical samples to expression columns
common_samples <- intersect(clin$GSM_ID, colnames(expr_mat))
cat("\nCommon samples (clinical + expression):", length(common_samples), "\n")

# Reorder
clin_matched <- clin[match(common_samples, clin$GSM_ID), ]
expr_matched <- expr_mat[, common_samples]

# 3a. 268-gene signature score (rank-based, same as validation)
calc_sig_score <- function(mat, genes_up, genes_down) {
  # Rank genes within each sample (column)
  ranks <- apply(mat, 2, rank)
  up_present <- intersect(rownames(ranks), genes_up)
  down_present <- intersect(rownames(ranks), genes_down)
  up_score <- colMeans(ranks[up_present, , drop = FALSE])
  if (length(down_present) > 0) {
    down_score <- colMeans(ranks[down_present, , drop = FALSE])
    score <- up_score - down_score
  } else {
    score <- up_score
  }
  return(score)
}

sig268_score <- calc_sig_score(expr_matched, up_genes, down_genes)
cat("268 signature score calculated for", length(sig268_score), "samples\n")

# 3b. 5-gene signature score (rank-based)
sig5_present <- intersect(sig5, rownames(expr_matched))
cat("5-gene signature present:", length(sig5_present), "/", length(sig5), "\n")
sig5_score <- calc_sig_score(expr_matched, sig5, character(0))

# 3c. Individual Hub gene expression
hub_expr <- t(expr_matched[intersect(hub5, rownames(expr_matched)), ])
cat("Hub genes present:", length(intersect(hub5, rownames(expr_matched))), "/", length(hub5), "\n")

# 3d. Individual signature gene expression
sig5_expr <- t(expr_matched[intersect(sig5, rownames(expr_matched)), ])

# 3e. Module eigengenes (calculate using existing module assignments)
mod_kme <- read.csv("wgcna_module_kME.csv", stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
cat("\nModule assignments:", nrow(mod_kme), "genes\n")
modules <- unique(mod_kme$Module)
cat("Modules:", paste(modules, collapse = ", "), "\n")

# Calculate eigengene for each module using GSE127797 data
calc_eigengene <- function(mat, gene_set) {
  present <- intersect(gene_set, rownames(mat))
  if (length(present) < 3) return(rep(NA, ncol(mat)))
  sub <- t(mat[present, ])
  # Remove zero-variance genes to prevent prcomp NaN with scale.=TRUE
  gene_sds <- apply(sub, 2, sd, na.rm = TRUE)
  sub <- sub[, gene_sds > 0, drop = FALSE]
  if (ncol(sub) < 3) return(rep(NA, ncol(mat)))
  pc <- prcomp(sub, scale. = TRUE, center = TRUE)
  return(pc$x[, 1])
}

module_eigengenes <- data.frame(row.names = colnames(expr_matched))
for (mod in modules) {
  mod_genes <- mod_kme$Gene_Symbol[mod_kme$Module == mod]
  eg <- calc_eigengene(expr_matched, mod_genes)
  module_eigengenes[[paste0("ME_", mod)]] <- eg
}
cat("Module eigengenes calculated for", length(modules), "modules\n")

## ---- 4. Assemble feature matrix ----
features <- data.frame(
  row.names = common_samples,
  ISN_class = clin_matched$ISN_RPS_class,
  ISN_numeric = clin_matched$ISN_numeric,
  ISN_group = clin_matched$ISN_group,
  ISN_IV = clin_matched$ISN_IV,
  Subclass = clin_matched$Subclass,
  sig268 = sig268_score[common_samples],
  sig5 = sig5_score[common_samples]
)
# Add Hub gene expression
for (g in hub5) {
  if (g %in% colnames(hub_expr)) {
    features[[g]] <- hub_expr[, g]
  }
}
# Add signature gene expression
for (g in sig5) {
  if (g %in% colnames(sig5_expr)) {
    features[[g]] <- sig5_expr[, g]
  }
}
# Add module eigengenes (positional assignment — data.frame strips names,
# so [common_samples] indexing would return all NA)
for (col in colnames(module_eigengenes)) {
  features[[col]] <- module_eigengenes[[col]]
}

cat("\nFeature matrix:", nrow(features), "samples x", ncol(features), "features\n")

## ---- 5. Statistical tests ----
results <- data.frame(
  feature = character(),
  test = character(),
  statistic = numeric(),
  p_value = numeric(),
  direction = character(),
  stringsAsFactors = FALSE
)

# Define feature columns (exclude metadata)
feat_cols <- setdiff(colnames(features), c("ISN_class", "ISN_numeric", "ISN_group", "ISN_IV", "Subclass"))

# 5a. Kruskal-Wallis: ISN/RPS class (as factor) × features
cat("\n=== Kruskal-Wallis: ISN/RPS class × features ===\n")
for (feat in feat_cols) {
  vals <- features[[feat]]
  cls <- features$ISN_class
  valid <- !is.na(vals) & !is.na(cls) & cls != "NA"
  if (sum(valid) < 5) next
  cls_factor <- factor(cls[valid])
  if (nlevels(droplevels(cls_factor)) < 2) next
  kw <- kruskal.test(vals[valid] ~ cls_factor)
  results <- rbind(results, data.frame(
    feature = feat, test = "KW_ISN_class",
    statistic = kw$statistic, p_value = kw$p.value,
    direction = ""
  ))
  cat(sprintf("  %s: chi2=%.2f, p=%.4f\n", feat, kw$statistic, kw$p.value))
}

# 5b. Spearman: ISN_numeric × features
cat("\n=== Spearman: ISN numeric × features ===\n")
for (feat in feat_cols) {
  vals <- features[[feat]]
  num <- features$ISN_numeric
  valid <- !is.na(vals) & !is.na(num)
  if (sum(valid) < 5) next
  sp <- cor.test(vals[valid], num[valid], method = "spearman", exact = FALSE)
  results <- rbind(results, data.frame(
    feature = feat, test = "Spearman_ISN_numeric",
    statistic = sp$estimate, p_value = sp$p.value,
    direction = ifelse(sp$estimate > 0, "positive", "negative")
  ))
  cat(sprintf("  %s: rho=%.3f, p=%.4f\n", feat, sp$estimate, sp$p.value))
}

# 5c. Wilcoxon: Proliferative vs Non-proliferative
cat("\n=== Wilcoxon: Proliferative vs Non-prolif ===\n")
for (feat in feat_cols) {
  vals <- features[[feat]]
  grp <- features$ISN_group
  valid <- !is.na(vals) & !is.na(grp) & grp != "NA"
  if (sum(valid) < 5) next
  grp_valid <- droplevels(factor(grp[valid]))
  if (nlevels(grp_valid) < 2) next
  if (sum(grp_valid == "Proliferative") < 3 || sum(grp_valid == "Non-prolif") < 3) next
  wcx <- wilcox.test(vals[valid] ~ grp_valid)
  results <- rbind(results, data.frame(
    feature = feat, test = "Wilcox_Prolif_vs_NonProlif",
    statistic = wcx$statistic, p_value = wcx$p.value,
    direction = ifelse(mean(vals[valid & grp == "Proliferative"], na.rm = TRUE) >
                        mean(vals[valid & grp == "Non-prolif"], na.rm = TRUE),
                       "higher_in_prolif", "lower_in_prolif")
  ))
  cat(sprintf("  %s: W=%.1f, p=%.4f (%s)\n", feat, wcx$statistic, wcx$p.value,
              ifelse(mean(vals[valid & grp == "Proliferative"], na.rm = TRUE) >
                      mean(vals[valid & grp == "Non-prolif"], na.rm = TRUE),
                      "higher_in_prolif", "lower_in_prolif")))
}

# 5d. Spearman: Subclass (numeric) × features
cat("\n=== Spearman: Subclass × features ===\n")
subclass_num <- as.numeric(features$Subclass)
for (feat in feat_cols) {
  vals <- features[[feat]]
  valid <- !is.na(vals) & !is.na(subclass_num)
  if (sum(valid) < 5) next
  sp <- cor.test(vals[valid], subclass_num[valid], method = "spearman", exact = FALSE)
  results <- rbind(results, data.frame(
    feature = feat, test = "Spearman_Subclass",
    statistic = sp$estimate, p_value = sp$p.value,
    direction = ifelse(sp$estimate > 0, "positive", "negative")
  ))
  cat(sprintf("  %s: rho=%.3f, p=%.4f\n", feat, sp$estimate, sp$p.value))
}

# BH correction across all tests within each test type
results$FDR <- NA
for (t in unique(results$test)) {
  idx <- results$test == t
  results$FDR[idx] <- p.adjust(results$p_value[idx], method = "BH")
}

# Write results
write.csv(results, "clinical_correlation_results.csv", row.names = FALSE)
cat("\nResults written to clinical_correlation_results.csv\n")

## ---- 6. CCP Subtype assignment for GSE127797 ----
cat("\n=== CCP Subtype assignment ===\n")
# Read training set CCP assignments
ccp_file <- "分子分型_样本亚型分配.csv"
if (file.exists(ccp_file)) {
  # cp to ASCII name first
  file.copy(ccp_file, "ccp_subtype_assignments.csv", overwrite = TRUE)
  ccp_train <- read.csv("ccp_subtype_assignments.csv", stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
  cat("Training set CCP assignments:", nrow(ccp_train), "samples\n")
  
  # Read training set expression
  train_expr <- read.csv("train55_combat.csv", stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM", check.names = FALSE)
  train_genes <- train_expr$Gene_Symbol
  # Skip Gene_Name column (column 2), keep gene symbol + sample columns
  train_mat <- as.matrix(train_expr[, -(1:2)])
  rownames(train_mat) <- train_genes
  mode(train_mat) <- "numeric"
  
  # Get LN samples from training set (first 32 columns are LN glomerular)
  ln_samples <- colnames(train_mat)[1:32]
  cat("Training LN samples:", length(ln_samples), "\n")
  
  # Calculate centroid per subtype (using 268 genes, sample-internal rank)
  common_genes <- intersect(rownames(expr_matched), rownames(train_mat))
  common_sig <- intersect(common_genes, cand$gene)
  cat("Common signature genes:", length(common_sig), "\n")
  
  # Sample-internal rank for training set
  train_ranks <- apply(train_mat[common_sig, ln_samples], 2, rank)
  # Sample-internal rank for GSE127797
  gse_ranks <- apply(expr_matched[common_sig, ], 2, rank)
  
  # Get subtype labels - CCP file has "Sample" and "Cluster" columns
  # Sample names match train_mat column names directly (e.g., "Glom_LN_401")
  train_sub <- setNames(ccp_train$Cluster, ccp_train$Sample)
  train_sub <- train_sub[ln_samples]  # Reorder to match train_mat
  train_sub <- train_sub[!is.na(train_sub)]
  cat("Training subtypes:", paste(names(table(train_sub)), table(train_sub), sep = "=", collapse = ", "), "\n")
  
  # Calculate centroid per subtype
  subtypes <- sort(unique(train_sub))
  centroids <- sapply(subtypes, function(st) {
    st_samples <- names(train_sub)[train_sub == st]
    st_present <- intersect(st_samples, colnames(train_ranks))
    if (length(st_present) < 1) return(rep(NA, nrow(train_ranks)))
    rowMeans(train_ranks[, st_present, drop = FALSE])
  })
  if (!is.matrix(centroids)) centroids <- as.matrix(centroids)
  colnames(centroids) <- paste0("C", subtypes)
  
  # Assign GSE127797 samples to subtypes (Spearman correlation with centroids)
  gse_subtype_cor <- cor(gse_ranks, centroids, method = "spearman", use = "pairwise.complete.obs")
  gse_subtype <- colnames(centroids)[apply(gse_subtype_cor, 1, which.max)]
  names(gse_subtype) <- colnames(gse_ranks)
  cat("GSE127797 subtype assignments:", paste(names(table(gse_subtype)), table(gse_subtype), sep = "=", collapse = ", "), "\n")
  
  # Add to features
  features$CCP_subtype <- gse_subtype[rownames(features)]
  
  # Fisher test: CCP subtype × ISN/RPS group
  ct <- table(features$CCP_subtype, features$ISN_group)
  cat("\nCCP subtype x ISN group cross-table:\n")
  print(ct)
  if (nrow(ct) > 1 && ncol(ct) > 1) {
    ft <- fisher.test(ct, simulate.p.value = TRUE, B = 10000)
    cat("Fisher exact test: p =", ft$p.value, "\n")
  }
  
  # CCP subtype × ISN_numeric
  cat("\nCCP subtype x ISN_numeric (Kruskal-Wallis):\n")
  if (length(unique(features$CCP_subtype)) > 1) {
    kw_ccp <- kruskal.test(features$ISN_numeric ~ as.factor(features$CCP_subtype))
    cat("  KW p =", kw_ccp$p.value, "\n")
  }
} else {
  cat("CCP assignment file not found - skipping subtype analysis\n")
}

## ---- 7. Visualization ----
# 7a. Box plots for key genes by ISN/RPS class
png("clinical_ISN_RPS_boxplots.png", width = 4000, height = 3000, res = 300)
par(mfrow = c(3, 4), mar = c(5, 4, 3, 1), cex.main = 1.2, cex.lab = 1.1, cex.axis = 0.9)

key_genes <- c(sig5, hub5)
for (g in key_genes) {
  if (!g %in% colnames(features)) next
  vals <- features[[g]]
  cls <- factor(features$ISN_class, levels = c("2", "3", "3+5", "4", "4+5", "5"))
  valid <- !is.na(vals)
  boxplot(vals[valid] ~ cls[valid], col = c("#88CCEE", "#117733", "#44AA99", "#DDCC77", "#CC6677", "#AA4499"),
          main = g, xlab = "ISN/RPS Class", ylab = "Expression (log2)", pch = 16, cex = 0.8)
  # Add individual points
  for (i in seq_along(levels(cls))) {
    lv <- levels(cls)[i]
    pts <- vals[valid & cls == lv]
    if (length(pts) > 0) {
      points(jitter(rep(i, length(pts)), amount = 0.15), pts, pch = 16, cex = 0.6, col = "darkgray")
    }
  }
}
# Add signature scores
for (sc in c("sig268", "sig5")) {
  if (!sc %in% colnames(features)) next
  vals <- features[[sc]]
  cls <- factor(features$ISN_class, levels = c("2", "3", "3+5", "4", "4+5", "5"))
  valid <- !is.na(vals)
  boxplot(vals[valid] ~ cls[valid], col = c("#88CCEE", "#117733", "#44AA99", "#DDCC77", "#CC6677", "#AA4499"),
          main = paste0(sc, " score"), xlab = "ISN/RPS Class", ylab = "Score", pch = 16, cex = 0.8)
}
dev.off()
cat("Box plots saved\n")

# 7b. Heatmap: molecular features × samples ordered by ISN/RPS class
library(pheatmap)
heat_feats <- features[, c("sig268", "sig5", sig5, hub5, grep("ME_", colnames(features), value = TRUE))]
heat_feats <- heat_feats[, !apply(heat_feats, 2, function(x) all(is.na(x)))]

# Z-score each feature
heat_z <- t(scale(t(heat_feats)))

# Order samples by ISN/RPS class
ord <- order(features$ISN_numeric)
heat_z <- heat_z[ord, , drop = FALSE]

# Annotation
ann_col <- data.frame(ISN_class = features$ISN_class[ord], ISN_group = features$ISN_group[ord])
ann_colors <- list(
  ISN_class = c("2" = "#88CCEE", "3" = "#117733", "3+5" = "#44AA99",
                "4" = "#DDCC77", "4+5" = "#CC6677", "5" = "#AA4499", "NA" = "gray"),
  ISN_group = c("Proliferative" = "#CC6677", "Non-prolif" = "#88CCEE", "NA" = "gray")
)

png("clinical_ISN_RPS_heatmap.png", width = 3000, height = 2000, res = 300)
pheatmap(t(heat_z),
         cluster_rows = TRUE, cluster_cols = FALSE,
         show_colnames = FALSE,
         annotation_col = ann_col,
         annotation_colors = ann_colors,
         main = "Molecular features by ISN/RPS class (GSE127797)",
         fontsize = 8)
dev.off()
cat("Heatmap saved\n")

## ---- 8. Text summary ----
sink("clinical_correlation_summary.txt")
cat("=== Clinical Correlation Analysis Summary ===\n")
cat("Dataset: GSE127797 (41 LN glomerular samples, GPL24299)\n")
cat("Clinical variable: ISN/RPS 2003 classification\n\n")
cat("ISN/RPS class distribution:\n")
print(table(clin$ISN_RPS_class, useNA = "ifany"))
cat("\nGrouped: Proliferative (III/IV/III+V/IV+V) vs Non-proliferative (V)\n")
print(table(clin$ISN_group, useNA = "ifany"))
cat("\n")

cat("=== Key Results (FDR < 0.05) ===\n")
sig_results <- results[results$FDR < 0.05, ]
if (nrow(sig_results) > 0) {
  print(sig_results[, c("feature", "test", "statistic", "p_value", "FDR", "direction")])
} else {
  cat("No features reached FDR < 0.05\n")
  cat("\n=== Nominal p < 0.05 results ===\n")
  nom_sig <- results[results$p_value < 0.05, ]
  if (nrow(nom_sig) > 0) {
    print(nom_sig[, c("feature", "test", "statistic", "p_value", "FDR", "direction")])
  } else {
    cat("No features reached nominal p < 0.05\n")
  }
}

cat("\n=== Published NephroSeq Results (GSE32591, for reference) ===\n")
cat("From Zhou et al. 2022 (PMID 35967373, NephroSeq V5):\n")
cat("  TGFBI (signature gene): upregulated in higher WHO class (p not reported)\n")
cat("  TGFBI: associated with female sex\n")
cat("  LUM: negatively correlated with GFR, positively with creatinine\n")
cat("  COL1A2: negatively with GFR, upregulated in higher WHO class, predictive of proteinuria\n")
cat("  POSTN: upregulated in higher WHO class, predictive of proteinuria\n")
cat("\nFrom Rapa et al. 2022 (Lupus Sci Med, PMID via ResearchGate):\n")
cat("  GSE32591 NephroSeq: Class II (n=6), Class III (n=6), Class IV (n=12)\n")
cat("  GFR slope available (delta GFR = [last GFR - biopsy GFR] / years follow-up)\n")
cat("  C3AR1/C5AR1 glomerular expression correlated with GFR slope\n")

cat("\n=== Limitations ===\n")
cat("1. GSE32591 clinical data (ISN/RPS, eGFR) not in GEO; available only through NephroSeq V5 (web tool)\n")
cat("2. GSE127797 has ISN/RPS class but no eGFR/creatinine/proteinuria in GEO metadata\n")
cat("3. GSE112943 has no clinical annotations beyond tissue type\n")
cat("4. eGFR correlation should be done on NephroSeq V5 platform directly (future work)\n")
cat("5. Sample size per ISN/RPS class is small (e.g., Class II n=1, Class III n=3)\n")
sink()
cat("Summary written\n")

cat("\n=== Done! ===\n")
cat("Output files:\n")
cat("  - clinical_correlation_results.csv\n")
cat("  - clinical_ISN_RPS_boxplots.png\n")
cat("  - clinical_ISN_RPS_heatmap.png\n")
cat("  - clinical_correlation_summary.txt\n")
