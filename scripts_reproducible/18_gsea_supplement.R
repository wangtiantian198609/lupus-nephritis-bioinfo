## GSEA 补充分析（只跑GSEA部分）
## 用法: Rscript 18_gsea_supplement.R [数据目录]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) setwd(args[1])

suppressMessages({
  library(clusterProfiler)
  library(ReactomePA)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(ggplot2)
})

set.seed(42)

# 加载数据
cand <- read.csv("cand268.csv", stringsAsFactors = FALSE)
load("wgcna_train55.RData")
module_genes <- split(colnames(Xf), moduleColors)
key_modules <- c("turquoise", "brown", "red", "pink")

all_genes <- unique(c(cand$gene, unlist(module_genes[key_modules])))
ego_map <- bitr(all_genes, fromType = "SYMBOL", toType = "ENTREZID",
                OrgDb = org.Hs.eg.db)
sym2entrez <- sapply(split(ego_map$ENTREZID, ego_map$SYMBOL), function(x) x[1])
universe <- unique(na.omit(sym2entrez[colnames(Xf)]))

pink_entrez <- unique(na.omit(sym2entrez[module_genes[["pink"]]]))
red_entrez <- unique(na.omit(sym2entrez[module_genes[["red"]]]))
turq_entrez <- unique(na.omit(sym2entrez[module_genes[["turquoise"]]]))
brown_entrez <- unique(na.omit(sym2entrez[module_genes[["brown"]]]))

# 读取limma全结果
deg_full <- read.csv("deg_full.csv", stringsAsFactors = FALSE)
deg_map <- bitr(deg_full$gene, fromType = "SYMBOL", toType = "ENTREZID",
                OrgDb = org.Hs.eg.db)
deg_merged <- merge(deg_full, deg_map, by.x = "gene", by.y = "SYMBOL")
deg_merged <- deg_merged[order(-abs(deg_merged$logFC)), ]
deg_merged <- deg_merged[!duplicated(deg_merged$ENTREZID), ]
gene_rank <- deg_merged$logFC
names(gene_rank) <- deg_merged$ENTREZID
gene_rank <- sort(gene_rank, decreasing = TRUE)
cat(sprintf("排序基因: %d\n", length(gene_rank)))

## GSEA GO BP
cat("\n=== GSEA GO BP ===\n")
gsea_go <- gseGO(gene_rank, OrgDb = org.Hs.eg.db, ont = "BP",
                 pvalueCutoff = 0.05, pAdjustMethod = "BH",
                 minGSSize = 15, maxGSSize = 500, verbose = FALSE)
cat(sprintf("  显著GSEA条目: %d (padj<0.05)\n", sum(gsea_go@result$p.adjust < 0.05)))
write.csv(gsea_go@result, "gsea_allGenes_GO_BP.csv", row.names = FALSE)

# pink相关
pink_terms <- gsea_go@result[sapply(gsea_go@result$core_enrichment, function(x) {
  sum(strsplit(x, "/")[[1]] %in% pink_entrez) >= 3
}), ]
cat(sprintf("  pink模块相关GSEA条目: %d (含≥3个pink基因)\n", nrow(pink_terms)))
if (nrow(pink_terms) > 0) {
  pink_terms <- pink_terms[order(pink_terms$p.adjust), ]
  write.csv(pink_terms, "gsea_pink_terms.csv", row.names = FALSE)
  cat("  Top 10 pink相关GSEA条目:\n")
  for (i in 1:min(10, nrow(pink_terms))) {
    n_pink <- sum(strsplit(pink_terms$core_enrichment[i], "/")[[1]] %in% pink_entrez)
    cat(sprintf("    %s | NES=%.2f | padj=%.2e | pink基因=%d\n",
                pink_terms$Description[i], pink_terms$NES[i],
                pink_terms$p.adjust[i], n_pink))
  }
}

# red相关
red_terms <- gsea_go@result[sapply(gsea_go@result$core_enrichment, function(x) {
  sum(strsplit(x, "/")[[1]] %in% red_entrez) >= 5
}), ]
cat(sprintf("\n  red模块相关GSEA条目: %d (含≥5个red基因)\n", nrow(red_terms)))
if (nrow(red_terms) > 0) {
  red_terms <- red_terms[order(red_terms$p.adjust), ]
  write.csv(red_terms, "gsea_red_terms.csv", row.names = FALSE)
  cat("  Top 10 red相关GSEA条目:\n")
  for (i in 1:min(10, nrow(red_terms))) {
    n_red <- sum(strsplit(red_terms$core_enrichment[i], "/")[[1]] %in% red_entrez)
    cat(sprintf("    %s | NES=%.2f | padj=%.2e | red基因=%d\n",
                red_terms$Description[i], red_terms$NES[i],
                red_terms$p.adjust[i], n_red))
  }
}

## GSEA KEGG
cat("\n=== GSEA KEGG ===\n")
gsea_kegg <- gseKEGG(gene_rank, organism = "hsa",
                     pvalueCutoff = 0.05, pAdjustMethod = "BH",
                     minGSSize = 15, maxGSSize = 500, verbose = FALSE)
cat(sprintf("  显著GSEA KEGG: %d\n", sum(gsea_kegg@result$p.adjust < 0.05)))
write.csv(gsea_kegg@result, "gsea_allGenes_KEGG.csv", row.names = FALSE)

# pink KEGG相关
pink_kegg <- gsea_kegg@result[sapply(gsea_kegg@result$core_enrichment, function(x) {
  sum(strsplit(x, "/")[[1]] %in% pink_entrez) >= 3
}), ]
cat(sprintf("  pink模块相关GSEA KEGG: %d\n", nrow(pink_kegg)))
if (nrow(pink_kegg) > 0) {
  write.csv(pink_kegg, "gsea_pink_KEGG.csv", row.names = FALSE)
}

# red KEGG相关
red_kegg <- gsea_kegg@result[sapply(gsea_kegg@result$core_enrichment, function(x) {
  sum(strsplit(x, "/")[[1]] %in% red_entrez) >= 5
}), ]
cat(sprintf("  red模块相关GSEA KEGG: %d\n", nrow(red_kegg)))
if (nrow(red_kegg) > 0) {
  write.csv(red_kegg, "gsea_red_KEGG.csv", row.names = FALSE)
}

## Ridge plot
cat("\n=== GSEA Ridge Plot ===\n")
top_gsea <- gsea_go@result[gsea_go@result$p.adjust < 0.05, ]
if (nrow(top_gsea) >= 5) {
  top_gsea <- top_gsea[order(-abs(top_gsea$NES)), ]
  top_gsea <- head(top_gsea, 15)
  ids <- rownames(top_gsea)
  p_ridge <- ridgeplot(gsea_go, showCategory = ids) +
    ggtitle("GSEA GO BP - Top 15 Significant Terms") +
    theme(plot.title = element_text(size = 11, face = "bold"))
  ggsave("fig_gsea_ridgeplot.png", p_ridge, width = 12, height = 8, dpi = 150, units = "in")
  cat("  保存: fig_gsea_ridgeplot.png\n")
}

cat("\nGSEA完成\n")
