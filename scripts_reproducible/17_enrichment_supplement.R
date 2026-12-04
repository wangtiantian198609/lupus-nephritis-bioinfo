## ============================================================
## 补充脚本: ASCII文件名 + 放宽pink/red阈值 + GSEA + 重绘完整图
## 用法: Rscript 17_enrichment_supplement.R [数据目录]
## 输入: cand268.csv, wgcna_train55.RData
## ============================================================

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

## ---- 1. 加载数据 ----
cat("=== 1. 加载数据 ===\n")
cand <- read.csv("cand268.csv", stringsAsFactors = FALSE)
cand_genes <- unique(cand$gene)
load("wgcna_train55.RData")
module_genes <- split(colnames(Xf), moduleColors)
key_modules <- c("turquoise", "brown", "red", "pink")

# 基因ID映射
all_genes <- unique(c(cand_genes, unlist(module_genes[key_modules])))
ego_map <- bitr(all_genes, fromType = "SYMBOL", toType = "ENTREZID",
                OrgDb = org.Hs.eg.db)
sym2entrez <- sapply(split(ego_map$ENTREZID, ego_map$SYMBOL), function(x) x[1])
universe <- unique(na.omit(sym2entrez[colnames(Xf)]))

gene_sets <- list()
gene_sets[["cand268"]] <- unique(na.omit(sym2entrez[cand_genes]))
for (m in key_modules) {
  gene_sets[[m]] <- unique(na.omit(sym2entrez[module_genes[[m]]]))
}
for (nm in names(gene_sets)) {
  cat(sprintf("  %-12s: %d Entrez IDs\n", nm, length(gene_sets[[nm]])))
}

## ---- 2. 268候选基因富集（ASCII文件名保存） ----
cat("\n=== 2. 268候选基因富集 (ASCII文件名) ===\n")

cand_entrez <- gene_sets[["cand268"]]

# GO BP
ego_bp_cand <- enrichGO(cand_entrez, OrgDb = org.Hs.eg.db, ont = "BP",
                         pvalueCutoff = 0.05, pAdjustMethod = "BH",
                         qvalueCutoff = 0.2, universe = universe, readable = TRUE)
cat(sprintf("  GO BP: %d 条目\n", nrow(as.data.frame(ego_bp_cand))))
write.csv(as.data.frame(ego_bp_cand), "enrich_cand268_GO_BP.csv", row.names = FALSE)

# GO CC
ego_cc_cand <- enrichGO(cand_entrez, OrgDb = org.Hs.eg.db, ont = "CC",
                         pvalueCutoff = 0.05, pAdjustMethod = "BH",
                         qvalueCutoff = 0.2, universe = universe, readable = TRUE)
cat(sprintf("  GO CC: %d 条目\n", nrow(as.data.frame(ego_cc_cand))))
write.csv(as.data.frame(ego_cc_cand), "enrich_cand268_GO_CC.csv", row.names = FALSE)

# GO MF
ego_mf_cand <- enrichGO(cand_entrez, OrgDb = org.Hs.eg.db, ont = "MF",
                         pvalueCutoff = 0.05, pAdjustMethod = "BH",
                         qvalueCutoff = 0.2, universe = universe, readable = TRUE)
cat(sprintf("  GO MF: %d 条目\n", nrow(as.data.frame(ego_mf_cand))))
write.csv(as.data.frame(ego_mf_cand), "enrich_cand268_GO_MF.csv", row.names = FALSE)

# KEGG
ekegg_cand <- tryCatch(enrichKEGG(cand_entrez, organism = "hsa",
                                   pvalueCutoff = 0.05, pAdjustMethod = "BH",
                                   qvalueCutoff = 0.2, universe = universe),
                        error = function(e) NULL)
if (!is.null(ekegg_cand)) {
  cat(sprintf("  KEGG: %d 条目\n", nrow(as.data.frame(ekegg_cand))))
  write.csv(as.data.frame(ekegg_cand), "enrich_cand268_KEGG.csv", row.names = FALSE)
}

# Reactome
ereact_cand <- enrichPathway(cand_entrez, organism = "human",
                              pvalueCutoff = 0.05, pAdjustMethod = "BH",
                              qvalueCutoff = 0.2, universe = universe, readable = TRUE)
cat(sprintf("  Reactome: %d 条目\n", nrow(as.data.frame(ereact_cand))))
write.csv(as.data.frame(ereact_cand), "enrich_cand268_Reactome.csv", row.names = FALSE)

## ---- 3. pink和red模块放宽阈值 ----
cat("\n=== 3. pink/red模块放宽阈值 (p<0.1, q<0.3) ===\n")

relaxed_enrichment <- function(entrez_ids, set_name) {
  results <- list()
  for (ont in c("BP", "CC", "MF")) {
    ego <- tryCatch({
      enrichGO(gene = entrez_ids, OrgDb = org.Hs.eg.db, ont = ont,
               pvalueCutoff = 0.1, pAdjustMethod = "BH",
               qvalueCutoff = 0.3, universe = universe, readable = TRUE)
    }, error = function(e) NULL)
    if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
      cat(sprintf("  [%s] GO %s: %d 条目 (放宽后)\n", set_name, ont, nrow(as.data.frame(ego))))
      results[[paste0("GO_", ont)]] <- as.data.frame(ego)
    }
  }
  ere <- tryCatch({
    enrichPathway(entrez_ids, organism = "human",
                  pvalueCutoff = 0.1, pAdjustMethod = "BH",
                  qvalueCutoff = 0.3, universe = universe, readable = TRUE)
  }, error = function(e) NULL)
  if (!is.null(ere) && nrow(as.data.frame(ere)) > 0) {
    cat(sprintf("  [%s] Reactome: %d 条目 (放宽后)\n", set_name, nrow(as.data.frame(ere))))
    results$Reactome <- as.data.frame(ere)
  }
  eke <- tryCatch({
    enrichKEGG(entrez_ids, organism = "hsa",
               pvalueCutoff = 0.1, pAdjustMethod = "BH",
               qvalueCutoff = 0.3, universe = universe)
  }, error = function(e) NULL)
  if (!is.null(eke) && nrow(as.data.frame(eke)) > 0) {
    cat(sprintf("  [%s] KEGG: %d 条目 (放宽后)\n", set_name, nrow(as.data.frame(eke))))
    results$KEGG <- as.data.frame(eke)
  }
  return(results)
}

relaxed_results <- list()
for (m in c("pink", "red")) {
  cat(sprintf("\n--- %s模块 (放宽阈值) ---\n", m))
  relaxed_results[[m]] <- relaxed_enrichment(gene_sets[[m]], m)
  for (type in names(relaxed_results[[m]])) {
    fname <- sprintf("enrich_%s_relaxed_%s.csv", m, type)
    write.csv(relaxed_results[[m]][[type]], fname, row.names = FALSE)
  }
}

## ---- 4. pink/red模块GSEA（基于全基因排序） ----
cat("\n=== 4. pink/red模块 GSEA ===\n")

# 读取训练集limma结果作为排序依据
deg_full <- read.csv("deg_full.csv", stringsAsFactors = FALSE)  # = limma_DEG_方案A_ComBat.csv
# 取有Entrez ID的基因做排序
deg_map <- bitr(deg_full$gene, fromType = "SYMBOL", toType = "ENTREZID",
                OrgDb = org.Hs.eg.db)
deg_merged <- merge(deg_full, deg_map, by.x = "gene", by.y = "SYMBOL")
# 去除重复Entrez ID（取logFC绝对值最大）
deg_merged <- deg_merged[order(-abs(deg_merged$logFC)), ]
deg_merged <- deg_merged[!duplicated(deg_merged$ENTREZID), ]
gene_rank <- deg_merged$logFC
names(gene_rank) <- deg_merged$ENTREZID
gene_rank <- sort(gene_rank, decreasing = TRUE)
cat(sprintf("  排序基因: %d (有Entrez ID)\n", length(gene_rank)))

# GSEA GO BP
gsea_go <- gseGO(gene_rank, OrgDb = org.Hs.eg.db, ont = "BP",
                 pvalueCutoff = 0.05, pAdjustMethod = "BH",
                 minGSSize = 15, maxGSSize = 500, verbose = FALSE)
cat(sprintf("  GSEA GO BP: %d 显著集 (|NES|>1, padj<0.05)\n",
            sum(gsea_go@result$p.adjust < 0.05 & abs(gsea_go@result$NES) > 1)))
write.csv(gsea_go@result, "gsea_allGenes_GO_BP.csv", row.names = FALSE)

# 提取pink和red模块特有通路的GSEA结果
cat("\n  pink模块基因(217)在GSEA中富集的条目:\n")
pink_entrez <- gene_sets[["pink"]]
gsea_pink_terms <- gsea_go@result[sapply(gsea_go@result$core_enrichment, function(x) {
  genes <- strsplit(x, "/")[[1]]
  sum(genes %in% pink_entrez) >= 5
}), ]
cat(sprintf("    命中 %d 个GSEA条目 (pink基因≥5)\n", nrow(gsea_pink_terms)))
if (nrow(gsea_pink_terms) > 0) {
  write.csv(gsea_pink_terms, "gsea_pink_terms.csv", row.names = FALSE)
  cat("    Top10 pink相关GSEA条目:\n")
  top10 <- head(gsea_pink_terms[order(gsea_pink_terms$p.adjust), ], 10)
  for (i in 1:min(10, nrow(top10))) {
    cat(sprintf("      %s | NES=%.2f | padj=%.2e\n",
                top10$Description[i], top10$NES[i], top10$p.adjust[i]))
  }
}

cat("\n  red模块基因(331)在GSEA中富集的条目:\n")
red_entrez <- gene_sets[["red"]]
gsea_red_terms <- gsea_go@result[sapply(gsea_go@result$core_enrichment, function(x) {
  genes <- strsplit(x, "/")[[1]]
  sum(genes %in% red_entrez) >= 5
}), ]
cat(sprintf("    命中 %d 个GSEA条目 (red基因≥5)\n", nrow(gsea_red_terms)))
if (nrow(gsea_red_terms) > 0) {
  write.csv(gsea_red_terms, "gsea_red_terms.csv", row.names = FALSE)
  cat("    Top10 red相关GSEA条目:\n")
  top10 <- head(gsea_red_terms[order(gsea_red_terms$p.adjust), ], 10)
  for (i in 1:min(10, nrow(top10))) {
    cat(sprintf("      %s | NES=%.2f | padj=%.2e\n",
                top10$Description[i], top10$NES[i], top10$p.adjust[i]))
  }
}

# GSEA KEGG
gsea_kegg <- gseKEGG(gene_rank, organism = "hsa",
                     pvalueCutoff = 0.05, pAdjustMethod = "BH",
                     minGSSize = 15, maxGSSize = 500, verbose = FALSE)
cat(sprintf("\n  GSEA KEGG: %d 显著集\n", sum(gsea_kegg@result$p.adjust < 0.05)))
write.csv(gsea_kegg@result, "gsea_allGenes_KEGG.csv", row.names = FALSE)

## ---- 5. 重绘完整4模块GO BP对比图（放宽阈值版） ----
cat("\n=== 5. 重绘完整4模块GO BP对比图 ===\n")

mod_plots <- list()
for (m in key_modules) {
  ent <- gene_sets[[m]]
  # 阈值：pink/red用放宽版，turquoise/brown用标准版
  if (m %in% c("pink", "red")) {
    p_cut <- 0.1; q_cut <- 0.3
  } else {
    p_cut <- 0.05; q_cut <- 0.2
  }
  ego <- enrichGO(ent, OrgDb = org.Hs.eg.db, ont = "BP",
                  pvalueCutoff = p_cut, pAdjustMethod = "BH",
                  qvalueCutoff = q_cut, universe = universe, readable = TRUE)
  if (nrow(as.data.frame(ego)) > 0) {
    mod_title <- sprintf("%s module (cor_LN=%s) - GO BP Top 12",
                         m, c("+0.873","-0.799","-0.645","+0.530")[match(m, key_modules)])
    p <- dotplot(ego, showCategory = 12) +
      ggtitle(mod_title) +
      theme(axis.text.y = element_text(size = 7),
            plot.title = element_text(size = 10, face = "bold"))
    mod_plots[[m]] <- p
  } else {
    cat(sprintf("  %s模块仍无显著条目，跳过\n", m))
  }
}

if (length(mod_plots) >= 2) {
  library(patchwork)
  combined <- wrap_plots(mod_plots, ncol = 1)
  ggsave("fig_modules_GO_BP_combined_relaxed.png", combined,
         width = 18, height = 5 * length(mod_plots), dpi = 150, units = "in")
  cat("  保存: fig_modules_GO_BP_combined_relaxed.png\n")
}

## ---- 6. 重绘268候选基因图（修正标题） ----
cat("\n=== 6. 重绘268候选基因图（修正标题） ===\n")
p1 <- dotplot(ego_bp_cand, showCategory = 20) +
  ggtitle("268 Candidate Genes - GO Biological Process (Top 20)") +
  theme(axis.text.y = element_text(size = 7),
        plot.title = element_text(size = 11, face = "bold"))
ggsave("fig_268_GO_BP.png", p1, width = 10, height = 10, dpi = 150, units = "in")
cat("  保存: fig_268_GO_BP.png (英文标题)\n")

if (!is.null(ekegg_cand) && nrow(as.data.frame(ekegg_cand)) > 0) {
  p2 <- dotplot(ekegg_cand, showCategory = 20) +
    ggtitle("268 Candidate Genes - KEGG Pathway (Top 20)") +
    theme(axis.text.y = element_text(size = 7),
          plot.title = element_text(size = 11, face = "bold"))
  ggsave("fig_268_KEGG.png", p2, width = 10, height = 10, dpi = 150, units = "in")
}

p3 <- dotplot(ereact_cand, showCategory = 20) +
  ggtitle("268 Candidate Genes - Reactome Pathway (Top 20)") +
  theme(axis.text.y = element_text(size = 7),
        plot.title = element_text(size = 11, face = "bold"))
ggsave("fig_268_Reactome.png", p3, width = 10, height = 10, dpi = 150, units = "in")

## ---- 7. GSEA ridge plot (Top10 NES绝对值) ----
cat("\n=== 7. GSEA ridge plot ===\n")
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

## ---- 8. 总结 ----
cat("\n=== 补充分析完成 ===\n")
cat("新增文件:\n")
cat("  enrich_cand268_GO_BP/CC/MF/KEGG/Reactome.csv (268候选基因ASCII文件名)\n")
cat("  enrich_pink_relaxed_*.csv / enrich_red_relaxed_*.csv (放宽阈值)\n")
cat("  gsea_allGenes_GO_BP.csv / gsea_allGenes_KEGG.csv (GSEA)\n")
cat("  gsea_pink_terms.csv / gsea_red_terms.csv (pink/red模块在GSEA中富集)\n")
cat("  fig_modules_GO_BP_combined_relaxed.png (4模块完整对比)\n")
cat("  fig_gsea_ridgeplot.png (GSEA ridge图)\n")
