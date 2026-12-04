## ============================================================
## 阶段3.1: GO/KEGG/Reactome 功能富集分析
## 对 268候选基因 + 4个关键模块(turquoise/brown/red/pink)分别做
## GO(BP/CC/MF) + KEGG + Reactome 富集
## 用法: Rscript 16_enrichment_analysis.R [数据目录]
## 输入: cand268.csv (= 验证集_候选基因签名.csv, 由 00 脚本准备)
##       wgcna_train55.RData (由 13 脚本生成)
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

# 268候选基因
cand <- read.csv("cand268.csv", stringsAsFactors = FALSE)
cand_genes <- unique(cand$gene)
cat(sprintf("候选基因: %d 个\n", length(cand_genes)))

# WGCNA模块归属
load("wgcna_train55.RData")
module_genes <- split(colnames(Xf), moduleColors)
key_modules <- c("turquoise", "brown", "red", "pink")
for (m in key_modules) {
  cat(sprintf("  %-10s: %d 基因\n", m, length(module_genes[[m]])))
}

## ---- 2. 基因符号 -> Entrez ID 转换 ----
cat("\n=== 2. 基因符号 -> Entrez ID 转换 ===\n")

# 汇总所有需要转换的基因（去重）
all_genes <- unique(c(cand_genes, unlist(module_genes[key_modules])))
cat(sprintf("待转换基因总数: %d\n", length(all_genes)))

ego <- bitr(all_genes, fromType = "SYMBOL", toType = "ENTREZID",
            OrgDb = org.Hs.eg.db)
cat(sprintf("成功转换: %d / %d (%.1f%%)\n",
            nrow(ego), length(all_genes), 100 * nrow(ego) / length(all_genes)))

# 构建 SYMBOL -> ENTREZID 映射表
sym2entrez <- split(ego$ENTREZID, ego$SYMBOL)
# 多个Entrez ID的取第一个（极少见）
sym2entrez <- sapply(sym2entrez, function(x) x[1])

# 准备各基因集的Entrez ID
gene_sets <- list()
gene_sets[["268候选基因"]] <- unique(na.omit(sym2entrez[cand_genes]))
for (m in key_modules) {
  gene_sets[[m]] <- unique(na.omit(sym2entrez[module_genes[[m]]]))
}
for (nm in names(gene_sets)) {
  cat(sprintf("  %-12s: %d Entrez IDs\n", nm, length(gene_sets[[nm]])))
}

# 保存映射表
write.csv(data.frame(SYMBOL = names(sym2entrez), ENTREZID = sym2entrez),
          "gene_symbol_to_entrez_mapping.csv", row.names = FALSE)

## ---- 3. 富集分析函数 ----
cat("\n=== 3. 定义富集分析函数 ===\n")

run_enrichment <- function(entrez_ids, set_name, org_db = org.Hs.eg.db) {
  results <- list()

  # universe = 所有5000基因中能转换的Entrez ID
  universe <- unique(na.omit(sym2entrez[colnames(Xf)]))

  ## GO BP
  cat(sprintf("  [%s] GO BP ... ", set_name))
  ego_bp <- tryCatch({
    enrichGO(gene = entrez_ids, OrgDb = org_db, ont = "BP",
             pvalueCutoff = 0.05, pAdjustMethod = "BH",
             qvalueCutoff = 0.2, universe = universe, readable = TRUE)
  }, error = function(e) NULL)
  if (!is.null(ego_bp) && nrow(as.data.frame(ego_bp)) > 0) {
    cat(sprintf("%d 条目\n", nrow(as.data.frame(ego_bp))))
    results$GO_BP <- as.data.frame(ego_bp)
  } else cat("无显著条目\n")

  ## GO CC
  cat(sprintf("  [%s] GO CC ... ", set_name))
  ego_cc <- tryCatch({
    enrichGO(gene = entrez_ids, OrgDb = org_db, ont = "CC",
             pvalueCutoff = 0.05, pAdjustMethod = "BH",
             qvalueCutoff = 0.2, universe = universe, readable = TRUE)
  }, error = function(e) NULL)
  if (!is.null(ego_cc) && nrow(as.data.frame(ego_cc)) > 0) {
    cat(sprintf("%d 条目\n", nrow(as.data.frame(ego_cc))))
    results$GO_CC <- as.data.frame(ego_cc)
  } else cat("无显著条目\n")

  ## GO MF
  cat(sprintf("  [%s] GO MF ... ", set_name))
  ego_mf <- tryCatch({
    enrichGO(gene = entrez_ids, OrgDb = org_db, ont = "MF",
             pvalueCutoff = 0.05, pAdjustMethod = "BH",
             qvalueCutoff = 0.2, universe = universe, readable = TRUE)
  }, error = function(e) NULL)
  if (!is.null(ego_mf) && nrow(as.data.frame(ego_mf)) > 0) {
    cat(sprintf("%d 条目\n", nrow(as.data.frame(ego_mf))))
    results$GO_MF <- as.data.frame(ego_mf)
  } else cat("无显著条目\n")

  ## KEGG
  cat(sprintf("  [%s] KEGG ... ", set_name))
  ekegg <- tryCatch({
    enrichKEGG(gene = entrez_ids, organism = "hsa",
               pvalueCutoff = 0.05, pAdjustMethod = "BH",
               qvalueCutoff = 0.2, universe = universe)
  }, error = function(e) NULL)
  if (!is.null(ekegg) && nrow(as.data.frame(ekegg)) > 0) {
    # 转换KEGG ID为基因符号
    ekegg_df <- as.data.frame(ekegg)
    ekegg_df$geneID <- sapply(strsplit(ekegg_df$geneID, "/"), function(ids) {
      syms <- sapply(ids, function(id) {
        idx <- which(sym2entrez == id)
        if (length(idx) > 0) names(sym2entrez)[idx[1]] else id
      })
      paste(syms, collapse = "/")
    })
    cat(sprintf("%d 条目\n", nrow(ekegg_df)))
    results$KEGG <- ekegg_df
  } else cat("无显著条目或网络不可用\n")

  ## Reactome
  cat(sprintf("  [%s] Reactome ... ", set_name))
  ereact <- tryCatch({
    enrichPathway(gene = entrez_ids, organism = "human",
                  pvalueCutoff = 0.05, pAdjustMethod = "BH",
                  qvalueCutoff = 0.2, universe = universe, readable = TRUE)
  }, error = function(e) NULL)
  if (!is.null(ereact) && nrow(as.data.frame(ereact)) > 0) {
    cat(sprintf("%d 条目\n", nrow(as.data.frame(ereact))))
    results$Reactome <- as.data.frame(ereact)
  } else cat("无显著条目\n")

  return(results)
}

## ---- 4. 执行全部富集分析 ----
cat("\n=== 4. 执行富集分析 ===\n")

all_results <- list()
for (nm in names(gene_sets)) {
  cat(sprintf("\n--- 基因集: %s (%d Entrez IDs) ---\n", nm, length(gene_sets[[nm]])))
  all_results[[nm]] <- run_enrichment(gene_sets[[nm]], nm)
}

## ---- 5. 保存结果表 ----
cat("\n=== 5. 保存结果表 ===\n")

set_labels <- list(
  "268候选基因" = "268候选基因",
  "turquoise" = "turquoise模块",
  "brown" = "brown模块",
  "red" = "red模块",
  "pink" = "pink模块"
)

for (nm in names(all_results)) {
  res <- all_results[[nm]]
  label <- set_labels[[nm]]
  for (type in names(res)) {
    fname <- sprintf("enrichment_%s_%s.csv", nm, type)
    write.csv(res[[type]], fname, row.names = FALSE)
    cat(sprintf("  保存: %s (%d 行)\n", fname, nrow(res[[type]])))
  }
}

## ---- 6. 汇总统计表 ----
cat("\n=== 6. 生成汇总统计表 ===\n")

summary_rows <- list()
for (nm in names(all_results)) {
  res <- all_results[[nm]]
  for (type in c("GO_BP", "GO_CC", "GO_MF", "KEGG", "Reactome")) {
    n_sig <- if (!is.null(res[[type]])) nrow(res[[type]]) else 0
    top_term <- if (!is.null(res[[type]]) && nrow(res[[type]]) > 0) {
      res[[type]]$Description[1]
    } else "—"
    top_p <- if (!is.null(res[[type]]) && nrow(res[[type]]) > 0) {
      signif(res[[type]]$p.adjust[1], 4)
    } else NA
    summary_rows[[length(summary_rows) + 1]] <- data.frame(
      GeneSet = set_labels[[nm]],
      EnrichmentType = type,
      SignificantTerms = n_sig,
      TopTerm = top_term,
      TopP.adjust = top_p
    )
  }
}
summary_df <- do.call(rbind, summary_rows)
write.csv(summary_df, "enrichment_summary.csv", row.names = FALSE)
cat("\n汇总表:\n")
print(summary_df, right = FALSE)

## ---- 7. 可视化 ----
cat("\n=== 7. 生成可视化 ===\n")

# 辅助函数：安全画dotplot
safe_dotplot <- function(obj, title, fname, topn = 20) {
  if (is.null(obj) || nrow(as.data.frame(obj)) == 0) {
    cat(sprintf("  跳过 %s (无显著条目)\n", fname))
    return(FALSE)
  }
  p <- tryCatch({
    dotplot(obj, showCategory = topn) +
      ggtitle(title) +
      theme(axis.text.y = element_text(size = 7),
            plot.title = element_text(size = 10, face = "bold"))
  }, error = function(e) NULL)
  if (is.null(p)) return(FALSE)
  h <- max(4, min(topn, nrow(as.data.frame(obj))) * 0.32 + 2)
  ggsave(fname, p, width = 10, height = h, dpi = 150, units = "in")
  cat(sprintf("  保存: %s\n", fname))
  return(TRUE)
}

# 7.1 268候选基因富集图
cat("\n--- 7.1 268候选基因富集图 ---\n")

# 重新跑enrichGO对象供dotplot用（因为之前只保存了data.frame）
cat("  重新构建enrichGO对象供绘图...\n")
cand_entrez <- gene_sets[["268候选基因"]]
universe <- unique(na.omit(sym2entrez[colnames(Xf)]))

ego_bp_cand <- enrichGO(cand_entrez, OrgDb = org.Hs.eg.db, ont = "BP",
                         pvalueCutoff = 0.05, pAdjustMethod = "BH",
                         qvalueCutoff = 0.2, universe = universe, readable = TRUE)
ego_cc_cand <- enrichGO(cand_entrez, OrgDb = org.Hs.eg.db, ont = "CC",
                         pvalueCutoff = 0.05, pAdjustMethod = "BH",
                         qvalueCutoff = 0.2, universe = universe, readable = TRUE)
ego_mf_cand <- enrichGO(cand_entrez, OrgDb = org.Hs.eg.db, ont = "MF",
                         pvalueCutoff = 0.05, pAdjustMethod = "BH",
                         qvalueCutoff = 0.2, universe = universe, readable = TRUE)
ekegg_cand <- tryCatch(enrichKEGG(cand_entrez, organism = "hsa",
                                   pvalueCutoff = 0.05, pAdjustMethod = "BH",
                                   qvalueCutoff = 0.2, universe = universe), error = function(e) NULL)
ereact_cand <- enrichPathway(cand_entrez, organism = "human",
                              pvalueCutoff = 0.05, pAdjustMethod = "BH",
                              qvalueCutoff = 0.2, universe = universe, readable = TRUE)

safe_dotplot(ego_bp_cand, "268候选基因 - GO Biological Process (Top 20)", "fig_268_GO_BP.png")
safe_dotplot(ego_cc_cand, "268候选基因 - GO Cellular Component (Top 15)", "fig_268_GO_CC.png", 15)
safe_dotplot(ego_mf_cand, "268候选基因 - GO Molecular Function (Top 15)", "fig_268_GO_MF.png", 15)
safe_dotplot(ekegg_cand, "268候选基因 - KEGG Pathway (Top 20)", "fig_268_KEGG.png")
safe_dotplot(ereact_cand, "268候选基因 - Reactome Pathway (Top 20)", "fig_268_Reactome.png")

# 7.2 各模块GO BP对比图（4模块合一张大图）
cat("\n--- 7.2 各模块GO BP对比图 ---\n")

mod_bp_plots <- list()
for (m in key_modules) {
  ent <- gene_sets[[m]]
  ego <- enrichGO(ent, OrgDb = org.Hs.eg.db, ont = "BP",
                  pvalueCutoff = 0.05, pAdjustMethod = "BH",
                  qvalueCutoff = 0.2, universe = universe, readable = TRUE)
  if (nrow(as.data.frame(ego)) > 0) {
    mod_title <- sprintf("%s模块 (cor_LN=%s) - GO BP Top 15",
                         m, c("0.873","-0.799","-0.645","0.530")[match(m, key_modules)])
    p <- dotplot(ego, showCategory = 15) +
      ggtitle(mod_title) +
      theme(axis.text.y = element_text(size = 6.5),
            plot.title = element_text(size = 9, face = "bold"))
    mod_bp_plots[[m]] <- p
  }
}

# 拼接4模块图
if (length(mod_bp_plots) >= 2) {
  library(patchwork)
  n_plots <- length(mod_bp_plots)
  if (n_plots == 4) {
    combined <- mod_bp_plots[[1]] + mod_bp_plots[[2]] +
                mod_bp_plots[[3]] + mod_bp_plots[[4]] +
                plot_layout(nrow = 2, byrow = TRUE)
    ggsave("fig_modules_GO_BP_combined.png", combined,
           width = 20, height = 16, dpi = 150, units = "in")
    cat("  保存: fig_modules_GO_BP_combined.png\n")
  } else {
    combined <- wrap_plots(mod_bp_plots, nrow = 2)
    ggsave("fig_modules_GO_BP_combined.png", combined,
           width = 20, height = 4 * ceiling(n_plots / 2), dpi = 150, units = "in")
    cat("  保存: fig_modules_GO_BP_combined.png\n")
  }
}

# 7.3 各模块Reactome对比图
cat("\n--- 7.3 各模块Reactome对比图 ---\n")

mod_react_plots <- list()
for (m in key_modules) {
  ent <- gene_sets[[m]]
  ere <- tryCatch(enrichPathway(ent, organism = "human",
                  pvalueCutoff = 0.05, pAdjustMethod = "BH",
                  qvalueCutoff = 0.2, universe = universe, readable = TRUE),
                  error = function(e) NULL)
  if (!is.null(ere) && nrow(as.data.frame(ere)) > 0) {
    mod_title <- sprintf("%s模块 - Reactome Top 15", m)
    p <- dotplot(ere, showCategory = 15) +
      ggtitle(mod_title) +
      theme(axis.text.y = element_text(size = 6.5),
            plot.title = element_text(size = 9, face = "bold"))
    mod_react_plots[[m]] <- p
  }
}

if (length(mod_react_plots) >= 2) {
  library(patchwork)
  combined_r <- wrap_plots(mod_react_plots, nrow = 2)
  ggsave("fig_modules_Reactome_combined.png", combined_r,
         width = 20, height = 4 * ceiling(length(mod_react_plots) / 2),
         dpi = 150, units = "in")
  cat("  保存: fig_modules_Reactome_combined.png\n")
}

# 7.4 268候选基因GO BP cnetplot（基因-条目关联网络）
cat("\n--- 7.4 268候选基因cnetplot ---\n")
if (nrow(as.data.frame(ego_bp_cand)) > 0) {
  # 取top10条目避免图太密
  ego_bp_top <- head(as.data.frame(ego_bp_cand), 10)
  cat(sprintf("  GO BP top10 条目用于cnetplot\n"))
  p_cnet <- tryCatch({
    cnetplot(ego_bp_cand, showCategory = 10,
             color.params = "p.adjust", size.params = "Count",
             foldChange = NULL) +
      ggtitle("268候选基因 - GO BP 基因-条目关联网络")
  }, error = function(e) {
    cat("  cnetplot失败，改用简化版\n"); NULL
  })
  if (!is.null(p_cnet)) {
    ggsave("fig_268_cnetplot_GO_BP.png", p_cnet,
           width = 14, height = 10, dpi = 150, units = "in")
    cat("  保存: fig_268_cnetplot_GO_BP.png\n")
  }
}

# 7.5 各模块KEGG对比图（如果有结果）
cat("\n--- 7.5 各模块KEGG对比图 ---\n")
mod_kegg_plots <- list()
for (m in key_modules) {
  ent <- gene_sets[[m]]
  eke <- tryCatch(enrichKEGG(ent, organism = "hsa",
                  pvalueCutoff = 0.05, pAdjustMethod = "BH",
                  qvalueCutoff = 0.2, universe = universe),
                  error = function(e) NULL)
  if (!is.null(eke) && nrow(as.data.frame(eke)) > 0) {
    mod_title <- sprintf("%s模块 - KEGG Top 15", m)
    p <- dotplot(eke, showCategory = 15) +
      ggtitle(mod_title) +
      theme(axis.text.y = element_text(size = 6.5),
            plot.title = element_text(size = 9, face = "bold"))
    mod_kegg_plots[[m]] <- p
  }
}
if (length(mod_kegg_plots) >= 2) {
  library(patchwork)
  combined_k <- wrap_plots(mod_kegg_plots, nrow = 2)
  ggsave("fig_modules_KEGG_combined.png", combined_k,
         width = 20, height = 4 * ceiling(length(mod_kegg_plots) / 2),
         dpi = 150, units = "in")
  cat("  保存: fig_modules_KEGG_combined.png\n")
} else {
  # 单独画有的模块
  for (m in names(mod_kegg_plots)) {
    ggsave(sprintf("fig_%s_KEGG.png", m), mod_kegg_plots[[m]],
           width = 10, height = 6, dpi = 150, units = "in")
    cat(sprintf("  保存: fig_%s_KEGG.png\n", m))
  }
}

## ---- 8. 关键生物学通路验证报告 ----
cat("\n=== 8. 关键生物学通路验证 ===\n")

# 检查预期通路是否在结果中
check_pathways <- function(res, keywords, label) {
  if (is.null(res)) return(FALSE)
  desc <- tolower(paste(res$Description, collapse = " "))
  hits <- sapply(keywords, function(kw) grepl(kw, desc, ignore.case = TRUE))
  if (any(hits)) {
    hit_terms <- res$Description[sapply(keywords, function(kw) grepl(kw, tolower(res$Description), ignore.case = TRUE))]
    hit_terms <- unique(unlist(hit_terms))
    cat(sprintf("  ✓ %s: 命中 %d 条 -> %s\n", label, length(hit_terms),
                paste(head(hit_terms, 3), collapse = "; ")))
    return(TRUE)
  }
  cat(sprintf("  ✗ %s: 未命中\n", label))
  return(FALSE)
}

cat("\n--- 预期通路验证 ---\n")
cat("turquoise模块预期: 固有免疫/炎症小体/NOD样受体\n")
turq_res <- all_results[["turquoise"]]
check_pathways(turq_res$GO_BP, c("innate", "inflammasome", "nod-like", "nlp", "myd88", "toll"), "turquoise GO BP")
check_pathways(turq_res$Reactome, c("innate", "inflammasome", "nod", "toll", "myd88"), "turquoise Reactome")
check_pathways(turq_res$KEGG, c("nod-like", "toll-like", "nf-kappa"), "turquoise KEGG")

cat("\nred模块预期: 足细胞结构/细胞粘附\n")
red_res <- all_results[["red"]]
check_pathways(red_res$GO_BP, c("podocyte", "cell adhesion", "focal adhesion", "actin"), "red GO BP")
check_pathways(red_res$GO_CC, c("cell junction", "membrane", "actin"), "red GO CC")
check_pathways(red_res$Reactome, c("adhesion", "extracellular", "membrane"), "red Reactome")

cat("\npink模块预期: 干扰素通路/抗原递呈\n")
pink_res <- all_results[["pink"]]
check_pathways(pink_res$GO_BP, c("interferon", "antigen", "defense", "viral", "mhc"), "pink GO BP")
check_pathways(pink_res$Reactome, c("interferon", "antigen", "mhc", "immune"), "pink Reactome")
check_pathways(pink_res$KEGG, c("antigen", "interferon"), "pink KEGG")

cat("\nbrown模块预期: 代谢过程\n")
brown_res <- all_results[["brown"]]
check_pathways(brown_res$GO_BP, c("metabolic", "oxidation", "fatty acid", "mitochondr"), "brown GO BP")
check_pathways(brown_res$KEGG, c("metabolic", "fatty", "oxidative"), "brown KEGG")

## ---- 9. 完成报告 ----
cat("\n=== 分析完成 ===\n")
cat("输出文件清单:\n")
cat("  enrichment_summary.csv (汇总统计表)\n")
cat("  enrichment_*.csv (各基因集×各类型详细结果)\n")
cat("  fig_268_*.png (268候选基因富集图)\n")
cat("  fig_modules_*_combined.png (模块对比图)\n")
cat("  fig_268_cnetplot_GO_BP.png (基因-条目网络图)\n")
cat("  gene_symbol_to_entrez_mapping.csv (基因ID映射表)\n")
cat("\n全部完成。\n")
