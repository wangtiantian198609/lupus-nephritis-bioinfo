## 仅重绘4模块完整GO BP对比图
## 用法: Rscript 19_plot_modules_relaxed.R [数据目录]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) setwd(args[1])

suppressMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(ggplot2)
  library(patchwork)
})

set.seed(42)

load("wgcna_train55.RData")
module_genes <- split(colnames(Xf), moduleColors)
key_modules <- c("turquoise", "brown", "red", "pink")

all_genes <- unique(unlist(module_genes[key_modules]))
ego_map <- bitr(all_genes, fromType = "SYMBOL", toType = "ENTREZID",
                OrgDb = org.Hs.eg.db)
sym2entrez <- sapply(split(ego_map$ENTREZID, ego_map$SYMBOL), function(x) x[1])
universe <- unique(na.omit(sym2entrez[colnames(Xf)]))

mod_plots <- list()
for (m in key_modules) {
  ent <- unique(na.omit(sym2entrez[module_genes[[m]]]))
  if (m %in% c("pink", "red")) { p_cut <- 0.1; q_cut <- 0.3 } else { p_cut <- 0.05; q_cut <- 0.2 }
  ego <- enrichGO(ent, OrgDb = org.Hs.eg.db, ont = "BP",
                  pvalueCutoff = p_cut, pAdjustMethod = "BH",
                  qvalueCutoff = q_cut, universe = universe, readable = TRUE)
  n_sig <- nrow(as.data.frame(ego))
  cat(sprintf("%s: %d 显著条目\n", m, n_sig))
  if (n_sig > 0) {
    cor_val <- c("turquoise"="+0.873", "brown"="-0.799", "red"="-0.645", "pink"="+0.530")[m]
    mod_title <- sprintf("%s module (cor_LN=%s) - GO BP Top 12", m, cor_val)
    p <- dotplot(ego, showCategory = 12) +
      ggtitle(mod_title) +
      theme(axis.text.y = element_text(size = 7),
            plot.title = element_text(size = 10, face = "bold"))
    mod_plots[[m]] <- p
  }
}

if (length(mod_plots) >= 3) {
  if (length(mod_plots) == 4) {
    combined <- (mod_plots[["turquoise"]] | mod_plots[["brown"]]) /
                (mod_plots[["red"]] | mod_plots[["pink"]])
    ggsave("fig_modules_GO_BP_combined_relaxed.png", combined,
           width = 20, height = 16, dpi = 150, units = "in")
  } else {
    combined <- wrap_plots(mod_plots, ncol = 1)
    ggsave("fig_modules_GO_BP_combined_relaxed.png", combined,
           width = 18, height = 5 * length(mod_plots), dpi = 150, units = "in")
  }
  cat("保存: fig_modules_GO_BP_combined_relaxed.png\n")
}

# Reactome对比
library(ReactomePA)
mod_react <- list()
for (m in key_modules) {
  ent <- unique(na.omit(sym2entrez[module_genes[[m]]]))
  if (m %in% c("pink", "red")) { p_cut <- 0.1; q_cut <- 0.3 } else { p_cut <- 0.05; q_cut <- 0.2 }
  ere <- tryCatch(enrichPathway(ent, organism = "human",
                  pvalueCutoff = p_cut, pAdjustMethod = "BH",
                  qvalueCutoff = q_cut, universe = universe, readable = TRUE),
                  error = function(e) NULL)
  if (!is.null(ere) && nrow(as.data.frame(ere)) > 0) {
    cat(sprintf("%s Reactome: %d\n", m, nrow(as.data.frame(ere))))
    mod_title <- sprintf("%s module - Reactome Top 12", m)
    p <- dotplot(ere, showCategory = 12) +
      ggtitle(mod_title) +
      theme(axis.text.y = element_text(size = 7),
            plot.title = element_text(size = 10, face = "bold"))
    mod_react[[m]] <- p
  }
}

if (length(mod_react) >= 2) {
  combined_r <- wrap_plots(mod_react, ncol = 1)
  ggsave("fig_modules_Reactome_combined_relaxed.png", combined_r,
         width = 18, height = 5 * length(mod_react), dpi = 150, units = "in")
  cat("保存: fig_modules_Reactome_combined_relaxed.png\n")
}

cat("完成\n")
