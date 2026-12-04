###############################################################################
## 23_string_ppi_cytohubba.R
## 阶段 3.2-3.3: STRING PPI 网络 + cytoHubba 核心基因鉴定
##
## 输入:
##   - cand268.csv               (268 候选基因: gene, logFC, adj.P.Val)
##   - train55_combat.csv         (训练集 ComBat 校正后矩阵)
##   - GSE112943_kidney21_gene_matrix.csv  (验证集基因矩阵)
##   - WGCNA_基因模块归属与kME_GS.csv       (模块归属, ASCII副本)
##
## 输出:
##   - PPI_268_edges.csv          (STRING 互作边表)
##   - PPI_268_network_stats.txt  (网络基本统计)
##   - PPI_268_network.png        (PPI 网络图)
##   - cytoHubba_各指标排名.csv   (MCC/Degree/Betweenness/Closeness/EPC/MNC)
##   - cytoHubba_Hub基因汇总表.csv (Top20交集/多数票)
##   - cytoHubba_Hub基因_Top20网络图.png
##   - Hub基因_单基因AUC.csv       (训练集+验证集)
##   - PPI_4模块_edges.csv + 图    (4个关键模块各自的PPI子网络)
##
## R 环境: E:/R-4.5.3, 需 igraph/httr/pROC/pheatmap
###############################################################################

suppressPackageStartupMessages({
  library(igraph)
  library(httr)
  library(pROC)
  library(pheatmap)
})

## ---- 0. 参数 ----
BASE <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(BASE)) BASE <- getwd()
message("BASE = ", BASE)

STRING_SCORE <- 400   # 中等置信度 (0-1000), 400=medium, 700=high
SPECIES <- 9606       # Homo sapiens
TOP_N <- 20           # cytoHubba 默认 Top N

## ---- 辅助函数: STRING API 批量查询 ----
string_get_network <- function(genes, species = SPECIES, score = STRING_SCORE) {
  ## 用 STRING network 端点, 一次提交所有基因
  url <- "https://string-db.org/api/tsv/network"
  body <- list(
    identifiers = paste(genes, collapse = "\n"),
    species = species,
    required_score = score,
    caller_identity = "ln_glomerulus_study_2026"
  )
  resp <- POST(url, body = body, encode = "form", timeout(120))
  stop_for_status(resp)
  txt <- content(resp, "text", encoding = "UTF-8")
  if (nchar(txt) < 10) return(data.frame())
  df <- read.table(text = txt, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  return(df)
}

string_get_enrichment <- function(genes, species = SPECIES, score = STRING_SCORE) {
  url <- "https://string-db.org/api/tsv/ppi_enrichment"
  body <- list(
    identifiers = paste(genes, collapse = "\n"),
    species = species,
    required_score = score,
    caller_identity = "ln_glomerulus_study_2026"
  )
  resp <- POST(url, body = body, encode = "form", timeout(120))
  stop_for_status(resp)
  txt <- content(resp, "text", encoding = "UTF-8")
  if (nchar(txt) < 10) return(data.frame())
  df <- read.table(text = txt, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  return(df)
}

## ---- cytoHubba 算法实现 ----

## MCC (Maximal Clique Centrality) — cytoHubba 首选
## MCC(v) = sum_{C in maximal cliques containing v} (|C|-1)!
calc_MCC <- function(g) {
  vnames <- V(g)$name
  if (is.null(vnames)) vnames <- V(g)
  ## 获取所有极大团
  cliques <- max_cliques(g, min = 2)
  mcc <- setNames(numeric(length(vnames)), vnames)
  for (cl in cliques) {
    k <- length(cl)
    fac <- factorial(k - 1)
    cl_names <- if (is.null(V(g)$name)) cl else V(g)$name[cl]
    for (vn in cl_names) {
      mcc[vn] <- mcc[vn] + fac
    }
  }
  return(mcc)
}

## EPC (Edge Percolated Centrality)
## EPC(v) = sum_{i} sum_{j} (w_ij * I_ij) where I_ij is edge importance
## 简化实现: EPC(v) = degree(v) * avg_edge_weight_among_neighbors
## 使用 STRING score 作为 edge weight, 归一化到 [0,1]
calc_EPC <- function(g) {
  vnames <- V(g)$name
  if (is.null(vnames)) vnames <- seq_len(vcount(g))
  ew <- E(g)$weight
  if (is.null(ew)) ew <- rep(1, ecount(g))
  epc <- setNames(numeric(length(vnames)), vnames)
  for (v in V(g)) {
    nn <- neighbors(g, v)
    if (length(nn) == 0) next
    ## 获取 v 与每个邻居的边权重
    eids <- E(g)[v %--% nn]
    w <- E(g)$weight[eids]
    if (is.null(w)) w <- rep(1, length(eids))
    w_norm <- w / 1000  ## STRING score 归一化
    epc[V(g)$name[v]] <- sum(w_norm * (1 - 0.5^unname(w_norm)))
  }
  return(epc)
}

## MNC (Maximum Neighborhood Component)
## v 的邻居诱导子图中最大连通分量的大小
calc_MNC <- function(g) {
  vnames <- V(g)$name
  if (is.null(vnames)) vnames <- seq_len(vcount(g))
  mnc <- setNames(numeric(length(vnames)), vnames)
  for (v in V(g)) {
    nn <- neighbors(g, v)
    if (length(nn) <= 1) {
      mnc[V(g)$name[v]] <- length(nn)
      next
    }
    subg <- induced_subgraph(g, nn)
    comps <- components(subg)
    mnc[V(g)$name[v]] <- max(comps$csize)
  }
  return(mnc)
}

## ---- 单基因 AUC 计算 ----
single_gene_auc <- function(expr_mat, labels, gene_list) {
  ## expr_mat: genes x samples matrix; labels: 0/1 vector
  ## gene_list: character vector of gene names
  genes_found <- intersect(gene_list, rownames(expr_mat))
  results <- data.frame(
    Gene = character(),
    AUC = numeric(),
    p_value = numeric(),
    direction = character(),
    stringsAsFactors = FALSE
  )
  for (g in genes_found) {
    vals <- as.numeric(expr_mat[g, ])
    if (sd(vals) == 0) next
    roc_obj <- tryCatch(
      roc(labels, vals, quiet = TRUE, direction = "<"),
      error = function(e) NULL
    )
    if (is.null(roc_obj)) {
      roc_obj <- tryCatch(
        roc(labels, vals, quiet = TRUE, direction = ">"),
        error = function(e) NULL
      )
    }
    if (is.null(roc_obj)) next
    auc_val <- as.numeric(auc(roc_obj))
    ## Wilcoxon test
    wt <- tryCatch(wilcox.test(vals ~ factor(labels)), error = function(e) NULL)
    p_val <- if (!is.null(wt)) wt$p.value else NA
    direction <- if (median(vals[labels == 1]) > median(vals[labels == 0])) "up" else "down"
    results <- rbind(results, data.frame(Gene = g, AUC = auc_val, p_value = p_val, direction = direction, stringsAsFactors = FALSE))
  }
  return(results)
}

## ---- 1. 读取数据 ----
message("\n=== 1. 读取数据 ===")
cand <- read.csv(file.path(BASE, "cand268.csv"), stringsAsFactors = FALSE)
gene268 <- cand$gene
message("268 候选基因: ", length(gene268), " (up=", sum(cand$logFC > 0), ", down=", sum(cand$logFC < 0), ")")

## 训练集矩阵 (Gene_Symbol 为行名, 跳过 Gene_Name 列)
train_raw <- read.csv(file.path(BASE, "train55_combat.csv"), stringsAsFactors = FALSE, check.names = FALSE)
rownames(train_raw) <- train_raw[[1]]
train_raw <- train_raw[, -(1:2)]  ## 去掉 Gene_Symbol 和 Gene_Name 列
train_mat <- as.matrix(train_raw)
## 标签: "Glom_LN_*" = LN(1), "Glom_LD_*" / "H*-Glom-LD*" = 正常(0)
train_labels <- as.integer(grepl("LN", colnames(train_mat)))
message("训练集: ", nrow(train_mat), " 基因 x ", ncol(train_mat), " 样本 (LN=", sum(train_labels), ", N=", sum(train_labels == 0), ")")
message("  LN 样本: ", paste(colnames(train_mat)[train_labels == 1][1:3], collapse = ", "), " ...")
message("  正常样本: ", paste(colnames(train_mat)[train_labels == 0][1:3], collapse = ", "), " ...")

## 验证集矩阵 (有 BOM, KC 在前 LN 在后)
val_file <- file.path(BASE, "GSE112943_kidney21_gene_matrix.csv")
if (!file.exists(val_file)) val_file <- file.path(BASE, "geo_search", "GSE112943_kidney21_gene_matrix.csv")
val_raw <- read.csv(val_file, stringsAsFactors = FALSE, check.names = FALSE)
## 去除 BOM
colnames(val_raw)[1] <- "gene"
rownames(val_raw) <- val_raw[[1]]
val_raw <- val_raw[, -1]
val_mat <- as.matrix(val_raw)
## 标签: "LN*" = LN(1), "KC*" = 正常(0)
val_labels <- as.integer(grepl("LN", colnames(val_mat)))
message("验证集: ", nrow(val_mat), " 基因 x ", ncol(val_mat), " 样本 (LN=", sum(val_labels), ", KC=", sum(val_labels == 0), ")")

## WGCNA 模块归属 (ASCII 副名, 由调用方 cp 生成)
wgcna_file <- file.path(BASE, "wgcna_module_kME.csv")
if (!file.exists(wgcna_file)) {
  ## 尝试 F 盘中文名, 先 cp 为 ASCII
  src <- "F:/2026.8.16起博士课题返工/WGCNA_基因模块归属与kME_GS.csv"
  if (file.exists(src)) file.copy(src, wgcna_file)
}
wgcna <- read.csv(wgcna_file, stringsAsFactors = FALSE)
modules_4 <- c("turquoise", "brown", "red", "pink")
module_genes <- lapply(modules_4, function(m) {
  wgcna$Gene_Symbol[wgcna$Module == m]
})
names(module_genes) <- modules_4
message("4 模块基因数: ", paste(paste0(modules_4, "=", sapply(module_genes, length)), collapse=", "))

## ---- 2. STRING PPI: 268 候选基因 ----
message("\n=== 2. STRING PPI 网络 (268 候选基因) ===")
ppi_edges <- string_get_network(gene268)
message("STRING 返回 ", nrow(ppi_edges), " 条互作边")

if (nrow(ppi_edges) > 0) {
  ## 提取基因级别的边
  edges_df <- data.frame(
    source = ppi_edges$preferredName_A,
    target = ppi_edges$preferredName_B,
    score = ppi_edges$score,
    stringId_A = ppi_edges$stringId_A,
    stringId_B = ppi_edges$stringId_B,
    stringsAsFactors = FALSE
  )
  ## 去重 (STRING 可能返回双向)
  edges_df <- edges_df[!duplicated(apply(edges_df[, 1:2], 1, function(x) paste(sort(x), collapse = "_"))), ]
  write.csv(edges_df, file.path(BASE, "PPI_268_edges.csv"), row.names = FALSE)
  message("去重后边数: ", nrow(edges_df))

  ## PPI enrichment
  ppi_enrich <- string_get_enrichment(gene268)
  if (nrow(ppi_enrich) > 0) {
    message("PPI enrichment p-value: ", ppi_enrich$p_value[1])
  }

  ## 构建 igraph 网络
  g <- graph_from_data_frame(edges_df[, 1:2], directed = FALSE)
  E(g)$weight <- edges_df$score[match(paste(ends(g, E(g))[, 1], ends(g, E(g))[, 2], sep = "~"),
                                       paste(edges_df$source, edges_df$target, sep = "~"))]
  ## 修正 weight 匹配 (无向图, 边可能反序)
  edge_list <- as_edgelist(g, names = TRUE)
  for (i in seq_len(ecount(g))) {
    a <- edge_list[i, 1]
    b <- edge_list[i, 2]
    w <- edges_df$score[edges_df$source == a & edges_df$target == b]
    if (length(w) == 0) w <- edges_df$score[edges_df$source == b & edges_df$target == a]
    E(g)$weight[i] <- if (length(w) > 0) w[1] else 1
  }

  ## 网络统计
  n_nodes <- vcount(g)
  n_edges <- ecount(g)
  avg_degree <- mean(degree(g))
  n_isolated <- sum(degree(g) == 0)
  density <- edge_density(g)
  n_components <- components(g)$no
  largest_comp <- max(components(g)$csize)
  ppi_p <- if (nrow(ppi_enrich) > 0) ppi_enrich$p_value[1] else NA

  stats_txt <- sprintf(
"STRING PPI 网络统计 (268 候选基因)
================================
物种: Homo sapiens (9606)
置信度阈值: %d (medium confidence)
提交基因数: %d
网络节点数: %d
网络边数: %d
平均度: %.2f
孤立节点数: %d
网络密度: %.4f
连通分量数: %d
最大连通分量大小: %d
PPI enrichment p-value: %s

解读:
- PPI enrichment p < 0.05 表示候选基因间互作显著富集(非随机)
- 平均度越高 = 基因间互作越密集
- 孤立节点 = 在 STRING 中无已知互作伙伴(在该基因集内)
",
    STRING_SCORE, length(gene268), n_nodes, n_edges, avg_degree,
    n_isolated, density, n_components, largest_comp,
    if (is.na(ppi_p)) "N/A" else format(ppi_p, scientific = TRUE, digits = 4)
  )
  cat(stats_txt)
  writeLines(stats_txt, file.path(BASE, "PPI_268_network_stats.txt"))

  ## ---- 3. cytoHubba 拓扑指标 ----
  message("\n=== 3. cytoHubba 拓扑指标计算 ===")

  ## 只在最大连通分量上计算 (孤立节点不影响排名)
  g_main <- induced_subgraph(g, which(components(g)$membership == which.max(components(g)$csize)))

  message("最大连通分量: ", vcount(g_main), " 节点, ", ecount(g_main), " 边")

  ## 3a. MCC (Maximal Clique Centrality)
  message("  计算 MCC...")
  mcc_scores <- calc_MCC(g_main)
  mcc_rank <- sort(mcc_scores, decreasing = TRUE)

  ## 3b. Degree
  message("  计算 Degree...")
  deg_scores <- degree(g_main)
  deg_rank <- sort(deg_scores, decreasing = TRUE)

  ## 3c. Betweenness
  message("  计算 Betweenness...")
  bet_scores <- betweenness(g_main, normalized = TRUE)
  bet_rank <- sort(bet_scores, decreasing = TRUE)

  ## 3d. Closeness
  message("  计算 Closeness...")
  clo_scores <- closeness(g_main, normalized = TRUE)
  clo_rank <- sort(clo_scores, decreasing = TRUE)

  ## 3e. EPC
  message("  计算 EPC...")
  epc_scores <- calc_EPC(g_main)
  epc_rank <- sort(epc_scores, decreasing = TRUE)

  ## 3f. MNC
  message("  计算 MNC...")
  mnc_scores <- calc_MNC(g_main)
  mnc_rank <- sort(mnc_scores, decreasing = TRUE)

  ## 汇总排名表
  all_metrics <- data.frame(
    Gene = V(g_main)$name,
    MCC = mcc_scores[V(g_main)$name],
    Degree = deg_scores[V(g_main)$name],
    Betweenness = bet_scores[V(g_main)$name],
    Closeness = clo_scores[V(g_main)$name],
    EPC = epc_scores[V(g_main)$name],
    MNC = mnc_scores[V(g_main)$name],
    stringsAsFactors = FALSE
  )
  ## 添加排名列
  all_metrics$MCC_rank <- rank(-all_metrics$MCC, ties.method = "min")
  all_metrics$Degree_rank <- rank(-all_metrics$Degree, ties.method = "min")
  all_metrics$Betweenness_rank <- rank(-all_metrics$Betweenness, ties.method = "min")
  all_metrics$Closeness_rank <- rank(-all_metrics$Closeness, ties.method = "min")
  all_metrics$EPC_rank <- rank(-all_metrics$EPC, ties.method = "min")
  all_metrics$MNC_rank <- rank(-all_metrics$MNC, ties.method = "min")
  ## 多数票: Top20 中出现次数
  rank_cols <- c("MCC_rank", "Degree_rank", "Betweenness_rank", "Closeness_rank", "EPC_rank", "MNC_rank")
  all_metrics$Top20_count <- rowSums(all_metrics[, rank_cols] <= TOP_N)
  all_metrics <- all_metrics[order(-all_metrics$Top20_count, -all_metrics$MCC), ]

  ## 合并候选基因信息
  cand_info <- cand[match(all_metrics$Gene, cand$gene), c("logFC", "adj.P.Val")]
  all_metrics$logFC <- cand_info$logFC
  all_metrics$adj.P.Val <- cand_info$adj.P.Val
  ## 合并模块归属
  all_metrics$Module <- wgcna$Module[match(all_metrics$Gene, wgcna$Gene_Symbol)]

  write.csv(all_metrics, file.path(BASE, "cytoHubba_all_metrics.csv"), row.names = FALSE)

  ## Top20 per metric
  top20_list <- list(
    MCC = names(mcc_rank)[1:min(TOP_N, length(mcc_rank))],
    Degree = names(deg_rank)[1:min(TOP_N, length(deg_rank))],
    Betweenness = names(bet_rank)[1:min(TOP_N, length(bet_rank))],
    Closeness = names(clo_rank)[1:min(TOP_N, length(clo_rank))],
    EPC = names(epc_rank)[1:min(TOP_N, length(epc_rank))],
    MNC = names(mnc_rank)[1:min(TOP_N, length(mnc_rank))]
  )

  cat("\ncytoHubba Top 20 per metric:\n")
  for (m in names(top20_list)) {
    cat(sprintf("  %-12s: %s\n", m, paste(top20_list[[m]][1:10], collapse=", ")))
  }

  ## Hub 基因: 在 ≥2 个指标 Top20 中出现
  hub_genes <- all_metrics$Gene[all_metrics$Top20_count >= 2]
  hub_table <- all_metrics[all_metrics$Gene %in% hub_genes, ]
  write.csv(hub_table, file.path(BASE, "cytoHubba_hub_summary.csv"), row.names = FALSE)

  message("\nHub 基因 (>=2 指标 Top20): ", length(hub_genes), " 个")
  message("  ", paste(hub_genes, collapse = ", "))

  ## 全部6指标交集 (最高标准)
  hub_core <- all_metrics$Gene[all_metrics$Top20_count == 6]
  if (length(hub_core) > 0) {
    message("\n核心 Hub 基因 (6 指标全部 Top20): ", length(hub_core), " 个")
    message("  ", paste(hub_core, collapse = ", "))
  } else {
    message("\n核心 Hub 基因 (6 指标全部 Top20): 0 个 (放宽到 >=5)")
    hub_core <- all_metrics$Gene[all_metrics$Top20_count >= 5]
    if (length(hub_core) > 0) message("  ", paste(hub_core, collapse = ", "))
  }

  ## >=3 指标 (中间标准)
  hub_3plus <- all_metrics$Gene[all_metrics$Top20_count >= 3]
  message("\n>=3 指标 Top20 Hub 基因: ", length(hub_3plus), " 个")

  ## ---- 4. Hub 基因单基因 AUC 验证 ----
  message("\n=== 4. Hub 基因单基因 AUC 验证 ===")

  ## 训练集 AUC
  train_auc <- single_gene_auc(train_mat, train_labels, hub_genes)
  colnames(train_auc) <- c("Gene", "AUC_train", "p_train", "direction_train")
  message("训练集 AUC 计算完成: ", nrow(train_auc), " / ", length(hub_genes), " 基因")

  ## 验证集 AUC
  val_auc <- single_gene_auc(val_mat, val_labels, hub_genes)
  colnames(val_auc) <- c("Gene", "AUC_val", "p_val", "direction_val")
  message("验证集 AUC 计算完成: ", nrow(val_auc), " / ", length(hub_genes), " 基因")

  ## 合并
  hub_auc <- merge(train_auc, val_auc, by = "Gene", all = TRUE)
  ## 添加拓扑信息
  hub_auc <- merge(hub_auc, all_metrics[, c("Gene", "MCC", "Degree", "Betweenness", "Top20_count", "logFC", "Module")], by = "Gene", all.x = TRUE)
  hub_auc <- hub_auc[order(-hub_auc$Top20_count, -hub_auc$MCC), ]
  write.csv(hub_auc, file.path(BASE, "hub_gene_auc.csv"), row.names = FALSE)

  cat("\nHub 基因单基因 AUC:\n")
  print(hub_auc[, c("Gene", "AUC_train", "p_train", "AUC_val", "p_val", "direction_train", "direction_val", "Top20_count", "Module")], row.names = FALSE)

  ## ---- 5. 网络可视化 ----
  message("\n=== 5. 网络可视化 ===")

  ## 5a. 完整 PPI 网络图 (节点大小=MCC, 颜色=模块)
  png(file.path(BASE, "PPI_268_network.png"), width = 1600, height = 1200, res = 150)
  set.seed(42)
  ## 节点颜色: 按模块
  module_colors <- c(turquoise = "#00CED1", brown = "#8B4513", red = "#FF6347",
                      pink = "#FF69B4", grey = "#D3D3D3", yellow = "#FFD700",
                      blue = "#4169E1", green = "#32CD32", black = "#000000",
                      magenta = "#FF00FF", salmon = "#FA8072", cyan = "#00FFFF",
                      purple = "#800080", midnightblue = "#191970", greenyellow = "#ADFF2F",
                      tan = "#D2B48C")
  v_module <- wgcna$Module[match(V(g)$name, wgcna$Gene_Symbol)]
  v_module[is.na(v_module)] <- "grey"
  v_col <- module_colors[v_module]
  v_col[is.na(v_col)] <- "#D3D3D3"
  ## 节点大小: 按度
  v_size <- sqrt(degree(g)) * 2 + 1
  ## Hub 基因高亮
  v_frame <- ifelse(V(g)$name %in% hub_genes, "red", "grey80")
  v_label <- ifelse(V(g)$name %in% hub_genes, V(g)$name, NA)
  plot(g,
       layout = layout_with_fr(g),
       vertex.color = v_col,
       vertex.size = v_size,
       vertex.frame.color = v_frame,
       vertex.label = v_label,
       vertex.label.cex = 0.6,
       vertex.label.color = "black",
       edge.color = rgb(0.5, 0.5, 0.5, 0.3),
       edge.width = E(g)$weight / 200,
       main = "STRING PPI Network (268 Candidate Genes)")
  legend("topright", legend = c("Hub genes", paste0("Module: ", modules_4)),
         pch = 21, col = c("red", modules_4),
         pt.bg = c("white", module_colors[modules_4]),
         cex = 0.7, bty = "n")
  dev.off()
  message("PPI 网络图已保存")

  ## 5b. Hub 基因子网络图 (Top20 各指标 + Hub 基因)
  hub_subgenes <- unique(c(hub_genes, unlist(top20_list)))
  hub_subgenes <- intersect(hub_subgenes, V(g)$name)
  g_hub <- induced_subgraph(g, hub_subgenes)
  png(file.path(BASE, "cytoHubba_hub_top20_network.png"), width = 1600, height = 1200, res = 150)
  set.seed(42)
  v_module_h <- wgcna$Module[match(V(g_hub)$name, wgcna$Gene_Symbol)]
  v_module_h[is.na(v_module_h)] <- "grey"
  v_col_h <- module_colors[v_module_h]
  v_col_h[is.na(v_col_h)] <- "#D3D3D3"
  v_size_h <- sqrt(degree(g_hub)) * 3 + 2
  v_frame_h <- ifelse(V(g_hub)$name %in% hub_genes, "red", "grey80")
  v_label_h <- V(g_hub)$name
  plot(g_hub,
       layout = layout_with_fr(g_hub),
       vertex.color = v_col_h,
       vertex.size = v_size_h,
       vertex.frame.color = v_frame_h,
       vertex.label = v_label_h,
       vertex.label.cex = 0.5,
       vertex.label.color = "black",
       edge.color = rgb(0.3, 0.3, 0.3, 0.4),
       edge.width = E(g_hub)$weight / 200,
       main = "cytoHubba Hub Gene Subnetwork (Top20 + Hub)")
  dev.off()
  message("Hub 基因子网络图已保存")

  ## ---- 6. 4 个关键模块 PPI ----
  message("\n=== 6. 4 个关键模块 PPI ===")
  module_ppi_results <- list()
  for (m in modules_4) {
    mgenes <- module_genes[[m]]
    message("\n  模块 ", m, ": ", length(mgenes), " 基因")
    ## STRING 查询 (模块基因可能多, 分批)
    mppi <- string_get_network(mgenes)
    if (nrow(mppi) == 0) {
      message("    无互作边")
      next
    }
    medges <- data.frame(
      source = mppi$preferredName_A,
      target = mppi$preferredName_B,
      score = mppi$score,
      stringsAsFactors = FALSE
    )
    medges <- medges[!duplicated(apply(medges[, 1:2], 1, function(x) paste(sort(x), collapse = "_"))), ]
    module_ppi_results[[m]] <- medges
    message("    节点: ", length(unique(c(medges$source, medges$target))), " 边: ", nrow(medges))

    ## 模块内 Top hub (MCC + Degree)
    mg <- graph_from_data_frame(medges[, 1:2], directed = FALSE)
    E(mg)$weight <- medges$score
    mg_mcc <- calc_MCC(mg)
    mg_deg <- degree(mg)
    mg_top <- data.frame(
      Gene = V(mg)$name,
      MCC = mg_mcc[V(mg)$name],
      Degree = mg_deg[V(mg)$name],
      stringsAsFactors = FALSE
    )
    mg_top <- mg_top[order(-mg_top$MCC), ]
    kME_col <- paste0("kME_", m)
    mg_top$kME <- wgcna[[kME_col]][match(mg_top$Gene, wgcna$Gene_Symbol)]
    write.csv(mg_top[1:min(30, nrow(mg_top)), ], file.path(BASE, paste0("PPI_module_", m, "_top30hub.csv")), row.names = FALSE)
  }

  ## 合并 4 模块边表
  all_module_edges <- do.call(rbind, lapply(names(module_ppi_results), function(m) {
    cbind(Module = m, module_ppi_results[[m]])
  }))
  write.csv(all_module_edges, file.path(BASE, "PPI_4modules_edges.csv"), row.names = FALSE)

  ## ---- 7. 汇总输出 ----
  message("\n=== 7. 汇总 ===")
  summary_txt <- sprintf(
"STRING PPI + cytoHubba 核心基因分析汇总
========================================

1. 268 候选基因 PPI 网络
   - 提交基因: %d
   - 网络节点: %d (孤立: %d)
   - 互作边: %d
   - 平均度: %.2f
   - PPI enrichment p: %s
   - 最大连通分量: %d 节点

2. cytoHubba 6 指标 Top20
   - MCC Top5: %s
   - Degree Top5: %s
   - Betweenness Top5: %s
   - Closeness Top5: %s
   - EPC Top5: %s
   - MNC Top5: %s

3. Hub 基因 (>=2 指标 Top20): %d 个
   %s

4. 核心 Hub (6 指标全部 Top20): %d 个
   %s

5. Hub 基因单基因 AUC:
   - 训练集 AUC > 0.7 的 Hub 基因数: %d / %d
   - 验证集 AUC > 0.7 的 Hub 基因数: %d / %d
   - 双队列 AUC > 0.7 的 Hub 基因: %s
",
    length(gene268), n_nodes, n_isolated, n_edges, avg_degree,
    if (is.na(ppi_p)) "N/A" else format(ppi_p, scientific = TRUE, digits = 4),
    vcount(g_main),
    paste(names(mcc_rank)[1:5], collapse = ", "),
    paste(names(deg_rank)[1:5], collapse = ", "),
    paste(names(bet_rank)[1:5], collapse = ", "),
    paste(names(clo_rank)[1:5], collapse = ", "),
    paste(names(epc_rank)[1:5], collapse = ", "),
    paste(names(mnc_rank)[1:5], collapse = ", "),
    length(hub_genes),
    paste(hub_genes, collapse = ", "),
    length(hub_core),
    if (length(hub_core) > 0) paste(hub_core, collapse = ", ") else "(无, 见 >=5)",
    sum(hub_auc$AUC_train > 0.7, na.rm = TRUE), nrow(hub_auc),
    sum(hub_auc$AUC_val > 0.7, na.rm = TRUE), nrow(hub_auc),
    paste(hub_auc$Gene[hub_auc$AUC_train > 0.7 & hub_auc$AUC_val > 0.7], collapse = ", ")
  )
  cat(summary_txt)
  writeLines(summary_txt, file.path(BASE, "PPI_cytoHubba_summary.txt"))

} else {
  message("ERROR: STRING API 返回 0 条边, 请检查网络连接或基因名")
}

message("\n=== 完成 ===")
