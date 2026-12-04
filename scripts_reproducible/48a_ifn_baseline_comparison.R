# 48a_ifn_baseline_comparison.R
# IFN 评分基线对照 (审稿人风险缺口: 268 签名相对现成经典 IFN score 的增益何在)
#
# 三个已发表经典 IFN 评分 (全部基因列表可溯源):
#   IFN_Bennett2003 : Bennett et al. 2003 J Exp Med 197:711 (MSigDB M12175
#                     BENNETT_SYSTEMIC_LUPUS_ERYTHEMATOSUS 官方版本, 29 基因;
#                     第一代 SLE IFN signature, 与 Baechler 2003 高度重叠)
#   IFN_Feng2006    : Feng et al. 2006 Arthritis Rheum 54:2951 (PMID 16947629),
#                     5 基因 qPCR IFN score (LY6E/OAS1/OASL/MX1/ISG15),
#                     首个与 LN 活动性关联的 IFN 评分
#   IFN6_clinical   : 现代临床 IFN-I 标准六基因 (SIGLEC1/IFI27/IFI44L/IFIT1/
#                     ISG15/RSAD2), qPCR/NanoString 时代通用
#
# 三件套:
#   A. 共线性: 各队列 s268 vs 各 IFN score 的 Spearman/Pearson
#   B. 判别:   与 37d 主分析同口径的 LN vs 对照 AUC 对比
#              (GSE104948 SLE vs LD / 同平台 SLE vs 其他肾病 / MCD 阴性对照,
#               GSE99340 Tub, GSE93798 IgAN, GSE96804 DN, GSE112943 主验证,
#               GSE127797 单样本)
#   C. 治疗动态: GSE200306 配对 Bx1->Bx2 按反应组 delta + CR vs NR 组间比较
#
# 评分口径: 每样本全基因池 rank 比例 (0-1, 0.5=随机期望) 后基因集均值 —— 与
# 37d/44d 完全一致, 保证 s268 与 IFN score 在同一口径下可比。
#
# 输出: ifn_baseline_scores_cohorts.csv / ifn_baseline_collinearity.csv /
#       ifn_baseline_auc.csv / ifn_baseline_treatment_paired.csv /
#       ifn_baseline_treatment_scores.csv / ifn_baseline_paper.txt
setwd("C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59")
set.seed(2026)

cat("=== 1. 签名定义 ===\n")
cand <- read.csv("cand268.csv")
genes268 <- as.character(cand$gene)
sig5 <- c("IFI44", "ISG20", "GATA3", "PARP12", "TGFBI")

ifn_sets <- list(
  IFN_Bennett2003 = c("AGRN","APOBEC3B","CAMP","CKAP4","DEFA1","DEFA3","FPR2",
                      "IFI35","IFI44L","IFIT3","IFITM3","IRF7","ISG15","LGALS3BP",
                      "LY6E","MX1","MX2","OAS1","OAS2","OASL","PLSCR1","RNASE2",
                      "S100A8","SERPING1","STAT1","TAP1","TDRD7","TNFSF10","XAF1"),
  IFN_Feng2006    = c("LY6E","OAS1","OASL","MX1","ISG15"),
  IFN6_clinical   = c("SIGLEC1","IFI27","IFI44L","IFIT1","ISG15","RSAD2")
)
# 与 268 的重叠 (供机制解释: IFN 组分在 268 池内的占比)
for (nm in names(ifn_sets)) {
  ov <- intersect(ifn_sets[[nm]], genes268)
  cat(sprintf("%s: %d 基因, 与268重叠 %d (%s)\n", nm, length(ifn_sets[[nm]]),
              length(ov), paste(ov, collapse = ",")))
}
cat(sprintf("sig5 中 ISG: IFI44/ISG20/PARP12 共 3/5\n"))

# ---------- 2. 秩次评分 ----------
rank_frac <- function(X) {
  R <- apply(X, 2, function(v) rank(v, na.last = "keep") / sum(!is.na(v)))
  rownames(R) <- rownames(X); R
}
score_set <- function(rf, genes) {
  gs <- intersect(genes, rownames(rf))
  if (length(gs) < 2) return(rep(NA_real_, ncol(rf)))
  colMeans(rf[gs, , drop = FALSE], na.rm = TRUE)
}
score_all <- function(X) {
  rf <- rank_frac(X)
  out <- data.frame(s268 = score_set(rf, genes268), s5 = score_set(rf, sig5))
  for (nm in names(ifn_sets)) out[[nm]] <- score_set(rf, ifn_sets[[nm]])
  out
}
auc_wilcox <- function(x, y) {
  wt <- suppressWarnings(wilcox.test(x, y))
  c(AUC = as.numeric(wt$statistic) / (length(x) * length(y)), p = wt$p.value)
}

# ---------- 3. 五个疾病对照队列 (与 37d 同源同参) ----------
load_cohort <- function(mat_file, grp_file, label, plat_file = NULL) {
  X <- read.csv(mat_file, row.names = 1, check.names = FALSE)
  g <- read.csv(grp_file, fileEncoding = "UTF-8-BOM")
  common <- intersect(colnames(X), g$GSM)
  X <- X[, common, drop = FALSE]
  g <- g[match(common, g$GSM), , drop = FALSE]
  sc <- cbind(data.frame(cohort = label, sample = colnames(X), group = g$group), score_all(X))
  if (!is.null(plat_file)) {
    pl <- read.csv(plat_file, fileEncoding = "UTF-8-BOM")
    sc$platform <- pl$platform[match(sc$sample, pl$GSM)]
  } else sc$platform <- NA
  list(X = X, sc = sc)
}
coh <- list()
coh$GSE104948 <- load_cohort("disease_GSE104948_matrix.csv", "grp_GSE104948.csv",
                             "GSE104948", "plat_GSE104948.csv")
coh$GSE99340  <- load_cohort("disease_GSE99340_Tub175_matrix.csv", "grp_GSE99340_Tub.csv",
                             "GSE99340_Tub", "plat_GSE99340_Tub.csv")
coh$GSE93798  <- load_cohort("disease_GSE93798_matrix.csv", "grp_GSE93798.csv", "GSE93798")
coh$GSE96804  <- load_cohort("disease_GSE96804_matrix.csv", "grp_GSE96804.csv", "GSE96804")
coh$GSE127797 <- load_cohort("disease_GSE127797_matrix.csv", "grp_GSE127797.csv", "GSE127797")

scores_list <- lapply(coh, function(c) c$sc)
scores_df <- do.call(rbind, scores_list)
write.csv(scores_df, "ifn_baseline_scores_cohorts.csv", row.names = FALSE)
for (nm in names(coh)) {
  cv <- sapply(ifn_sets, function(gs) sum(gs %in% rownames(coh[[nm]]$X)))
  cat(sprintf("%s: IFN覆盖 Bennett=%d/29 Feng=%d/5 IFN6=%d/6\n", nm, cv[1], cv[2], cv[3]))
}

# ---------- 4. A. 共线性 ----------
cat("\n=== A. s268 vs IFN score 共线性 ===\n")
coll <- list()
for (nm in names(coh)) {
  sc <- coh[[nm]]$sc
  for (s in names(ifn_sets)) {
    ok <- !is.na(sc$s268) & !is.na(sc[[s]])
    ct_s <- suppressWarnings(cor.test(sc$s268[ok], sc[[s]][ok], method = "spearman", exact = FALSE))
    ct_p <- suppressWarnings(cor.test(sc$s268[ok], sc[[s]][ok], method = "pearson"))
    coll[[length(coll) + 1]] <- data.frame(
      cohort = nm, n = sum(ok), sig = s,
      spearman_rho = unname(ct_s$estimate), spearman_p = ct_s$p.value,
      pearson_r = unname(ct_p$estimate), pearson_p = ct_p$p.value)
  }
}
coll_df <- do.call(rbind, coll)
write.csv(coll_df, "ifn_baseline_collinearity.csv", row.names = FALSE)
print(coll_df, digits = 3)

# ---------- 5. B. 判别对比 (与 37d 主分析同口径) ----------
cat("\n=== B. LN vs 对照 AUC 对比 ===\n")
auc_rows <- list()
add_auc <- function(coh_name, sc, case, ctrl, analysis, platform = NA) {
  if (!is.na(platform)) sc <- sc[sc$platform == platform, ]
  for (s in c("s268", "s5", names(ifn_sets))) {
    x <- sc[[s]][sc$group %in% case]; y <- sc[[s]][sc$group %in% ctrl]
    if (length(x) < 3 || length(y) < 3) next
    r <- auc_wilcox(x, y)
    auc_rows <<- c(auc_rows, list(data.frame(
      analysis = analysis, cohort = coh_name, score = s,
      n_case = length(x), n_ctrl = length(y),
      AUC = r[["AUC"]], p = r[["p"]])))
  }
}
sc104 <- coh$GSE104948$sc
add_auc("GSE104948", sc104, "SLE", "LD", "SLE_vs_LD_fullplatform")
add_auc("GSE104948", sc104, "SLE",
        setdiff(unique(sc104$group), c("SLE", "LD", "TN")), "SLE_vs_otherKD_GPL24120", "GPL24120")
add_auc("GSE104948", sc104, "MCD", "LD", "MCD_vs_LD_GPL22945_negcontrol", "GPL22945")
add_auc("GSE99340", coh$GSE99340$sc, "SLE",
        setdiff(unique(coh$GSE99340$sc$group), c("SLE", "TN", "CD")),
        "SLE_vs_otherKD_Tub_GPL19184", "GPL19184")
add_auc("GSE93798", coh$GSE93798$sc, "IgAN", "Control", "IgAN_vs_Control")
add_auc("GSE96804", coh$GSE96804$sc, "DN", "Control", "DN_vs_Control")

# 主验证集 GSE112943 (14 LN vs 7 KC)
Xv <- read.csv("geo_search/GSE112943_kidney21_gene_matrix.csv", row.names = 1, check.names = FALSE)
Xv <- as.matrix(Xv); mode(Xv) <- "numeric"
scv <- score_all(Xv)
scv$group <- ifelse(grepl("^LN", colnames(Xv)), "LN", "KC")
scv$sample <- colnames(Xv); scv$cohort <- "GSE112943"; scv$platform <- NA
add_auc("GSE112943", scv, "LN", "KC", "LN_vs_KC_mainvalidation")

# GSE127797 单样本 (LN 41 vs 0.5 期望)
sc127 <- coh$GSE127797$sc
for (s in c("s268", "s5", names(ifn_sets))) {
  v <- sc127[[s]][!is.na(sc127[[s]])]
  st <- suppressWarnings(wilcox.test(v, mu = 0.5))
  auc_rows[[length(auc_rows) + 1]] <- data.frame(
    analysis = "LN41_vs_0.5_onesample", cohort = "GSE127797", score = s,
    n_case = length(v), n_ctrl = NA, AUC = mean(v), p = st$p.value)
}
auc_df <- do.call(rbind, auc_rows)
auc_df$padj <- p.adjust(auc_df$p, method = "BH")
write.csv(auc_df, "ifn_baseline_auc.csv", row.names = FALSE)
print(auc_df, digits = 3)

# AUC 差值 (268 - IFN) 汇总
cat("\n=== AUC 差值 (s268 - IFN) ===\n")
for (an in unique(auc_df$analysis[auc_df$score == "s268"])) {
  row268 <- auc_df$AUC[auc_df$analysis == an & auc_df$score == "s268"]
  for (s in names(ifn_sets)) {
    r2 <- auc_df$AUC[auc_df$analysis == an & auc_df$score == s]
    if (length(r2) == 1) cat(sprintf("%-34s s268=%.3f %s=%.3f diff=%+.3f\n",
                                     an, row268, s, r2, row268 - r2))
  }
}

# ---------- 6. C. 治疗纵向动态 (GSE200306, 与 44d 同源同参) ----------
cat("\n=== C. 治疗配对动态 ===\n")
expr <- read.csv("geo_search/GSE200306_expr_clean.csv", check.names = FALSE, row.names = 1)
Xt <- as.matrix(expr); mode(Xt) <- "numeric"
cl <- read.csv("GSE200306_clinical_full.csv", check.names = FALSE, stringsAsFactors = FALSE)
cl$patient[cl$source == "Healthy Control"] <- NA
is_g <- grepl("XNG|YG", cl$title) & cl$source == "Healthy Control"
is_t <- !is_g & cl$source == "Healthy Control"
cl$compartment[is_g] <- "glomeruli"; cl$compartment[is_t] <- "tubulointerstitium"
cl$response3 <- ifelse(cl$response_group == "", NA, toupper(substr(cl$response_group, 1, 1)))
cl$response3 <- factor(cl$response3, levels = c("C", "P", "N"))
rownames(cl) <- cl$gsm
cl <- cl[colnames(Xt), ]
cl$sample_id <- cl$gsm

rf_t <- rank_frac(Xt)
sct <- data.frame(sample_id = cl$gsm, patient = cl$patient, biopsy = cl$biopsy,
                  compartment = cl$compartment, response = cl$response3)
sct$s268_58 <- score_set(rf_t, intersect(toupper(genes268), rownames(Xt)))
for (nm in names(ifn_sets)) sct[[nm]] <- score_set(rf_t, ifn_sets[[nm]])
write.csv(sct, "ifn_baseline_treatment_scores.csv", row.names = FALSE)
cat("panel覆盖: s268_58 =", sum(toupper(genes268) %in% rownames(Xt)),
    "| IFN:", sapply(ifn_sets, function(gs) sum(gs %in% rownames(Xt))), "\n")
cat("Bennett 在 panel 内:", paste(intersect(ifn_sets$IFN_Bennett2003, rownames(Xt)), collapse = ","), "\n")

tp <- list()
for (s in c("s268_58", names(ifn_sets))) {
  for (comp in c("glomeruli", "both")) {
    for (rsp in c("C", "P", "N")) {
      keep <- sct$biopsy == "first" & sct$response == rsp & !is.na(sct$patient)
      keep2 <- sct$biopsy == "second" & sct$response == rsp & !is.na(sct$patient)
      if (comp != "both") {
        keep <- keep & sct$compartment == comp
        keep2 <- keep2 & sct$compartment == comp
      }
      p1 <- sct$patient[keep]; p2 <- sct$patient[keep2]
      common <- intersect(p1, p2)
      if (length(common) < 5) next
      v1 <- sct[[s]][keep][match(common, p1)]
      v2 <- sct[[s]][keep2][match(common, p2)]
      if (sum(!is.na(v1)) < 5 || sum(!is.na(v2)) < 5) next
      pw <- suppressWarnings(wilcox.test(v1, v2, paired = TRUE))
      tp[[length(tp) + 1]] <- data.frame(
        score = s, compartment = comp, response = rsp, n_pairs = length(common),
        mean_Bx1 = round(mean(v1), 3), mean_Bx2 = round(mean(v2), 3),
        mean_delta = round(mean(v2 - v1), 3),
        paired_p = signif(pw$p.value, 3))
    }
  }
  # CR vs NR delta 组间 (both 隔室, 每患者两隔室平均)
  d <- c(); grps <- c()
  for (p in unique(sct$patient[!is.na(sct$patient)])) {
    v1 <- sct[[s]][sct$patient == p & sct$biopsy == "first"]
    v2 <- sct[[s]][sct$patient == p & sct$biopsy == "second"]
    if (length(v1) > 0 && length(v2) > 0 && sum(!is.na(v1)) > 0 && sum(!is.na(v2)) > 0) {
      d <- c(d, mean(v2, na.rm = TRUE) - mean(v1, na.rm = TRUE))
      grps <- c(grps, as.character(unique(sct$response[sct$patient == p & !is.na(sct$response)])[1]))
    }
  }
  ok <- !is.na(grps) & !is.na(d)
  pn <- if (all(c("C", "N") %in% grps[ok])) signif(wilcox.test(d[ok][grps[ok] == "C"], d[ok][grps[ok] == "N"])$p.value, 3) else NA
  kw <- try(suppressWarnings(kruskal.test(d[ok] ~ grps[ok])), silent = TRUE)
  tp[[length(tp) + 1]] <- data.frame(
    score = s, compartment = "both_delta_between", response = "CR_vs_NR",
    n_pairs = sum(ok),
    mean_Bx1 = round(mean(d[ok][grps[ok] == "C"]), 3),
    mean_Bx2 = round(mean(d[ok][grps[ok] == "N"]), 3),
    mean_delta = NA, paired_p = pn)
  tp[[length(tp) + 1]] <- data.frame(
    score = s, compartment = "both_delta_KW", response = "C_vs_P_vs_N",
    n_pairs = sum(ok),
    mean_Bx1 = NA, mean_Bx2 = NA, mean_delta = NA,
    paired_p = if (inherits(kw, "try-error")) NA else signif(kw$p.value, 3))
}
tp_df <- do.call(rbind, tp)
write.csv(tp_df, "ifn_baseline_treatment_paired.csv", row.names = FALSE)
print(tp_df, digits = 3)

cat("\n全部完成\n")
