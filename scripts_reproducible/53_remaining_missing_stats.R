## 53_remaining_missing_stats.R
## Purpose: fill all remaining [missing] marks in Results draft with REAL computations
##   (a) pseudo-signature AUC 95% CI (tub34, glom11) on GSE112943 - stratified bootstrap
##   (b) module activity AUC 95% CI (turquoise/brown/red/pink) - stratified bootstrap
##   (c) KW H(4) + epsilon^2 for 4 functional axes across 5 subtypes (96 samples)
##   (d) Fisher z 95% CI for immune-pattern correlations (C1/C3/C4, n = 21 features)
##   (e) Clopper-Pearson 95% CI for concordance rates 77.9% (2211/2838), 76.7% (23/30)
## Output: repro_smoke/remaining_missing_stats.csv (+ console)

setwd("C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59")

X <- read.csv("geo_search/GSE112943_kidney21_gene_matrix.csv", row.names = 1, check.names = FALSE)
grp <- c(rep("KC", 7), rep("LN", 14))
stopifnot(all(colnames(X) == c(paste0("KC", 1:7), paste0("LN", 1:14))))

auc_mw <- function(case, ctrl) {
  W <- suppressWarnings(wilcox.test(case, ctrl)$statistic)
  as.numeric(W) / (length(case) * length(ctrl))
}
boot_strat_auc <- function(case, ctrl, B = 1000, seed = 123) {
  set.seed(seed); a <- numeric(B)
  for (b in seq_len(B)) {
    a[b] <- auc_mw(sample(case, length(case), replace = TRUE),
                   sample(ctrl, length(ctrl), replace = TRUE))
  }
  quantile(a, c(0.025, 0.975), na.rm = TRUE)
}
score_meanrank <- function(Xm, gs) {
  gs <- gs[gs %in% rownames(Xm)]
  R <- apply(Xm, 2, rank)
  colMeans(R[gs, , drop = FALSE])
}

res <- data.frame()

## ---- (a) pseudo-signature AUC CI (markers identical to 14e) ----
glom <- c("NPHS1","NPHS2","PODXL","WT1","SYNPO","SYNPO2","PLCE1","PLA2R1","CD2AP","PTPRO","KIRREL")
tub_all <- c("UMOD","LRP2","CUBN","SLC22A6","SLC22A8","SLC22A2","SLC22A11","SLC34A1",
             "SLC12A1","SLC12A3","AQP1","AQP2","AQP3","SLC5A2","SLC13A1","SLC3A1",
             "SLC7A13","SLC6A19","SLC6A20","SLC27A2","GATM","GSTA1","GSTA2","ALDOB",
             "PCK1","FABP1","KCNJ1","ATP6V0A4","SLC26A4","SLC4A1","HNF4A","SLC12A7",
             "SLC5A1","SLC5A8")
for (nm in c("tub34_pseudo", "glom11_pseudo")) {
  gs <- if (nm == "tub34_pseudo") tub_all else glom
  s <- score_meanrank(X, gs)
  obs <- auc_mw(s[grp == "LN"], s[grp == "KC"])
  ci  <- boot_strat_auc(s[grp == "LN"], s[grp == "KC"])
  res <- rbind(res, data.frame(item = nm, stat = "AUC", obs = round(obs, 4),
    ci_lo = round(ci[1], 4), ci_hi = round(ci[2], 4), extra = length(gs)))
}

## ---- (b) module activity AUC CI ----
load("wgcna_train55.RData")   # Xf, moduleColors
for (m in c("turquoise", "brown", "red", "pink")) {
  gs <- colnames(Xf)[moduleColors == m]
  s <- score_meanrank(X, gs)
  obs <- auc_mw(s[grp == "LN"], s[grp == "KC"])
  ci  <- boot_strat_auc(s[grp == "LN"], s[grp == "KC"])
  res <- rbind(res, data.frame(item = paste0("activity_", m), stat = "AUC",
    obs = round(obs, 4), ci_lo = round(ci[1], 4), ci_hi = round(ci[2], 4),
    extra = sum(gs %in% rownames(X))))
}

## ---- (c) KW H(4) + epsilon^2 for 4 axes ----
sub <- read.csv("subtype_chronicity_scores.csv", check.names = FALSE)
axes <- c("IFN_268", "GZMK_CD8", "Fibrosis_EMT", "Myeloid_SAM")
k <- length(unique(sub$subtype)); n <- nrow(sub)
for (ax in axes) {
  kt <- kruskal.test(sub[[ax]], sub$subtype)
  H <- unname(kt$statistic); df <- unname(kt$parameter); p <- kt$p.value
  eps2 <- (H - k + 1) / (n - k)
  res <- rbind(res, data.frame(item = paste0("KW_", ax), stat = "H",
    obs = round(H, 3), ci_lo = NA, ci_hi = NA,
    extra = sprintf("df=%d, p=%.3g, epsilon2=%.3f, n=%d", df, p, eps2, n)))
}

## ---- (d) Fisher z CI for immune-pattern correlations (n = 21 features) ----
nf <- 21
for (cc in c(C1 = 0.686, C3 = 0.758, C4 = 0.689)) {
  z <- atanh(cc); se <- 1 / sqrt(nf - 3)
  lo <- tanh(z - 1.96 * se); hi <- tanh(z + 1.96 * se)
  res <- rbind(res, data.frame(item = paste0("immune_pattern_r_", names(cc)[1]),
    stat = "r", obs = cc, ci_lo = round(lo, 3), ci_hi = round(hi, 3),
    extra = sprintf("n_features=%d", nf)))
}

## ---- (e) Clopper-Pearson CI for concordance rates ----
for (cc in list(list("sc_label_concordance", 2211, 2838), list("tf_top30_concordance", 23, 30))) {
  bt <- binom.test(cc[[2]], cc[[3]])
  res <- rbind(res, data.frame(item = cc[[1]], stat = "proportion",
    obs = round(cc[[2]] / cc[[3]], 4), ci_lo = round(bt$conf.int[1], 4),
    ci_hi = round(bt$conf.int[2], 4), extra = sprintf("%d/%d", cc[[2]], cc[[3]])))
}

print(res, right = FALSE)
write.csv(res, "repro_smoke/remaining_missing_stats.csv", row.names = FALSE)
cat("saved: repro_smoke/remaining_missing_stats.csv\n")
