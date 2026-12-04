## 52_disease_specificity_stratified_ci.R
## Purpose: stratified bootstrap 95% CI (B=1000, seed=123, 2.5%/97.5% percentiles)
##          for the 7 disease-specificity AUC comparisons flagged in Results draft
## Input:   F:/2026.8.16.../disease_specificity_scores.csv (per-sample s268/s5 scores)
## Output:  repro_smoke/disease_specificity_stratified_ci.csv (ASCII workspace, then cp)

setwd("C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59")

sc <- read.csv("disease_specificity_scores.csv", check.names = FALSE)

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

get_scores <- function(cohort, case_groups, ctrl_groups, score_col,
                       platform = NULL) {
  d <- sc[sc$cohort == cohort, ]
  if (!is.null(platform)) d <- d[d$platform == platform, ]
  list(case = d[[score_col]][d$group %in% case_groups],
       ctrl = d[[score_col]][d$group %in% ctrl_groups])
}

kd <- c("IgAN", "RPGN", "MGN", "FSGS", "HTN", "MCD", "DN", "FSGS_MCD", "TMD")

specs <- list(
  list(id = "GSE104948_GPL22945_MCD_vs_LD",     cohort = "GSE104948",   case = "MCD",  ctrl = "LD",      score = "s268", plat = "GPL22945"),
  list(id = "GSE104948_GPL24120_SLE_vs_IgAN",   cohort = "GSE104948",   case = "SLE",  ctrl = "IgAN",    score = "s268", plat = "GPL24120"),
  list(id = "GSE104948_GPL24120_SLE_vs_otherKD_s268", cohort = "GSE104948", case = "SLE", ctrl = kd,     score = "s268", plat = "GPL24120"),
  list(id = "GSE104948_GPL24120_SLE_vs_otherKD_s5",   cohort = "GSE104948", case = "SLE", ctrl = kd,     score = "s5",   plat = "GPL24120"),
  list(id = "GSE99340_Tub_SLE_vs_otherKD",      cohort = "GSE99340_Tub", case = "SLE", ctrl = kd,        score = "s268", plat = NULL),
  list(id = "GSE93798_IgAN_vs_Control",         cohort = "GSE93798",    case = "IgAN", ctrl = "Control", score = "s268", plat = NULL),
  list(id = "GSE96804_DN_vs_Control_s268",      cohort = "GSE96804",    case = "DN",   ctrl = "Control", score = "s268", plat = NULL),
  list(id = "GSE96804_DN_vs_Control_s5",        cohort = "GSE96804",    case = "DN",   ctrl = "Control", score = "s5",   plat = NULL)
)

res <- data.frame()
for (sp in specs) {
  g <- get_scores(sp$cohort, sp$case, sp$ctrl, sp$score, sp$plat)
  obs <- auc_mw(g$case, g$ctrl)
  ci  <- boot_strat_auc(g$case, g$ctrl)
  res <- rbind(res, data.frame(
    analysis = sp$id, score = sp$score,
    n_case = length(g$case), n_ctrl = length(g$ctrl),
    AUC_obs = round(obs, 4),
    strat_CI_lo = round(ci[1], 4), strat_CI_hi = round(ci[2], 4),
    row.names = NULL))
}
print(res)
write.csv(res, "repro_smoke/disease_specificity_stratified_ci.csv", row.names = FALSE)
cat("saved: repro_smoke/disease_specificity_stratified_ci.csv\n")
