## 52b_disease_specificity_full_ci.R
## 扩展脚本 52：为疾病特异性 45 项对照中的全部 44 项两样本比较计算分层 bootstrap 95% CI
## 同口径（与脚本 52 逐字一致）：B = 1000，seed = 123，分层重采样（病例/对照各自有放回），取 2.5%/97.5% 分位数
## 输入： disease_specificity_scores.csv（每样本 s268/s5 等评分；F 盘副本与旧工作区字节一致）
## 输出： repro_smoke/disease_specificity_stratified_ci_full.csv（ASCII 路径，后 cp 至 F 盘）
##       另附 GSE112943 上调/下调子集的 AUC + 分层 bootstrap CI + Wilcoxon P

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
get_scores <- function(cohort, case_groups, ctrl_groups, score_col, platform = NULL) {
  d <- sc[sc$cohort == cohort, ]
  if (!is.null(platform)) d <- d[d$platform == platform, ]
  list(case = d[[score_col]][d$group %in% case_groups],
       ctrl = d[[score_col]][d$group %in% ctrl_groups])
}

kd9 <- c("IgAN", "RPGN", "MGN", "FSGS", "HTN", "MCD", "DN", "FSGS_MCD", "TMD")
kd8 <- c("IgAN", "MGN", "FSGS", "HTN", "MCD", "DN", "FSGS_MCD", "TMD")   # 不含 RPGN

## 44 项，顺序与 disease_specificity_stats.csv 第 1–44 行一致（第 45 行为单样本检验，无 CI 定义）
specs <- list(
  list(no=1,  id="GSE104948_full_SLE_vs_LD",           co="GSE104948",    case="SLE",       ctrl="LD",       plat=NULL),
  list(no=2,  id="GSE104948_full_IgAN_vs_LD",          co="GSE104948",    case="IgAN",      ctrl="LD",       plat=NULL),
  list(no=3,  id="GSE104948_full_RPGN_vs_LD",          co="GSE104948",    case="RPGN",      ctrl="LD",       plat=NULL),
  list(no=4,  id="GSE104948_full_MGN_vs_LD",           co="GSE104948",    case="MGN",       ctrl="LD",       plat=NULL),
  list(no=5,  id="GSE104948_full_FSGS_vs_LD",          co="GSE104948",    case="FSGS",      ctrl="LD",       plat=NULL),
  list(no=6,  id="GSE104948_full_HTN_vs_LD",           co="GSE104948",    case="HTN",       ctrl="LD",       plat=NULL),
  list(no=7,  id="GSE104948_full_MCD_vs_LD",           co="GSE104948",    case="MCD",       ctrl="LD",       plat=NULL),
  list(no=8,  id="GSE104948_full_DN_vs_LD",            co="GSE104948",    case="DN",        ctrl="LD",       plat=NULL),
  list(no=9,  id="GSE104948_full_FSGS_MCD_vs_LD",      co="GSE104948",    case="FSGS_MCD",  ctrl="LD",       plat=NULL),
  list(no=10, id="GSE104948_full_TMD_vs_LD",           co="GSE104948",    case="TMD",       ctrl="LD",       plat=NULL),
  list(no=11, id="GSE104948_GPL24120_SLE_vs_otherKD",  co="GSE104948",    case="SLE",       ctrl=kd9,        plat="GPL24120"),
  list(no=12, id="GSE104948_GPL22945_RPGN_vs_LD_TN",   co="GSE104948",    case="RPGN",      ctrl=c("LD","TN"), plat="GPL22945"),
  list(no=13, id="GSE104948_GPL24120_SLE_vs_IgAN",     co="GSE104948",    case="SLE",       ctrl="IgAN",     plat="GPL24120"),
  list(no=14, id="GSE104948_GPL24120_SLE_vs_MGN",      co="GSE104948",    case="SLE",       ctrl="MGN",      plat="GPL24120"),
  list(no=15, id="GSE104948_GPL24120_SLE_vs_HTN",      co="GSE104948",    case="SLE",       ctrl="HTN",      plat="GPL24120"),
  list(no=16, id="GSE104948_GPL24120_SLE_vs_MCD",      co="GSE104948",    case="SLE",       ctrl="MCD",      plat="GPL24120"),
  list(no=17, id="GSE104948_GPL24120_SLE_vs_FSGS",     co="GSE104948",    case="SLE",       ctrl="FSGS",     plat="GPL24120"),
  list(no=18, id="GSE104948_GPL24120_SLE_vs_DN",       co="GSE104948",    case="SLE",       ctrl="DN",       plat="GPL24120"),
  list(no=19, id="GSE104948_GPL22945_RPGN_vs_LD",      co="GSE104948",    case="RPGN",      ctrl="LD",       plat="GPL22945"),
  list(no=20, id="GSE104948_GPL22945_DN_vs_LD",        co="GSE104948",    case="DN",        ctrl="LD",       plat="GPL22945"),
  list(no=21, id="GSE104948_GPL22945_FSGS_vs_LD",      co="GSE104948",    case="FSGS",      ctrl="LD",       plat="GPL22945"),
  list(no=22, id="GSE104948_GPL22945_FSGS_MCD_vs_LD",  co="GSE104948",    case="FSGS_MCD",  ctrl="LD",       plat="GPL22945"),
  list(no=23, id="GSE104948_GPL22945_MCD_vs_LD",       co="GSE104948",    case="MCD",       ctrl="LD",       plat="GPL22945"),
  list(no=24, id="GSE99340_Tub_SLE_vs_otherKD",        co="GSE99340_Tub", case="SLE",       ctrl=kd9,        plat=NULL),
  list(no=25, id="GSE99340_Tub19184_SLE_vs_otherKD",   co="GSE99340_Tub", case="SLE",       ctrl=kd8,        plat="GPL19184"),
  list(no=26, id="GSE99340_Tub19184_SLE_vs_IgAN",      co="GSE99340_Tub", case="SLE",       ctrl="IgAN",     plat="GPL19184"),
  list(no=27, id="GSE99340_Tub19184_SLE_vs_DN",        co="GSE99340_Tub", case="SLE",       ctrl="DN",       plat="GPL19184"),
  list(no=28, id="GSE99340_Tub19184_SLE_vs_MGN",       co="GSE99340_Tub", case="SLE",       ctrl="MGN",      plat="GPL19184"),
  list(no=29, id="GSE99340_Tub19184_SLE_vs_HTN",       co="GSE99340_Tub", case="SLE",       ctrl="HTN",      plat="GPL19184"),
  list(no=30, id="GSE99340_Tub19184_SLE_vs_FSGS",      co="GSE99340_Tub", case="SLE",       ctrl="FSGS",     plat="GPL19184"),
  list(no=31, id="GSE99340_Tub19184_SLE_vs_MCD",       co="GSE99340_Tub", case="SLE",       ctrl="MCD",      plat="GPL19184"),
  list(no=32, id="GSE99340_Tub19184_SLE_vs_TMD",       co="GSE99340_Tub", case="SLE",       ctrl="TMD",      plat="GPL19184"),
  list(no=33, id="GSE99340_Tub_SLE_vs_TN_CD",          co="GSE99340_Tub", case="SLE",       ctrl=c("TN","CD"), plat=NULL),
  list(no=34, id="GSE99340_Tub_DN_vs_TN_CD",           co="GSE99340_Tub", case="DN",        ctrl=c("TN","CD"), plat=NULL),
  list(no=35, id="GSE99340_Tub_MCD_vs_TN_CD",          co="GSE99340_Tub", case="MCD",       ctrl=c("TN","CD"), plat=NULL),
  list(no=36, id="GSE99340_Tub_TMD_vs_TN_CD",          co="GSE99340_Tub", case="TMD",       ctrl=c("TN","CD"), plat=NULL),
  list(no=37, id="GSE99340_Tub_HTN_vs_TN_CD",          co="GSE99340_Tub", case="HTN",       ctrl=c("TN","CD"), plat=NULL),
  list(no=38, id="GSE99340_Tub_IgAN_vs_TN_CD",         co="GSE99340_Tub", case="IgAN",      ctrl=c("TN","CD"), plat=NULL),
  list(no=39, id="GSE99340_Tub_FSGS_vs_TN_CD",         co="GSE99340_Tub", case="FSGS",      ctrl=c("TN","CD"), plat=NULL),
  list(no=40, id="GSE99340_Tub_MGN_vs_TN_CD",          co="GSE99340_Tub", case="MGN",       ctrl=c("TN","CD"), plat=NULL),
  list(no=41, id="GSE99340_Tub_FSGS_MCD_vs_TN_CD",     co="GSE99340_Tub", case="FSGS_MCD",  ctrl=c("TN","CD"), plat=NULL),
  list(no=42, id="GSE99340_Tub_RPGN_vs_TN_CD",         co="GSE99340_Tub", case="RPGN",      ctrl=c("TN","CD"), plat=NULL),
  list(no=43, id="GSE93798_IgAN_vs_Control",           co="GSE93798",     case="IgAN",      ctrl="Control",  plat=NULL),
  list(no=44, id="GSE96804_DN_vs_Control",             co="GSE96804",     case="DN",        ctrl="Control",  plat=NULL)
)

res <- data.frame()
for (sp in specs) {
  g <- get_scores(sp$co, sp$case, sp$ctrl, "s268", sp$plat)
  obs <- auc_mw(g$case, g$ctrl)
  ci  <- boot_strat_auc(g$case, g$ctrl)
  res <- rbind(res, data.frame(
    row_no = sp$no, analysis = sp$id,
    n_case = length(g$case), n_ctrl = length(g$ctrl),
    AUC_obs = round(obs, 4),
    CI_lo = round(ci[1], 4), CI_hi = round(ci[2], 4),
    row.names = NULL))
}
print(res, row.names = FALSE)
write.csv(res, "repro_smoke/disease_specificity_stratified_ci_full.csv", row.names = FALSE)
cat("\nsaved: repro_smoke/disease_specificity_stratified_ci_full.csv\n")

## ---------- 附：GSE112943 上调/下调子集（主验证段，14d 同一打分口径）----------
X <- read.csv("geo_search/GSE112943_kidney21_gene_matrix.csv", row.names = 1, check.names = FALSE)
sig <- read.csv("repro_smoke/validation_signature_genes.csv", check.names = FALSE)
up   <- sig$gene[sig$logFC > 0]; down <- sig$gene[sig$logFC < 0]
up   <- up[up %in% rownames(X)];  down <- down[down %in% rownames(X)]
grp  <- c(rep("KC", 7), rep("LN", 14))
stopifnot(all(colnames(X) == c(paste0("KC", 1:7), paste0("LN", 1:14))))

sub_up <- apply(X, 2, function(x)  mean(rank(x)[rownames(X) %in% up]))    # 上调子集：均值越高越像 LN
sub_dn <- apply(X, 2, function(x) -mean(rank(x)[rownames(X) %in% down]))  # 下调子集：取负使方向一致（LN 下调 -> 分数高）

sub_res <- data.frame()
for (nm in c("up", "down")) {
  s <- if (nm == "up") sub_up else sub_dn
  cs <- s[grp == "LN"]; ct <- s[grp == "KC"]
  obs <- auc_mw(cs, ct)
  ci  <- boot_strat_auc(cs, ct)
  pv  <- suppressWarnings(wilcox.test(cs, ct)$p.value)
  sub_res <- rbind(sub_res, data.frame(
    subset = nm, n_gene = if (nm == "up") length(up) else length(down),
    n_case = length(cs), n_ctrl = length(ct),
    AUC_obs = round(obs, 4), CI_lo = round(ci[1], 4), CI_hi = round(ci[2], 4),
    wilcox_p = signif(pv, 4), row.names = NULL))
}
cat("\n--- GSE112943 up/down subsets ---\n")
print(sub_res, row.names = FALSE)
write.csv(sub_res, "repro_smoke/gse112943_updown_subset_ci.csv", row.names = FALSE)
cat("\nsaved: repro_smoke/gse112943_updown_subset_ci.csv\n")
cat("\nR version:", R.version.string, "\n")
