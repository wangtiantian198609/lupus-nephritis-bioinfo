# 61c_control_baseline_crosscheck.R
# 对照基线假设的实测检验（探索性）
#
# 待检验假设 H1：GSE98422 判别 AUC 偏低（0.721）是因对照为肾癌旁组织、基线炎症抬升所致。
# 检验方式：跨队列比较各队列【对照侧】的 268 签名秩次评分分布。
#   若 H1 成立：GSE98422 healthy（癌旁）应显著高于 GSE104948 LD（活体供肾）。
#   若 H1 不成立：两类对照评分分布应接近重合。
# 同时给出【病例侧】跨队列分布，用于说明跨队列绝对分数的可比性边界。
#
# 口径说明：所有队列均为"样本内秩次比例"（随机期望 0.5），但基因池/平台不同，
#          跨队列绝对分数仅作探索性比较，不作确证性检验。
set.seed(123)

BASE <- "C:/Users/Administrator/AppData/Local/Temp/gse98422_in"
OUT  <- "C:/Users/Administrator/AppData/Local/Temp/gse98422_out"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

sc984 <- read.csv(file.path(OUT, "gse98422_sample_scores.csv"), stringsAsFactors = FALSE)
ds    <- read.csv(file.path(BASE, "disease_specificity_scores.csv"), stringsAsFactors = FALSE)
g112  <- read.csv(file.path(BASE, "p1_gse112943_sample_scores.csv"), stringsAsFactors = FALSE)

# ---------- 构造跨队列对照组集合 ----------
ctrl <- list(
  "GSE98422_healthy(癌旁)"   = sc984$s268[sc984$group == "healthy"],
  "GSE112943_KC(未细分)"     = g112$s268[g112$label == "KC"],
  "GSE104948_LD(活体供肾)"   = ds$s268[ds$cohort == "GSE104948" & ds$group == "LD"],
  "GSE96804_Control(癌旁)"   = ds$s268[ds$cohort == "GSE96804"  & ds$group == "Control"],
  "GSE93798_Control"         = ds$s268[ds$cohort == "GSE93798"  & ds$group == "Control"]
)
case <- list(
  "GSE98422_LN"     = sc984$s268[sc984$group == "LN"],
  "GSE112943_LN"    = g112$s268[g112$label == "LN"],
  "GSE127797_LN"    = ds$s268[ds$cohort == "GSE127797" & ds$group == "LN"],
  "GSE104948_SLE"   = ds$s268[ds$cohort == "GSE104948" & ds$group == "SLE"]
)

desc <- function(L, kind) {
  data.frame(side = kind, set = names(L), n = sapply(L, length),
             median = sapply(L, median), mean = sapply(L, mean),
             q25 = sapply(L, function(v) quantile(v, .25)),
             q75 = sapply(L, function(v) quantile(v, .75)),
             stringsAsFactors = FALSE)
}
d <- rbind(desc(ctrl, "对照侧"), desc(case, "病例侧"))
print(d, digits = 4, row.names = FALSE)

# ---------- 对照侧两两比较 ----------
pw <- function(L, lab) {
  nm <- names(L); out <- list()
  for (i in seq_along(nm)) for (j in seq_along(nm)) {
    if (i >= j) next
    a <- L[[i]]; b <- L[[j]]
    wt <- suppressWarnings(wilcox.test(a, b, exact = FALSE))
    U <- as.numeric(wt$statistic)
    out[[length(out) + 1]] <- data.frame(
      side = lab, set_a = nm[i], set_b = nm[j],
      n_a = length(a), n_b = length(b),
      median_a = median(a), median_b = median(b),
      AUC = U / (length(a) * length(b)),
      p = wt$p.value, stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}
res <- rbind(pw(ctrl, "对照侧"), pw(case, "病例侧"))
print(res, digits = 4, row.names = FALSE)

write.csv(d,   file.path(OUT, "cross_cohort_baseline_desc.csv"), row.names = FALSE)
write.csv(res, file.path(OUT, "cross_cohort_baseline_pairs.csv"), row.names = FALSE)
cat("\nDONE\n")
