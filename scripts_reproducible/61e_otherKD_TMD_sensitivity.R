# ==========================================================
# 61e — GSE104948 / GPL24120 内 SLE vs pooled-other-KD sensitivity
#        A original 88 (TMD included)
#        B drop TMD  -> 85
#        C drop DN   -> 83
#        D drop TMD + DN -> 80
#   Reuses 37d compare() logic: Wilcoxon rank-sum, AUC = U/(nx*ny)
# ==========================================================
IN  <- "C:/Users/Administrator/AppData/Local/Temp/gse98422_in"
OUT <- "C:/Users/Administrator/AppData/Local/Temp/otherkd_sens"

sc <- read.csv(file.path(IN, "disease_specificity_scores.csv"), stringsAsFactors = FALSE)
sc <- sc[sc$cohort == "GSE104948", ]
sc24120 <- sc[sc$platform == "GPL24120", ]

cat(sprintf("GSE104948 total n=%d ; GPL24120 subset n=%d\n", nrow(sc), nrow(sc24120)))
print(table(sc24120$group))

cat("\n=== platform x group cross-tab (GEO platform_id) ===\n")
print(table(sc$platform, sc$group))
cat("\ncol sums:\n"); print(colSums(table(sc$platform, sc$group)))
cat("row sums:\n");   print(rowSums(table(sc$platform, sc$group)))

compare2 <- function(dat, case, ctrl) {
  x  <- dat$s268[dat$group %in% case]; y  <- dat$s268[dat$group %in% ctrl]
  x5 <- dat$s5[dat$group %in% case];   y5 <- dat$s5[dat$group %in% ctrl]
  if (length(x) < 3 || length(y) < 3) return(NULL)
  wt  <- suppressWarnings(wilcox.test(x, y))
  wt5 <- suppressWarnings(wilcox.test(x5, y5))
  auc  <- as.numeric(wt$statistic)  / (length(x)  * length(y))
  auc5 <- as.numeric(wt5$statistic) / (length(x5) * length(y5))
  data.frame(n_case = length(x), n_ctrl = length(y),
             med_case = median(x), med_ctrl = median(y),
             AUC268 = auc, p268 = wt$p.value, delta268 = 2 * auc - 1,
             AUC5 = auc5, p5 = wt5$p.value, delta5 = 2 * auc5 - 1)
}

base <- c("IgAN", "MGN", "HTN", "MCD", "FSGS", "DN", "TMD")   # = actual other88 composition
resA <- compare2(sc24120, "SLE", base)
resB <- compare2(sc24120, "SLE", setdiff(base, "TMD"))
resC <- compare2(sc24120, "SLE", setdiff(base, "DN"))
resD <- compare2(sc24120, "SLE", setdiff(base, c("TMD", "DN")))

lab <- c("A_orig_incl_TMD_88", "B_drop_TMD_85", "C_drop_DN_83", "D_drop_TMD_DN_80")
out <- rbind(resA, resB, resC, resD)
out <- cbind(set = lab, out)

cat("\n=== SLE vs pooled other kidney diseases (GPL24120, four definitions) ===\n")
print(out, row.names = FALSE, digits = 4)

dA <- out$AUC268[1]
cat(sprintf("\nDelta vs original (268): B=%+.4f  C=%+.4f  D=%+.4f\n",
            out$AUC268[2] - dA, out$AUC268[3] - dA, out$AUC268[4] - dA))
cat(sprintf("Delta vs original (5gene): B=%+.4f  C=%+.4f  D=%+.4f\n",
            out$AUC5[2] - out$AUC5[1], out$AUC5[3] - out$AUC5[1], out$AUC5[4] - out$AUC5[1]))

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
write.csv(out, file.path(OUT, "otherkd_sensitivity.csv"), row.names = FALSE)
write.csv(as.data.frame.matrix(table(sc$platform, sc$group)),
          file.path(OUT, "platform_by_group_check.csv"))
cat("\nwritten to: ", OUT, "\n")
