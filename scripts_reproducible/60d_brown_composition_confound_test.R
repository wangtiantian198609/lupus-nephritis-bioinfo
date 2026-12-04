## =====================================================================
## 60d_brown_composition_confound_test.R
## 决定性检验：brown 的 LN 关联是"细胞内在信号"还是"小管实质含量"的代理？
##
## 设计：训练集 55 例（32 LN + 23 normal）
##   ① 用【非 brown 成员】的近端小管标记基因构建 PT 含量代理分数
##   ② 用【非 brown 成员】的 ECM/成纤维标记构建纤维化含量代理分数
##   ③ 用【非 brown 成员】的免疫标记构建炎症含量代理分数
##   ④ 比较 LN~brown / LN~PT含量 / LN~brown+PT含量 的系数与 AUC
##      —— 若 brown 系数在校正后归零 -> 纯组织构成代理
## =====================================================================
suppressMessages({ library(dplyr) })

base <- "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"
expr <- readRDS(file.path(base, "train55_removeBatchEffect.rds"))
me   <- read.csv(file.path(base, "_ascii_module_eigengenes.csv"), row.names = 1,
                 check.names = FALSE)
brown_gene_tab <- read.csv(file.path(base, "_ascii_module_kME.csv"))
brown_genes <- as.character(brown_gene_tab$Gene_Symbol[brown_gene_tab$Module == "brown"])

## 样本对齐
samp <- intersect(colnames(expr), rownames(me))
expr <- expr[, samp, drop = FALSE]
lab  <- me[samp, ]
cat("===== 0. 样本数 =====\n")
cat("矩阵:", nrow(expr), "基因 x", ncol(expr), "样本\n")
cat("LN 列分布:\n"); print(table(lab$LN))
y <- as.numeric(lab$LN)

## ── 代理分数（严格排除 brown 成员，避免循环）──────────────
pt_markers <- c("LRP2","CUBN","SLC34A1","PDZK1IP1","ALDOB","SLC22A8","SLC5A2",
                "SLC22A6","SLC22A12","PCK1","SLC4A4","SLC13A3","HNF4A","MIOX","AQP1")
fib_markers <- c("COL1A1","COL1A2","COL3A1","FN1","POSTN","DCN","LUM","FBLN1",
                 "THY1","ACTA2","COL6A1","SPARC","TIMP1","IGFBP7","COMP")
imm_markers <- c("PTPRC","CD3E","CD3D","CD19","MS4A1","CD14","LYZ","CD68",
                 "CXCL9","CXCL10","CCL5","IL2RG","CD2","CD48","CORO1A")

score_of <- function(genes, name) {
  g <- setdiff(intersect(genes, rownames(expr)), brown_genes)   # 关键排除
  g <- intersect(g, rownames(expr))
  if (length(g) < 4) stop(sprintf("%s 可用基因过少 (%d)", name, length(g)))
  z <- t(scale(t(expr[g, , drop = FALSE])))                     # 每基因 z 化后均分
  s <- colMeans(z, na.rm = TRUE)
  cat(sprintf("%s: 用 %d 个基因 (brown 成员已剔除): %s\n", name, length(g),
              paste(g, collapse = ", ")))
  s
}
cat("\n===== 1. 构建含量代理分数 =====\n")
PT  <- score_of(pt_markers,  "PT_content")
FIB <- score_of(fib_markers, "FIB_content")
IMM <- score_of(imm_markers, "IMM_content")
BR  <- as.numeric(lab$MEbrown)

cat("\n===== 2. 代理分数与 brown 的相关 =====\n")
for (nm in c("PT","FIB","IMM")) {
  v <- get(nm)
  ct <- cor.test(BR, v, method = "spearman")
  cat(sprintf("  brown vs %s_content : rho = %+.3f, p = %.3g\n",
              nm, unname(ct$estimate), ct$p.value))
}
cat(sprintf("  PT vs FIB : rho = %+.3f\n", unname(cor.test(PT,FIB,method='spearman')$estimate)))

## ── 逻辑回归 + AUC ─────────────────────────────────────────
auc_ap <- function(pred, y) {
  r <- rank(pred); n1 <- sum(y==1); n0 <- sum(y==0)
  (sum(r[y==1]) - n1*(n1+1)/2) / (n1*n0)
}
cv_auc <- function(dat, form, k = 5, rep = 20, seed = 42) {
  set.seed(seed); a <- c()
  for (i in seq_len(rep)) {
    f <- sample(rep(1:k, length.out = nrow(dat)))
    p <- rep(NA_real_, nrow(dat))
    for (j in 1:k) {
      tr <- f != j; te <- f == j
      m <- suppressWarnings(glm(form, data = dat[tr, , drop=FALSE], family = binomial))
      p[te] <- tryCatch(predict(m, newdata = dat[te, , drop=FALSE], type = "response"),
                        error = function(e) NA_real_)
    }
    if (!any(is.na(p))) a <- c(a, auc_ap(p, dat$y))
  }
  mean(a, na.rm = TRUE)
}

dat <- data.frame(y = y, brown = BR, PT = PT, FIB = FIB, IMM = IMM)
cat("\n===== 3. 单变量与多变量逻辑回归 =====\n")
models <- list(
  "LN ~ brown"                  = glm(y ~ brown, data = dat, family = binomial),
  "LN ~ PT_content"             = glm(y ~ PT,    data = dat, family = binomial),
  "LN ~ FIB_content"            = glm(y ~ FIB,   data = dat, family = binomial),
  "LN ~ brown + PT_content"     = glm(y ~ brown + PT, data = dat, family = binomial),
  "LN ~ brown + PT + FIB"       = glm(y ~ brown + PT + FIB, data = dat, family = binomial),
  "LN ~ brown + PT + FIB + IMM" = glm(y ~ brown + PT + FIB + IMM, data = dat, family = binomial)
)
for (nm in names(models)) {
  m <- models[[nm]]
  ap <- auc_ap(predict(m, type = "response"), y)
  cv <- cv_auc(dat, formula(m))
  co <- summary(m)$coefficients
  br_row <- if ("brown" %in% rownames(co)) co["brown", ] else c(NA, NA, NA, NA)
  cat(sprintf("\n[%s]\n", nm))
  cat(sprintf("  表观 AUC = %.3f | 5折CV AUC(20次) = %.3f\n", ap, cv))
  if ("brown" %in% rownames(co))
    cat(sprintf("  brown 系数 = %+.3f, SE = %.3f, p = %.3g\n",
                br_row[1], br_row[2], br_row[4]))
  print(round(co, 4))
}

cat("\n===== 4. 偏相关：brown vs LN 校正 PT 含量 =====\n")
r0 <- cor(BR, y, method = "spearman")
rb <- rank(BR); rp <- rank(PT); ry <- rank(y)
pb <- residuals(lm(rb ~ rp)); py <- residuals(lm(ry ~ rp))
cat(sprintf("  原始 Spearman(brown, LN)      = %+.3f\n", r0))
cat(sprintf("  校正 PT 含量后偏相关          = %+.3f\n",
            unname(cor(pb, py, method = "pearson"))))
rf <- rank(FIB); pf <- residuals(lm(rb ~ rp + rf)); pyf <- residuals(lm(ry ~ rp + rf))
cat(sprintf("  校正 PT + FIB 含量后偏相关    = %+.3f\n",
            unname(cor(pf, pyf, method = "pearson"))))

cat("\n===== 5. 组内变异（brown 在 LN / normal 内部的离散）=====\n")
cat(sprintf("  LN    brown: mean=%+.3f, sd=%.3f, range=[%+.3f, %+.3f], n=%d\n",
            mean(BR[y==1]), sd(BR[y==1]), min(BR[y==1]), max(BR[y==1]), sum(y==1)))
cat(sprintf("  normal brown: mean=%+.3f, sd=%.3f, range=[%+.3f, %+.3f], n=%d\n",
            mean(BR[y==0]), sd(BR[y==0]), min(BR[y==0]), max(BR[y==0]), sum(y==0)))
cat(sprintf("  Wilcoxon p = %.3g\n", wilcox.test(BR[y==1], BR[y==0])$p.value))

cat("\n===== 完成 =====\n")
