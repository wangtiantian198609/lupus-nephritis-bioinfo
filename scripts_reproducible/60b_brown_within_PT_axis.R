## =====================================================================
## 60b_brown_within_PT_axis.R
## 判定性检验之二：在小管上皮细胞内部，brown 是一条状态轴还是常数/技术噪声？
##   ① brown 与 PT 损伤标记（VCAM1/HAVCR1/SPP1/CD44/LCN2）的相关
##   ② brown 与 PT 分化标记（GPX3/GATM/ASS1/AK4/PDZK1IP1）的相关
##   ③ 技术混杂检查：brown vs nFeature / percent.mt
##   ④ 样本间离散度：brown 在 PT 内是样本级强轴还是样本内噪声
## =====================================================================
suppressMessages({ library(Seurat); library(dplyr) })

base <- "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"
seu <- readRDS(file.path(base, "AMP_SLE_21cluster_with_scores.rds"))
DefaultAssay(seu) <- "RNA"

pt <- subset(seu, subset = cell_type_fine == "Tubular_Epi")
cat("===== 1. 小管上皮细胞数 =====\n")
cat("PT cells =", ncol(pt), " / 全部", ncol(seu), sprintf("(%.1f%%)\n", ncol(pt)/ncol(seu)*100))
cat("涉及样本数 =", length(unique(pt$orig.ident)), "\n\n")

want <- c("Module_brown","Module_turquoise","Signature_268","Signature_DN",
          "nFeature_RNA","nCount_RNA","percent.mt","orig.ident",
          "GPX3","GATM","ASS1","CXCL14","AK4","PDZK1IP1","GLYAT",
          "VCAM1","HAVCR1","LCN2","SPP1","CD44","NGFR",
          "UMOD","FBP1","PDK4","SLC34A1","LRP2","CUBN","ALDOB")
have <- intersect(want, colnames(pt@meta.data))
miss <- setdiff(want, have)
cat("===== 2. 字段可得性 =====\n")
cat("有:", paste(have, collapse=", "), "\n")
cat("缺(不在对象中):", paste(miss, collapse=", "), "\n\n")

df <- FetchData(pt, vars = have)
num <- setdiff(have, "orig.ident")

cat("===== 3. brown 与各变量的 Spearman 相关（PT 细胞内，n=", nrow(df), "）=====\n", sep="")
res <- data.frame()
for (v in num) {
  if (v == "Module_brown") next
  ok <- is.finite(df[[v]]) & is.finite(df$Module_brown)
  if (sum(ok) < 30) next
  ct <- suppressWarnings(cor.test(df$Module_brown[ok], df[[v]][ok], method = "spearman"))
  res <- rbind(res, data.frame(var = v, rho = round(unname(ct$estimate), 3),
                               p = signif(ct$p.value, 3)))
}
res <- res[order(-abs(res$rho)), ]
print(res, row.names = FALSE)

cat("\n===== 4. brown 在 PT 细胞内的分布 =====\n")
print(summary(df$Module_brown))
cat("sd =", sd(df$Module_brown), "\n")

cat("\n===== 5. 样本间离散度（PT 细胞 brown 均分 by sample）=====\n")
s <- df %>% group_by(orig.ident) %>%
  summarise(n_PT = n(),
            brown_mean = round(mean(Module_brown), 4),
            brown_sd   = round(sd(Module_brown), 4), .groups = "drop") %>%
  arrange(desc(brown_mean)) %>% as.data.frame()
print(s, row.names = FALSE)
cat("\n样本间方差检验 (Kruskal-Wallis, brown ~ sample):\n")
kw <- kruskal.test(df$Module_brown ~ as.factor(df$orig.ident))
cat(sprintf("  chi2 = %.1f, p = %.3g\n", kw$statistic, kw$p.value))
cat(sprintf("  组间 SD(样本均分) = %.4f ; 组内平均 SD = %.4f ; 比值 = %.2f\n",
            sd(s$brown_mean), mean(s$brown_sd), sd(s$brown_mean)/mean(s$brown_sd)))

cat("\n===== 6. 对比：turquoise 在 PT 细胞内的同样指标 =====\n")
s2 <- df %>% group_by(orig.ident) %>%
  summarise(brown = mean(Module_brown), turq = mean(Module_turquoise), .groups="drop") %>% as.data.frame()
cat(sprintf("  brown   组间SD=%.4f  组内平均SD=%.4f  比值=%.2f\n",
            sd(s2$brown), mean(df %>% group_by(orig.ident) %>% summarise(x=sd(Module_brown)) %>% pull(x)),
            sd(s2$brown)/mean(df %>% group_by(orig.ident) %>% summarise(x=sd(Module_brown)) %>% pull(x))))
cat(sprintf("  turquoise 组间SD=%.4f 组内平均SD=%.4f 比值=%.2f\n",
            sd(s2$turq), mean(df %>% group_by(orig.ident) %>% summarise(x=sd(Module_turquoise)) %>% pull(x)),
            sd(s2$turq)/mean(df %>% group_by(orig.ident) %>% summarise(x=sd(Module_turquoise)) %>% pull(x))))

cat("\n===== 完成 =====\n")
