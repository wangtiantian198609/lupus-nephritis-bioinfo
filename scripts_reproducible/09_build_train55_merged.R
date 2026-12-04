## ============================================================
## 09_build_train55_merged.R
## 可复现流水线 · 训练集构建
## 合并 GSE32591(GPL14663) 46例 + GSE37463(GPL14663) 9例正常
## -> 训练集55例表达矩阵 (Gene_Symbol, Gene_Name + 55样本列)
## ============================================================
## 用法: Rscript 09_build_train55_merged.R [数据目录]
## 输入: GSE32591_GPL14663_46glom_expr_dedup.csv
##       GSE37463_GPL14663_9normal_glom_expr_dedup.csv
## 输出: train55_raw.csv (ASCII 名, 供下游 R 脚本读取)
##       中文正式名由 99_rename_outputs.py 统一生成 (R 写中文名会乱码)
## ============================================================
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) setwd(args[1])

## ---- 1. 读取两个平台文件 ----
## 注: 源文件为 utf-8-sig, 第一列名带 BOM, 必须用位置 [[1]] 取基因列
d1 <- read.csv("GSE32591_GPL14663_46glom_expr_dedup.csv",
               check.names = FALSE, stringsAsFactors = FALSE)
d2 <- read.csv("GSE37463_GPL14663_9normal_glom_expr_dedup.csv",
               check.names = FALSE, stringsAsFactors = FALSE)
## 清理可能带 BOM 的列名
names(d1)[1] <- "Gene_Symbol"; names(d2)[1] <- "Gene_Symbol"
cat(sprintf("GSE32591: %d基因 x %d样本\n", nrow(d1), ncol(d1) - 2))
cat(sprintf("GSE37463: %d基因 x %d样本\n", nrow(d2), ncol(d2) - 2))

## ---- 2. 统一列名并合并 ----
## d1 列: Gene_Symbol, Gene_Name, Glom_LN_*..., Glom_LD_*...
## d2 列: Entrez_ID, Gene_Symbol, Gene_Name, H*-Glom-LD*...  (去掉 Entrez_ID)
d2 <- d2[, !colnames(d2) %in% c("Entrez_ID")]

common <- intersect(d1$Gene_Symbol, d2$Gene_Symbol)
cat("基因交集:", length(common), "\n")

## 以 d1 为基准, 按交集顺序合并
idx1 <- match(common, d1$Gene_Symbol)
idx2 <- match(common, d2$Gene_Symbol)
m <- data.frame(Gene_Symbol = common,
                Gene_Name   = ifelse(is.na(d1$Gene_Name[idx1]), d2$Gene_Name[idx2], d1$Gene_Name[idx1]),
                d1[idx1, -(1:2)],
                d2[idx2, -(1:2)],
                check.names = FALSE, stringsAsFactors = FALSE)
cat(sprintf("合并后: %d基因 x %d样本\n", nrow(m), ncol(m) - 2))

## ---- 3. 输出 ----
## ASCII 名 (供下游 R 脚本; R 在部分环境下读中文名会乱码)
write.csv(m, "train55_raw.csv", row.names = FALSE, fileEncoding = "UTF-8")
cat("已写出: train55_raw.csv (中文正式名由 99_rename_outputs.py 生成)\n")
cat("样本列(前5):", paste(head(colnames(m)[-(1:2)], 5), collapse = ", "), "\n")
cat("样本列(后5):", paste(tail(colnames(m)[-(1:2)], 5), collapse = ", "), "\n")
cat("完成\n")
