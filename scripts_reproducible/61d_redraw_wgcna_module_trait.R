## =====================================================================
## 61d_redraw_wgcna_module_trait.R
## 只加载既有 wgcna_train55.RData（不重跑 WGCNA），重算模块-性状相关，
## 与正文数值核对后重画热图（修正模块名截断 + 300 dpi 投稿分辨率）。
## 输出: <OUT>/Fig3-2A_wgcna_module_trait.png
## =====================================================================
suppressPackageStartupMessages(library(WGCNA))
options(stringsAsFactors = FALSE)

RDATA <- "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59/wgcna_train55.RData"
OUT   <- "C:/Users/Administrator/AppData/Local/Temp/wgcna_redraw"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

load(RDATA)   # 载入 MEs, trait, moduleColors 等
stopifnot(exists("MEs"), exists("trait"))
cat("MEs:", nrow(MEs), "samples x", ncol(MEs), "modules\n")

## 重算模块-性状相关与 p 值（与 13 脚本同口径）
moduleTraitCor <- cor(MEs, trait, use = "p")
moduleTraitP   <- corPvalueStudent(moduleTraitCor, nrow(MEs))

## 核对：打印 5 个关键模块，与正文 v19.24 L191 比对
## 正文: turquoise +0.873 / brown -0.799 / green +0.665 / red -0.645 / pink +0.530
key <- c("MEturquoise","MEbrown","MEgreen","MEred","MEpink")
cat("\n===== 与正文核对 =====\n")
for (m in key) {
  if (m %in% rownames(moduleTraitCor))
    cat(sprintf("%-14s r = %6.3f   p = %9.3g\n", m,
                moduleTraitCor[m,"LN"], moduleTraitP[m,"LN"]))
}

## 按相关绝对值排序模块行，便于阅读（与正文 5 达标模块对应）
ord <- order(moduleTraitCor[,"LN"])
mc <- moduleTraitCor[ord, , drop = FALSE]
mp <- moduleTraitP[ord, , drop = FALSE]

textMat <- paste(signif(mc, 2), "\n(", signif(mp, 1), ")", sep = "")
dim(textMat) <- dim(mc)

## 重画：左侧边距加大（10 行）防止模块名截断；300 dpi
png(file.path(OUT, "Fig3-2A_wgcna_module_trait.png"),
    width = 2200, height = 2600, res = 300)
par(mar = c(4, 12, 5, 3))
labeledHeatmap(Matrix = mc, xLabels = colnames(trait),
               yLabels = rownames(mc), ySymbols = rownames(mc),
               colorLabels = FALSE, colors = blueWhiteRed(50),
               textMatrix = textMat, setStdMargins = FALSE,
               cex.text = 0.55, zlim = c(-1, 1),
               main = "Module-trait relationships (LN vs Normal)")
dev.off()
cat("\n输出:", file.path(OUT, "Fig3-2A_wgcna_module_trait.png"), "\n")
