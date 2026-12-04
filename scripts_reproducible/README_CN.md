# 狼疮肾炎（LN）转录组分析 —— 可复现流水线

本目录包含博士课题「狼疮性肾炎（LN）肾小球转录组差异分析与候选基因验证」的**全部可复现脚本**（Python + R），
按编号顺序运行即可在新环境 / 新数据目录下重跑完整分析流程。

---

## 1. 环境要求

### 1.1 R（>= 4.4，推荐 4.5.3）

| 包 | 用途 |
|---|---|
| limma | 差异表达（双轨：方案A=含协变量，方案B=简单设计） |
| sva | ComBat 批次校正 |
| WGCNA | 加权基因共表达网络模块分析 |
| clusterProfiler / enrichplot | GO / KEGG / Reactome 富集 |
| org.Hs.eg.db | 人类基因 ID 映射（bitr） |
| DOSE / ReactomePA | 富集补充 |
| msigdbr / fgsea | GSEA 基因集 |
| pROC / ROCR | 验证集 AUC |
| glmnet | LASSO（5 折 CV 训练） |
| ggplot2 / pheatmap / corrplot / gridExtra | 可视化 |
| dplyr / tidyr / stringr / reshape2 / matrixStats | 数据处理 |

> 关键点：**R 必须能访问全部包的 library 目录**（Windows 下若 R 装在含中文的路径，
> 需显式设置 `R_HOME` / `R_LIBS` 环境变量，见第 5 节）。

### 1.2 Python（>= 3.10）

- 标准库即可（`csv / gzip / json / urllib`）
- 可选：`mygene` 在线查询仅在无种子映射表时使用（见 3.1）

---

## 2. 数据目录结构

```
<工作目录>/                    # 由命令行第 1 个参数传入（BASE），不硬编码路径
├── geo_check/                 # GEO Series Matrix 文件（.txt 或 .txt.gz）
│   ├── GSE32591-GPL14663_series_matrix.txt.gz
│   ├── GSE37463-GPL14663_series_matrix.txt.gz
│   └── GSE127797_series_matrix.txt.gz
├── 用户文件/                  # 用户提供的验证集（GPL11670）及整理文件（可放 BASE 下任意位置，用参数传入）
├── <脚本输出 CSV / RData / 图>
└── 中文正式名产物/             # 由 99_rename_outputs.py 生成
```

**命名约定（重要）**：
- 所有 R 脚本**只读写 ASCII 文件名**（R 在 Windows 下写中文文件名会报错 / 乱码）
- 中文正式名由 Python 脚本 `99_rename_outputs.py` 统一生成（复制改名，不覆盖）
- 所有 Python / R 脚本均接受 `BASE` 路径参数（`sys.argv[1]` / `commandArgs()[1]`），
  默认 `setwd` / `os.getcwd()`，**不硬编码任何绝对路径**

---

## 3. 运行顺序（流水线）

### 阶段 0：输入准备

| 步骤 | 脚本 | 输入 → 输出 | 说明 |
|---|---|---|---|
| 0 | `00_prepare_inputs.py` | 正式中文名产物 → ASCII 名副本（`deg_full.csv`、`cand268.csv` 等） | 将论文已有产物复制为流水线输入 |
| 0b | `00b_gpl14663_entrez2symbol.py` | GEO matrix / 种子产物 → `GPL14663_entrez2symbol.csv` | **打破 01/02 循环依赖**：Entrez→Symbol 统一映射表。优先从种子产物复用映射（保证与论文基因数 11,920 一致），无种子时用 mygene.info 批量查询（约 11,886 个，略少，仅兜底） |

### 阶段 1：数据提取与整理（Python）

| 步骤 | 脚本 | 输入 → 输出 | 说明 |
|---|---|---|---|
| 1 | `01_extract_gse32591_glom.py` | GSE32591 matrix + 映射表 → `GSE32591_GPL14663_46glom_expr.csv`(+dedup) | 46 例肾小球（32 LN + 14 正常），GSM 定位列 |
| 2 | `02_extract_gse37463_gpl14663_9normal.py` | GSE37463 matrix + 映射表 → `GSE37463_GPL14663_9normal_glom_expr.csv`(+dedup) | 9 例正常肾小球。**用 GSM 定位列，勿用标题索引**（曾踩 off-by-one：数据表第 0 列是 ID_REF） |
| 3 | `03_extract_gse127797_glom.py` | GSE127797 matrix → `GSE127797_GPL24299_41LNglom_expr.csv`(+dedup) | 验证集 41 例 LN |
| 4 | `04_fix_user_file_symbols.py` | 用户文件（GPL11670）→ 基因名修正版 | 去除版本号 / 非法字符 |
| 5 | `05_audit_online_maps.py` | 用户文件 vs 在线映射 → 审计报告 | 核对基因符号映射质量 |
| 6 | `06_rebuild_final.py` | 三个 json（gene_diff_user_vs_ours / online_confirmed / manual_confirmed）→ 最终用户文件 | 重建基因差异结论 |
| 7 | `07_gse32591_gene_diff.py` | 用户 LN/NL 文件 vs 本流程 GSE32591 → 差异统计 | 用户数据与流程数据一致性核验 |
| 8 | `08_gse32591_gene_diff2.py` | 同上（补充）→ 差异统计 | 第二版核验 |

### 阶段 2：训练集构建与批次校正（R）

| 步骤 | 脚本 | 输入 → 输出 | 说明 |
|---|---|---|---|
| 9 | `09_build_train55_merged.R` | 01+02 产物 → `train55_raw.csv` | 合并 55 例（46+9），11920 基因 × 55 样本。**修复 BOM**：读入后 `names(d)[1] <- "Gene_Symbol"` |
| 10 | `10_combat_train55.R` | train55_raw.csv → `train55_combat.csv` + `fig_combat_pca_before_after.png` | ComBat 批次校正（批次=平台），PCA 前后对比 |
| 11 | `11_adonis_limma_evidence.R` | train55_raw/combat → `limma_degA.csv` / `limma_degB.csv` | limma 双轨差异（A=含协变量，B=简单）；脚本输出 18 上调金标准 16/18（二项 P=6.6e-4）；论文口径另加 6 足细胞下调→24 基因双向 22/24（P=1.8e-5，见 S1 补充表） |
| 12 | `12_sensitivity_rbe_check.R` | train55_raw → `limma_DEG_sens46.csv`、`train55_removeBatchEffect.rds`、`combat_vs_rbe_pca.png` | 敏感性（仅 46 例）+ removeBatchEffect 对比 |

### 阶段 3：WGCNA 与验证（R）

| 步骤 | 脚本 | 输入 → 输出 | 说明 |
|---|---|---|---|
| 13 | `13_wgcna_train55.R` | train55_combat.csv → `wgcna_train55.RData` + 模块 CSV/图 | WGCNA；关键模块 turquoise(1123)/brown(550)/red(332)/pink(217)，red cor_LN=-0.645 |
| 14 | `14_validation_robustness.R` | combat + limma_degA + WGCNA + 验证集 → 三重防线结果 + 严格 5 折 CV + 平台效应诊断 | 外部验证 AUC=0.9959、双置换 p=0.001；**5 折 CV 为严格无泄露版（每折内重算 DEG + 重跑 WGCNA 模块 + LASSO）**；随机基因负对照用于平台效应诊断 |
| 14b | `14b_strict_top3_check.R` | 同 14（收紧版）→ 控制台输出 | 敏感性：每折内 WGCNA 仅保留 \|cor\| 最大 3 个模块，其余逻辑同 14；**AUC 仍 1.000×5**，证明结论不依赖关键模块选择规则 |
| 14c | `14c_platform_aware_checks.R` | validation59_merged + 签名 → `platform_aware_checks_results.txt` + `val_platform_permutation_null.png` | **平台-aware 检验**：①等价性演示（原"平台置换"=标签置换别名）②平台空模型（固定真实标签+随机基因 B=1000，95%/99% 分位、观测百分位）③per-platform z-score 标准化敏感性（决定性证据，见注 3） |
| 14d | `14d_gse112943_validation.R` | GSE112943 肾样本矩阵 + 签名 → `gse112943_validation_results.txt` + `gse112943_validation_null.png` + `validation_evidence_comparison.png` | **同平台全转录组独立验证**：GSE112943（14 LN + 7 KC，GPL10558 whole kidney）覆盖 257/268 基因，AUC=0.9898，随机基因负对照 p_perm=0.018；与 59 例跨平台验证集对比，构成真正的生物学验证证据（见复现表） |
| 14e | `14e_tissue_composition_check.R` | GSE112943 肾矩阵 → `tissue_composition_check.txt` + `tissue_marker_expression.png` | **组织差异辩护**：①肾小球/小管/内皮标志基因在 whole kidney 中均可检出（全肾混合成立）②268 签名与小管结构标志重叠=0，剔除后 AUC 保持 0.9898 ③反向对照：纯小管标志伪签名 p=0.247（无显著判别力），纯肾小球标志伪签名 AUC=0.714（疾病信号来自肾小球方向） |
| 14f | `14f_missing_gene_bias_check.py` | 训练集矩阵 + 签名 + GPL10558 annot + GSE127797 → `missing_gene_bias_check.txt` | **缺失基因偏倚检查（审稿人防御）**：11 个缺失基因中 10 个在 GPL10558 上无探针、CCR1 探针被上游 QC 过滤（均发生在矩阵生成前，与全肾无关）；缺失基因在肾小球中多为中低丰度、无一是 \|logFC\| 前 30 强 DEG；训练集内剔除 11 基因后 AUC 不变（0.9878→0.9878），与随机剔除 11 基因分布一致（第 40 百分位）→ 缺失不承载核心判别力 |
| 15b | `15b_merge96_sensitivity.R` | train55_raw + GSE127797 41LN → `merge96_sensitivity_results.txt` + `sensitivity_GS55_vs_GS96.png` + 系列 CSV | **并入版敏感性分析**：把原验证集的 GSE127797 41LN 并入训练集（55→96 例）后重跑 ComBat+limma+WGCNA，与 55 例版对比。DEG 交集 361/363（Jaccard=0.994）、logFC r=1.000；GS r=0.999；268 候选中 263 保留（98.1%）。说明 GSE127797 的 LN 信号与训练集高度同源，可作为补充材料稳健性证据（但 WGCNA 模块边界重排，主分析仍建议保持 55 例） |
| 15 | `15_cv_degenerate_check.R` | combat + WGCNA → 控制台诊断输出 | 快速退化检查（min/1se 对比），模块来自全集=半泄露，**仅诊断不作正式估计**（正式严格 CV 见 14） |

### 阶段 4：富集与可视化（R）

| 步骤 | 脚本 | 输入 → 输出 | 说明 |
|---|---|---|---|
| 16 | `16_enrichment_analysis.R` | cand268 + WGCNA → `enrich_*.csv` + 点图 | 268 候选基因 GO/KEGG 富集 |
| 17 | `17_enrichment_supplement.R` | cand268 + deg_full + WGCNA → `enrich_cand268_*.csv` | GO BP/CC/MF、KEGG、Reactome 补充 |
| 18 | `18_gsea_supplement.R` | cand268 + deg_full → GSEA 结果 | 全基因排序 GSEA |
| 19 | `19_plot_modules_relaxed.R` | WGCNA RData → 模块对比点图（放宽版） | 4 模块 GO_BP 对比点图 |

### 阶段 5：输出改名（Python）

| 步骤 | 脚本 | 说明 |
|---|---|---|
| 99 | `99_rename_outputs.py` | ASCII 输出名 → 中文正式名（复制改名，约 30 条映射：`训练集_GSE32591_46例+GSE37463GPL14663_9正常_55例.csv`、`验证集_候选基因签名.csv`、`富集_268候选基因_GO_BP.csv` 等） |

---

## 4. 复现验证对照表（关键指标）

| 指标 | 论文版 | 复现版 | 状态 |
|---|---|---|---|
| GSE32591 提取基因数 | 11920 | 11920 | ✅ |
| GSE37463 9 例合并组 | 16 组（ALG13、CFAP74、ESS2…） | 16 组 | ✅ |
| train55 矩阵 | 11920 × 55 | 11920 × 55（数值逐格比对 0 差异） | ✅ |
| ComBat 批次相关 | -0.44 | -0.44 | ✅ |
| 文献标志方向一致（18 上调金标准） | 16/18（二项 P=6.6e-4） | 16/18 | ✅ |
| 文献标志双向（+6 足细胞下调，论文口径） | 22/24（二项 P=1.8e-5） | 22/24 | ✅ |
| WGCNA 模块分布 | turquoise 1123 / brown 550 / red 332 / pink 217 | 同左 | ✅ |
| red 模块 cor_LN | -0.645 | -0.645 | ✅ |
| 候选基因签名 | 268（up=253 / down=15） | 268（up=253 / down=15） | ✅ |
| 验证集 AUC | 0.996 | 0.9959 | ✅ |
| 标签置换 1000× | p=0.001 | p=0.0010 | ✅ |
| 平台置换 1000× | p=0.001 | p=0.0010（⚠️ 与标签置换等价，见 14c 与注 3） | ⚠️ |
| 5 折 CV AUC（严格无泄露，折内重跑 WGCNA） | — | **1.000 × 5**（均值 1.000±0.000，合并 1.0000，准确率 98.2%，LASSO 系数 13–16 稀疏） | ✅ |
| 平台空模型（随机基因负对照 B=1000，14c） | — | 均值 0.491±0.434，范围 [0.000, 1.000]；**95% 分位=1.000**；35.2% 随机基因集 AUC≥0.9；观测 AUC 位于第 80.0 百分位、z=1.16、p_perm=0.205 | ⚠️ 不能排除平台解释 |
| per-platform z-score 敏感性（14c） | — | **AUC 0.9959 → 0.5203**（−0.476）；shift 对齐中位数（单调变换）AUC 不变 0.9959（验证 rank 不变性） | 🔴 平台尺度有实质贡献 |
| **GSE112943 同平台验证（14d）** | — | 21 例 whole kidney（14 LN + 7 KC），GPL10558，签名覆盖率 257/268（95.9%），down 覆盖 14/15（93.3%）；**AUC=0.9898**；随机基因 null 均值 0.520±0.295，95% 分位=0.939，p_perm=0.018，10.1% 随机集 AUC≥0.9 | ✅ 真实生物学验证证据 |
| **GSE112943 组织差异加固（14e）** | — | 小管标志高表达（UMOD 98.8%、LRP2 98.8%、AQP2 96.9%），肾小球标志可检出（NPHS2 81.5%、PODXL 83.5%）；**268 签名与小管结构标志重叠=0**；剔除小管后 AUC 保持 0.9898（p_perm=0.018）；纯小管标志伪签名 p=0.247（无显著判别力），纯肾小球标志伪签名 AUC=0.714 | ✅ 判别力不依赖小管稀释，信号来自肾小球方向 |
| **GSE112943 缺失基因偏倚（14f）** | — | 11 缺失基因：10 个 GPL10558 无探针 + CCR1 探针被上游 QC 过滤（均与全肾组织无关）；缺失基因在肾小球分离矩阵中多为中低丰度，无一是 \|logFC\| 前 30 名；训练集内剔除 11 基因后 AUC 0.9878→0.9878（Δ=0.0000），位于随机剔除 11 基因对照分布第 40 百分位 | ✅ 缺失不承载核心判别力，"丢失核心致病基因"质疑不成立 |
| **并入版敏感性分析（15b）** | — | 55例 + GSE127797 41LN = 96例；ComBat 三平台（GSE32591/GSE37463/GSE127797）；DEG 交集 361/363（Jaccard=0.994），logFC r=1.000，方向一致 100%；GS r=0.999；268 候选保留 263/268（98.1%），方向一致 100% | ✅ 信号稳健；⚠️ 模块结构重排 |
| GSE127797 病理梯度 | — | III/IV vs V: p=0.0652；KW p=0.0605 | 记录 |

> 注 1：早期"半泄露"版 5 折 CV（折内 DEG × 全集 WGCNA 模块）曾得 AUC=1.000×5。
> 注 2：**严格版每折内重跑 WGCNA**（软阈值固定 power=6，关键模块规则 pre-specified：\|cor_LN\|≥0.4 且 p<0.05，退化取前 2），
> 再取折内 DEG 交集、LASSO（内层 nfolds=3）。**实测严格版 AUC 仍为 1.000×5**——
> 说明原结论不依赖 WGCNA 模块泄露；折内 DEG 信号本身在 44 例训练子集内即可完美分类
> （收紧版敏感性检验：仅取 \|cor\| 最大 3 模块，结果见 `14b_strict_top3_check.R` 输出）。
> 注 3：**验证集平台混杂已被 14c 证实为主效应**。验证集 LN（GPL24299）与正常（GPL11670）分属不同芯片平台，平台=分组完全混杂。
> ① 原 14 脚本第 4 节"平台置换"（随机抽 41 样本标 LN）与标签置换在数学上等价（14c 节 A 证实：两空分布同分布），
> 其 p=0.001 是"真实标签≠随机标签"的证据，在纯平台效应假说下同样成立，**不能区分疾病 vs 平台**；
> ② 真正的平台空模型（固定真实标签+随机基因 B=1000）：95% 分位=1.000、35.2% 随机基因集 AUC≥0.9、
> 观测 AUC=0.9959 仅位于第 80.0 百分位（p_perm=0.205）→ **不能排除平台效应单独解释高 AUC**；
> ③ 决定性证据：per-platform per-gene z-score 标准化后重打分 AUC **0.9959 → 0.5203**（−0.476），
> 即消除平台尺度后签名判别力基本消失 → **平台尺度对验证集高 AUC 有实质（很可能主导）贡献**。
> 结论：**验证集 59 例的外部 AUC=0.9959 不能作为 LN 生物学信号的独立证据**，论文必须降级处理，
> 仅保留为方法学演示；外部验证应改用同平台（或每平台内 LN+正常）数据集重做，否则审稿人可据此质疑全部验证结论。
> **注 4：同平台验证集的解决方案**：`14d_gse112943_validation.R` 使用 GSE112943（GPL10558，14 LN + 7 KidneyControl，whole kidney）。
> 该数据集为独立原始数据、全转录组、组内组织与平台均一致；签名覆盖 257/268（95.9%），AUC=0.9898，
> 随机基因负对照 p_perm=0.018（98.2 百分位），显著优于 59 例跨平台验证集（p=0.205，80.0 百分位）。
> 针对训练集为肾小球分离、验证集为 whole kidney 的组织差异，`14e_tissue_composition_check.R` 做了三点辩护：
> ① 组织标志基因可检出——小管标志（UMOD、LRP2、AQP2 等）中位秩百分位 >95%，肾小球标志（NPHS2 81.5%、PODXL 83.5%、NPHS1 75.7%）全部可检出；
> ② 268 签名与 34 个小管结构标志基因重叠 = 0，剔除后 AUC 仍为 0.9898（p_perm=0.018）——判别力不依赖小管组分；
> ③ 反向对照：纯小管标志伪签名 AUC=0.7551（p_perm=0.247，不显著），纯肾小球标志伪签名 AUC=0.7143——说明独立判别力来自肾小球方向。
> 这是目前可获取的、方法学最干净的独立验证证据；其局限为样本量较小（21 例）且组织为 whole kidney（非肾小球分离）。
> 针对"95.9% 覆盖率，缺失 4.1% 是否丢失核心致病基因"，`14f_missing_gene_bias_check.py` 做了三层检查：
> ① 缺失原因：11 个缺失基因中 10 个在 GPL10558 上根本无探针、CCR1 唯一探针 ILMN_1678833 被上游 QC 过滤（矩阵 47,304 行中无此行）——缺失均发生在表达矩阵生成之前，与全肾组织无关；
> ② 缺失基因身份：在 GSE127797 肾小球分离矩阵中多为中低丰度（RIGI 20.7%、NIBAN1 19.2%、CRYBG1 21.2%），且无一是 268 签名中 |logFC| 前 30 的强 DEG（最强 CCR1 排第 68 位）；
> ③ 定量剔除敏感性：训练集内剔除 11 基因后打分 AUC 0.9878→0.9878（Δ=0.0000），落在"随机剔除任意 11 基因"200 次对照分布的中间（第 40 百分位）——缺失基因不承载核心判别力。
>
> **注 5：GSE127797 并入训练集的敏感性分析（15b）**。
> 把原验证集的 GSE127797 41LN 并入训练集（55→96 例）后重跑完整流水线：
> ① DEG 层面极其稳健：显著 DEG 交集 361/363（Jaccard=0.994），全体基因 logFC 相关 r=1.000，方向一致 100%；
> ② 基因-疾病显著性（GS）高度一致：Pearson r=0.999、Spearman r=0.999；
> ③ 268 候选基因中 263 个（98.1%）仍保留，方向一致 100%；
> ④ 但 WGCNA 模块边界明显重排（55 例版的 4 大关键模块在 96 例版中拆散到多个模块），且 GPL24299 平台无正常对照导致
> ComBat 对平台效应的识别能力弱于 55 例内部校正。
> **论文建议**：训练集主分析保持 55 例同平台纯净版；15b 结果作为补充材料，证明"55 例结果对独立 LN 队列扩样稳健"，
> 而不是把 96 例版作为新主结果。这样既能回应审稿人"样本量"质疑，又不牺牲训练集的方法学纯度。

---

## 5. 运行示例（Windows）

### 5.1 Python 脚本

```bash
python 00_prepare_inputs.py   <BASE> [用户文件目录]
python 00b_gpl14663_entrez2symbol.py <BASE>
python 01_extract_gse32591_glom.py   <BASE>
python 02_extract_gse37463_gpl14663_9normal.py <BASE>
python 03_extract_gse127797_glom.py  <BASE>
# 04/05/06/07/08 需要用户文件路径时作为第 2 个及之后参数传入
```

### 5.2 R 脚本

```bash
# Linux / macOS / Git Bash（R 路径无中文时）
Rscript 09_build_train55_merged.R <BASE>

# Windows（R 装在含中文路径时，务必设置环境变量）
set R_HOME=D:\R-4.5.3
set R_LIBS=D:\R-4.5.3\library
Rscript.exe 09_build_train55_merged.R <BASE>
```

### 5.3 完整重跑

```bash
# 阶段 0-1（Python）
python 00_prepare_inputs.py <BASE> [用户文件]
python 00b_gpl14663_entrez2symbol.py <BASE>
python 01_extract_gse32591_glom.py <BASE>
python 02_extract_gse37463_gpl14663_9normal.py <BASE>
python 03_extract_gse127797_glom.py <BASE>
# （04-08 为用户文件核验，可按需运行）

# 阶段 2-4（R）
for i in 09 10 11 12 13 14 14b 14c 15 16 17 18 19; do
  Rscript ${i}_*.R <BASE>
done

# 阶段 5（Python）
python 99_rename_outputs.py <BASE>
```

---

## 6. 关键技术坑与约定（务必阅读）

1. **R 不能写中文文件名**：Windows 下 `write.csv(..., "中文.csv")` 报
   `cannot open file '...'`。→ 所有 R 脚本只写 ASCII 名，中文名由 `99_rename_outputs.py` 复制生成。
2. **CSV BOM**：Python 用 `utf-8-sig` 写 CSV 后，R 读入首列名带 BOM（`$Gene_Symbol` 取 NULL）。
   → R 脚本读后立即 `names(d)[1] <- "Gene_Symbol"`。
3. **off-by-one 列偏移**：Series Matrix 数据表第 0 列是 `ID_REF`（非样本）。**定位样本列必须用
   `header.index(GSM)` 或对数据行加 1 偏移**，切勿用标题列表索引直接取值（曾导致 9 列样本整体错位、
   下游 WGCNA/验证全错，AUC 0.996 → 0.0000）。
4. **种子映射优先**：GPL14663 Entrez→Symbol 映射优先从论文产物复用
   （`GSE37463_GPL14663_9normal_glom_expr.csv` / `GSE32591_GPL14663_46glom_expr.csv`），
   保证 11,920 基因与论文一致；mygene 在线查询仅兜底（返回 11,886，少 50 个）。
5. **循环依赖**：01 与 02 曾互相引用对方输出做映射。→ 独立 `00b` 脚本生成统一映射表，01/02 均引用之。
6. **路径参数化**：所有脚本第 1 个参数为 `BASE`（工作目录），不硬编码绝对路径，便于换机器重跑。
7. **R 环境变量**：R 装在含中文路径（如 `D:\联影\R-4.4.1`）时 Git Bash 调用会因编码失败，
   → 用 PowerShell 或 cmd 显式设置 `R_HOME` / `R_LIBS`，或改用纯 ASCII 路径的 R 安装。
8. **WGCNA 模块泄露（CV 中最隐蔽的坑）**：若 5 折 CV 内只用折内 DEG、却与**全集** WGCNA 模块取交集，
   测试折样本信息已参与模块划分，属隐性泄露（曾致 AUC=1.000×5 虚高）。
   → 正式估计必须**每折内重跑 WGCNA**（`14_validation_robustness.R` 已实现：折内软阈值+模块+关键模块选择）。
9. **验证集平台混杂（已证实为主效应）**：外部验证集若病例与对照来自不同芯片平台（GPL24299 vs GPL11670），
   平台效应与分组完全混杂。**勿用"标签置换/随机41/18标签"判断**（它与标签置换等价，p 会虚假地小）；
   正确的平台空模型 = 固定真实标签 + 随机基因负对照（B≥1000，看观测 AUC 是否超过 95% 分位）；
   决定性检验 = **per-platform per-gene z-score 标准化后重打分**（14c 实测 AUC 0.9959→0.5203）。
   → 平台混杂下外部验证证据强度有限，论文必须降级声明并寻找同平台 LN+正常数据集复核。

---

## 7. 主要产物（中文正式名）

| 中文正式名 | ASCII 源 |
|---|---|
| 训练集_GSE32591_46例+GSE37463GPL14663_9正常_55例.csv | train55_raw.csv |
| 训练集_ComBat批次校正_55例.csv | train55_combat.csv |
| limma_DEG_方案A_ComBat.csv | limma_degA.csv |
| limma_DEG_方案B_简单设计.csv | limma_degB.csv |
| 敏感性_GSE32591仅46例_DEG.csv | limma_DEG_sens46.csv |
| 验证集_候选基因签名.csv | validation_signature_genes.csv |
| 验证集_59例合并矩阵.csv | validation59_merged.csv |
| 富集_268候选基因_GO_BP/CC/MF、KEGG、Reactome.csv | enrich_cand268_*.csv |
| 4模块_GO_BP对比点图_放宽版.png | （19 脚本产物） |
| WGCNA_模块-性状热图.png | WGCNA_module_trait_heatmap.png |
| 并入版_96例敏感性分析报告.txt | merge96_sensitivity_results.txt |
| 并入版_96例_GS55_vs_GS96一致性图.png | sensitivity_GS55_vs_GS96.png |

完整映射见 `99_rename_outputs.py`。

---

## 8. 免疫浸润与泛RCD分析（2026-08-18 新增）

| 脚本 | 分析 | 输入 | 主要产物（中文正式名） |
|---|---|---|---|
| `20_immune_infiltration.R` | ssGSEA 免疫浸润反卷积（MSigDB C8 签名单，21 细胞类型） | train55_combat.csv + GSE112943_kidney21_gene_matrix.csv | 免疫浸润_ssGSEA分数_训练集55例.csv、免疫浸润_ssGSEA分数_验证集21例.csv、免疫浸润_双队列差异检验.csv、免疫浸润热图_训练集55例.png、免疫浸润热图_验证集21例.png、免疫浸润_双队列差异对比图.png |
| `21_rcd_panorama.R` | GSVA 泛 RCD 全景评分（8 通路）+ 训练集 RCD×4模块 Spearman | 同上 + wgcna_eigengenes.csv | RCD通路评分_训练集55例.csv、RCD通路评分_验证集21例.csv、RCD通路_双队列差异检验.csv、RCD通路_模块关联分析.csv、RCD通路_双队列差异对比图.png、RCD通路_模块关联热图.png |

**关键结论（论文口径）**：
- 免疫浸润：训练集 19/21、验证集 17/21 种免疫细胞显著富集（FDR<0.05），**双队列方向一致 21/21**。
- 泛 RCD：焦亡（FDR=6.3e-11/5.5e-4）、坏死性凋亡（FDR=5.1e-10、验证集 P=0.031）、凋亡（FDR=4.6e-6/0.017）双队列上调；**铁死亡/铜死亡/双硫死亡两队列均不显著**。
- RCD×模块：turquoise/pink（免疫-干扰素）与焦亡/坏死性凋亡/凋亡强正相关（ρ=0.64-0.85）；brown/red（代谢-足细胞）强负相关（ρ=-0.52~-0.82）→ "免疫-RCD 激活轴 vs 代谢-足细胞稳态轴"拮抗叙事。

**注意**：R 读取中文文件名（如 WGCNA_模块eigengenes.csv）会失败——先 cp 为 ASCII 名（wgcna_eigengenes.csv）再读（见 21 脚本）。

---

## 9. AMP-SLE 单细胞定位（2026-08-18 新增）

| 脚本 | 分析 | 输入 | 主要产物 |
|---|---|---|---|
| `22_amp_sle_singlecell_localization.R` | AddModuleScore 定位 268 签名 + 4 关键模块到 AMP-SLE 22 个肾细胞类型 | SLE_Broad_All22_Immune_Seurat_Final.rds (F盘旧目录) + cand268.csv + wgcna_module_kME.csv | AMP_SLE_seurat_with_scores.rds、AMP_SLE_各细胞类型签名得分.csv、AMP_SLE_大类签名得分.csv、AMP_SLE_热图_细胞类型x签名.png、AMP_SLE_热图_大类x签名.png、UMAP/VlnPlot 共 15 张 PNG、KW/Wilcoxon 检验表 |

**关键结论（论文口径）**：
- AMP-SLE 单细胞 22,447 基因 × 2,838 细胞，22 个细胞类型；268 签名覆盖率 92.9%（249/268）。
- 268 签名得分最高细胞类型全部为单核/巨噬细胞亚群（CM1=0.547，CM4=0.514，CM0=0.497，CM2=0.399，CM3=0.359）；上皮/内皮细胞 CE0 是唯一负值（-0.083）。
- 模块定位：turquoise → 髓系单核/巨噬细胞；brown → 上皮/内皮细胞（代谢）；red → 上皮/内皮细胞（足细胞结构）；pink → 髓系干扰素应答。
- 统计：所有 7 个得分在 22 个细胞类型间 Kruskal-Wallis P < 2.2×10⁻¹⁶。
- 形成三层证据链：**bulk 发现 → 单细胞定位 → GSE112943 独立队列验证**。

### 阶段 3.2–3.3：STRING PPI + cytoHubba 核心基因鉴定（脚本 23）

| 脚本 | 分析 | 输入 | 主要产物 |
|---|---|---|---|
| `23_string_ppi_cytohubba.R` | STRING v12.0 PPI 网络（268 候选基因 + 4 模块子网络） + cytoHubba 6 算法（MCC/Degree/Betweenness/Closeness/EPC/MNC） + Hub 基因双队列 AUC 验证 | cand268.csv + train55_combat.csv + GSE112943_kidney21_gene_matrix.csv + wgcna_module_kME.csv | PPI_268候选基因_互作边表.csv、PPI_268候选基因_网络统计.txt、PPI_268候选基因_网络图.png、cytoHubba_各指标排名_MCC_Degree_Betweenness_Closeness_EPC_MNC.csv、cytoHubba_Hub基因汇总表.csv、cytoHubba_Hub基因_Top20网络图.png、Hub基因_单基因AUC_训练集+验证集.csv、PPI_4模块_互作边表.csv、4 模块各 Top30hub.csv、PPI_cytoHubba_核心基因分析汇总报告.txt |

**关键结论（论文口径）**：
- 268 候选基因 PPI 网络显著富集：242 节点 / 2,971 边 / 平均度 24.55 / PPI enrichment p < 10⁻⁹⁹⁹。
- 6 种 cytoHubba 算法鉴定出 32 个 Hub 基因（≥2 指标 Top20），其中 5 个核心 Hub（≥5/6 指标 Top20）：**PTPRC、TYROBP、TLR2、CSF1R、CXCL10**——全部属于 turquoise 模块，双队列 AUC 均 > 0.7。
- Hub 基因诊断验证：31/32 训练 AUC > 0.7，28/32 验证 AUC > 0.7，27 个双队列 AUC > 0.7（84.4%）。
- MCC 与其他 5 项指标互补：MCC 偏好致密干扰素团块（OAS2/STAT1/IFIT1），Degree/Betweenness/Closeness/EPC/MNC 识别全局枢纽（PTPRC/TYROBP/TLR2/CSF1R/CXCL10）。
- **技术坑**：R 写中文文件名会报错 → 全部 ASCII 名输出后 Python 重命名；WGCNA 中文名 CSV 需先 `cp` 为 ASCII 副名；STRING API 一次提交 268 基因无压力（network 端点上限 500）。

### 阶段四：LASSO + 随机森林建模（脚本 24）

| 脚本 | 分析 | 输入 | 主要产物 |
|---|---|---|---|
| `24_lasso_rf_modeling.R` | LASSO logistic 回归（10 折 CV, deviance, lambda.min/1se） + 随机森林（ntree=1000, mtry=√268, OOB） + 5 PPI Hub 基因精简 RF + 双模型交集 signature + GSE112943 秩次法验证 + 1000 次置换检验 | cand268.csv + train55_combat.csv + GSE112943_kidney21_gene_matrix.csv | LASSO_lambda_min/1se_非零系数.csv、LASSO_CV曲线_系数路径.png、RF_特征重要性_全排序.csv、RF_Top20重要性条形图.png、RF_OOB误差曲线.png、RF_5Hub基因精简模型.csv、最终signature_双模型交集基因.csv、最终signature_验证集打分与置换检验.csv、最终signature_ROC曲线_置换分布.png、阶段四_LASSO_RF_汇总报告.txt |

**关键结论（论文口径）**：
- LASSO lambda.min 筛选 12 个非零基因（lambda.1se = 9 个），最大正系数 GATA3（2.224），最大负系数 PDE4B（−1.301）。
- RF OOB 准确率 98.18%（误差 1.82%），Top 5 全部为 I 型 IFN 应答基因（IFI44/ISG20/OAS2/HERC5/IFI16）。
- **最终 5 基因 signature**（LASSO.min ∩ RF Top20）：**IFI44、ISG20、GATA3、PARP12、TGFBI**——全部上调，全部 turquoise 模块。
- GSE112943 验证：AUC = 0.8878（95% CI: 0.7026–1.0000），p_perm = 0.106；保留 268 签名 AUC（0.9898）的 89.7%。
- 5 PPI Hub 基因精简 RF：OOB 准确率 92.73%，TYROBP Gini 重要性最高。
- **统计核心（IFI44 等）与拓扑核心（TLR2 等）完全不重叠但互补**：LASSO/RF 选 IFN 效应分子（表达差异最大），cytoHubba 选受体/信号接头（连接度最高）→ "受体感知 → 信号转导 → IFN 放大 → 组织重塑"完整通路。
- **技术坑**：10 折 CV type.measure="auc" 需每折 ≥10 样本（55/10=5.5 不满足）→ 改用 deviance；5 基因全上调导致 score_mat 中 down_genes 为空 → 需处理 mean(numeric(0))=NaN。

### 阶段五：ConsensusClusterPlus 分子分型（脚本 25）

| 脚本 | 分析 | 输入 | 主要产物 |
|---|---|---|---|
| `25_consensus_clustering.R` | ConsensusClusterPlus 无监督共识聚类（32 例 LN × 268 基因, km, euclidean, reps=1000, k=2–6）+ PAC 选 k + 亚型热图 + limma 亚型间差异 + ANOVA | cand268.csv + train55_combat.csv | 分子分型_PAC_k选择表.csv、分子分型_样本亚型分配.csv、分子分型_亚型热图_268签名.png、分子分型_亚型间差异表达_top20.csv、分子分型_亚型间ANOVA_全基因.csv、分子分型_results_k2to6.rds |
| `25b_subtype_characterization.R` | 亚型特征刻画：4 模块 eigengene + 21 免疫细胞 + 8 RCD 通路 KW 检验 + 亚型标志基因（limma 每亚型 vs 其余） | 25 产物 + wgcna_eigengenes.csv + 免疫浸润/RCD 评分 | 分子分型_亚型特征_KW检验汇总.csv、分子分型_亚型特征_综合热图.png、分子分型_模块活性_箱线图.png、分子分型_亚型标志基因_每亚型vs其余.csv |
| `25c_subtype_validation.R` | 验证集验证：训练集亚型 centroid（样本内秩次）→ GSE112943 14 例 LN 分配亚型（Spearman）+ 免疫模式一致性 | 25 产物 + GSE112943 矩阵 + 验证集免疫/RCD 评分 | 分子分型_验证集_样本亚型相关矩阵.csv、分子分型_验证集_亚型分配.csv、分子分型_验证集_免疫浸润亚型热图.png、分子分型_验证集_RCD亚型热图.png、分子分型_验证集_免疫模式一致性.csv |
| `25d_ccp_figures.R` | 重绘 CCP 关键图：CDF 曲线 + delta area + k=5 共识矩阵热图 | 25 产物 | 分子分型_CDF曲线.png、分子分型_delta_area曲线.png、分子分型_consensus矩阵热图_k5.png |

**关键结论（论文口径）**：
- PAC 选 k：k=2–6 的 PAC = 0.393/0.444/0.321/0.252/0.244；k=6 虽最小但 ΔPAC(k5→k6)=−0.008 边际可忽略且产生 2 例碎片亚型 → **选 k=5**（C1=8, C2=12, C3=6, C4=2, C5=4）。
- 亚型间差异：3/4 模块、16/21 免疫细胞、5/8 RCD 通路 FDR<0.05；ANOVA 231/268 基因（86.2%）亚型间差异。
- **C4（n=2）= 浆细胞/B 细胞富集亚型**（TNFRSF17/BCMA、CD27、IGHV3-9、CD79A、SPIB、STAP1、TRAT1，98 个上调标志）→ 对应 Berthier 2012 "IL/淋巴样" LN 亚型。
- **C2（n=12）= 髓系炎症亚型**（PTX3、CCR1、PLA2G7、AQP9、CD36、PLAUR、CCRL2，47 个上调标志）。
- C3（n=6）= 45 个下调标志 → 低炎症/代谢静止型。
- 验证：GSE112943 14 例 LN 经 centroid 分配 → C4=11、C3=2、C1=1；C1/C3/C4 免疫模式跨队列一致（r = 0.686/0.758/0.689）。
- **技术坑**：① CCP 的 consensusMatrix 无行名/列名，需用 consensusClass 的 names 补充；② Windows 文件系统大小写不敏感，`ccp_`→`CCP_` 重命名被当作同一文件 → 改用"分子分型_"前缀；③ pheatmap 的 annotation_colors 键必须与 annotation 列名精确匹配。

### 阶段六：TF 调控网络（脚本 26 系列）

| 脚本 | 分析 | 输入 | 主要产物 |
|---|---|---|---|
| `26_tf_regulatory_network.R` | DoRothEA A/B/C 级 regulon + VIPER(aREA) TF 活性推断（271 TF × 55 样本）+ limma LN vs Normal + 亚型 KW/limma + 模块 eigengene 相关 | dorothea_hs.rda + train55_combat.csv + wgcna_eigengenes.csv + ccp_样本亚型分配.csv | TF调控_活性矩阵_55例.csv、TF调控_regulon统计.csv、TF调控_LNvs正常_差异TF.csv、TF调控_火山图_LNvs正常.png、TF调控_亚型KW检验.csv、TF调控_亚型特异TF.csv、TF调控_亚型TF热图.png、TF调控_模块相关.csv |
| `26b_tf_validation.R` | 验证集 GSE112943 同 regulon+同流程推断 TF 活性 + limma LN vs KC + 与训练集方向一致性 | dorothea_hs.rda + GSE112943_kidney21_gene_matrix.csv | TF调控_验证集_活性矩阵.csv、TF调控_验证集_LNvsKC_差异TF.csv、TF调控_验证集_一致性汇总.csv、TF调控_验证集_一致性散点图.png |
| `26c_tf_consistency_test.R` | 一致性严格检验：top-N 分层一致率 + 10,000 次置换检验（双显著 TF） | 26/26b 产物 | TF调控_验证集_一致性富集检验.png |
| `26d_tf_key_boxplots.R` | 核心 TF 活性箱线图（ISGF3/髓系 × LN vs N；B 系程序 × 五亚型） | 26 产物 | TF调控_核心TF箱线图_LNvs正常.png、TF调控_核心TF箱线图_亚型.png |

**关键结论（论文口径）**：
- regulon：DoRothEA A/B/C 级 = 271 TF / 5321 靶基因 / 13223 边；GPL14663 平均靶基因命中率 85.3%，全部 TF 命中 ≥5。
- **LN vs Normal：178 个显著差异 TF（FDR<0.05，up 111/down 67）**；活性上调最强 = IRF9/STAT2/RUNX1/RUNX3/STAT1/SPI1/IRF1/IRF2 → **ISGF3（IRF9+STAT1+STAT2）干扰素轴 + 髓系（SPI1/RUNX1/3）双轴激活**，TF 层面独立复现 mRNA 模块信号。
- **亚型：115 个 TF 亚型间显著（KW FDR<0.05）**；C4 浆细胞型特异程序 = **PAX5/SPIB/POU2F2/BCL11A/MAF/TBX21/RELB**（B 系主调控），与 C4 基因标志（TNFRSF17/CD27）闭环；C3 低炎症型 84 个 TF 下调。
- 模块关联：turquoise 正相关 136 TF（SPI1/JUN/IKZF1/RELA/FOS = 髓系炎症程序）；brown 负相关 134 TF。
- **跨队列一致性：138 个双显著 TF 方向一致率 65.9%，置换检验 p=0.0021（null 均值 57.2%）**；top30 一致率 76.7%；不一致 TF（AR/HNF4G/NRF1/YY1）多为组织差异敏感的代谢/管家类。
- **技术坑（重要）**：viper 包已从 Bioconductor 3.22 移除 + GitHub 仓库删除（saezlab/viper 404），官方转向 decoupleR；CRAN/r-universe 当前镜像均不可用 → 用与 VIPER 数学等价的 aREA（解析秩次富集：mor 加权秩和 + 跨样本 NES 标准化）自实现，regulon 用 DoRothEA 官方数据（GitHub raw 下载 dorothea_hs.rda）。论文方法学必须写明此替代。

### 阶段六补充：TF–靶基因–模块三联网络主图（脚本 27）

| 脚本 | 分析 | 输入 | 主要产物 |
|---|---|---|---|
| `27_triple_network.R` | 三联网络主图构建：TF 调控程序（26 系列产物）× WGCNA 模块桥基因 × PPI 拓扑 Hub + 5 基因 signature，整合为单一可视化主图（igraph 三列分层布局 + regulon 有向边 + STRING PPI 无向边） | wgcna_module_kME.csv + cand268.csv + PPI_268_edges.csv(≥0.7) + dorothea_hs.rda + tf_limma_LN_vs_N.csv + tf_module_cor.csv + 23/24 脚本 Hub/signature 产物 | 三联网络_主图.png(4000×2600, 300dpi) + .pdf(13×8.5") + 三联网络_节点表.csv(79行) + 三联网络_边表.csv(157行) |

**网络结构与关键结论（论文口径）**：
- **79 节点 / 157 边**：TF 层 23 个（20/23 FDR<0.05），4 轴 = IFN(IRF9/STAT2/STAT1/IRF1/IRF2) + Myeloid(SPI1/RUNX1/RUNX3/JUN/FOS/RELA/IKZF1/CEBPB) + Bcell(PAX5/SPIB/POU2F2/BCL11A/MAF/TBX21/RELB) + Metab(FOXO1/PPARG/HNF4G)；桥基因 46 个（turquoise 25/red 15/pink 6）；Hub 5(PTPRC/TYROBP/TLR2/CSF1R/CXCL10) + Signature 5(IFI44/ISG20/GATA3/PARP12/TGFBI)。
- **边**：regulon 97 条（激活 94 / 抑制 3，其中跨层 TF→非TF 59 条）+ STRING PPI 60 条（仅含 Hub 节点的边）。
- **三轴闭环**：① ISGF3(IRF9+STAT1+STAT2)→IFN 效应分子(IFIT1/3/ISG15/MX1/OAS2)→CXCL10(Hub)→IFI44(sig)（PPI 边连接）；② SPI1/RUNX1→PTPRC/TYROBP/CSF1R(Hub)→髓系效应分子(CD14/CD163/CTSS/CYBB)，TLR2→CD14/LY96/CD36(先天免疫受体)；③ PAX5/SPIB/POU2F2/TBX21→B 系基因(MX2/LYN/CXCR4)；④ PPARG→CD36/LPL(red 代谢轴)。
- **桥基因定义**：268 签名中同时为 TF regulon 靶基因且 PPI Hub 邻居的模块基因；turquoise 按 |logFC| 取 top25，red 全 15、pink 全 6；排除兼为 TF 层节点的基因（IRF7 兼 pink 模块基因 + IFN 轴 TF）避免跨层重复。

**技术坑（重要）**：
1. **igraph 2.3.2 无内置 "diamond" shape**：仅 circle/crectangle/csquare/none/pie/raster/rectangle/sphere/square/vrectangle → 需用 `add_shape("diamond", clip=shapes("circle")$clip, plot=function(coords, v=NULL, params){...})` 注册自定义菱形；**接口签名**：igraph 2.x 的 plot 函数参数是 `coords`（坐标矩阵）+ `params`（访问器，第一个参数是 type 即 "vertex"/"edge"/"plot"，第二个参数是属性名如 "size"），**不是**旧版的 `function(x, y, w, h, col, border, lwd, ...)`。
2. **`rescale=FALSE` 必须设置**：igraph 默认 `rescale=TRUE` 把 layout 缩放到 [-1,1]，导致后续 `text()`（列标题）/`legend()` 的用户坐标失效（标题和图例不显示）。必须 `rescale=FALSE` + `xlim/ylim` 显式设置用户坐标范围。
3. **图例 inset 策略**：用 `par(fig=c(x1,x2,y1,y2), new=TRUE, mar=c(0,0,0,0))` + `plot.new(); plot.window(...)` 创建独立 inset 区域放 legend，避免被 igraph 主图扩展范围挤出可视区。列标题用 `text()` 而非 `mtext()`（后者 `at` 参数在 `outer=FALSE` 时用用户坐标，三个标题会挤成一团）。
4. **IRF7 跨层去重**：IRF7 既是 IFN 轴 TF 又是 pink 模块 268 签名基因 → `graph_from_data_frame()` 报 "duplicated vertex names" → 桥基因 `setdiff(bridge, c(hubs, sig5, tfs_all))` 排除 TF 层节点。
5. **PPI 边精简**：完整 score≥0.7 子网 298 条直接绘制会糊图 → 仅保留含 Hub 节点的边（60 条）。
6. **桥基因标签精简**：turquoise 36→25 节点 + 只显示 top10 标签（按 |logFC| 排序）；red 15 只显示 top8；pink 全 6；总标签 24 个，平衡信息量与可读性。
7. **Windows R 中文文件名**：R 直接 `write.csv("中文名.csv")` 失败 → 全部 ASCII 名输出后 bash `cp` 重命名。

### 阶段七：临床相关分析 —— ISN/RPS 病理分级 × 分子特征（脚本 28）

| 脚本 | 分析 | 输入 | 主要产物 |
|---|---|---|---|
| `28_clinical_correlation.R` | GSE127797 ISN/RPS 2003 分级 × 28 项分子特征关联分析（KW + Spearman + Wilcoxon，4 类检验 × 28 特征 = 112 次检验）+ CCP 分子分型跨数据集分配 × ISN/RPS 交叉检验 + NephroSeq V5 文献引用 | clinical_GSE127797_ISN_RPS.csv + GSE127797_GPL24299_41LNglom_expr.csv + cand268.csv + wgcna_module_kME.csv + 分子分型_样本亚型分配.csv + train55_combat.csv | 临床关联_ISN_RPS_统计结果.csv(112行)、临床关联_ISN_RPS_箱线图.png、临床关联_ISN_RPS_热图.png、临床关联_分析摘要.txt、临床关联_GSE127797_ISN_RPS数据.csv |

**关键结论（论文口径）**：
- **5 基因签名（IFI44/ISG20/GATA3/PARP12/TGFBI）与病理活动性评分（Subclass 0–6）显著正相关（Spearman ρ=0.455, p=0.020）**——唯一达到 nominal 显著性的结果；IFI44（ρ=0.351, p=0.078）和 PTPRC/CD45（ρ=0.342, p=0.087）为驱动基因。
- 268 基因签名在增殖型 vs 非增殖型 LN 中边际高表达（Wilcoxon p=0.065, higher_in_prolif）。
- TYROBP 在 ISN/RPS 各分级间边际差异（KW p=0.053），IV+V 级最高。
- CCP 分子分型与 ISN/RPS 分级无显著关联（Fisher p=0.880），两者捕获 LN 异质性的不同维度。
- GSE32591 训练集的 eGFR/GFR slope 数据仅在 NephroSeq V5 在线工具可用；引用 Zhou et al. 2022 (PMID 35967373)：TGFBI 在较高 WHO 分级中上调（与本研究方向一致）。
- **NephroSeq V5 文献证据系统检索**（阶段七补充）：8/10 基因有已发表证据，7/8 方向与 GSE127797 一致。详见 `论文_NephroSeq_文献证据汇总.md`（11 篇文献引用 + 2 张证据表 + 10 基因逐条评述 + 中英论文段落）和 `NephroSeq_文献证据_汇总表.csv`（21 行）。
- FDR 校正后无特征达显著（样本量 n=41 限制），需更大队列验证。

**技术坑（重要）**：
1. **data.frame 列赋值丢失 names 属性**：`df[["col"]] <- named_vector` 后 `df[["col"]]` 返回无 names 的向量 → 后续 `df[["col"]][sample_names]` 按名索引返回全 NA。修复：用位置赋值 `df[["col"]] <- df_src[["col"]]`（行序一致时），或直接赋值原始 vector 而非经 data.frame 中转。
2. **prcomp scale.=TRUE 零方差基因**：零方差基因经 scale() 产生 NaN → SVD 全局 NaN。修复：`calc_eigengene()` 内 `gene_sds <- apply(sub, 2, sd); sub <- sub[, gene_sds > 0]`。
3. **GSE32591 临床数据不可从 GEO 获取**：ISN/RPS class、eGFR 不在 Series Matrix metadata 中。**已解决**：通过 NephroSeq V5 REST API 直接批量查询（见阶段七补充，脚本 29/29b）。

### 阶段七补充：NephroSeq V5 直接 API 查询（脚本 29/29b，2026-08-18）

| 脚本 | 分析 | 输入 | 主要产物 |
|---|---|---|---|
| `29_nephroseq_api_query.py` | NephroSeq V5 REST API 批量查询 10 基因（5 签名 + 5 Hub）全量分析；API 端点自前端 JS 逆向；实际执行用 curl `--max-time 300`（urllib 60s 超时不够，响应 3.2–3.7MB 需 100–200s） | nephroseq.org `/api/gene/{symbol}/requestId/{int}` + `/api/analysis/gene/{geneId}/requestId/{int}` POST | `_nephroseq_raw/*.json`（10 基因原始响应） |
| `29b_nephroseq_parse.py` | 解析 10 个 JSON：提取临床相关分析（GFR/WHO LN/血清肌酐/蛋白尿/Disease vs Control）+ 狼疮数据集（Berthier/ERCB/Peterson Lupus）分析 | `_nephroseq_raw/*.json` | `NephroSeq_API_10基因_分析结果.csv`（3,225 行）、`NephroSeq_API_10基因_摘要.txt` |

**API 逆向工程要点（复现必读）**：
1. **端点**：`baseUrl = "https://nephroseq.org/api"`；基因符号搜索 `/api/gene/{symbol}/requestId/{int}`；基因分析 `/api/analysis/gene/{geneId}/requestId/{int}`（POST，body=`{"foldChange":0,"pValue":1,"rValue":0}` 放松阈值取全量）；响应字段为 `analysisDisplayModels`（不是 `analyses`）。
2. **NephroSeq 内部基因 ID ≠ NCBI Entrez ID**（5/10 不一致：IFI44=10561、ISG20=3669、TGFBI=7045、TLR2=7097、CXCL10=3627），必须先按符号搜索拿内部 ID。
3. **requestId 是 Java int**（上限 ~2.1×10⁹）：传 Unix 毫秒时间戳（~1.78×10¹²）会 400 Bad Request；前端原始代码用 `getUTCMilliseconds()`（0–999），用小整数（如 123）即可。
4. **数据库版本**：ns5_042_20230418（2023 年 4 月），36 数据集 / 2,105 样本；Berthier Lupus Glom = GSE32591 肾小球（训练集），TubInt = 小管间质，ERCB/Peterson Lupus = 独立 LN 队列。
5. **Python urllib 注意**：需禁用 SSL 验证（`ctx.check_hostname=False; ctx.verify_mode=ssl.CERT_NONE`，企业网络证书链问题）；SPA 路由 `/genesummary` 对非 JS 客户端 404，不要走网页路由。

**关键结论（论文口径，详见《论文_NephroSeq_文献证据汇总.md》Section 2A + 《论文_临床相关_方法与结果.md》Section 2.7）**：
- 10 基因 × 511–576 分析 = 5,632 总分析；790 显著（p<0.05）；630 狼疮数据集分析。
- **全部 10 基因在 GSE32591（Berthier Lupus Glom, n=46）Disease vs Control 显著上调**（FC=2.33–10.15，9/10 p<0.0001）→ 训练集 DEG 的外部方法学交叉验证；ERCB 独立队列 7/10 复现。
- **WHO LN Class 最强 = TGFBI**（FC=2.07, p=0.0003）；PTPRC（FC=2.64, p=0.016）/TYROBP/CSF1R 名义显著。
- **GFR (MDRD) 区室依赖**：小管间质 4/5 Hub 显著负相关（TLR2 r=−0.520 p=0.003 最强，PTPRC −0.455、TYROBP −0.398、CSF1R −0.386），ERCB TubInt 独立复现 TLR2 r=−0.849 p=0.016；肾小球区室 GFR 全 ns → "小球=活动性炎症、间质=功能损伤"区室分工。
- **血清肌酐（GSE32591 Glom, n=31）**：PARP12 r=−0.427 p=0.017（唯一无文献证据基因获得首个 NephroSeq 证据）、IFI44 r=−0.393 p=0.029。
- Berthier Lupus Mouse Kidney 蛋白尿状态：9/10 基因蛋白尿阳性组显著上调（GATA3 方向不一致）。

### 阶段六补充：单细胞 TF 活性定位（decoupleR + AUCell，脚本 31c/31d，2026-08-20）

| 脚本 | 分析 | 输入 | 主要产物 |
|---|---|---|---|
| `31c_decoupler_aucell.R` | decoupleR/AUCell 单细胞 TF 活性打分（257 TF × 2,838 cell）+ 按 22 簇/5 谱系聚合 + 与 bulk aREA 178 差异 TF 交叉对比 + KW 检验 | AMP_SLE_seurat_with_scores.rds（22,447×2,838）、dorothea_hs.rda（ABC级271 TF）、tf_limma_LN_vs_N.csv | `sc_tf_aucell_activity.csv` (12.4MB)、`sc_tf_celltype_mean.csv`、`sc_tf_lineage_mean.csv`、`sc_tf_KW_celltype.csv`、`sc_tf_bulk_sc_comparison.csv`、`sc_tf_celltype_bulkcor.csv` |
| `31d_sc_tf_visualization.R` | 5 张可视化：KW Top50 热图 + bulk差异TF按方向热图 + 细胞类型-bulk相关性条形图 + 关键TF UMAP overlay + 谱系箱线图 | 上述 CSV + Seurat X/Y 坐标 | `sc_tf_heatmap_kw_top50.png`、`sc_tf_heatmap_bulk_sig.png`、`sc_tf_celltype_bulkcor_bar.png`、`sc_tf_umap_key_tfs.png`、`sc_tf_lineage_boxplot.png` |

**关键技术决策（论文方法学必写）**：
1. **不用完整 SCENIC 选 decoupleR 路径**：Holland et al. 2020 (*Genome Biology*) 基准测试证明 DoRothEA 审编 regulon + AUCell 在 scRNA-seq 上**部分优于** SCENIC（de novo 推断）——因为基因集质量比统计方法更关键。本研究优先选择路径稳健性而非 de novo 创新。
2. **绕开 decoupleR::run_aucell 调 AUCell 直接调用**：decoupleR v2.16 内部硬编码 `MulticoreParam(workers=nproc)`，在 Windows 平台触发 `doMC` 不可用错误。改为直接调用 `AUCell::AUCell_buildRankings` + `AUCell_calcAUC` + `getAUC`，参数与 decoupleR 完全一致（`abs(mat)` + `aucMaxRank=5%` + `BPPARAM=SerialParam()` + `nCores=1`），AUCell_calcAUC 体内 36.7s 完成 257×2838 打分。
3. **核心生物学发现（机制层）**：
   - **ISGF3 干扰素轴（IRF9 AUC=0.730、STAT2=0.514、IRF1=0.248）全部峰值在 CB3（B 细胞亚型）**，CM 居次——从机制上解释 C4 浆细胞富集亚型为何同时是 IFN-high
   - **CE0 是唯一与 bulk LN logFC 负相关的细胞类型（ρ=−0.153）**，其他 21 个细胞类型全部弱正相关（~+0.23）——LN 是"免疫获得 LN 程序 + 上皮丧失稳态程序"的双向失调
   - **bulk 上调 TF（111）单细胞最高活性分布**：CB3 (15) + CB2b (14) + CM2 (11) + CT1 (10) + CD0 (8) → B细胞+髓系双峰，与 ConsensusClusterPlus C4/C2 亚型机制收敛
   - **bulk 下调 TF（67）最高活性集中在 CE0 (18)** → 上皮身份程序（HNF1A/HNF4A）正是 LN 攻击的目标

**R 包依赖**：`BiocManager::install(c('decoupleR','AUCell'))`（v2.16 / v1.32）
