# Hard-coded path audit (2026-12-03)

Generated automatically from the exact script files archived in `scripts_reproducible/`.
Scripts were archived **byte-identical** to the files used for the analyses reported in
the manuscript; no code was rewritten. A subset still carries absolute paths from the
development machine. Supply `<BASE>` explicitly when running and replace any hard-coded
prefix as needed (see README section 3).

Total matching lines: **73** across **55** of **92** code files.

| Category | Lines |
|---|---|
| hard-coded path (other) | 35 |
| hard-coded I/O path | 20 |
| parameter default (BASE overridable) | 16 |
| comment/example | 2 |

| File | Line | Category | Source line (truncated) |
|---|---|---|---|
| `04_fix_user_file_symbols.py` | 13 | hard-coded path (other) | `用户文件默认 = F:/2026.8.16起博士课题返工/GSE37463-GPL11670-正常肾小球样本18_我下载，用于验证正确性.csv` |
| `04_fix_user_file_symbols.py` | 19 | hard-coded path (other) | `r"F:/2026.8.16起博士课题返工/GSE37463-GPL11670-正常肾小球样本18_我下载，用于验证正确性.csv")` |
| `06_rebuild_final.py` | 5 | hard-coded path (other) | `用户文件默认 = F:/2026.8.16起博士课题返工/GSE37463-GPL11670-正常肾小球样本18_我下载，用于验证正确性.csv` |
| `06_rebuild_final.py` | 12 | hard-coded path (other) | `r"F:/2026.8.16起博士课题返工/GSE37463-GPL11670-正常肾小球样本18_我下载，用于验证正确性.csv")` |
| `07_gse32591_gene_diff.py` | 9 | hard-coded path (other) | `U_DIR = 'F:/2026.8.16起博士课题返工/'` |
| `08_gse32591_gene_diff2.py` | 10 | hard-coded path (other) | `'F:/2026.8.16起博士课题返工/我下载用于验证/GSE32591_LN肾小球样本32_我下载用于验证.csv')` |
| `14d_gse112943_validation.R` | 7 | hard-coded I/O path | `setwd("C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59")` |
| `14e_tissue_composition_check.R` | 8 | hard-coded I/O path | `setwd("C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59")` |
| `20_immune_infiltration.R` | 14 | hard-coded path (other) | `base <- "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"` |
| `21_rcd_panorama.R` | 11 | hard-coded path (other) | `base <- "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"` |
| `22_amp_sle_singlecell_localization.R` | 13 | hard-coded path (other) | `base <- "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"` |
| `22_amp_sle_singlecell_localization.R` | 14 | hard-coded path (other) | `sc_dir <- "F:/2026.3.16起博士课题攻关/肾小球训练集4加验证集1/肾小球22簇免疫分析6.26-27"` |
| `23_string_ppi_cytohubba.R` | 207 | hard-coded path (other) | `src <- "F:/2026.8.16起博士课题返工/WGCNA_基因模块归属与kME_GS.csv"` |
| `24_lasso_rf_modeling.R` | 33 | parameter default (BASE overridable) | `BASE <- if (length(args) >= 1) args[1] else "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"` |
| `24b_frozen_model_validation.R` | 28 | parameter default (BASE overridable) | `BASE <- if (length(args) >= 1) args[1] else "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"` |
| `25_consensus_clustering.R` | 7 | parameter default (BASE overridable) | `BASE <- ifelse(is.na(args[1]), "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59", args[1])` |
| `25b_subtype_characterization.R` | 6 | parameter default (BASE overridable) | `BASE <- ifelse(is.na(args[1]), "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59", args[1])` |
| `25c_subtype_validation.R` | 6 | parameter default (BASE overridable) | `BASE <- ifelse(is.na(args[1]), "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59", args[1])` |
| `25d_ccp_figures.R` | 6 | parameter default (BASE overridable) | `BASE <- ifelse(is.na(args[1]), "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59", args[1])` |
| `28_clinical_correlation.R` | 22 | hard-coded I/O path | `setwd("C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59")` |
| `29_nephroseq_api_query.py` | 228 | hard-coded path (other) | `outdir = "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"` |
| `29b_nephroseq_parse.py` | 11 | hard-coded path (other) | `RAW_DIR = "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59/_nephroseq_raw"` |
| `29b_nephroseq_parse.py` | 12 | hard-coded path (other) | `OUT_DIR = "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"` |
| `31_check_resources.R` | 2 | hard-coded I/O path | `setwd("C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59")` |
| `31b_check_meta.R` | 3 | hard-coded I/O path | `obj <- readRDS("F:/2026.8.16起博士课题返工/AMP_SLE_seurat_with_scores.rds")` |
| `31c_decoupler_aucell.R` | 14 | hard-coded I/O path | `setwd("C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59")` |
| `31c_decoupler_aucell.R` | 18 | hard-coded I/O path | `obj <- readRDS("F:/2026.8.16起博士课题返工/AMP_SLE_seurat_with_scores.rds")` |
| `31d_sc_tf_visualization.R` | 14 | hard-coded I/O path | `setwd("C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59")` |
| `31d_sc_tf_visualization.R` | 17 | hard-coded I/O path | `obj <- readRDS("F:/2026.8.16起博士课题返工/AMP_SLE_seurat_with_scores.rds")` |
| `48a_ifn_baseline_comparison.R` | 28 | hard-coded I/O path | `setwd("C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59")` |
| `49_rank_biserial_effect_sizes.R` | 9 | hard-coded I/O path | `setwd(utils::shortPathName("F:/2026.8.16起博士课题返工"))` |
| `50_stratified_bootstrap_sensitivity.R` | 7 | hard-coded I/O path | `setwd(utils::shortPathName("F:/2026.8.16起博士课题返工"))` |
| `50b_stratified_bootstrap_raw_scores.R` | 7 | hard-coded I/O path | `setwd("C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59")` |
| `51_soft_threshold_table.R` | 4 | comment/example | `## 输出: F:/2026.8.16起博士课题返工/repro_smoke/soft_threshold_fitindices_train55.csv` |
| `51_soft_threshold_table.R` | 6 | hard-coded I/O path | `setwd("C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59")` |
| `51_soft_threshold_table.R` | 27 | hard-coded I/O path | `write.csv(fi, utils::shortPathName("F:/2026.8.16起博士课题返工/repro_smoke/soft_threshold_fitindices_train55.csv"),` |
| `51_soft_threshold_table.R` | 29 | hard-coded path (other) | `cat("saved: F:/2026.8.16起博士课题返工/repro_smoke/soft_threshold_fitindices_train55.csv\n")` |
| `52_disease_specificity_stratified_ci.R` | 4 | comment/example | `## Input:   F:/2026.8.16.../disease_specificity_scores.csv (per-sample s268/s5 scores)` |
| `52_disease_specificity_stratified_ci.R` | 7 | hard-coded I/O path | `setwd("C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59")` |
| `52b_disease_specificity_full_ci.R` | 8 | hard-coded I/O path | `setwd("C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59")` |
| `52c_gse127797_onesample_effect.R` | 10 | hard-coded I/O path | `setwd("C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59")` |
| `52d_SLE_vs_otherKD_composition.R` | 10 | hard-coded I/O path | `setwd("C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59")` |
| `53_remaining_missing_stats.R` | 10 | hard-coded I/O path | `setwd("C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59")` |
| `59e_xenium_panel_coverage_vs_brown.py` | 17 | hard-coded path (other) | `WORK = r"C:\Users\Administrator\WorkBuddy\2026-08-14-20-17-59"` |
| `59i_geomx_wta_coverage_vs_brown.py` | 16 | hard-coded path (other) | `WORK = r"C:\Users\Administrator\WorkBuddy\2026-08-14-20-17-59"` |
| `59j_sync_to_F.py` | 11 | hard-coded path (other) | `r"C:\Users\Administrator\WorkBuddy\2026-08-14-20-17-59\brown模块_公共数据可得性检索报告_2026-10-03.md",` |
| `59j_sync_to_F.py` | 12 | hard-coded path (other) | `r"C:\Users\Administrator\WorkBuddy\2026-08-14-20-17-59\brown模块_独立研究可行性与思路清单.md",` |
| `59j_sync_to_F.py` | 14 | hard-coded path (other) | `SRC_SCRIPT_DIR = r"C:\Users\Administrator\WorkBuddy\2026-08-14-20-17-59\scripts_reproducible"` |
| `59j_sync_to_F.py` | 15 | hard-coded path (other) | `DST_ROOT = r"F:\2026.8.16起博士课题返工"` |
| `60a_brown_within_PT_test.R` | 9 | hard-coded path (other) | `base <- "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"` |
| `60b_brown_within_PT_axis.R` | 11 | hard-coded path (other) | `base <- "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"` |
| `60c_brown_vs_PT_markers.R` | 7 | hard-coded path (other) | `base <- "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"` |
| `60d_brown_composition_confound_test.R` | 14 | hard-coded path (other) | `base <- "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"` |
| `61a_gse98422_build_counts.py` | 27 | parameter default (BASE overridable) | `BASE = "F:/2026.8.16起博士课题返工"` |
| `61b_gse98422_score.R` | 14 | parameter default (BASE overridable) | `BASE <- "C:/Users/Administrator/AppData/Local/Temp/gse98422_in"` |
| `61b_gse98422_score.R` | 15 | hard-coded path (other) | `OUT  <- "C:/Users/Administrator/AppData/Local/Temp/gse98422_out"` |
| `61c_control_baseline_crosscheck.R` | 14 | parameter default (BASE overridable) | `BASE <- "C:/Users/Administrator/AppData/Local/Temp/gse98422_in"` |
| `61c_control_baseline_crosscheck.R` | 15 | hard-coded path (other) | `OUT  <- "C:/Users/Administrator/AppData/Local/Temp/gse98422_out"` |
| `61d_redraw_wgcna_module_trait.R` | 10 | hard-coded path (other) | `RDATA <- "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59/wgcna_train55.RData"` |
| `61d_redraw_wgcna_module_trait.R` | 11 | hard-coded path (other) | `OUT   <- "C:/Users/Administrator/AppData/Local/Temp/wgcna_redraw"` |
| `61d_sync_brown_verdict_to_F.py` | 5 | hard-coded path (other) | `SRC_ROOT = r"C:\Users\Administrator\WorkBuddy\2026-08-14-20-17-59"` |
| `61d_sync_brown_verdict_to_F.py` | 8 | hard-coded path (other) | `DST_ROOT = r"F:\2026.8.16起博士课题返工"` |
| `61e_otherKD_TMD_sensitivity.R` | 9 | hard-coded path (other) | `IN  <- "C:/Users/Administrator/AppData/Local/Temp/gse98422_in"` |
| `61e_otherKD_TMD_sensitivity.R` | 10 | hard-coded path (other) | `OUT <- "C:/Users/Administrator/AppData/Local/Temp/otherkd_sens"` |
| `62b_brown_in_ampsle2.py` | 10 | parameter default (BASE overridable) | `BASE = "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"` |
| `62c_brown35_replication.py` | 7 | parameter default (BASE overridable) | `BASE = "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"` |
| `62d_clock_gc_confound.py` | 7 | parameter default (BASE overridable) | `BASE = "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"` |
| `62e_axis_magnitude_by_celltype.py` | 9 | parameter default (BASE overridable) | `BASE = "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"` |
| `62f_gsea_pt_check.py` | 8 | hard-coded path (other) | `PUB = "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59/ampsle2_pub"` |
| `62g_gsea_chronicity_check.py` | 7 | hard-coded path (other) | `PUB = "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59/ampsle2_pub"` |
| `63a_scan_turquoise_ifn.py` | 4 | parameter default (BASE overridable) | `BASE = r"C:\Users\Administrator\WorkBuddy\2026-08-14-20-17-59\P1_SCI_投稿_JTM"` |
| `63b_module_vs_coreifn_dilution.py` | 7 | parameter default (BASE overridable) | `BASE = "C:/Users/Administrator/WorkBuddy/2026-08-14-20-17-59"` |
| `64_apply_ifn_caption_fix.py` | 7 | parameter default (BASE overridable) | `BASE = r"C:\Users\Administrator\WorkBuddy\2026-08-14-20-17-59"` |
