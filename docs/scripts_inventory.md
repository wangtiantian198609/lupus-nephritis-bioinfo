# Script inventory

Auto-generated on 2026-10-19 from `scripts_reproducible/` (107 entries).
Stage labels reflect the analysis pipeline described in README.md.

| # | File | Language | Size (B) | Pipeline stage |
|---|---|---|---|---|
| 00 | `00_prepare_inputs.py` | Python | 2449 | S0 Input preparation |
| 00b | `00b_gpl14663_entrez2symbol.py` | Python | 5970 | S0 Input preparation |
| 01 | `01_extract_gse32591_glom.py` | Python | 4293 | S1 Data extraction |
| 02 | `02_extract_gse37463_gpl14663_9normal.py` | Python | 5815 | S1 Data extraction |
| 03 | `03_extract_gse127797_glom.py` | Python | 4974 | S1 Data extraction |
| 04 | `04_fix_user_file_symbols.py` | Python | 5582 | S1 Data extraction |
| 05 | `05_audit_online_maps.py` | Python | 1951 | S1 Data extraction |
| 06 | `06_rebuild_final.py` | Python | 3543 | S1 Data extraction |
| 07 | `07_gse32591_gene_diff.py` | Python | 6630 | S1 Data extraction |
| 08 | `08_gse32591_gene_diff2.py` | Python | 4433 | S1 Data extraction |
| 09 | `09_build_train55_merged.R` | R | 2646 | S2 Training set construction |
| 10 | `10_combat_train55.R` | R | 3537 | S2 Training set construction |
| 11 | `11_adonis_limma_evidence.R` | R | 4147 | S2 Training set construction |
| 12 | `12_sensitivity_rbe_check.R` | R | 5867 | S2 Training set construction |
| 13 | `13_wgcna_train55.R` | R | 6322 | S3 WGCNA / validation robustness |
| 14 | `14_validation_robustness.R` | R | 19172 | S3 WGCNA / validation robustness |
| 14b | `14b_strict_top3_check.R` | R | 3646 | S3 WGCNA / validation robustness |
| 14c | `14c_platform_aware_checks.R` | R | 8933 | S3 WGCNA / validation robustness |
| 14d | `14d_gse112943_validation.R` | R | 6474 | S3 WGCNA / validation robustness |
| 14e | `14e_tissue_composition_check.R` | R | 10298 | S3 WGCNA / validation robustness |
| 14f | `14f_missing_gene_bias_check.py` | Python | 11964 | S3 WGCNA / validation robustness |
| 15 | `15_cv_degenerate_check.R` | R | 2936 | S3 WGCNA / validation robustness |
| 15b | `15b_merge96_sensitivity.R` | R | 11397 | S3 WGCNA / validation robustness |
| 16 | `16_enrichment_analysis.R` | R | 17306 | S4 Enrichment & visualization |
| 17 | `17_enrichment_supplement.R` | R | 12293 | S4 Enrichment & visualization |
| 18 | `18_gsea_supplement.R` | R | 5155 | S4 Enrichment & visualization |
| 19 | `19_plot_modules_relaxed.R` | R | 3405 | S4 Enrichment & visualization |
| 20 | `20_immune_infiltration.R` | R | 7524 | S5 Immune / RCD panorama |
| 21 | `21_rcd_panorama.R` | R | 7689 | S5 Immune / RCD panorama |
| 22 | `22_amp_sle_singlecell_localization.R` | R | 11994 | S6 Single-cell localization |
| 23 | `23_string_ppi_cytohubba.R` | R | 23166 | S6 Single-cell localization |
| 24 | `24_lasso_rf_modeling.R` | R | 21916 | S7 Modelling (LASSO / RF) |
| 24b | `24b_frozen_model_validation.R` | R | 8921 | S7 Modelling (LASSO / RF) |
| 25 | `25_consensus_clustering.R` | R | 7265 | S8 Molecular subtyping |
| 25b | `25b_subtype_characterization.R` | R | 6508 | S8 Molecular subtyping |
| 25c | `25c_subtype_validation.R` | R | 7846 | S8 Molecular subtyping |
| 25d | `25d_ccp_figures.R` | R | 3542 | S8 Molecular subtyping |
| 26 | `26_tf_regulatory_network.R` | R | 10292 | S9 TF regulatory network |
| 26b | `26b_tf_validation.R` | R | 6394 | S9 TF regulatory network |
| 26c | `26c_tf_consistency_test.R` | R | 3595 | S9 TF regulatory network |
| 26d | `26d_tf_key_boxplots.R` | R | 2230 | S9 TF regulatory network |
| 28 | `28_clinical_correlation.R` | R | 20301 | S10 Clinicopathological association |
| 29 | `29_nephroseq_api_query.py` | Python | 10469 | S10 Clinicopathological association |
| 29b | `29b_nephroseq_parse.py` | Python | 11001 | S10 Clinicopathological association |
| 31 | `31_check_resources.R` | R | 1716 | S11 Resource / decoupler checks |
| 31b | `31b_check_meta.R` | R | 583 | S11 Resource / decoupler checks |
| 31c | `31c_decoupler_aucell.R` | R | 7603 | S11 Resource / decoupler checks |
| 31d | `31d_sc_tf_visualization.R` | R | 6522 | S11 Resource / decoupler checks |
| 48a | `48a_ifn_baseline_comparison.R` | R | 12576 | S12 Statistics & CI (revisions) |
| 49 | `49_rank_biserial_effect_sizes.R` | R | 2080 | S12 Statistics & CI (revisions) |
| 50 | `50_stratified_bootstrap_sensitivity.R` | R | 1967 | S12 Statistics & CI (revisions) |
| 50b | `50b_stratified_bootstrap_raw_scores.R` | R | 2632 | S12 Statistics & CI (revisions) |
| 51 | `51_soft_threshold_table.R` | R | 1275 | S12 Statistics & CI (revisions) |
| 52 | `52_disease_specificity_stratified_ci.R` | R | 3067 | S12 Statistics & CI (revisions) |
| 52b | `52b_disease_specificity_full_ci.R` | R | 9455 | S12 Statistics & CI (revisions) |
| 52c | `52c_gse127797_onesample_effect.R` | R | 3380 | S12 Statistics & CI (revisions) |
| 52d | `52d_SLE_vs_otherKD_composition.R` | R | 2952 | S12 Statistics & CI (revisions) |
| 53 | `53_remaining_missing_stats.R` | R | 4524 | S12 Statistics & CI (revisions) |
| 59a | `59a_geo_hits_brown_followup.json` | output/json | 244061 | X1 Exploratory: external panel / GEO survey |
| 59a | `59a_geo_search_brown_followup.py` | Python | 6071 | X1 Exploratory: external panel / GEO survey |
| 59b | `59b_fetch_geo_soft_candidates.py` | Python | 5227 | X1 Exploratory: external panel / GEO survey |
| 59b | `59b_geo_candidates_parsed.json` | output/json | 80804 | X1 Exploratory: external panel / GEO survey |
| 59c | `59c_parse_geo_cache_detail.py` | Python | 4022 | X1 Exploratory: external panel / GEO survey |
| 59d | `59d_geo_round2.json` | output/json | 24367 | X1 Exploratory: external panel / GEO survey |
| 59d | `59d_targeted_geo_round2.py` | Python | 5183 | X1 Exploratory: external panel / GEO survey |
| 59e | `59e_xenium_panel_coverage_vs_brown.py` | Python | 5771 | X1 Exploratory: external panel / GEO survey |
| 59e | `59e_xenium_panel_genes.txt` | output/text | 3298 | X1 Exploratory: external panel / GEO survey |
| 59f | `59f_geo_round3.json` | output/json | 73667 | X1 Exploratory: external panel / GEO survey |
| 59f | `59f_geo_round3_spatial_human.py` | Python | 6330 | X1 Exploratory: external panel / GEO survey |
| 59g | `59g_scan_series_matrix_annotations.py` | Python | 4820 | X1 Exploratory: external panel / GEO survey |
| 59h | `59h_final_gap.json` | output/json | 34661 | X1 Exploratory: external panel / GEO survey |
| 59h | `59h_final_gap_check.py` | Python | 6806 | X1 Exploratory: external panel / GEO survey |
| 59i | `59i_geomx_wta_coverage_vs_brown.py` | Python | 3648 | X1 Exploratory: external panel / GEO survey |
| 59i | `59i_wta_targets.txt` | output/text | 542220 | X1 Exploratory: external panel / GEO survey |
| 59j | `59j_sync_to_F.py` | Python | 2147 | X1 Exploratory: external panel / GEO survey |
| 60a | `60a_brown_within_PT_test.R` | R | 1450 | X2 Exploratory: brown-PT analysis |
| 60b | `60b_brown_within_PT_axis.R` | R | 3936 | X2 Exploratory: brown-PT analysis |
| 60b | `60b_report.txt` | output/text | 1996 | X2 Exploratory: brown-PT analysis |
| 60c | `60c_brown_vs_PT_markers.R` | R | 3240 | X2 Exploratory: brown-PT analysis |
| 60c | `60c_report.txt` | output/text | 4040 | X2 Exploratory: brown-PT analysis |
| 60d | `60d_brown_composition_confound_test.R` | R | 6418 | X2 Exploratory: brown-PT analysis |
| 60d | `60d_report.txt` | output/text | 3562 | X2 Exploratory: brown-PT analysis |
| 61a | `61a_geo_search_ln_kidney_sc.py` | Python | 3199 | X3 Exploratory: single-cell GEO survey |
| 61a | `61a_ln_kidney_sc_hits.json` | output/json | 1083 | X3 Exploratory: single-cell GEO survey |
| 61a | `61a_report.txt` | output/text | 605 | X3 Exploratory: single-cell GEO survey |
| 61b | `61b_geo_search_ln_kidney_sc_v2.py` | Python | 3342 | X3 Exploratory: single-cell GEO survey |
| 61b | `61b_ln_kidney_sc_hits.json` | output/json | 57981 | X3 Exploratory: single-cell GEO survey |
| 61b | `61b_report.txt` | output/text | 29563 | X3 Exploratory: single-cell GEO survey |
| 61c | `61c_fetch_ln_sc_candidates.py` | Python | 3192 | X3 Exploratory: single-cell GEO survey |
| 61c | `61c_ln_sc_candidates.json` | output/json | 37603 | X3 Exploratory: single-cell GEO survey |
| 61c | `61c_report.txt` | output/text | 17331 | X3 Exploratory: single-cell GEO survey |
| 61d | `61d_sync_brown_verdict_to_F.py` | Python | 3307 | X3 Exploratory: single-cell GEO survey |
| 62a | `62a_inspect_ampsle2_deg.py` | Python | 954 | X4 Exploratory: AMP-SLE re-analysis |
| 62b | `62b_brown_in_ampsle2.py` | Python | 5305 | X4 Exploratory: AMP-SLE re-analysis |
| 62c | `62c_brown35_replication.py` | Python | 3732 | X4 Exploratory: AMP-SLE re-analysis |
| 62d | `62d_clock_gc_confound.py` | Python | 2813 | X4 Exploratory: AMP-SLE re-analysis |
| 62e | `62e_axis_magnitude_by_celltype.py` | Python | 4024 | X4 Exploratory: AMP-SLE re-analysis |
| 62f | `62f_gsea_pt_check.py` | Python | 3266 | X4 Exploratory: AMP-SLE re-analysis |
| 62g | `62g_gsea_chronicity_check.py` | Python | 2512 | X4 Exploratory: AMP-SLE re-analysis |
| 63a | `63a_report.txt` | output/text | 12225 | X5 Exploratory: module dilution checks |
| 63a | `63a_scan_turquoise_ifn.py` | Python | 1306 | X5 Exploratory: module dilution checks |
| 63b | `63b_module_vs_coreifn_dilution.py` | Python | 4073 | X5 Exploratory: module dilution checks |
| 64 | `64_apply_ifn_caption_fix.py` | Python | 5731 | X6 Exploratory: caption fix sync |
| 64 | `64_report.txt` | output/text | 2934 | X6 Exploratory: caption fix sync |
| 99 | `99_rename_outputs.py` | Python | 6525 | S13 Output renaming |
| — | `platform_aware_checks_results.txt` | output/text | 2498 | X0 Auxiliary / intermediate artifacts |
| — | `val_platform_permutation_null.png` | figure | 10106 | X0 Auxiliary / intermediate artifacts |
