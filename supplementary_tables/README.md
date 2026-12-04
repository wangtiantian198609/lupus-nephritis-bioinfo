# Supplementary tables (`supplementary_tables/`)

Machine-readable versions (`.csv`) of the tables in **Additional file 2** of the submission. Formats declared in the Declarations are `.docx` for the main file and `.csv` here for re-analysis.

| Table | Contents | Source script / file |
|---|---|---|
| S11 | LASSO / RF overfitting robustness | `24_lasso_rf_modeling.R`, `24b_frozen_model_validation.R` |
| S12 | Bootstrap resampling sensitivity (including random-gene permutation null morphology) | `50_`, `50b_`, `14d_` |
| S13 | WGCNA soft-threshold survey | `51_soft_threshold_table.R` |
| S14 | Original ethics approvals of the source datasets | manual compilation from GEO records |
| S15 | Complete 45-test disease-specificity list (+ 95% CI column) | `52b_disease_specificity_full_ci.R` |
| S16 | Complete 112-test clinicopathological association list | `28_clinical_correlation.R` |
| S17–S21 | 363 DEGs, 268-gene pool, 12 LASSO non-zero coefficients, RF Top 20 | `11_`, `14e_`, `24_` |
| S22 | 21-cluster → 7-lineage mapping; old-vs-new annotation cross-tabulation and the fate of the 627 discordant cells | `22_`, cross-tab script output |

Files should be **UTF-8 with header row, comma separated, no thousands separator, decimals with a leading zero**. Files exceeding 10 MB should be split or uploaded to Zenodo rather than committed here.
