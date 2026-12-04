# A 268-gene immune–interferon transcriptional signature for lupus nephritis: reproducible analysis code

**Companion repository for the manuscript submitted to _Journal of Translational Medicine_ (2026).**

This repository contains the complete analysis code used to derive, validate and biologically anchor a 268-gene immune–interferon signature for lupus nephritis (LN), together with its 5-gene minimal clinical version (**IFI44, ISG20, GATA3, PARP12, TGFBI**). Raw data are **not** included in this repository; all primary inputs are publicly available from NCBI GEO and the Broad Single Cell Portal (accessions below).

> **Status.** Deposited in the public GitHub repository https://github.com/wangtiantian198609/lupus-nephritis-bioinfo (tag v1.0.0). A version-specific Zenodo DOI will be inserted here after the release is archived.

---

## 1. What this repository reproduces

| Reported result | Key value | Producing scripts |
|---|---|---|
| Training set | 55 glomerular samples (32 LN + 23 controls), 11,920 genes | `09_build_train55_merged.R` |
| Batch correction | ComBat; batch–trait correlation −0.44 | `10_combat_train55.R` |
| Differential expression | 363 DEGs (limma, dual design) | `11_adonis_limma_evidence.R` |
| Co-expression modules | 16 WGCNA modules (soft threshold power = 5); 5 trait-associated; key modules turquoise *r* = +0.873, brown −0.799, green +0.665, red −0.645, pink +0.530 | `13_wgcna_train55.R` |
| Candidate pool | 268 genes (253 up / 15 down) = 363 DEG ∩ turquoise/red/pink | `14e_tissue_composition_check.R` (list) |
| Strict leakage-free 5-fold CV | AUC = 1.000 in all five folds; non-zero coefficients 13 / 13 / 16 / 14 / 16 | `14_validation_robustness.R` → `results_key_csv/train55_5foldCV_results.csv` |
| Primary external validation (GSE112943, GPL10558 whole kidney, 14 LN vs 7 controls) | 268-gene AUC = 0.9898 (95% CI 0.9388–1.0000); coverage 257/268 (95.9%); random-gene permutation *p* = 0.018 (98.2nd percentile) | `14d_gse112943_validation.R`, `52_disease_specificity_stratified_ci.R` |
| 5-gene signature in the same cohort | AUC = 0.8878 (95% CI 0.6939–1.0000) | `24_lasso_rf_modeling.R`, `50_stratified_bootstrap_sensitivity.R` |
| Disease-specificity cross-cohort panel (GSE104948, *n* = 196) | SLE vs living donors AUC = 0.978; IgAN 0.979; SLE vs pooled other nephropathies 0.818 (5-gene 0.841) | `52b_disease_specificity_full_ci.R`, `52d_SLE_vs_otherKD_composition.R` |
| Cross-compartment test (GSE99325 tubulointerstitium) | SLE vs other nephropathies AUC = 0.652; within-platform GPL19184 subset 0.711 | same as above |
| Treatment longitudinal cohort (GSE200306, NanoString) | CR Δ = −0.064 (paired Wilcoxon *p* = 7.6e-05); NR Δ = +0.003 (*p* = 0.69); baseline CR-vs-NR AUC = 0.754 (*p* = 0.053) | `48a_ifn_baseline_comparison.R` (see manuscript Methods 2.18) |
| Single-cell anchoring (AMP-SLE, SCP279, 2,838 cells) | Signature highest in renal infiltrating myeloid subsets; old-vs-new annotation lineage agreement 77.9% (2,211/2,838) | `22_amp_sle_singlecell_localization.R`, `31c_decoupler_aucell.R` |

Full numeric outputs are listed in §6; a complete script inventory is in `docs/scripts_inventory.md`.

---

## 2. Data availability

No raw expression data are redistributed here. Download the Series Matrix / SOFT files directly:

| Dataset | Role | Source | Accession |
|---|---|---|---|
| ERCB LN glomeruli (training, 46 samples) | Training | GEO | GSE32591 (GPL14663) |
| Normal glomeruli (9 samples) | Training supplement | GEO | GSE37463 (GPL14663) |
| Whole-kidney LN vs controls (21) | **Primary external validation** | GEO | GSE112943 (GPL10558) |
| Multi-disease glomerular panel (196) | Disease specificity | GEO | GSE104948 (GPL24120 125 + GPL22945 71) |
| LN glomeruli with ISN/RPS classes (41) | Clinicopathological association | GEO | GSE127797 (GPL24299) |
| IgAN vs controls | Independent cross-disease test | GEO | GSE93798 |
| Diabetic nephropathy vs controls | Independent cross-disease test | GEO | GSE96804 |
| Tubulointerstitial LN panel (175) | Cross-compartment test | GEO | **GSE99325** (SubSeries of SuperSeries GSE99340) |
| Treatment longitudinal LN biopsy pairs | Treatment dynamics | GEO | GSE200306 (NanoString) |
| AMP-SLE phase 1 kidney atlas | Single-cell localization | Single Cell Portal | SCP279 |

Secondary datasets used only for direction checks (blood): GSE50772, GSE61635, GSE138458.

A minimal download helper is provided in `data/README_DATA.md`.

---

## 3. Repository layout

```
.
├── README.md                     # this file
├── CITATION.cff                  # citation metadata (Zenodo harvests this)
├── LICENSE
├── .gitignore
├── docs/
│   ├── scripts_inventory.md      # 2026-10-19 historical snapshot
│   ├── scripts_inventory_20261203.md  # current inventory of archived scripts
│   ├── path_audit_20261203.md    # hard-coded path audit (reproducibility note)
│   └── UPLOAD_CHECKLIST.md       # Chinese pre-upload checklist (internal)
├── scripts_reproducible/         # all analysis scripts (00–99 execution order)
│   └── README_CN.md              # original Chinese pipeline documentation
├── data/
│   └── README_DATA.md            # where to obtain each input (no raw data stored)
├── results_key_csv/              # small, publication-critical numeric outputs
└── supplementary_tables/         # machine-readable versions of Additional file 2 tables
```

Scripts are designed to take the working directory as their first argument (`Rscript xx_name.R <BASE>`, `python xx_name.py <BASE>`). **Reproducibility note (2026-12-03):** a subset of the archived scripts still contains hard-coded paths from the development machine (for example `setwd(...)` or a default `BASE` fallback). These reflect the exact files used for the analyses reported in the manuscript and were deliberately kept byte-identical to the analysis originals. Supply `<BASE>` explicitly when running and replace any hard-coded prefix as needed; a file-by-file audit is provided in `docs/path_audit_20261203.md`. All R scripts write **ASCII-only** file names (Windows R cannot translate Chinese paths in `write.csv`). Chinese-named deliverables are produced afterwards by `99_rename_outputs.py`.

---

## 4. Computational environment

- **R ≥ 4.4** (developed and verified on **R 4.5.3**)
  - Core: `limma`, `sva`, `WGCNA`, `glmnet`, `randomForest`, `pROC`
  - Annotation/enrichment: `org.Hs.eg.db`, `clusterProfiler`, `enrichplot`, `DOSE`, `ReactomePA`, `msigdbr`, `fgsea`, `GSVA`
  - Single cell: `Seurat`, `SingleCellExperiment`, `decoupleR`, `AUCell`, `CellChat`, `igraph`
  - Utilities: `dplyr`, `tidyr`, `reshape2`, `matrixStats`, `ggplot2`, `pheatmap`, `corrplot`, `gridExtra`, `ConsensusClusterPlus`
  - Note: the `viper` package has been removed from Bioconductor 3.22 and its repository is unavailable. TF activity is therefore inferred with a mathematically equivalent analytic rank-based enrichment (aREA) implementation using DoRothEA A/B/C regulons — see `26_tf_regulatory_network.R`.
- **Python ≥ 3.10** — standard library only (optionally `mygene` as an offline fallback for Entrez→Symbol mapping).

### Random seeds

| Procedure | Seed |
|---|---|
| Global `set.seed` | 1 |
| LASSO feature selection, random-gene permutation nulls | 20260818 |
| Stratified bootstrap confidence intervals | 123 |
| ssGSEA immune infiltration, random gene-dropout null | 42 |
| Consensus clustering | 2026 |

**Known non-determinism:** PERMANOVA batch-effect assessments (`11_adonis_limma_evidence.R`, `12_sensitivity_rbe_check.R`) and the permutation tests for module preservation and intra-/inter-module regulation (`35_*`, `36_*`) were executed without an explicitly recorded seed. This is disclosed in the manuscript (Availability of data and materials).

---

## 5. Running the pipeline

```bash
# 0) prepare inputs and the Entrez→Symbol mapping table
python scripts_reproducible/00_prepare_inputs.py        <BASE> [user_file_dir]
python scripts_reproducible/00b_gpl14663_entrez2symbol.py <BASE>

# 1) extract datasets (Series Matrix files must sit in <BASE>/geo_search/)
python scripts_reproducible/01_extract_gse32591_glom.py          <BASE>
python scripts_reproducible/02_extract_gse37463_gpl14663_9normal.py <BASE>
python scripts_reproducible/03_extract_gse127797_glom.py         <BASE>

# 2) training set + batch correction
Rscript scripts_reproducible/09_build_train55_merged.R <BASE>
Rscript scripts_reproducible/10_combat_train55.R       <BASE>

# 3) DEG → WGCNA → validation & sensitivity battery
Rscript scripts_reproducible/11_adonis_limma_evidence.R  <BASE>
Rscript scripts_reproducible/13_wgcna_train55.R          <BASE>
Rscript scripts_reproducible/14_validation_robustness.R  <BASE>
Rscript scripts_reproducible/14d_gse112943_validation.R  <BASE>

# 4+) enrichment, immune/RCD panorama, modelling, subtyping, TF network, clinical association
#     run scripts 16 → 29b in numerical order; see scripts_reproducible/README_CN.md for the
#     full stage-by-stage table with inputs and outputs.

# 99) recreate Chinese-named deliverables
python scripts_reproducible/99_rename_outputs.py <BASE>
```

**Two documented pitfalls that invalidate downstream results if ignored**

1. In Series Matrix files the first data column is `ID_REF`, not a sample. Always locate samples by GSM identifier; a historical off-by-one caused a 9-column shift that drove validation AUC from 0.996 to 0.0000.
2. In cross-validation, WGCNA module membership must be re-estimated **inside each fold**. Using full-cohort modules with fold-internal DEGs is silent leakage. The strict implementation is in `14_validation_robustness.R`.

---

## 6. Contents of `results_key_csv/`

| File | Contents |
|---|---|
| `train55_5foldCV_results.csv` | Strict leakage-free 5-fold CV: per-fold key modules, AUC, non-zero coefficient count |
| `disease_specificity_stratified_ci_full.csv` | All 44 two-sample disease-specificity comparisons with AUC + stratified bootstrap 95% CI |
| `gse112943_updown_subset_ci.csv` | Attribution check: up-subset (243 measurable genes) and down-subset (14 genes) |
| `gse127797_onesample_effect.csv` | Single-sample effect size for GSE127797 (rank-biserial *r*, median Δ, CI) |
| `SLE_vs_otherKD_composition.csv` | Composition of the pooled non-SLE comparator with and without DN cases |
| `soft_threshold_fitindices_train55.csv` | WGCNA soft-threshold survey |

Machine-readable versions of the complete supplementary tables (363 DEGs, 268-gene pool, LASSO coefficients, RF Top 20, 45-test and 112-test families, cluster-to-lineage mapping) are in `supplementary_tables/`.

---

## 7. Citation

If you reuse this code, please cite both the manuscript and the archive:

> 【Authors】. 【Manuscript title】. _Journal of Translational Medicine_. 【year; volume:pages】.
> Code and intermediate outputs: 【authors】 (【year】). 【repository name】 (version v1.0). Zenodo. https://doi.org/【Zenodo DOI】

See `CITATION.cff` for machine-readable metadata.

---

## 8. License

Code is released under the **MIT License** (see `LICENSE`). Note that the underlying third-party datasets retain the terms of their respective sources (NCBI GEO data use policies and the Single Cell Portal terms).
