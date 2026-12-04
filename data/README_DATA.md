# Input data — sources, not content

This repository intentionally ships **no raw expression data**. All inputs are public; retrieve them with `GEOquery` or a direct download and place the files under a working directory `<BASE>/geo_search/`, which each script receives as its first argument.

```r
# R: minimal example
library(GEOquery)
acc <- c("GSE32591", "GSE37463", "GSE112943", "GSE104948",
         "GSE127797", "GSE93798", "GSE96804", "GSE99325", "GSE200306")
for (a in acc) getGEOSuppFiles(a, baseDir = "<BASE>/geo_search/")   # Series Matrix / SOFT
```

| Dataset | Analysed arm | Samples used | Accession |
|---|---|---|---|
| ERCB LN glomeruli | Glomeruli (GPL14663) | 32 LN + 14 controls (→ training, with GSE37463) | GSE32591 |
| Normal glomeruli | Glomeruli (GPL14663) | 9 controls (→ training) | GSE37463 |
| LN whole kidney | Whole kidney (GPL10558) | 14 LN + 7 kidney controls | GSE112943 |
| Multi-disease glomerular panel | GPL24120 (125) + GPL22945 (71) | 196 total; comparator subsets used per comparison | GSE104948 |
| LN glomeruli with ISN/RPS | Glomeruli (GPL24299) | 41 LN | GSE127797 |
| IgAN vs controls | Glomeruli | See manuscript Table 1 | GSE93798 |
| Diabetic nephropathy vs controls | Glomeruli | See manuscript Table 1 | GSE96804 |
| LN tubulointerstitium | Tubulointerstitial arm | 175 (SubSeries of SuperSeries **GSE99340**) | **GSE99325** |
| Treatment longitudinal LN biopsies | NanoString, paired Bx1/Bx2 | 31 glomerular pairs | GSE200306 |
| AMP-SLE phase 1 kidney atlas | scRNA-seq | 2,838 cells | Single Cell Portal **SCP279** |

> **Naming note.** GSE99340 is a SuperSeries (413 samples) that also contains *in vitro* HIF1α/HIF2α knockdown experiments in proximal tubular cells and podocytes. All analyses here use the tubulointerstitial sub-series **GSE99325** (175 samples); GSE99340 is cited in the manuscript only as the parent record.

Expected file names inside `<BASE>/geo_search/`:

```
GSE32591-GPL14663_series_matrix.txt.gz
GSE37463-GPL14663_series_matrix.txt.gz
GSE127797_series_matrix.txt.gz
GSE112943_kidney21_gene_matrix.csv        # built by script 14d
GSE104948-GPL24120_matrix.txt.gz
GSE104948-GPL22945_matrix.txt.gz
GSE200306_expr_clean.csv
```

All files must be **ASCII-named**; R on Windows cannot read or write Chinese paths reliably.
