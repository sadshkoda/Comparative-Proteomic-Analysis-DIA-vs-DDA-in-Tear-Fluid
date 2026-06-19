# Comparative Proteomic Analysis: DIA vs DDA in Tear Fluid

## Author

**Amina Akparova**

Bioinformatics Course Project

# Project - Comparative Proteomic Analysis: DIA vs DDA in Tear Fluid

Comparative proteomics project evaluating identification depth, quantitative agreement, reproducibility, and overlap between **DIA** and **DDA** acquisition methods applied to the same pooled tear fluid sample, using mass spectrometry data and R.

------------------------------------------------------------------------

## Overview

This project compares two mass spectrometry acquisition strategies - **Data-Independent Acquisition (DIA)** and **Data-Dependent Acquisition (DDA)** - at both the protein and peptide level, using repeated measurements of the same pooled tear sample.

The analysis focuses on:

- protein and peptide identification counts
- overlap between DIA and DDA identifications
- quantitative concordance between methods
- technical reproducibility (CV across replicates)
- data completeness across replicates
- visualisation of the most variable shared proteins
- global sample structure between methods (PCA on shared proteins)

Because all replicates originate from the same pooled tear sample, variation observed within each method reflects **technical**, not biological, variability - making this dataset well suited for a direct method-comparison study.

The goal is to determine whether DIA and DDA provide comparable proteome coverage and quantitative reliability, or whether one method shows a clear advantage for tear proteomics.

------------------------------------------------------------------------

## Repository contents

``` text
Tears_DIA_vs_DDA_analysis.R     # Full analysis script
READMEr1.md                     # This file
```

All figures and tables are generated automatically after running the script and are stored in the output directory:

``` text
output_figures/
```

------------------------------------------------------------------------

## Data

Three input files are required.

| File | Method | Level | Format |
|----------------------|----------------|----------------|------------------|
| Report_training_data.pg_matrix.tsv | DIA | Protein groups | Wide protein × sample matrix |
| Report_training_data.pr_matrix.tsv | DIA | Precursors/peptides | Wide precursor × sample matrix |
| psm.tsv | DDA | PSM (FragPipe) | Long-format PSM table |

------------------------------------------------------------------------

## Dataset description

### DIA dataset

The DIA dataset originates from DIA-NN protein-group and precursor-level reports.

Only pooled technical replicates are used:

``` text
Pool_DIA_R1
Pool_DIA_R2
Pool_DIA_R3
Pool_DIA_R4
Pool_DIA_R5
Pool_DIA_R6
Pool_DIA_R7
Pool_DIA_R8
```

These represent repeated measurements of the same pooled tear sample.

------------------------------------------------------------------------

### DDA dataset

The DDA dataset originates from FragPipe PSM output (`psm.tsv`).

PSMs are filtered using:

``` r
Is Decoy == FALSE
Is Contaminant == FALSE
Qvalue <= 0.01
```

Run identity is recovered from the `Spectrum File` / `Spectrum` columns and matched against:

``` text
Pool_DDA_R1 … Pool_DDA_R8
```

Protein- and peptide-level matrices are then built by counting filtered PSMs per entity per run.

------------------------------------------------------------------------

## Analysis structure

The script is divided into helper-function blocks followed by a sequential analysis pipeline.

------------------------------------------------------------------------

### Data loading and preprocessing

Both DIA and DDA datasets are imported into R.

Identifiers are standardised:

- UniProt accession extraction from DIA-NN protein group strings
- removal of isoform suffixes
- peptide sequence cleaning (removal of flanking residues and modification tags)
- matching of DDA runs to expected sample names via regex on spectrum file/title

Both datasets are converted into comparable entity × sample matrices at protein and peptide level.

------------------------------------------------------------------------

### Identification summary

For each method/level combination:

- total number of unique entities identified (≥1 replicate)
- total number of entities identified in ≥4 replicates (50% threshold)
- average number of entities detected per replicate
- coefficient of variation (CV) per entity across replicates where detected

Results are exported as CSV tables (`identification_summary.csv`, `entity_cv_summary.csv`).

------------------------------------------------------------------------

### Identification counts (Figure 2)

Bar charts comparing unique and average per-replicate identification counts between DIA and DDA, at both unfiltered and ≥4-replicate-filtered levels, for proteins and peptides.

------------------------------------------------------------------------

### Overlap and correlation (Figure 3)

Custom geometry-based Venn diagrams visualise the overlap of identified proteins/peptides between DIA and DDA, at both unfiltered and filtered (≥4 replicates) levels.

Quantitative agreement between methods is assessed via Pearson correlation between mean DIA intensity (log2) and mean DDA PSM count (log2) for shared entities.

------------------------------------------------------------------------

### Data completeness (Figure 4)

Completeness is defined as:

``` text
Number of replicates in which an entity is detected (out of 8)
```

Stacked bar charts show the distribution of replicate-completeness for proteins and peptides, separately for DIA and DDA.

------------------------------------------------------------------------

### Reproducibility / CV (Figure 5)

For entities detected in ≥4 replicates, the coefficient of variation (CV%) is calculated and visualised:

- CV distribution histograms per method
- CV categorised into \<10%, 10–20%, \>20% bins

This evaluates technical reproducibility of each acquisition method.

------------------------------------------------------------------------

### Heatmap of top variable shared proteins (Figure 6)

Proteins shared between DIA and DDA (≥4 replicates in each) are ranked by variance of log2 intensity across DIA replicates.

The top N (default 50) most variable proteins are selected and visualised in a heatmap using:

- row-wise Z-score normalisation
- combined DIA + DDA sample columns
- method annotation colours (DIA / DDA)

------------------------------------------------------------------------

### PCA of DIA and DDA samples (Figure 7)

Principal Component Analysis is used to evaluate the global structure of all DIA and DDA replicates together, based on shared, well-detected proteins.

Workflow:

- proteins are retained only if detected in ≥4 replicates in **both** DIA and DDA
- log2 intensities (DIA) and log2 PSM counts (DDA) for these shared proteins are combined into a single protein × sample matrix (8 DIA + 8 DDA columns)
- any remaining missing/non-finite values are imputed with the row (protein) median
- `prcomp()` is run on samples (centred and scaled), with proteins as features

Outputs:

- a scree plot summarising variance explained by PC1–PC5 (printed to console and plotted)
- scatter plots of PC1 vs PC2, PC3 vs PC4, and PC1 vs PC5, coloured by method (DIA / DDA) and labelled by sample, with `ggrepel` used to avoid overlapping labels

This evaluates whether DIA and DDA replicates cluster separately (method-driven variance) or together (similar quantitative behaviour) when based on the same set of shared proteins.

------------------------------------------------------------------------

## Outputs

All outputs are written to:

``` text
output_figures/
```

| File | Description |
|--------------------------------|----------------------------------------|
| identification_summary.csv | Identification counts per method/level |
| entity_cv_summary.csv | Per-entity detection stats and CV |
| Figure2_identification_counts.png | Identification counts, DIA vs DDA |
| Figure3_overlap_correlation.png | Venn diagrams + DIA–DDA correlation |
| Figure4_data_completeness.png | Replicate completeness, proteins and peptides |
| Figure5_reproducibility_CV.png | CV distributions and CV category breakdown |
| Figure6_heatmap_DIA_vs_DDA.png | Heatmap of top variable shared proteins |
| Figure7_PCA_DIA_vs_DDA.png | PCA of DIA and DDA samples on shared proteins |

------------------------------------------------------------------------

## Results

### Identification counts

![Identification counts](output_figures/Figure2_identification_counts.png)

Comparison of unique and average per-replicate protein/peptide counts identified by DIA and DDA, before and after applying the ≥4-replicate (50%) filter.

------------------------------------------------------------------------

### Overlap and correlation

![Overlap and correlation](output_figures/Figure3_overlap_correlation.png)

Venn diagrams show the overlap of identified proteins and peptides between DIA and DDA (unfiltered and ≥4-replicate-filtered), alongside Pearson correlation between mean DIA intensity and mean DDA PSM count for entities shared between the two methods.

------------------------------------------------------------------------

### Data completeness

![Data completeness](output_figures/Figure4_data_completeness.png)

Distribution of replicate completeness (1–8 replicates) for proteins and peptides identified by each method.

------------------------------------------------------------------------

### Reproducibility (CV)

![Reproducibility CV](output_figures/Figure5_reproducibility_CV.png)

CV distributions and CV category breakdown (\<10%, 10–20%, \>20%) for entities detected in ≥4 replicates, evaluating technical reproducibility within each method.

------------------------------------------------------------------------

### Heatmap of top variable shared proteins

![Heatmap DIA vs DDA](output_figures/Figure6_heatmap_DIA_vs_DDA.png)

Z-scored log2 intensity of the top 50 most variable proteins shared between DIA and DDA (≥4 replicates in each), across all replicates of both methods.

------------------------------------------------------------------------

### PCA of DIA and DDA samples

![PCA DIA vs DDA](output_figures/Figure7_PCA_DIA_vs_DDA.png)

Principal component analysis of all DIA and DDA replicates based on shared, well-detected proteins, showing the scree plot (PC1–PC5) and pairwise PC scatter plots coloured by method.

------------------------------------------------------------------------

## Dependencies

### CRAN packages

``` r
install.packages(
  c(
    "tidyverse",
    "patchwork",
    "scales",
    "pheatmap",
    "RColorBrewer",
    "ggrepel"
  )
)
```

------------------------------------------------------------------------

## How to run

1.  Download the datasets (DIA-NN `.pg_matrix.tsv` / `.pr_matrix.tsv`, FragPipe `psm.tsv`).
2.  Place input files in the expected folders, or update the paths at the top of the script:

``` r
dia_dir      <- "D:/R/Tears_DIA"
fragpipe_dir <- "D:/R/Tears_DDA"
```

3.  Open the R script in RStudio.
4.  Run the entire script.

All figures and tables will be generated automatically in `output_figures/`.

------------------------------------------------------------------------

## Session info

sessionInfo()

R version 4.5.3 (2026-03-11 ucrt) Platform: x86_64-w64-mingw32/x64 Running under: Windows 11 x64 (build 26200)

Matrix products: default LAPACK version 3.12.1

locale: [1] LC_COLLATE=English_United Kingdom.utf8 LC_CTYPE=English_United Kingdom.utf8 LC_MONETARY=English_United Kingdom.utf8 LC_NUMERIC=C\
[5] LC_TIME=English_United Kingdom.utf8

time zone: Europe/Kiev tzcode source: internal

attached base packages: [1] stats graphics grDevices utils datasets methods base

other attached packages: [1] ggrepel_0.9.8 RColorBrewer_1.1-3 pheatmap_1.0.13 scales_1.4.0 patchwork_1.3.2 lubridate_1.9.5 forcats_1.0.1 stringr_1.6.0\
[9] dplyr_1.2.1 purrr_1.2.2 readr_2.2.0 tidyr_1.3.2 tibble_3.3.1 ggplot2_4.0.2 tidyverse_2.0.0

loaded via a namespace (and not attached): [1] utf8_1.2.6 generics_0.1.4 lattice_0.22-9 stringi_1.8.7 hms_1.1.4 magrittr_2.0.5 grid_4.5.3 timechange_0.4.0 [9] Matrix_1.7-4 mgcv_1.9-4 textshaping_1.0.5 cli_3.6.6 rlang_1.2.0 crayon_1.5.3 bit64_4.8.0 splines_4.5.3\
[17] withr_3.0.2 tools_4.5.3 parallel_4.5.3 tzdb_0.5.0 vctrs_0.7.3 R6_2.6.1 lifecycle_1.0.5 bit_4.6.0\
[25] vroom_1.7.1 ragg_1.5.2 pkgconfig_2.0.3 pillar_1.11.1 gtable_0.3.6 glue_1.8.1 Rcpp_1.1.1-1.1 systemfonts_1.3.2 [33] tidyselect_1.2.1 rstudioapi_0.18.0 farver_2.1.2 nlme_3.1-168 labeling_0.4.3 compiler_4.5.3 S7_0.2.1-1
