# HIO transcriptomic analysis scripts

This repository contains the R scripts and curated gene-set definitions used for the transcriptomic analyses and figure generation in a study of 17beta-estradiol (E2), IFN-gamma and PBMC exposure in human intestinal organoids (HIOs).

Only analysis code and analysis definitions are included. Raw or processed expression data, gene counts, statistical result tables and generated figures are intentionally excluded because the underlying experimental data are not licensed for public redistribution.

## Analysis workflow

1. `run_pca_deseq2_vst.R` performs DESeq2 normalization, variance-stabilizing transformation and PCA.
2. `run_deseq2_deg.R` runs the predefined pairwise differential-expression comparisons.
3. `run_fgsea_gsea.R` performs preranked GSEA using the DESeq2 Wald statistics and the definitions in [`GeneSets.txt`](GeneSets.txt).
4. `run_thesis_interactions.R` fits the factorial `E2 * IFNG * PBMC` DESeq2 model and performs interaction-ranked GSEA.
5. `run_epithelial_marker_qc.R` summarizes selected epithelial, leukocyte and estrogen-receptor marker genes.
6. `run_epithelial_deconvolution.R` constructs a four-state epithelial reference from the Yu et al. four-week HIO single-cell dataset and fits non-negative least-squares RNA fractions, with reference and marker sensitivity checks.
7. The `make_*.R` scripts generate the study figures from the analysis output tables.
8. `generate_supplement_tables.R` converts analysis output tables into LaTeX supplementary tables.

## Gene-set definitions

[`GeneSets.txt`](GeneSets.txt) contains the inflammatory, immune-response and epithelial-maintenance gene panels used for pairwise and interaction-ranked GSEA. It is included as part of the analysis specification and contains gene symbols only; it does not contain expression values or analysis results.

## Requirements

The scripts require R and, depending on the analysis, the packages `DESeq2`, `fgsea`, `Matrix`, `ggplot2`, `cowplot` and `scales`. Users must provide their own count matrix, sample names and any required external reference data in the formats expected by the individual scripts. The supplied gene-set file can be replaced with another file using the same format.

The deconvolution script expects the four-week in-vitro HIO single-cell RNA-seq reference described by Yu et al. (2021), available separately from Mendeley Data under DOI `10.17632/x53tts3zfr.1`. That reference dataset is not redistributed here.

## Reproducibility note

Each analysis script writes a `sessionInfo.txt` file alongside its outputs where applicable. File paths can be supplied through command-line arguments; otherwise, several scripts use the directory names documented in their source code.
