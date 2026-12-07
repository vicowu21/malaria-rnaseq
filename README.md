# Host blood response to childhood malaria: a paired RNA-seq analysis

How does a child's blood gene expression change when they develop symptomatic *Plasmodium falciparum* malaria, compared with their own blood before infection?

This project is an independent re-analysis of whole-blood RNA-seq from children in Burkina Faso, each sampled before infection and again during symptomatic malaria ([GEO GSE156791](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE156791); first published by Abdrabou et al., *Nature Metabolism* 2021). Each child acts as their own control. The original study used these data alongside metabolomics to study infection-associated steroids. This project analyses the gene expression data on its own, genome-wide.

## What the analysis does

| Step | Script | Methods |
|---|---|---|
| Download | `R/01_download_data.R` | NCBI-generated raw counts, gene annotation, GEO series matrix |
| Prepare | `R/02_prepare_data.R` | Parse sample metadata, keep complete pairs, `edgeR::filterByExpr` |
| Quality control | `R/03_quality_control.R` | VST, PCA, sample distances, blood cell-type marker scores |
| Differential expression | `R/04_differential_expression_deseq2.R` | DESeq2, paired design `~ child + status`, apeglm shrinkage, cell-composition sensitivity analysis |
| Method comparison | `R/05_method_comparison_limma_voom.R` | limma-voom with the same design, agreement with DESeq2 |
| Pathways | `R/06_pathway_enrichment.R` | `limma::camera` competitive gene-set test on GO biological processes |
| Classifier | `R/07_classifier.R` | Elastic-net logistic regression, nested cross-validation grouped by child, comparison with a deliberately leaky estimate |
| Report | `report.qmd` | Quarto HTML report with all figures, tables and interpretation |

## How to run it

1. Open `malaria-rnaseq.Rproj` in RStudio.
2. Run `source("R/00_install_packages.R")` once.
3. Run `source("run_all.R")`. It downloads about 10 MB of data and takes about 5 to 10 minutes.
4. Open `report.qmd` and click **Render**.

Outputs go to `results/` (tables) and `figures/` (plots).

If NCBI answers R's download of the gene annotation file with a "not a robot" page, download `Human.GRCh38.p13.annot.tsv.gz` from the [GSE156791 download page](https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE156791) in a browser and copy it into `data/`.

## Key results

- **Data:** 19 children with complete before/during-infection pairs (38 samples; NCBI counts were unavailable for 17 of the 72 GEO samples), 15,569 genes after filtering.
- **Large blood response:** 10,119 genes changed at FDR < 0.05; 587 rose and 165 fell more than two-fold. Neutrophil and inflammatory genes rose (CD177, MMP8, MMP9, HP, ANKRD22, GPR84); T-cell, NK-cell and γδ T-cell genes fell (CD3E, TRDC, TRGV9, TRDV2, ZNF683).
- **Cell-mix shift:** T-cell and NK-cell marker scores fell in all 19 children. After adjusting for neutrophil and T-cell scores, only 3 genes stayed significant, so most of the signal tracks changes in blood cell composition.
- **Robust to method:** DESeq2 and limma-voom fold changes correlated at r = 0.995, and their significant gene sets overlapped by 94%.
- **Pathways:** 87 GO processes up (led by IL-1β and TNF production, phagocytosis, myeloid activation) and 147 down (led by ribosome biogenesis and translation, matching earlier multi-cohort reports).
- **Classifier:** elastic-net model with nested, child-grouped cross-validation: AUC 0.95, accuracy 0.88, 38 genes in the final model.

## Folder structure

```
malaria-rnaseq/
├── R/                 analysis scripts, run in order
├── data/              downloaded input files (not committed to Git)
├── results/           tables and saved R objects
├── figures/           plots
├── run_all.R          runs every step
└── report.qmd         final report
```

## Data source

Abdrabou W, Dieng MM, Diawara A, *et al.* Metabolome modulation of the host adaptive immunity in human malaria. *Nature Metabolism* 2021;3:1001-1016. GEO accession GSE156791. Samples were collected by the Idaghdour lab (NYU Abu Dhabi) and the Centre National de Recherche et de Formation sur le Paludisme, Burkina Faso.

A related study from the same research group: Dieng *et al.*, *Nature Communications* 2020;11:5093.

## Author

Victoria Owusua Amoako
