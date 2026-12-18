# ALS cervical spinal cord RNA-seq re-analysis (PRJNA1211982 / GSE287256)

Re-analysis of bulk RNA-seq from post-mortem cervical spinal cord: **8 ALS vs 4 controls**, paired-end (NovaSeq 6000), originally published by Zelic et al. (Sanofi), bioRxiv [10.1101/2024.04.12.589201](https://doi.org/10.1101/2024.04.12.589201).

**Question.** Which genes and pathways change in ALS spinal cord, and are the results robust to the quantification pipeline and to RNA-quality covariates?

The data were processed with **two independent pipelines** that were analysed separately and compared only at the end:

- **STAR 2.7.11b** genome alignment → gene counts (ReadsPerGene, reverse-stranded)
- **kallisto 0.51.1** pseudo-alignment (`--rf-stranded`) → gene counts with tximport

Reference: GRCh38 primary assembly + GENCODE v50. Statistics in R 4.6 / Bioconductor 3.23 (DESeq2 1.52.0).

## Main findings

| | STAR | kallisto |
|---|---|---|
| Genes tested (after filter) | 26,026 | 30,082 |
| DEGs (padj < 0.05, \|log2FC\| ≥ 0.585) | 5,706 (2,844 up / 2,862 down) | 5,253 (2,764 up / 2,489 down) |

- **Pipelines agree closely:** on 25,038 genes tested in both, log2FC Pearson r = 0.94, Wald statistic r = 0.95; 4,468 shared DEGs, Jaccard 0.73, **0 genes with opposite direction**.
- **Up in ALS:** immune / inflammatory genes (CCL2, CHI3L2, S100A9, SPP1) and necroptosis genes RIPK1 and RIPK3; GO and Reactome enrichment point to neutrophil degranulation, interleukin and IFN-γ signalling and extracellular matrix.
- **Down in ALS:** neuronal and synaptic genes (NEFL, STMN2, CHAT); Reactome GSEA "Neuronal System" NES ≈ −3.1 in all runs.
- Every key gene reported in the original paper goes in the same direction here.
- **Robustness:** adding RIN and/or PMI as covariates keeps Wald statistics highly correlated with the main model (r 0.90–0.95), and CHAT, STMN2, NEFL, S100A9, CHI3L2 stay significant.

## Methods in short

- Design `~ sex + condition` (Control as reference), Wald test, BH correction.
- Filter: ≥ 10 counts in ≥ 4 samples. DEG = padj < 0.05 and |unshrunken log2FC| ≥ 0.585; apeglm-shrunken log2FC reported for plotting/ranking.
- All 12 samples kept (PCA: PC1 tracks condition, PC2 tracks sex; sex confirmed with XIST / Y-chromosome genes).
- Enrichment: GO BP over-representation and GSEA (clusterProfiler), Reactome ORA and GSEA (ReactomePA).
- Sensitivity: covariate models with RIN, PMI and both (sample covariates from Table S1 of the original paper, `metadata_extended.csv`).

## Repository layout

```
metadata.csv                 sample sheet (sample, condition), checked against GEO and SRA
metadata_extended.csv        donor, sex, age, RIN, PMI (paper Table S1); see metadata_extended.README.txt
SraRunTable.csv, SRR_Acc_List.txt, GSE287256_series_matrix.txt.gz   original public metadata
counts/                      final STAR gene count matrix + provenance
kallisto/qc/                 kallisto quantification QC
qc/multiqc_report.html       FastQC / MultiQC of all 24 FASTQ files
scripts/                     build_star_matrix.py, R/ (numbered analysis scripts 00-12), utils/, legacy/ (record of early helper scripts)
results/                     kallisto_tximport, 01_exploratory, 02_DESeq2, 02_DESeq2_sensitivity_covariates,
                             03_comparison, 04_enrichment, 05_figures, 06_checks
reports/                     mapping QC, software versions, conda package list, project report
```

## Figures

| | |
|---|---|
| ![PCA](results/05_figures/STAR_PCA.png) | ![Heatmap](results/05_figures/STAR_heatmap_shared_DEGs.png) |
| ![GO](results/05_figures/STAR_GO_BP_ORA_dotplot.png) | ![Reactome](results/05_figures/STAR_Reactome_GSEA_NES.png) |

## Reproducing

Raw FASTQ files, BAMs, genome/transcriptome indices and R objects (`.rds`) are not included because of their size. Reads can be downloaded from SRA with `SRR_Acc_List.txt`. Starting from `counts/STAR_gene_counts_matrix.tsv` and the kallisto quantifications, run the scripts in `scripts/R/` in numerical order. Scripts use absolute paths from the original machine (`D:/ALS_transcriptome_project`); edit `project_dir` at the top of each script.

## Limitations

- Small sample (n = 12) with unbalanced groups and sex (ALS 5M/3F, controls 1M/3F).
- RIN and PMI differ between groups and are partly confounded with condition.
- HOXC genes are strongly "up" in 7/8 ALS samples but near zero in controls, which may reflect spinal cord sampling level rather than disease.
- Bulk tissue: neuronal loss and glial/immune infiltration change cell composition, which drives part of the signal.
- A coherent ribosomal-protein shift (GSEA) has unclear cause (biology vs RNA quality or normalisation) and is not interpreted as increased translation.

## Reference

Zelic et al. (Sanofi), bioRxiv 2024 (v1 posted 2024-04-15). doi:10.1101/2024.04.12.589201
