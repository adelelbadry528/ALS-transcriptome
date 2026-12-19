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
- Sensitivity: covariate models with RIN, PMI and both (sample covariates from Table S1 of the original paper, `metadata_extended.csv`); formal lfcThreshold test; hidden-confounder models (SVA, RUVg); cell-type composition (BRETIGEA marker scores; Bisque deconvolution with a spinal cord snRNA-seq reference).
- External validation: same model in an independent cohort (GSE153960, cervical spinal cord).

## Robustness and validation

| Check | Result |
|---|---|
| **Formal fold-change test** (`results(lfcThreshold = 0.585)`) | 2,051 genes pass H0: \|log2FC\| ≤ 0.585 (889 up / 1,162 down); all of them are also DEGs by the post-hoc rule. The post-hoc list (5,706) is the broader, less conservative set. |
| **Hidden confounders: SVA** (2 surrogate variables) | 4,802 DEGs, 4,365 shared with the main model, Wald statistic r = 0.97, 0 genes change direction |
| **Hidden confounders: RUVg** (k = 1, 2; 2,000 empirical control genes) | 5,951 / 5,969 DEGs, Wald statistic r = 0.995 / 0.985, 0 genes change direction |
| **Cell-type composition**: marker scores (BRETIGEA) and reference-based deconvolution (Bisque with a human spinal cord snRNA-seq atlas, GSE190442) | Estimated motor-neuron fraction falls from 4.8% in controls to 1.2% in ALS (FDR 0.03); astrocytes, microglia and meningeal cells tend to be higher. The two methods agree for neurons, astrocytes and microglia (Spearman 0.91-0.97). Total neuron fraction correlates with disease status (r = −0.84). |
| **Composition-adjusted DE** (~ neuron + microglia proportions + sex + condition) | 2,703 DEGs remain (1,468 up / 1,235 down; 2,322 shared with the main model). CHAT, STMN2 and NEFL stay down (log2FC about −1.6 to −1.9), CHI3L2, S100A9, CCL2 and RIPK3 stay up; SPP1 and RIPK1 lose significance, so their change is mostly explained by composition. |
| **External validation**: NYGC ALS Consortium (GEO GSE153960), cervical spinal cord, 155 ALS vs 41 controls, one sample per donor | log2FC correlation r = 0.51 over 18,839 shared genes (0.67 over our DEGs); 83.7% of our DEGs change in the same direction and 60.0% replicate (padj < 0.05, same direction). CCL2, CHI3L2, SPP1, RIPK1, RIPK3 and NEFL replicate; CHAT and STMN2 go the same way but are not significant; S100A9 does not replicate, and MLKL is slightly lower in ALS there (padj 0.047). |

The external cohort shows the same immune-up / neuronal-down pattern with smaller fold changes, as expected for a larger and more heterogeneous cohort sampled at different spinal levels.

| | |
|---|---|
| ![External validation](results/09_external_validation_GSE153960/log2FC_this_study_vs_GSE153960.png) | ![Cell types](results/10_reference_deconvolution/proportions_stacked.png) |

### TDP-43 cryptic splicing (script 17)

Loss of nuclear TDP-43 lets cryptic exons into some neuronal transcripts; the best known is the cryptic exon 2a of STMN2 (truncated STMN2).

- **STMN2 cryptic exon 2a junction** (exon 1 → exon 2a): detected in 3 of 8 ALS samples (2-5 reads each) and in none of the 4 controls (Fisher p = 0.49). Read coverage of exon 2a relative to an intron-1 background window is raised in the same ALS samples (ratio 5.5-9 in three of them), but the group difference is not significant (p = 0.35). Coverage is low because STMN2 itself is about 10-fold lower in ALS (fewer motor neurons), and bulk tissue dilutes the neurons that carry the cryptic exon.
- **UNC13A cryptic exon**: no reads; the gene has only 5-16 junction reads per ALS sample, too few to detect it.
- **Genome-wide screen**: 1,772 unannotated junctions anchored at a known splice site occur in at least 3 of 8 ALS samples and no control; with the real labels this number ranks 7th of all 495 possible 8-vs-4 splits of the samples (permutation p ≈ 0.014), a modest excess over chance. After requiring the host gene to be expressed in controls, 1,331 remain, including junctions in AGRN and PFKP, two genes reported to carry TDP-43-dependent cryptic exons.

Bulk RNA-seq at this depth is a weak tool for cryptic splicing; the results are consistent with TDP-43 loss of function in part of the ALS samples but do not demonstrate it.

### Leave-one-out (script 18)

The main STAR + DESeq2 model (5,706 DEGs) was refitted 12 times, each time without one sample.

- All 11 key genes (CHAT, STMN2, NEFL, CCL2, CHI3L2, S100A9, SPP1, RIPK1, RIPK3, HOXC8, HOXC10) stay at padj < 0.05 in every refit.
- The Wald statistics stay highly correlated with the main model (r 0.969-0.998).
- Without SRR32032820, the ALS sample closest to the controls in the PCA, the DEG count goes up slightly (5,965; r = 0.988) and the key genes become more significant, so this sample is not driving the result.
- The largest change comes from leaving out SRR32032824, the only male control: 4,345 DEGs (1,736 lost, r = 0.969). With one male control, part of the DEG list may carry a sex effect; the key genes are not affected.

## Repository layout

```
metadata.csv                 sample sheet (sample, condition), checked against GEO and SRA
metadata_extended.csv        donor, sex, age, RIN, PMI (paper Table S1); see metadata_extended.README.txt
SraRunTable.csv, SRR_Acc_List.txt, GSE287256_series_matrix.txt.gz   original public metadata
environment.yml              conda environment for the command-line tools
renv.lock                    exact R package versions (restore with renv::restore())
counts/                      final STAR gene count matrix + provenance
kallisto/qc/                 kallisto quantification QC
qc/multiqc_report.html       FastQC / MultiQC of all 24 FASTQ files
scripts/pipeline/            FASTQ to counts: download, reference, FastQC, STAR, RSeQC, kallisto
scripts/R/                   numbered analysis scripts 00-18
results/                     kallisto_tximport, 01_exploratory, 02_DESeq2, 02_DESeq2_sensitivity_covariates,
                             03_comparison, 04_enrichment, 05_figures, 06_checks,
                             07_robustness_lfcThreshold_SVA_RUV, 08_celltype_deconvolution,
                             09_external_validation_GSE153960, 10_reference_deconvolution, 11_cryptic_splicing,
                             12_leave_one_out
reports/                     mapping QC, software versions, conda package list, project_report.md (full report)
```

## Figures

| | |
|---|---|
| ![PCA](results/05_figures/STAR_PCA.png) | ![Heatmap](results/05_figures/STAR_heatmap_shared_DEGs.png) |
| ![GO](results/05_figures/STAR_GO_BP_ORA_dotplot.png) | ![Reactome](results/05_figures/STAR_Reactome_GSEA_NES.png) |

## Reproducing

1. Tools: `conda env create -f environment.yml`; R packages: `renv::restore()` (R 4.6, Bioconductor 3.23).
2. FASTQ to counts: run `scripts/pipeline/01_*.sh` to `08_*.sh` from the project root (see `scripts/pipeline/README.md`).
3. Statistics: open `ALS-transcriptome.Rproj` (or set the working directory to the project root) and run `scripts/R/` in numerical order. Paths are relative to the project root (`here` package).

Raw FASTQ files, BAMs, genome indices and R objects (`.rds`) are not in the repository because of their size. Scripts 13 to 16 and 18 run directly from the files that are included (script 17 needs the STAR output in `aligned/`); scripts 15 and 16 download the external datasets (GSE153960, GSE190442) into `data/external/`.

## Limitations

- Small sample (n = 12) with unbalanced groups and sex (ALS 5M/3F, controls 1M/3F).
- RIN and PMI differ between groups and are partly confounded with condition.
- Donor ID ranges do not overlap between groups (ALS 5724-6350, controls 13085-13446), which may point to different tissue sources or collection periods; such a factor would be fully confounded with disease status.
- HOXC genes are strongly "up" in 7/8 ALS samples but near zero in controls, which may reflect spinal cord sampling level rather than disease.
- Bulk tissue: neuronal loss and glial/immune infiltration change cell composition. Deconvolution shows a large loss of motor neurons and a shift towards glia in ALS; about half of the DEGs disappear after adjusting for neuron and microglia proportions. The reference is lumbar cord from organ donors (single nuclei), the bulk is cervical post-mortem tissue (total RNA), so proportions are approximate.
- A coherent ribosomal-protein shift (GSEA) has unclear cause (biology vs RNA quality or normalisation) and is not interpreted as increased translation.

## Reference

Zelic et al. (Sanofi), bioRxiv 2024 (v1 posted 2024-04-15). doi:10.1101/2024.04.12.589201

Other data and methods used: NYGC ALS Consortium RNA-seq (GEO GSE153960); Yadav A, Matson KJE et al., A cellular taxonomy of the adult human spinal cord, *Neuron* 2023 (GEO GSE190442); Bisque (Jew B et al., *Nat Commun* 2020); BRETIGEA (McKenzie AT et al., *Sci Rep* 2018).
