# ALS cervical spinal cord RNA-seq re-analysis (PRJNA1211982)

**STAR and kallisto quantification, DESeq2 differential expression, and functional enrichment**

Project report, December 2026. All numbers are taken from the result files in this repository (paths listed in section 9).

## 1. Summary

- **Question.** Which genes and pathways differ between ALS (n = 8) and control (n = 4) bulk cervical spinal cord RNA-seq samples (GEO GSE287256, SRA PRJNA1211982)?

- **Design.** Two independent quantification pipelines (STAR + gene counts; kallisto + tximport), each analysed with DESeq2 using the model ~ sex + condition (Control as reference).

- **Main result.** 5,706 DEGs in the STAR pipeline (2,844 up, 2,862 down in ALS) and 5,253 in the kallisto pipeline (2,764 up, 2,489 down), defined as padj \< 0.05 and \|log2FC\| ≥ 0.585. The two pipelines agree strongly: log2FC Pearson r = 0.94 over 25,038 genes tested in both, 4,468 shared DEGs, and no DEG with opposite direction.

- **Biology.** Genes down in ALS are enriched for neuronal and synaptic functions (e.g. Neuronal System, transmission across chemical synapses); genes up in ALS are enriched for immune and inflammatory functions (e.g. neutrophil degranulation, cytokine signalling). Marker genes behave as expected: NEFL, STMN2 and CHAT down; CCL2, CHI3L2, S100A9 and SPP1 up. These patterns match what the source publication reports for the same samples.

- **Robustness.** Adding RIN and/or PMI to the design reduces the number of DEGs (to 2,622 STAR and 2,270 kallisto with both covariates) but keeps the direction of the enrichment themes unchanged (100% same sign among shared significant GSEA terms).

- **Caveats that matter.** Small sample size (n = 12), sex imbalance, RIN and PMI differing between groups, cell-type composition effects in bulk tissue, a coherent upward shift of ribosomal protein genes of unclear cause, HOX gene differences that may reflect sampling level, and one ALS sample (SRR32032820) that sits between the groups. See section 7.

## 2. Data and samples

Twelve paired-end bulk RNA-seq libraries from cervical spinal cord (Illumina NovaSeq 6000; ribosomal RNA and globin depleted total RNA, according to the source preprint). The data come from Zelic et al. (Sanofi), bioRxiv 10.1101/2024.04.12.589201 (v1 posted 2024-04-15); this project is a re-analysis with its own pipelines. Condition labels were verified against GEO sample titles and SRA experiment accessions (12/12). Donor, sex, age, RIN and PMI were transcribed from Table S1 of the preprint (v1) and verified on 2026-12-08: all 12 rows match.

| Sample      | Donor | Condition | Sex    | Age | RIN | PMI (h) |
|-------------|-------|-----------|--------|-----|-----|---------|
| SRR32032813 | 6350  | ALS       | Male   | 60  | 8.3 | 10      |
| SRR32032814 | 6314  | ALS       | Female | 68  | 7.4 | 7       |
| SRR32032815 | 6290  | ALS       | Male   | 61  | 8.2 | 11      |
| SRR32032816 | 5974  | ALS       | Male   | 56  | 7.9 | 22      |
| SRR32032817 | 5951  | ALS       | Female | 54  | 7.2 | 12      |
| SRR32032818 | 5867  | ALS       | Male   | 51  | 7.8 | 19      |
| SRR32032819 | 5781  | ALS       | Female | 61  | 7.2 | 3       |
| SRR32032820 | 5724  | ALS       | Male   | 65  | 7.5 | 25      |
| SRR32032821 | 13446 | Control   | Female | 59  | 7.1 | 17.47   |
| SRR32032822 | 13394 | Control   | Female | 65  | 9.0 | 16.82   |
| SRR32032823 | 13122 | Control   | Female | 68  | 8.7 | 26.5    |
| SRR32032824 | 13085 | Control   | Male   | 57  | 8.9 | 22.35   |

Group summaries: ALS 5 male / 3 female, mean age 59.5, mean RIN 7.7, mean PMI 13.6 h; Control 1 male / 3 female, mean age 62.3, mean RIN 8.4, mean PMI 20.8 h. The ALS group contains 6 sporadic and 2 familial cases according to the data portal; the assignment per donor is not known. Donor ID ranges differ between groups (ALS 5724 to 6350, controls 13085 to 13446); the reason is unknown.

Not verified: the mapping from SRR accession to donor (taken from GEO sample titles; the sex check below supports it for sex), and whether a later peer-reviewed version of the paper changed any value.

## 3. Methods

### 3.1 Environment and references

Alignment and quantification ran in WSL2 Ubuntu (conda environment EGCB); statistics and plots ran in Windows R 4.6.0 with Bioconductor 3.23. Reference: GRCh38 primary assembly with GENCODE v50 annotation. Software versions: STAR 2.7.11b, kallisto 0.51.1, SAMtools 1.23.1, gffread 0.12.7, DESeq2 1.52.0, clusterProfiler 4.20.3, org.Hs.eg.db 3.23.1, ReactomePA 1.56.0, reactome.db 1.96.0, ggplot2 4.0.3.

### 3.2 Raw data and alignment QC

FastQC and MultiQC were run on all 24 FASTQ files (a poly-G artefact typical of NovaSeq data was noted; no trimming was applied). STAR alignments (coordinate-sorted BAM, --quantMode GeneCounts, GENCODE v50 splice junctions) were checked with samtools quickcheck and flagstat. Uniquely mapped reads ranged from 86.5% (SRR32032813) to 92.8% across samples. SRR32032815 was originally aligned without --quantMode GeneCounts; it was re-aligned with identical settings plus gene counting, and the resulting count file was checksum-verified.

### 3.3 STAR gene counts

Gene counts come from STAR ReadsPerGene.out.tab column 4 (reverse-stranded counts). The library is reverse-stranded (dUTP type), established from the library chemistry and two checks on the aligned data. RSeQC infer_experiment.py was run on all 12 samples (reports in qc/strandedness/): in every sample 97.6% to 98.6% of the reads with a determinable strand match the reverse pattern (the forward pattern accounts for about 1%), and 32% to 42% of the sampled reads could not be assigned a strand. The default 200,000-read report of SRR32032823 was atypical (71% undetermined); a repeat on 1,000,000 reads gave 98.5% reverse among determinable reads and 26% undetermined, in line with the other samples, and that repeat is the one counted here. featureCounts on SRR32032814 assigned 46,950,767 with -s 2 versus 5,824,494 with -s 1 (8.1-fold), and the reverse-stranded featureCounts totals for SRR32032813, SRR32032814 and SRR32032815 (41.64, 46.95 and 44.98 million) are within 1% of the STAR column-4 totals (41.29, 46.55 and 44.67 million). Across all 12 STAR count files the reverse column (4) exceeds the forward column (3) by 7.9 to 9.2 fold, so no sample is close to a ratio of 1 (unstranded) or below 1 (forward-stranded). The final matrix has 78,733 genes by 12 samples of raw integer counts, validated for gene ID identity and order across samples.

### 3.4 kallisto and tximport

The transcriptome FASTA contains 644,292 sequences whose headers hold only the GENCODE v50 transcript identifier. This format is consistent with extraction from the GRCh38 genome and the GENCODE v50 GTF with gffread (version 0.12.7 is installed), but the exact command was not recorded in the available logs. The sequences were indexed with k = 31. Each sample was quantified with kallisto quant -t 4 --rf-stranded on the original paired FASTQ files (not the BAMs). The number of reads processed by kallisto equals the STAR input read count in all 12 samples. Pseudoalignment rates ranged from 63.3% to 77.9%. Transcript estimates were imported with tximport (kallisto, gene-level summarisation with txOut = FALSE, countsFromAbundance = "no") and passed to DESeq2 with transcript-length offsets (78,733 genes by 12 samples before filtering). STAR and kallisto matrices were never merged or averaged; each pipeline has its own DESeq2 analysis.

### 3.5 Differential expression

For each pipeline: genes with at least 10 counts in at least 4 samples were kept (STAR 26,026 genes, of which 26,001 received an adjusted p-value; kallisto 30,082 genes, 30,057 with adjusted p-values). Model: ~ sex + condition, Control as reference, contrast ALS versus Control, Benjamini-Hochberg adjustment. A gene is called differentially expressed (DEG) when padj \< 0.05 and \|log2FC\| ≥ 0.585 (fold change of at least 1.5), using the unshrunken log2 fold change. Shrunken log2 fold changes (apeglm) are also stored in the result tables (column log2FC_shrunk) but are not used to define DEGs. This is the same cut-off pair as the source publication. All 12 samples were kept; no sample was removed.

### 3.6 Sensitivity analysis for covariates

The same data were refitted with RIN and/or PMI (z-scored) added to the design: ~ sex + RIN + condition, ~ sex + PMI + condition, and ~ sex + RIN + PMI + condition. A refit of the main model reproduced the saved main results exactly (5,706 and 5,253 DEGs; maximum log2FC difference about 5e-15). These models are reported as sensitivity analyses; the main model stays primary because it was specified before the results were seen.

### 3.7 Functional enrichment

Gene identifiers were converted from Ensembl (version suffix removed) to Entrez with org.Hs.eg.db, keeping only strict one-to-one mappings (this removes, for example, rRNA genes that map to dozens of Entrez IDs). Over-representation analysis (ORA) was run separately for up, down and all DEGs, with the background restricted to tested genes with a one-to-one Entrez mapping (STAR 19,173 genes, kallisto 20,546). GO Biological Process terms (size 10 to 500) were simplified with a semantic similarity cut-off of 0.7; Reactome ORA used ReactomePA. Gene set enrichment analysis (GSEA) ranked all one-to-one genes by the DESeq2 Wald statistic (positive means higher in ALS) for GO Biological Process and Reactome, for the main model and for the model with RIN and PMI (called M3). Multiple testing used Benjamini-Hochberg. Because GSEA p-values reach a floor, terms are ranked by normalised enrichment score (NES).

## 4. Quality control results

- **Sex check.** Expression of XIST and Y-linked genes (RPS4Y1, KDM5D, DDX3Y, UTY) separates males from females with no overlap in both pipelines (STAR: lowest male Y-gene mean 10.69 versus highest female 3.22 log2 units; lowest female XIST 14.19 versus highest male 6.79), matching the sex recorded in the metadata for all 12 samples.

- **PCA (VST, 500 most variable genes).** PC1 explains 59.8% (STAR) and 49.6% (kallisto) of variance and correlates with condition (r about -0.95). PC2 explains 15.9% and 13.6% and correlates with sex (r = 0.92). RIN and PMI correlate moderately with PC1 and PC2 (r 0.4 to 0.6), but both are confounded with condition, so their separate effect cannot be established with n = 12.

- **Covariate balance.** Median RIN was 7.6 in ALS versus 8.8 in controls (Wilcoxon p = 0.21); median PMI 11.5 h versus 19.9 h (p = 0.15); median age 60.5 versus 62.0 years (p = 0.55). Tests are underpowered; the differences in medians are the relevant information.

- **Sample SRR32032820.** This ALS sample lies roughly midway between the groups on PC1 in both pipelines and shows HOX gene expression near zero and the highest STMN2 among ALS samples (see limitations).

## 5. Differential expression results

|                                             | STAR          | kallisto      |
|---------------------------------------------|---------------|---------------|
| Genes with padj                             | 26,001        | 30,057        |
| padj \< 0.05                                | 7,944         | 6,754         |
| DEGs (padj \< 0.05 and abs(log2FC) ≥ 0.585) | 5,706         | 5,253         |
| Up / down in ALS                            | 2,844 / 2,862 | 2,764 / 2,489 |
| abs(log2FC) ≥ 1 and padj \< 0.05            | 3,686         | 3,276         |

**Agreement between pipelines** (25,038 genes tested in both): log2FC Pearson 0.9406, Spearman 0.9270, Wald statistic Pearson 0.9534. Restricted to those genes, STAR has 5,597 DEGs and kallisto 4,968; 4,468 are shared (2,321 up and 2,147 down), 1,129 are STAR-only and 500 are kallisto-only (Jaccard 0.733), and no shared DEG changes direction. The largest log2FC disagreements are low-count pseudogenes and long non-coding RNAs plus AQP9, NLRP12, IL1RN and ZMAT4 (same direction, different magnitude); a plausible reason is the different handling of multi-mapping and overlapping reads, which was not tested.

**Marker genes** (log2FC, both pipelines): CCL2 +3.6, CHI3L2 +4.2, S100A9 +4.5, SPP1 +1.3, RIPK3 +1.5; NEFL -3.1, STMN2 -3.1, CHAT -2.4 (STAR) and -2.0 (kallisto). RIPK1 (+0.55 and +0.51) and MLKL (+0.92 in STAR, padj 0.042; +0.64 in kallisto, padj 0.26) change less and fall below the fold-change cut-off. All nine genes move in the direction reported by the source publication; eight of nine have padj \< 0.05 in kallisto and nine of nine in STAR. Because the samples are the same, this is a consistency check, not an independent replication. Sex-linked genes (XIST, RPS4Y1, KDM5D) are not significant, as expected after adjusting for sex.

## 6. Functional enrichment results

**GO Biological Process ORA.** Up in ALS: immune effector process, response to bacterium, regulation of cell or leukocyte activation, adaptive immune response, cytokine production. Down in ALS: modulation of chemical synaptic transmission, regulation of trans-synaptic signalling, regulation of membrane potential, neurotransmitter transport and secretion. The two pipelines share 82% of significant terms in both directions (Jaccard 0.82).

**Reactome ORA.** Up: neutrophil degranulation (STAR 180 of 1,535 genes, padj 1.2e-36), signalling by interleukins, interferon gamma signalling, extracellular matrix organisation. Down: Neuronal System (185 of 1,007 genes, padj 7.9e-79), transmission across chemical synapses, neurotransmitter receptors and postsynaptic signal transmission, potassium channels. STAR versus kallisto Jaccard: 0.69 (up), 0.84 (down).

**GSEA.** GO Biological Process, number of significant terms: STAR 2,276 (main) and 1,902 (M3); kallisto 2,297 and 2,014. Main versus M3 Jaccard about 0.72 in both pipelines with 100% of shared terms having the same NES sign; STAR versus kallisto Jaccard 0.843 (main) and 0.791 (M3). Reactome GSEA: 646 significant pathways in STAR main (550 positive, 96 negative), 513 in M3, 729 in kallisto main and 609 in M3; Neuronal System has NES about -3.1 in all four runs, and the strongest positive NES values belong to ribosome, translation and nonsense-mediated decay pathways (about +3.0, see 6.2). The number of significant terms is inflated by redundancy among GO and Reactome terms and should not be read as the number of independent processes.

### 6.1 Covariate sensitivity

| Model                         | STAR DEGs | kallisto DEGs |
|-------------------------------|-----------|---------------|
| ~ sex + condition (main)      | 5,706     | 5,253         |
| ~ sex + RIN + condition       | 5,069     | 4,719         |
| ~ sex + PMI + condition       | 3,310     | 2,931         |
| ~ sex + RIN + PMI + condition | 2,622     | 2,270         |

The Wald statistic stays highly correlated with the main model (Pearson 0.90 to 0.95; lowest 0.895). CHAT, STMN2, NEFL, S100A9, CHI3L2 and HOXC8/HOXC10 remain significant in all models and both pipelines; CCL2 falls to padj about 0.05 to 0.07 in the models containing PMI. A drop in the number of DEGs is expected when a covariate that is correlated with condition is added (fewer degrees of freedom, shared variance), so it does not show that the original DEGs are false, and it does not show that they are true. What it does show is that the main themes are not driven by RIN or PMI alone.

### 6.2 Ribosomal protein genes

Seventy-two RPL/RPS genes (pseudogenes excluded by name) shift together: median log2FC +0.56 (STAR) and +0.62 (kallisto) versus about 0 for all other genes; 96% to 99% have positive log2FC and 82% have padj \< 0.05. Many sit just below the 0.585 cut-off, which is why they dominate GSEA but not ORA. A shift this uniform looks like a shared factor rather than 70 independent regulatory events. Candidate explanations are biology, RNA quality, library composition after rRNA depletion, cell-type composition, or normalisation effects when a large fraction of genes changes; the data cannot distinguish them. This should not be interpreted as activation of translation.

## 7. Limitations

1.  **Sample size and imbalance.** Twelve samples, 8 versus 4; one control is male and five of eight ALS samples are male, so the sex adjustment relies on few observations.

2.  **RIN and PMI.** Controls have higher RIN and longer PMI. Both are confounded with condition and cannot be separated from disease with this design. The sensitivity analysis shows direction stability, not absence of bias.

3.  **Bulk tissue.** Down-regulation of neuronal genes and up-regulation of immune and glial genes can reflect fewer neurons and more glia or immune cells, a change in cell state, or both. Deconvolution with a spinal cord single-nucleus reference (script 16) estimates a fall in motor-neuron fraction from 4.8% to 1.2%; after adjusting for neuron and microglia proportions 2,703 of the DEGs remain. The source study reports glial state changes in the same donors with single-nucleus data. Enrichment results are hypotheses, not evidence that a pathway is activated or inhibited.

4.  **HOX genes and sampling level.** HOX genes are on in 7 of 8 ALS samples and near zero in all controls (HOXC8 +7.2, HOXC10 +8.5 log2FC in STAR). Differences in the spinal level sampled and disease-linked induction cannot be separated. HOX log2FC values are inflated by near-zero control counts. HOX genes are not responsible for the main GO terms: only two HOX genes fall in the largest development-related terms.

5.  **SRR32032820.** An ALS sample close to the control side of PC1 with HOX near zero; it was kept. A leave-one-out analysis has not been done.

6.  **Heterogeneity of ALS.** Two of the eight ALS donors are familial; their identity is unknown, so subtype effects cannot be examined.

7.  **Fold-change definition.** The \|log2FC\| ≥ 0.585 cut-off was applied after testing, on unshrunken estimates; low-count genes can have inflated estimates. A formal DESeq2 test against the threshold (lfcThreshold, script 13) gives a smaller, high-confidence set of 2,051 genes, all contained in the 5,706 DEGs.

8.  **Pipeline differences.** 1,629 DEGs are called by only one pipeline, mostly near the threshold or low-count; the shared set (4,468) is the more conservative list.

9.  **Enrichment coverage.** About 936 of 5,706 STAR DEGs have no Entrez ID (mostly non-coding) and cannot enter GO or Reactome analyses; GO and Reactome terms are redundant.

10. **Possible source or batch effect.** Donor ID ranges do not overlap between groups (ALS 5724 to 6350, controls 13085 to 13446), which may mean that cases and controls came from different tissue sources or collection periods. If so, that factor is completely confounded with disease status and cannot be adjusted for.

11. **Metadata provenance.** Covariates are verified against Table S1 of preprint v1 only; the SRR-to-donor link comes from GEO titles.

## 8. Figures and tables

- Volcano and MA plots (unshrunken log2FC, thresholds at padj 0.05 and 0.585): results/02_DESeq2/ (\*\_volcano_v2.png, \*\_MA_plot_v2.png). An earlier version coloured points using one log2FC and plotted another; the v2 plots fix this.

- PCA, heatmap of 40 shared DEGs, GO ORA dot plot and Reactome GSEA NES bar plot for each pipeline: results/05_figures/. The heatmap genes were chosen by their DE statistic, so the clean separation of groups is by construction and is not independent evidence.

- Full result tables: results/02_DESeq2/\<pipeline\>/\<pipeline\>\_DESeq2_results_all.tsv (log2FC, shrunken log2FC, Wald statistic, p-values and padj).

## 9. Reproducibility

Scripts (numbered, in scripts/R/): 00 tximport, 01 and 02 exploratory QC, 01b sex check, 03 and 04 DESeq2 (STAR, kallisto), 05 and 05b STAR versus kallisto comparison, 06 v2 volcano and MA plots, 07 GO ORA, 08 covariate sensitivity, 09 and 09b GSEA GO (09b recomputes the summary without NA rows), 10 Reactome, 11 figures, 12 documented QC checks. Result folders: results/01_exploratory, 02_DESeq2, 02_DESeq2_sensitivity_covariates, 03_comparison, 04_enrichment, 05_figures, 06_checks, kallisto_tximport. Software versions are listed in reports/software_versions.txt and results/05_figures/sessionInfo.txt. Follow-up scripts 13 to 17 (formal threshold test, SVA and RUVg, cell-type composition, external validation in GSE153960, reference-based deconvolution, TDP-43 cryptic splicing) are described in README.md, with results in results/07 to results/11. Reference summary files: results/03_comparison/STAR_vs_kallisto_summary.txt, results/04_enrichment/GSEA_GO/GSEA_summary_corrected.txt (the older GSEA_summary.txt counted empty rows and should not be cited), results/04_enrichment/Reactome/Reactome_summary.txt, results/06_checks/checks_summary.txt.

## 10. Future work

- Compare the results with a peer-reviewed version of the source study once available, including any update to its Table S1.

- Additional analyses were run after this report (scripts 13-18; details in README.md): a fold-change threshold and hidden-confounder correction (SVA, RUVg), marker-based and reference-based cell-type deconvolution, external validation in GSE153960, TDP-43 cryptic splicing (the STMN2 cryptic junction is seen in 3 of 8 ALS samples and no control, at low read counts) and a leave-one-out analysis (all key genes stay significant in all 12 refits, including without SRR32032820).

## Appendix A. Data provenance and issues resolved

The items below affected data integrity or provenance during the project. Each was investigated and resolved before the results in this report were produced.

1.  **SRR32032815 had no STAR gene counts.** The original alignment (September 2026) was run without --quantMode GeneCounts. Only this sample was re-aligned, with the same index, annotation and parameters plus gene counting. The BAM header of the re-run confirms the setting, samtools quickcheck returned exit code 0, and the copied count file has an identical SHA256 checksum to the source (84a73f20...). The re-run had 71,194,667 input reads and 92.80% uniquely mapped reads. No other sample was re-aligned.

2.  **A count matrix mixed two counting methods.** While the STAR count file of SRR32032815 was missing, an earlier matrix combined featureCounts values for that sample with STAR counts for the others. This was replaced by a matrix built only from STAR ReadsPerGene.out.tab column 4 for all 12 samples (78,733 genes, validated for identical gene IDs and order, non-negative integers). The earlier file was kept under a legacy name and is not used in this report.

3.  **The kallisto output folder of SRR32032814 was empty.** The folder came from an unfinished run, although a structural QC based on log files had passed. The original run had sequence-specific bias correction enabled and stopped before writing any output. A completed run of the same sample, using exactly the same command as the other 11 samples (kallisto 0.51.1, same index, --rf-stranded, no --bias), was copied into place with a provenance note, and the files (abundance.tsv, run_info.json) were checked directly. The copied abundance.tsv has the same SHA256 checksum as the test-run original, and run_info.json reports 73,825,481 processed reads with 74.7% pseudoaligned; the call line in the copied run_info.json records the test-run output path. Lesson applied: QC of the files themselves, not only of the logs.

4.  **Per-sample STAR logs appeared to be missing.** An early search looked for files named Log.final.out; the logs exist as SRRxxx_Log.final.out in each sample folder and were used for the mapping QC table.

5.  **FASTQ integrity checks were initially inconclusive.** seqkit stats stalled and gzip -t exit codes were not captured. This was a tool problem, not evidence of corrupt files; FastQC and MultiQC were then run on all 24 FASTQ files.

6.  **Condition labels and covariates were not in the SRA run table.** Condition labels were checked against GEO sample titles and SRA experiment accessions. Sex, age, RIN and PMI come from Table S1 of the source preprint (v1) and were verified row by row on 2026-12-08; the SRR-to-donor mapping comes from GEO titles.

7.  **Ensembl-to-Entrez mapping was many-to-many for some genes.** In the kallisto gene set, ribosomal RNA genes map to 91 to 208 Entrez identifiers each. Only strict one-to-one mappings were kept for the enrichment background and the GSEA ranking, applied identically to both pipelines.

8.  **Volcano and MA plots were inconsistent.** Points were coloured using the unshrunken log2 fold change but plotted using the shrunken one, so 333 (STAR) and 417 (kallisto) coloured points fell inside the fold-change band. The v2 plots use the unshrunken value for both axes and colour.

9.  **The first GSEA summary counted empty rows.** The fast GSEA algorithm could not compute p-values for 2 to 3 gene sets per run, leaving empty rows with NA values. A corrected summary excluding them was produced from the saved full tables (differences of 2 to 3 terms); the corrected file is the reference.
