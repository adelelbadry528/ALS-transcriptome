# Upstream pipeline (FASTQ to counts)

Ubuntu / WSL2, conda environment from `environment.yml`. Run from the project root, in order.
The tool settings below are the ones recorded in the original run logs
(STAR `Log.out` command lines, kallisto `run_info.json`, index build logs).

| Script | Step |
|---|---|
| `01_download_fastq.sh` | 24 paired-end FASTQ files from ENA (`fastq_links.txt`) |
| `02_reference.sh` | GRCh38 primary assembly + GENCODE v50 GTF; transcript FASTA (gffread) and tx2gene table |
| `03_fastqc.sh` | FastQC on all FASTQ files + MultiQC report |
| `04_star_index.sh` | STAR genome index |
| `05_star_align.sh` | STAR alignment with gene counting (`--quantMode GeneCounts`) |
| `06_strandedness.sh` | RSeQC `infer_experiment.py` (library is reverse-stranded) |
| `07_star_count_matrix.sh` | Gene x sample matrix from STAR ReadsPerGene column 4 |
| `08_kallisto.sh` | kallisto index (k = 31) and quantification (`--rf-stranded`) |

After this, run the R scripts in `scripts/R/` in numerical order.
