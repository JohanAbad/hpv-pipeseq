# HPV-PipeSeq - Human Papilome Virus Sequences Analysis Workflow
*Laboratorio Para Ensayos Biologícos, Biologícos y Diagnosticos - ENBIDIA ESPOL*

[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)

**HPV-Pipeseq** is a bioinformatics pipeline optimized for the processing, quality control, and genotyping of Human Papillomavirus (HPV) isolates from third-generation long-read sequencing data (**Oxford Nanopore Technologies - ONT**). 

This workflow mitigates systematic terminal read noise and executes precise taxonomic assignments against the internationally curated reference database from **PaVE (The Papillomavirus Episteme)**.

---

## Pipeline Architecture

The pipeline is executed modularly within High-Performance Computing (**HPC**) distributed environments under the **SLURM** workload manager.
---

## Environment Requirements

The pipeline is built on top of a virtualized `Conda` environment. Core dependencies utilized up to the current stage are:
Bash
# Served and installed on the HPC cluster
conda activate bioinfo

# Main dependencies:
- chopper (v0.7.0+)
- blast-plus (v2.14.0+)
- pandas (v2.0.0+)

# Step-by-Step Execution Guide
1. Quality Control and Asymmetric Trimming
Visual inspections with nanoQC revealed a critical drop in base quality at the terminal ends of the reads (~Q10). To prevent artificial mismatches during downstream alignment, reads are filtered to maintain a minimum overall quality of Q12 and subjected to a strict asymmetric trim of the last 15 bases.

# Internal execution via Chopper
gunzip -c barcode18_18277.fastq.gz | chopper -q 12 --trim_end 15 | gzip > barcode18_18277_V2.fastq.gz

2. Header Purging and Format Conversion
To guarantee clean output reports, the compressed FASTQ is transformed into a flat FASTA file. This process drops the quality score lines (special characters) and truncates the read identifier header at the first whitespace.

zcat barcode18_18277_V2.fastq.gz | awk 'NR%4==1 {print ">" substr($1,2)} NR%4==2 {print}' > barcode18_18277_clean.fasta

3. Local Reference Database Construction (PaVE)
A local custom database was structured using an internationally curated dataset of 224 official reference genomes retrieved via Entrez Batch from PaVE. The cluster indexes the database using:
makeblastdb -in pave_hpv_ref.fasta -dbtype nucl -out references/blast_db/hpv_complete_db
4. Homologous Similarity Search (BLASTN)
Due to the intrinsic residual error rate of Nanopore sequencing, the algorithm is adjusted by forcing the standard blastn task and reducing the seed word size (word_size 7) to maximize L1 amplicon alignment sensitivity.
