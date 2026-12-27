# RNA-seq analysis of lithium response in bipolar disorder

Scripts and results of an RNA-seq pipeline (FASTQ to differential expression and functional enrichment) comparing lithium responders and non-responders with bipolar disorder (BD) in whole-blood samples.

Developed during a research internship at the Centro de Biología Molecular Severo Ochoa (CBM, CSIC-UAM), Madrid, as part of the Master's in Bioinformatics and
Computational Biology.

## Overview

1. **Preprocessing** (`preproc/`): quality control, adapter trimming, alignment to the human reference genome and gene-level counting.
2. **Differential expression** (`R/`): DESeq2 comparing responders (ALDA ≥ 7) and non-responders, in all patients and in the BD-I and BD-II subgroups.
3. **Functional enrichment** (`R/`): GSEA and over-representation analysis (ORA) on MSigDB C5 gene sets, with bubble plots.

## Repository structure

```
preproc/     Shell scripts for preprocessing (steps 01 to 06)
R/           R scripts for differential expression and functional analysis
results/     Differential expression tables, figures and enrichment results
vignette/    PDF guide to the workflow
```

## Tools and versions

| Step | Tool | Version |
|---|---|---|
| Quality control | FastQC | v.0.11.9 |
| Trimming | Trimmomatic | v.0.39 |
| Alignment | HISAT2 | v.2.1.0 |
| BAM processing | SAMtools | v.1.9 |
| Counting | HTSeq | v.2.2.1 |
| Statistics | R | v.4.5.1 |
| Differential expression | DESeq2 | v1.48.1 |
| Enrichment | clusterProfiler, msigdbr | v.4.16.0, v.26.1.1 |

Reference genome and annotation: Ensembl *Homo sapiens* GRCh38, release 112.

## How to run

Scripts are numbered in execution order.

```bash
# 1. Preprocessing (per sample)
bash preproc/01.fastqc.sh
bash preproc/02.trimmomatic.sh
# ... see each script for its parameters

# 2. Differential expression and enrichment
Rscript R/differential_expression.R
Rscript R/functional_analysis.R
```

## Data availability

The raw sequencing data and the sample-level clinical metadata come from the MadManic cohort and are **not included**, as they are patient data. The scripts are published to document the analysis. Access to the data can be requested from the research group.

## Results

`results/` contains gene-level statistics (log2 fold change, p-values, adjusted p-values), plots (volcano, MA, PCA, dispersion, heatmaps) and GSEA/ORA tables for each analysis (all patients, BD-I and BD-II). Sample-level count tables are not included.

## Vignette

A step-by-step description of the workflow is available in vignette.pdf.

## Author

Gabriel Reinoso Calderón.
Supervisor: Claudio Toma (CBM-CSIC/UAM). 
Academic tutor: Jaime Martínez de Villareal Chico.


