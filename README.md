# RNA-Seq Differential Gene Expression Analysis Pipeline

**An automated Nextflow workflow for differential gene expression analysis using paired-end RNA-Seq data.**

---

## 1. Project Overview

This project implements an automated computational pipeline for differential gene expression (DGE) analysis based on RNA sequencing (RNA-Seq) data.

The pipeline processes paired-end sequencing reads and performs the following operations:

- Reference transcript sequence indexing.
- Sequencing read quality control and filtering.
- Transcript quantification.
- Aggregation of quantification results across biological replicates.
- Sample metadata generation.
- Statistical differential gene expression analysis.
- Visualization of differential expression results.

The analysis focuses on *Staphylococcus aureus* RN4220 and aims to investigate the effect of a mutation in the **SaoC transcription factor gene** on gene expression.

### Experimental design

The dataset consists of six independent biological replicates divided into two experimental groups:

| Experimental group | Description | Number of replicates |
|---|---|---:|
| WT (wild type) | Wild-type *Staphylococcus aureus* RN4220 strain. Reference group. | 3 |
| MT (mutant) | Strain carrying a mutation in the SaoC transcription factor gene. | 3 |
| **Total** | | **6** |

Each biological replicate consists of two paired-end sequencing files:

- `R1` – first sequencing read.
- `R2` – second sequencing read.

The primary objective is to identify genes exhibiting statistically significant expression differences between the mutant and wild-type strains (MT vs. WT), determine the direction of these changes, and estimate their magnitude.

The workflow is implemented using **Nextflow**, which manages process execution, data dependencies, and the overall analysis workflow.

---

## 2. Workflow Overview

The pipeline consists of seven main computational processes:

1. **Salmon index** – constructs an index of reference transcript sequences.
2. **fastp** – performs sequencing read quality control and filtering.
3. **Salmon quant** – quantifies transcript abundance using filtered paired-end reads.
4. **Salmon quantmerge** – combines quantification results from all biological replicates into a single table.
5. **quantMetadata** – generates sample metadata based on quantification directory paths.
6. **DESeq2 (`dge.r`)** – performs statistical differential gene expression analysis.
7. **DGE visualization (`dgeplot.py`)** – generates a volcano plot of differential expression results.

### Workflow diagram

The following diagram illustrates the data flow and dependencies between pipeline processes.

```text
                    REFERENCE SEQUENCES
                         refs/rn.fna
                             |
                             v
                       Salmon index
                             |
                             v
                          indexDir
                             |
                             |
RAW READS                    |
reads/                       |
R1 + R2                      |
   |                         |
   v                         |
 fastp                       |
   |                         |
   +----> HTML reports       |
   |      JSON reports       |
   |                         |
   v                         |
Filtered FASTQ files         |
   |                         |
   +-----------------------+
   |
   v
Salmon quant
   |
   v
Individual quantification directories
   |
   +---------------------------+
   |                           |
   v                           v
Salmon quantmerge         quantMetadata
   |                           |
   v                           v
numreads_merged.tsv       quant_metadata.tsv
   |                           |
   +-------------+-------------+
                 |
                 v
              dge.r
             DESeq2
                 |
                 v
             dge.tsv
                 |
                 v
            dgeplot.py
                 |
                 v
           dgeplot.png
