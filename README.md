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
                                |
                                +---- Individual quant.sf files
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
```

The `fastp` and `Salmon quant` processes are executed independently for each of the six biological replicates.

The quantification results are subsequently processed by two independent branches:

- `Salmon quantmerge` generates the aggregated quantification table.
- `quantMetadata` generates the sample metadata table.

The DESeq2 analysis uses `quant_metadata.tsv` together with the individual Salmon quantification directories. The `numreads_merged.tsv` table is a separate workflow output and is not read by `dge.r`.

---

## 3. Project Structure

```text
nextflow-rnaseq/
├── .gitignore
├── README.md
├── main.nf
├── nextflow.config
├── envs/
│   ├── powb-deseq2.yml
│   ├── powb-fastp.yml
│   ├── powb-next.yml
│   ├── powb-python.yml
│   └── powb-salmon.yml
├── refs/
│   └── rn.fna
└── templates/
    ├── dge.r
    └── dgeplot.py
```

**Note:** The `reads/` directory is used for local input but is not included in the repository. The `.gitignore` file excludes `*.fastq.gz` files. FASTQ files must be provided locally before executing the pipeline.

### 3.1. Main workflow files

#### `main.nf`

The main Nextflow workflow definition, responsible for implementing and coordinating the computational pipeline.

It defines the individual processes, their input and output channels, and the dependencies between consecutive analysis stages.

Its responsibilities include:

- Reading input sequencing files and reference sequences.
- Constructing the Salmon reference index.
- Identifying paired-end FASTQ files belonging to individual biological replicates.
- Executing quality control and read filtering with fastp.
- Performing transcript quantification with Salmon.
- Merging quantification results.
- Generating sample metadata.
- Executing differential gene expression analysis using DESeq2.
- Generating the final volcano plot.

Nextflow handles the execution of individual processes and ensures that the required outputs are passed to subsequent stages.

#### `nextflow.config`

The configuration file containing parameters and settings required to execute the workflow.

It centralizes pipeline configuration, allowing the workflow to be adapted without modifying its main implementation.

Important configuration elements include:

| Parameter | Description |
|---|---|
| `repNameRegex` | Regular expression used to extract the biological replicate identifier from the R1 FASTQ filename. |
| `groupNameRegex` | Regular expression used to extract the experimental group identifier from a quantification directory path. |
| `alpha` | Statistical significance threshold used in DGE analysis and result visualization. |
| `lfcCutOff` | Minimum absolute log2 fold change used to classify a gene as significantly changed in the volcano plot. |
| `refGroup` | Experimental group used as the baseline for the statistical comparison (`wt`). |
| `refTrans` | Location of the reference transcript FASTA file. |
| `reads` | Input pattern for R1 FASTQ files. |
| `libType` | Salmon library type (`ISR`). |
| `maxCpus` | Maximum number of CPUs used by the local executor. |
| Output paths | Output directories configured in the `output` block of `main.nf`. |

The configuration file makes it possible to adjust the analysis parameters and input locations without changing the individual processes or analysis scripts.

#### `.gitignore`

Specifies files and directories that should not be tracked by Git.

The current `.gitignore` excludes:

- `.DS_Store` files.
- Nextflow working data and logs, including `.nextflow/`, `log/`, and `work/`.
- The `reports/` directory.
- Compressed FASTQ files matching `*.fastq.gz`.

#### `README.md`

Project documentation describing the purpose, structure, requirements, workflow, and execution of the pipeline.

---

### 3.2. Software environments – `envs/`

The `envs/` directory contains YAML files defining software environments for individual pipeline components.

Each environment specifies the software dependencies required by a particular analysis stage.

| File | Software | Purpose |
|---|---|---|
| `powb-next.yml` | Nextflow | Workflow orchestration and process management. |
| `powb-fastp.yml` | fastp | Quality control and filtering of sequencing reads. |
| `powb-salmon.yml` | Salmon | Reference indexing, transcript quantification, and quantification merging. |
| `powb-deseq2.yml` | R, tximport, DESeq2, apeglm | Statistical differential gene expression analysis. |
| `powb-python.yml` | Python, NumPy, Polars, Matplotlib | Visualization of differential expression results. |

Separating dependencies into individual environments helps prevent software conflicts and supports reproducibility.

---

### 3.3. Analysis scripts – `templates/`

This directory contains external scripts executed by the Nextflow workflow.

#### `dge.r`

An R script responsible for statistical differential gene expression analysis using the **DESeq2** package.

Its main responsibilities include:

- Loading sample metadata generated by `quantMetadata`.
- Resolving each replicate's `quant.sf` file.
- Importing transcript counts with tximport.
- Associating quantification data with the corresponding biological replicates and experimental groups.
- Defining the experimental design.
- Setting the wild-type group as the reference group.
- Filtering transcripts with fewer than 10 counts in at least 2 samples.
- Performing statistical modeling of gene expression changes.
- Calculating log2 fold changes (`log2FoldChange`).
- Calculating adjusted p-values (`padj`) to account for multiple hypothesis testing.
- Applying apeglm log2 fold-change shrinkage.
- Exporting the differential expression results.

The script receives the statistical significance threshold (`alpha`), the reference group, the metadata table, and the quantification directories as inputs.

Transcripts skipped by DESeq2 are restored in the output with `NA` values.

**Output:**

`dge/dge.tsv`

This file contains the results of the differential gene expression analysis, including expression changes and their statistical significance.

#### `dgeplot.py`

A Python script responsible for visualizing the differential gene expression results.

It generates a volcano plot showing the relationship between the magnitude of expression changes and their statistical significance.

The plot contains:

- X-axis: `log2FoldChange`.
- Y-axis: `-log10(padj)`.

Genes are highlighted when they satisfy both conditions:

```text
abs(log2FoldChange) >= lfcCutOff
padj <= alpha
```

The plot allows the identification of genes exhibiting statistically significant upregulation or downregulation in the mutant relative to the wild-type strain.

Missing `padj` values are treated as 1.0, and values below `1e-300` are clipped to avoid infinite values on the plot.

**Output:**

`dge_plot/dgeplot.png`

The script uses the Python environment defined in `envs/powb-python.yml`.

---

### 3.4. Reference sequences – `refs/`

#### `rn.fna`

A FASTA file containing the reference nucleotide sequences used to construct the Salmon index.

The reference sequences provide the basis for read assignment and transcript abundance estimation.

The file is used as input by the `Salmon index` process.

---

### 3.5. Raw sequencing data – `reads/`

This directory contains the six pairs of compressed FASTQ files used as input for the analysis.

The dataset includes:

- Three wild-type biological replicates (`wt`).
- Three mutant biological replicates (`mt`).

Each replicate consists of two paired-end sequencing files (`R1` and `R2`).

The FASTQ files are processed independently by fastp and subsequently passed to Salmon for transcript quantification.

**Important:** Raw sequencing data are not included in the Git repository.

---

## 4. Sample Naming Convention

All sequencing files follow a standardized naming convention:

```text
rn_<groupName>_lg_<replicate>_<read>.fastq.gz
```

Example:

```text
rn_wt_lg_1_R1.fastq.gz
rn_wt_lg_1_R2.fastq.gz
```

The individual filename components are described below:

| Component | Description | Values |
|---|---|---|
| `rn` | Bacterial strain identifier | RN4220 |
| `groupName` | Experimental group | `wt`, `mt` |
| `lg` | Growth phase | Logarithmic phase |
| `replicate` | Biological replicate number | `1`, `2`, `3` |
| `read` | Paired-end read identifier | `R1`, `R2` |
| `fastq.gz` | Compressed FASTQ format | Fixed extension |

### Sample identification

The variable `repName` represents the sample identifier extracted from the R1 FASTQ filename using the `repNameRegex` parameter defined in the configuration file.

The variables `groupName` and `repName` are subsequently extracted from the Salmon quantification directory names using `groupNameRegex` and `repNameRegex`, respectively.

These identifiers are used to associate individual quantification results with their corresponding biological replicates and experimental groups.

---

## 5. Detailed Pipeline Description

### 5.1. Salmon index

**Purpose:** Construction of an index of reference transcript sequences.

**Input:**

- Reference FASTA file: `refs/rn.fna`.

**Processing:**

The `Salmon index` process uses the reference FASTA file to construct an index required for transcript quantification.

The resulting index is stored in the Nextflow work directory and passed to the quantification processes.

**Output:**

- `indexDir/` – directory containing the Salmon reference index in the Nextflow work directory.

**Software environment:**

- `envs/powb-salmon.yml`

The generated index is reused by all subsequent Salmon quantification processes.

---

### 5.2. fastp

**Purpose:** Quality control and filtering of raw paired-end sequencing reads.

**Input:**

- Sample identifier (`repName`).
- Raw R1 FASTQ file.
- Raw R2 FASTQ file.

**Processing:**

The `fastp` process is executed independently for each biological replicate.

It performs sequencing read quality assessment and filtering, producing cleaned paired-end reads for downstream analysis.

The sample identifier is extracted from the R1 filename using the `repNameRegex` parameter.

**Output:**

For each biological replicate:

- Filtered R1 FASTQ file.
- Filtered R2 FASTQ file.
- HTML quality control report.
- JSON quality control report.

The filtered FASTQ files are process outputs used by Salmon quantification. They are not published as top-level output files.

Quality control reports are published in:

```text
reports/
```

Example report filenames:

```text
rn_wt_lg_1.html
rn_wt_lg_1.json
```

The HTML report provides a human-readable summary of quality control results, while the JSON report contains machine-readable statistics.

**Software environment:**

- `envs/powb-fastp.yml`

The filtered FASTQ files are passed to the Salmon quantification process.

---

### 5.3. Salmon quant

**Purpose:** Transcript quantification based on filtered RNA-Seq reads.

**Input:**

- Sample identifier (`repName`).
- Filtered R1 FASTQ file.
- Filtered R2 FASTQ file.
- Salmon reference index (`indexDir`).

**Processing:**

The `Salmon quant` process uses the reference transcript index and filtered paired-end sequencing reads to estimate transcript abundance.

Salmon performs read mapping and quantification, producing a separate result directory for each biological replicate.

Each sample is processed independently.

**Output:**

- Individual Salmon quantification directories.
- Quantification files, including `quant.sf`.

Example directory name:

```text
rn_wt_lg_1
```

The quantification directories are created in the Nextflow work directory. They are used as input by both `Salmon quantmerge` and `quantMetadata`, and are also passed to the DESeq2 process. They are not published as top-level output directories.

**Software environment:**

- `envs/powb-salmon.yml`

---

### 5.4. Salmon quantmerge

**Purpose:** Aggregation of transcript quantification results from all biological replicates.

**Input:**

- Sorted list of directories generated by `Salmon quant`.

**Processing:**

The `Salmon quantmerge` process collects the individual quantification results and combines them into a single table.

This provides a unified representation of transcript quantification across all six biological replicates.

**Output:**

```text
merge/numreads_merged.tsv
```

The resulting TSV file contains aggregated `NumReads` values for the reference transcripts.

**Software environment:**

- `envs/powb-salmon.yml`

The merged quantification table is published as a workflow output. It is not passed to the `dge.r` script.

---

### 5.5. quantMetadata

**Purpose:** Generation of sample metadata required for differential gene expression analysis.

**Input:**

- Paths to all directories generated by `Salmon quant`.

**Processing:**

The `quantMetadata` process collects the paths of individual Salmon quantification directories and extracts sample information using regular expressions defined in the pipeline configuration.

Two parameters are used:

- `groupNameRegex` – extracts the experimental group identifier.
- `repNameRegex` – extracts the biological replicate identifier.

The extracted information is combined with the corresponding quantification directory path to generate a metadata table.

**Output:**

The process creates `quant_metadata.tsv` in its Nextflow work directory. This file is passed to `dge.r` but is not published as a separate top-level output.

The resulting TSV file contains the following columns:

| Column | Description |
|---|---|
| `groupName` | Experimental group identifier (`wt` or `mt`). |
| `repName` | Biological replicate identifier. |
| `quantDir` | Path to the corresponding Salmon quantification directory. |

The metadata table provides the information needed to associate each quantification result with its experimental group and biological replicate.

This file is passed to `dge.r` as an input for the statistical analysis.

---

### 5.6. Differential gene expression analysis – DESeq2

**Purpose:** Identification of statistically significant differences in gene expression between the mutant and wild-type groups.

**Input:**

- Significance threshold (`alpha`).
- Reference experimental group (`wt`).
- Metadata table (`quant_metadata.tsv`).
- Individual Salmon quantification directories.

**Processing:**

The `dge.r` script performs statistical analysis using the R package **DESeq2**.

The analysis involves:

1. Loading sample metadata.
2. Resolving each replicate's `quant.sf` file.
3. Importing transcript counts with tximport.
4. Associating samples with their corresponding experimental groups.
5. Defining the experimental design.
6. Setting the wild-type group as the reference.
7. Filtering transcripts with fewer than 10 counts in at least 2 samples.
8. Estimating differences in gene expression between the experimental groups.
9. Calculating log2 fold changes.
10. Calculating adjusted p-values.
11. Applying apeglm log2 fold-change shrinkage.
12. Exporting the statistical results.

The main experimental comparison is:

```text
MT vs. WT
```

The principal output variables are:

| Variable | Description |
|---|---|
| `log2FoldChange` | Log2-transformed fold change in expression between the mutant and reference groups. |
| `padj` | Multiple-testing-adjusted p-value indicating statistical significance. |

#### Interpretation of results

The direction of expression changes is interpreted relative to the wild-type reference group.

| log2FoldChange | Interpretation |
|---|---|
| Positive | Higher expression in the mutant (MT) relative to WT. |
| Negative | Lower expression in the mutant (MT) relative to WT. |
| Approximately zero | Little or no difference in expression. |

Statistical significance is evaluated using the adjusted p-value and the configured `alpha` threshold.

Genes satisfying:

```text
padj <= alpha
```

are considered statistically significant.

**Output:**

```text
dge/dge.tsv
```

This file contains the differential gene expression results and serves as input for the visualization stage.

**Software environment:**

- `envs/powb-deseq2.yml`

---

### 5.7. DGE visualization – dgeplot.py

**Purpose:** Graphical representation of differential gene expression results.

**Input:**

- Differential expression results (`dge/dge.tsv`).
- `lfcCutOff` – minimum absolute log2 fold change threshold.
- `alpha` – adjusted p-value significance threshold.

**Processing:**

The `dgeplot.py` script generates a volcano plot illustrating the relationship between the magnitude of gene expression changes and their statistical significance.

The visualization uses:

- X-axis: `log2FoldChange`.
- Y-axis: `-log10(padj)`.

Genes are highlighted when they satisfy both conditions:

```text
abs(log2FoldChange) >= lfcCutOff
padj <= alpha
```

The thresholds allow the identification of genes exhibiting statistically significant expression changes with a sufficiently large effect size.

The plot distinguishes between:

- Upregulated genes – genes with increased expression in the mutant relative to WT.
- Downregulated genes – genes with decreased expression in the mutant relative to WT.
- Genes that do not meet the selected significance and fold-change thresholds.

**Output:**

```text
dge_plot/dgeplot.png
```

**Software environment:**

- `envs/powb-python.yml`

---

## 6. Input Data

The pipeline requires the following input files and directories:

| Input | Description |
|---|---|
| `refs/rn.fna` | Reference FASTA sequences used to construct the Salmon index. |
| `reads/*.fastq.gz` | Raw paired-end sequencing reads supplied locally. |
| `envs/*.yml` | Software environment definitions. |
| `templates/dge.r` | R script for differential expression analysis. |
| `templates/dgeplot.py` | Python script for result visualization. |

### Expected dataset

| Group | Biological replicates | FASTQ files |
|---|---:|---:|
| WT | 3 | 6 |
| MT | 3 | 6 |
| **Total** | **6** | **12** |

Each biological replicate must contain exactly one R1 file and one corresponding R2 file.

The FASTQ filenames must follow the naming convention described in Section 4.

---

## 7. Output Structure

The workflow publishes its main outputs in directories configured by the `output` block in `main.nf`. These are written relative to the workflow launch directory.

```text
dge_plot/
└── dgeplot.png

dge/
└── dge.tsv

merge/
└── numreads_merged.tsv

reports/
├── rn_wt_lg_1.html
├── rn_wt_lg_1.json
├── ...
├── rn_mt_lg_3.html
├── rn_mt_lg_3.json
├── report.html
└── timeline.html
```

The individual output files have the following purposes:

| Output | Description |
|---|---|
| `reports/*.html` | Human-readable fastp quality control reports. |
| `reports/*.json` | Machine-readable fastp quality control reports. |
| `merge/numreads_merged.tsv` | Aggregated `NumReads` table generated by Salmon quantmerge. |
| `dge/dge.tsv` | Differential gene expression results generated by DESeq2. |
| `dge_plot/dgeplot.png` | Volcano plot generated from the DGE results. |
| `reports/report.html` | Nextflow execution report. |
| `reports/timeline.html` | Nextflow execution timeline. |

The Salmon index and individual quantification directories are created in Nextflow work directories and are not published as top-level output directories. `quant_metadata.tsv` is also created in a process work directory and is not published as a top-level output.

---

## 8. Configuration Parameters

The pipeline parameters are centralized in `nextflow.config`.

The most important parameters are described below.

| Parameter | Function |
|---|---|
| `repNameRegex` | Extracts the sample identifier from the R1 FASTQ filename. |
| `groupNameRegex` | Extracts the experimental group identifier from the quantification directory name. |
| `alpha` | Defines the adjusted p-value threshold for statistical significance. |
| `lfcCutOff` | Defines the minimum absolute log2 fold change used to highlight genes in the volcano plot. |
| `refGroup` | Specifies the baseline experimental group for the DGE comparison (`wt`). |
| `refTrans` | Specifies the reference transcript FASTA file. |
| `libType` | Specifies the Salmon library type (`ISR`). |
| `reads` | Specifies the R1 FASTQ input pattern. |
| `maxCpus` | Specifies the maximum CPU count for the local executor. |

Centralized parameter management improves workflow maintainability and allows the pipeline to be reused with different datasets.

---

## 9. Software and Dependencies

The pipeline uses the following software and technologies:

| Software / Technology | Application |
|---|---|
| Nextflow | Workflow orchestration and process management. |
| fastp | Sequencing read quality control and filtering. |
| Salmon | Reference indexing and transcript quantification. |
| Salmon quantmerge | Aggregation of quantification results. |
| R | Statistical analysis environment. |
| tximport | Import of Salmon quantification results into R. |
| DESeq2 | Differential gene expression analysis. |
| apeglm | Shrinkage of log2 fold-change estimates. |
| Python | Visualization of differential expression results. |
| Conda | Software dependency and environment management. |
| Git | Source code version control. |

The required software dependencies are defined in the YAML files located in the `envs/` directory.

Each pipeline component uses its corresponding software environment.

---

## 10. Execution

The pipeline is executed using Nextflow.

From the project root directory, run:

```bash
nextflow run main.nf
```

Before execution, ensure that:

1. Nextflow is installed and available in the system environment.
2. Conda is installed and available for the process environments.
3. All required FASTQ files are present in `reads/`.
4. The reference FASTA file is available at `refs/rn.fna`.
5. The paths and parameters in `nextflow.config` are correctly configured.
6. The software environments defined in `envs/` can be created and accessed.

The workflow then executes the processes according to their defined dependencies.

The configuration enables the Nextflow execution report and timeline at:

```text
reports/report.html
reports/timeline.html
```

---

## 11. Reproducibility and Version Control

Reproducibility is supported through the use of Nextflow and separate Conda environments.

Nextflow manages process execution and dependencies between pipeline stages, while the YAML environment definitions specify the software dependencies required by individual components.

The `.gitignore` file excludes compressed FASTQ files and Nextflow execution artifacts from Git tracking.

This approach keeps raw sequencing data and generated execution files out of the repository while retaining the workflow source code, configuration files, analysis scripts, and reference data.

For improved reproducibility, software versions and pipeline configuration should be maintained and documented alongside the source code.

---

## 12. Project Summary

The developed workflow provides an automated approach to differential gene expression analysis using paired-end RNA-Seq data.

By integrating Nextflow, fastp, Salmon, DESeq2, R, and Python, the pipeline covers the main stages of RNA-Seq data processing, from raw sequencing reads to statistical analysis and graphical representation of results.

The analysis investigates transcriptional changes associated with the SaoC mutation in *Staphylococcus aureus* RN4220 by comparing three mutant biological replicates with three wild-type biological replicates.

The final output consists of a differential gene expression results table and a volcano plot, enabling the identification and visualization of genes exhibiting statistically significant expression changes.

---

**Project name:** `nextflow-rnaseq-dge`  
**Analysis type:** Differential Gene Expression (DGE)  
**Sequencing technology:** Paired-end RNA-Seq  
**Organism:** *Staphylococcus aureus* RN4220  
**Experimental comparison:** Mutant (MT) vs. Wild type (WT)  
**Biological replicates:** 3 per experimental group  
**Workflow manager:** Nextflow  
**Statistical analysis:** DESeq2  
**Visualization:** Python
