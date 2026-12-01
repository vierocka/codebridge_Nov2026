# From reads to biology: RNA-seq data processing, QC and filtering

Teaching material for the bioinformatics and data-processing course at [CodeBridge College](https://codebridgecollege.com/), **25–26 November 2026**.

## Aim of the course
Learn data processing **from FASTQ to biology**: quality control → filtering → mapping → counting → differential expression (DE) → gene ontology (GO). Above all, **understand the methods**:
- spot **batch effects**;
- understand the impact of **filtering**, **normalisation** and the **reference** (background) you choose.

We start with general patterns in **bulk RNA-seq**, add complexity (**confounding effects**, **poor data quality**), and then move to **proteomics** and **single-cell RNA-seq**.
The course covers the basics only, with no advanced techniques.

## Course structure
| Day | Focus | Format | Notebooks / AI |
|---|---|---|---|
| **Wednesday** | Understanding: logs, PCA, experimental design, batch effects, reproducibility | Games, group activities, instructor's practical examples and best practice | Mostly **without** |
| **Thursday** | Doing: 2 presented example projects, then independent tasks | Walk-through + individual/group work, **presentations at the end** | **With** |

**Where to start:** Wednesday → [`Wed/README.md`](Wed/README.md) · Thursday examples → [`gDros`](Thu_DE_examples/gDros/README.md), [`Svulg_toy`](Thu_DE_examples/Svulg_toy/README.md) · Thursday tasks → [`tasks_perPerson_or_group.md`](Thu_tasks/tasks_perPerson_or_group.md)

---

## ROADMAP
| Link | Description | Purpose |
|---|---|---|
| **[`Wed/`](Wed/README.md)** | **Day 1: theory and group work** | **Understand before computing** |
| [`Wed/ROADMAP.md`](Wed/ROADMAP.md) | Links to Froussios examples | Batch effects, false DE |
| **[`Thu_DE_examples/`](Thu_DE_examples/)** | **Day 2: two presented projects** | **Learn full pipelines by example** |
| [`SRAtools_download_instructions.txt`](Thu_DE_examples/SRAtools_download_instructions.txt) | Download runs, samples, projects | Get FASTQ from SRA |
| [`gDros/`](Thu_DE_examples/gDros/README.md) | *D. yakuba* male vs. female | DESeq2, normalisation, GO choices |
| [`Svulg_toy/`](Thu_DE_examples/Svulg_toy/README.md) | Tiny *Silene* copper dataset | Reads to DE genes |
| **[`Thu_tasks/`](Thu_tasks/)** | **Day 2: independent projects** | **Apply, explore, present results** |
| [`tasks_perPerson_or_group.md`](Thu_tasks/tasks_perPerson_or_group.md) | Task list per person/group | What each team investigates |
| [`HCT116/`](Thu_tasks/HCT116/) | Human cell line, WT vs. KO | Mapping tools, reference effects |
| [`Hsap_skin_scRNA_test/`](Thu_tasks/Hsap_skin_scRNA_test/) | Skin scRNA-seq, Scanpy notebook | Impact of cell filtering |
| [`Hsap_proteomics/`](Thu_tasks/Hsap_proteomics/) | proBatch mouse proteomics data | Batch correction in proteomics |
| [`what_to_check.csv`](Thu_tasks/Hsap_proteomics/what_to_check.csv) | RNA-seq vs. proteomics checklist | Compare data properties |
| [`Scer/ref/`](Thu_tasks/Scer/ref/) | *S. cerevisiae* genome + GTF | Reference, contamination tests |
| [`Scer/ONT/`](Thu_tasks/Scer/ONT/) | ONT run SRR32918129 (download) | Long-read QC and mapping |
| [`.gitignore`](.gitignore) | Excluded large files | Keep repository small |

---

## Data to download (not stored in this repository)
GitHub does not store large files. Download or regenerate these before the tasks:

| What | Size | Where it goes | How |
|---|---|---|---|
| ONT reads SRR32918129 | 4.5 GB (2.2 GB gzipped) | `Thu_tasks/Scer/ONT/reads/` | [SRA guide](Thu_DE_examples/SRAtools_download_instructions.txt), section 1 (or the first 10,000 reads, section 2) |
| SRA project PRJNA1035025 (*Y. lipolytica*) | depends on runs | your task folder | [SRA guide](Thu_DE_examples/SRAtools_download_instructions.txt), section 3 |
| Three *Y. lipolytica* references | ~20 MB each | your task folder | links in [`tasks_perPerson_or_group.md`](Thu_tasks/tasks_perPerson_or_group.md) (`wget`) |
| HLA-A/-B/-C allele frequencies | small | your task folder | <https://www.allelefrequencies.net/> |
| Python environment for the scRNA notebook | ~1 GB | `Thu_tasks/Hsap_skin_scRNA_test/.venv` | commands in [`notes.txt`](Thu_tasks/Hsap_skin_scRNA_test/notes.txt) (`pip install scanpy ...`) |
| proBatch R package | small | R library | `BiocManager::install("proBatch")` (the data tables are already included) |

**Already included:** count tables (gDros, HCT116 quantifications), the Svulg toy FASTQ files, the *S. cerevisiae* R64-1-1 reference (Ensembl release 113), the scRNA `.h5` file (GSM3892582) and the proteomics tables.

## Software
`sra-tools`, `FastQC`, `STAR`, `featureCounts` (Subread), `kallisto`, `minimap2`, `samtools`, `R` with `DESeq2, edgeR, apeglm, topGO, pheatmap, ggplot2`, and Python with `scanpy`.
Suggested installation: `conda install -c bioconda -c conda-forge <tool>`.
