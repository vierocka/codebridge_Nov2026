# Svulg_toy – from reads to DE genes in one small example

A tiny, subsampled dataset (*Silene vulgaris* roots, copper-treated vs. wild type) for learning the **whole path**:
reads → QC → mapping → counting → DE genes → visualisation → annotation (BLAST) → GO.
Everything runs on a laptop in about a minute.

Files at a glance: [`ROADMAP.md`](ROADMAP.md)

---

## 1. The dataset
| | |
|---|---|
| Organism / tissue | *Silene vulgaris* (bladder campion), roots |
| Conditions | `Cu` = copper-treated, `wt` = wild type (reference) |
| Replicates | 3 per condition (`s1`–`s3`) |
| Reads | paired-end FASTQ, 1,800–6,800 read pairs per sample ([`SS_fastq/`](SS_fastq/)) |
| Reference | 13 assembled transcripts (17,194 bp) ([`SileneVulgaris_SS_root_example.fa`](SileneVulgaris_SS_root_example.fa)) |
| Annotation | [`SV_toy.SAF`](SV_toy.SAF): one feature per transcript (full length) |

File names: `SS_root_Cu_s1_1.fq` = **SS** sample, **root** tissue, **Cu** condition, **s1** replicate, **_1/_2** read 1/read 2 of the pair.

> No organism-specific genome or GO annotation exists for *S. vulgaris*. This is common in non-model organisms: we work with a de novo transcriptome and annotate it by homology (step 6).

## 2. The pipeline

```
FASTQ ──FastQC──> QC report
  │   (trimming skipped here: reads are already clean)
  └──STAR──> SAM ──featureCounts──> count table ──DESeq2──> DE genes ──> plots
                                                              │
                                                              └──BLASTn (NCBI web)──> gene names ──> GO
```

### Step 1 – Quality control (FastQC)
```bash
mkdir -p fastqc && fastqc SS_fastq/*.fq -o fastqc
```
Check: per-base quality, adapter content, duplication, GC content. Trimming is skipped in this example; in real data, decide based on this report.

### Step 2 + 3 – Mapping (STAR) and counting (featureCounts)
```bash
bash run_STAR_featureCounts.sh            # STAR and featureCounts must be in PATH
# or: STAR=/path/to/STAR THREADS=4 bash run_STAR_featureCounts.sh
```
Key settings, and **why**:

| Setting | Why |
|---|---|
| `--genomeSAindexNbases 6`, `--genomeChrBinNbits 10` | The reference is tiny; STAR's defaults are for large genomes |
| `--alignIntronMax 1` | The reference is transcripts, so there are no introns: no spliced alignment |
| `--outSAMunmapped Within KeepPairs` | Keep unmapped reads in the SAM, so nothing is hidden |
| featureCounts `-p --countReadPairs` | Paired-end: count fragments, not single reads |
| `-Q 255`, no `-M` | Count only uniquely mapped reads |
| `-s 0` | Unstranded library (**always check your protocol!**) |

Mapping check: 72–89 % of reads map uniquely (`STAR_results/logs/*_Log.final.out`).

### Step 4 – Differential expression (DESeq2)
```bash
Rscript run_DESeq2.R                        # outputs in DESeq2_results/
```
Design `~ condition` (wt = reference). DE = FDR (BH) < 0.05 **and** |log2FC| > 1.
**Result: 7 of 13 transcripts are DE: 3 up and 4 down in Cu.**

### Step 5 – Visual outputs: what to look for
| Plot | Question it answers |
|---|---|
| `PCA_rlog.png` | Do samples separate by condition? Is any replicate an outlier? |
| `sample_distance_heatmap.png` | How similar is each pair of samples? (darker = more similar) |
| `sample_dendrogram.png` | Do replicates cluster together (hierarchical clustering)? |
| `volcano_Cu_vs_wt.png` | Effect size (x) vs. significance (y): which genes pass both? |
| `heatmap_DE_Cu_vs_wt.png` | DE transcripts per sample (row z-scores) + dendrograms |
| `heatmap_DE_condition_means.png` | Mean expression per condition (rlog), size of the difference |

> With only 13 transcripts, `vst()` does not work (it needs about 1,000 genes), so `rlog()` is used.
> Note that `Cu_s3` is weaker than `Cu_s1`/`s2` for several DE genes. Is this biology or a weaker treatment? Check it in the PCA and the dendrogram.

### Step 6 – Fast annotation: most homologous gene with NCBI BLASTn
1. Copy one DE transcript sequence from `SileneVulgaris_SS_root_example.fa` (e.g. `Contig3177`, strongly up in Cu).
2. Open <https://blast.ncbi.nlm.nih.gov/Blast.cgi> → **Nucleotide BLAST**.
3. Paste the sequence. Database: **core_nt** (or *RefSeq RNA*). Program: **megablast** (fast). For distant homologs, use **blastn** or **tblastx**.
4. Read the top hit: **E-value** (lower = better; < 1e-10 is convincing), **% identity**, **query coverage**, organism.
5. Prefer hits from close relatives (Caryophyllaceae, e.g. *Silene*, *Dianthus*, *Beta vulgaris*) or the model plant *Arabidopsis thaliana*.

### Step 7 – Gene ontology (GO)
A statistical GO enrichment (as in [`../gDros`](../gDros/README.md)) is **not meaningful with 13 transcripts**. Instead:
- Take the gene name of the best BLAST hit (ideally an *Arabidopsis* homolog).
- Look up its GO terms on [UniProt](https://www.uniprot.org/) or [TAIR](https://www.arabidopsis.org/).
- Ask: do the up-regulated genes make sense for copper stress (metal binding, oxidative stress, transport)?

In a real project: annotate the whole transcriptome (BLAST/eggNOG/InterProScan), transfer GO terms, then run a GO enrichment with **all expressed transcripts as the universe**.

## 3. Best practice in this example
- Name files systematically (sample_tissue_condition_replicate_mate).
- Keep unmapped reads and log files: they are your QC evidence.
- Know your library: paired-end? stranded? This decides the featureCounts settings.
- Count unique mappers only, unless you have a reason not to.
- Use VST/rlog for plots and raw counts for DESeq2.
- Save `sessionInfo()` (`DESeq2_results/sessionInfo.txt`).
