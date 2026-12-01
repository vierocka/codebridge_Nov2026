# gDros – DESeq2 pipeline on *Drosophila yakuba* (male vs. female carcass)

**Goal:** learn the DESeq2 pipeline: counts → QC → PCA → differential expression (DE) → gene ontology enrichment (GO).
**Main question:** do our choices (normalisation, shrinkage, cut-offs) change the biological story?

Files at a glance: [`ROADMAP.md`](ROADMAP.md)

---

## 1. The dataset
| | |
|---|---|
| Species / tissue | *D. yakuba*, carcass, batch 6 |
| Samples | 2 females (`fem1` RefI, `fem2` RefII) vs. 4 males (`male1`–`male4`, strains NY66-2, NY56, NY73, NY85) |
| Input | [`Dyak_2FC_4MC_B6.csv`](Dyak_2FC_4MC_B6.csv): tab-separated despite `.csv`; rows 1–4 = sample annotation, row 5 = header, then counts (4,443 genes) |
| Annotation | [`annotation/fb.gaf.gz`](annotation/fb.gaf.gz): FlyBase GO annotation (gene symbols + GO terms) |

> **Look before you analyse.** The design is imbalanced (2 vs. 4), every sample is a different strain, and female libraries are about twice as large as male ones (≈ 20 M vs. 8–12 M reads). Normalisation has to handle this.

## 2. How to run
```bash
cd Thu_DE_examples/gDros
Rscript gDros_DESeq2_analysis.R        # ~3 min; all outputs go to results/
```
R packages: `data.table, edgeR, DESeq2, apeglm, ggplot2, ggrepel, topGO, patchwork`.
No downloads needed: all inputs are in this folder.

## 3. Guided questions

### a) Does normalisation change PCA and the "top 50 genes"?
AI tools disagree on the "right" normalisation: Gemini suggested only log2(CPM+1), ChatGPT size factors, Claude VST.
The script runs all three on the same genes:

```
log2(CPM+1)   -> PCA -> top 50 genes by |PC1 loading| -> GO
VST           -> PCA -> top 50 genes by |PC1 loading| -> GO
size factors  -> PCA -> top 50 genes by |PC1 loading| -> GO
```
Ask of each top-50 set: is it about **biology** (male vs. female), the **most transcribed genes**, or a few **extreme genes**?

| Method | PC1 | Median expression percentile of top 50 | Top 50 with FDR < 0.05 | Overlap with VST |
|---|---|---|---|---|
| log2(CPM+1) | 76 % | 53 | 49 | 41 |
| VST | 70 % | 59 | 47 | 50 |
| size factors (count scale, no log) | 95 % | **99** | 36 | 5 |

**Take-home message:** log2(CPM+1) and VST tell a similar story. Size-factor-normalised counts *without a log* are dominated by the most highly expressed genes, so PC1 tracks expression level rather than biology.
(Set `SF_LOG <- TRUE` in the script to see what a log does.)
Outputs: `PCA_normalisation_comparison.png`, `normalisation_comparison_summary.tsv`, `PC1_top50_genes_by_normalisation.tsv`, `GO_BP_PC1top50_by_normalisation.tsv`.

### b) What can we learn from replicate–replicate (R-R) plots?
`RR_plots.png` plots log2 CPM of one sample against another; points on the diagonal = identical expression.
- Female vs. female: r = 0.97; male vs. male: r = 0.96; female vs. male: r = 0.85.
- A **tight cloud** means good replicates. A **wide spread at low expression** is counting noise (Poisson). **Points far off the diagonal** in a same-group pair suggest outliers, contamination or a sample swap.

### c) What do the log2 CPM histograms tell us? Do we need filtering?
`log2CPM_histograms.png`: one histogram per sample; grey = genes removed by `filterByExpr`.
- A peak near the minimum value = genes with zero or almost zero counts. They add noise, not information.
- Filtering removes them **before** normalisation and testing; it also improves the multiple-testing correction (fewer tests).
- Compare the histogram shapes between samples: a shifted or flattened histogram points to a library problem.

### d) GO enrichment of DE gene sets: shrinkage and cut-offs
DESeq2 (`~ sex`, male vs. female; female = reference); FDR = Benjamini–Hochberg.
Six gene sets, each tested for GO Biological Process enrichment (topGO, Fisher test, `weight01`):

| Set | No shrinkage | apeglm shrinkage |
|---|---|---|
| FDR < 0.05 | 1,078 genes | 1,078 (identical: apeglm changes fold changes, not p-values) |
| FDR < 0.05 and \|log2FC\| > 1 | 714 | 602 |
| \|log2FC\| > 2 only (no FDR!) | 400 (median baseMean 117; 17.5 % not significant) | 240 (all significant) |

**Take-home message:** a fold-change cut-off without an FDR picks up noisy low-count genes with huge but unreliable fold changes. apeglm shrinks those towards zero. Shrinkage matters for **ranking and cut-offs**, not for p-values.
Outputs: `DE_sets_summary.tsv`, `GO_BP_DE_sets_shrinkage_cutoffs.tsv`.

### Bonus: what drives the top DE genes?
The strongest genes are yolk proteins (`Yp1`, `Yp2`, `Yp3`; higher in females): expected biology, and a good positive control.
The top-50 GO result (`GO_BP_top50_DE.tsv`) shows lipid catabolism and eggshell formation.

## 4. Best practice in this example
- Inspect the raw data first: design, library sizes, zeros.
- Filter low counts **before** testing.
- Use VST/rlog (or log-CPM) for **visualisation**, and raw counts + DESeq2 for **testing**.
- Report the FDR **and** the effect size; shrink fold changes (apeglm) before ranking.
- GO universe = genes actually tested, **not** the whole genome.
- Save `sessionInfo()` for reproducibility (`results/sessionInfo.txt`).
