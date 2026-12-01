# Wednesday – understanding first

**From theory, discussion and group activities to real wet-lab observations.**
Mostly without notebooks or AI: pen, paper, whiteboard, discussion.
The instructor presents practical examples and best practice; Thursday turns them into hands-on analysis.

Links to all examples: [`ROADMAP.md`](ROADMAP.md)

| Block | Topic | Format |
|---|---|---|
| a | log2 and log10 scaling | Short recap + exercises on paper |
| b | How to read a PCA | Presentation + discussion |
| c | Experimental design, PCA and clustering patterns | **Group activity** |
| d | GitHub, Zenodo, Shiny, Snakemake | Presentation (live demo) |
| e | Froussios et al. 2019 benchmark | Worked examples |

---

## a) log2 and log10 scaling – why do we use them in RNA-seq?

**Recap.** A logarithm asks: *"how many times must I multiply the base to get x?"*

| x | log2(x) | log10(x) |
|---|---|---|
| 1 | 0 | 0 |
| 2 | 1 | 0.30 |
| 8 | 3 | 0.90 |
| 10 | 3.32 | 1 |
| 1,000 | 9.97 | 3 |
| 1,000,000 | 19.9 | 6 |

- log(a × b) = log(a) + log(b): multiplication becomes addition.
- log2(x) = log10(x) / log10(2) ≈ 3.32 × log10(x).
- log(0) is undefined, so we add a **pseudocount**: log2(count + 1).

**Why log in RNA-seq?**
1. **Huge range:** counts go from 0 to over 1,000,000. On a linear scale a few very highly expressed genes dominate every plot, PCA and distance.
2. **Biology is multiplicative:** "twice as much" matters, not "+100 reads". On the log2 scale, 2× up = **+1** and 2× down = **−1**: symmetric.
3. **log2 fold change (log2FC)** is easy to read: 1 = 2×, 2 = 4×, 3 = 8×, −1 = half.
4. **log10** is used for very wide ranges: p-values (−log10 p in volcano plots: 3 = p of 0.001), library sizes, read lengths.
5. The log makes the variance more similar across expression levels, but not equal: low counts stay noisy. That is why **VST** and **rlog** exist.

*Exercise:* a gene goes from 50 to 400 reads. What is the log2FC? (Answer: log2(400/50) = log2(8) = 3.)

---

## b) PCA – how to read it

- **Each dot = one sample.** Dots close together = similar overall expression.
- **PC1** = the direction with the most variation between samples; **PC2** = the next, independent direction. The **% variance** on each axis says how much of the total variation that axis shows.
- **Colour the same PCA several ways:** by condition, but also by batch, date, sex, RNA quality (RIN), library size and rRNA %. If PC1 follows the batch rather than the condition, you have a batch effect.
- **Check the axis scales.** A long PC1 and a short PC2 can look equal if the plot is square; compare the numbers.
- **Loadings** tell you which genes drive a PC. Are they biology, or just the most highly expressed genes? (See Thursday, [`gDros`](../Thu_DE_examples/gDros/README.md) example a.)
- Run PCA on transformed data (log/VST/rlog), usually on the 500 most variable genes.
- With 3 samples per group, a PCA can show only very little; do not over-interpret one dot.

---

## c) Group activity – experimental design, PCA and clustering patterns

**Format:** groups of 3–4 participants; each group works through **at least 4 examples**.
The instructor uses hand-drawn PCA plots, dendrograms and heatmaps and tells a **real story** for each, to support creativity and deepen understanding.

**Per example, the group answers:**
1. What was the experiment (design, groups, replicates)?
2. What do you see: separation, an outlier, clusters, a gradient?
3. Is it biology or technology? What else could explain it?
4. What would you do: remove, model, repeat or collect more metadata?
5. How should the experiment have been designed?

**Aims:**
- Spot **batch effects** (samples cluster by processing day, lane, kit or person, not by condition).
- Understand the **limits of small experiments** (n = 2–3: one odd sample changes everything; no power to detect batch).
- Learn **best practice of experimental design:**
  - Never confound batch with condition: spread each condition over all batches.
  - Randomise the processing order; balance groups (avoid 2 vs. 4).
  - Use biological replicates, at least 3 and preferably more than 4–6.
  - Record **all** metadata (dates, kits, RIN, operator, lane).
  - Plan the analysis before you sequence.

---

## d) Transparency, reproducibility and interactive results

| Tool | What it is for |
|---|---|
| **GitHub** | Version control for code and notes; others can see, reuse and cite what you did (like this repository). |
| **Zenodo** | Permanent archive with a **DOI** for a snapshot of code or data (GitHub releases can be archived automatically). |
| **Shiny** (R or Python) | Interactive web app: readers change cut-offs or filters and see the result. |
| **Snakemake** | Workflow manager: every step from FASTQ to counts is written down, rerunnable and resumable. |
| conda / containers | Same software versions on another computer or HPC, years later. |

Rule of thumb: **another person (or you, in a year) must be able to rerun everything from raw data to figures.**

---

## e) Froussios et al. 2019 – a benchmark dataset for false discoveries

Froussios K. *et al.* (2019) *Bioinformatics* 35(18):3372. [doi:10.1093/bioinformatics/btz089](https://doi.org/10.1093/bioinformatics/btz089). Data: ArrayExpress E-MTAB-5446.

**Experimental design:** 17 biological replicates of *Arabidopsis thaliana* Col-0, **one genotype and one growth condition**, grown in three separate experiments: ExpA (replicates 1–7), ExpB (8–14) and ExpC (15–17).
→ There is **no designed difference**. Any "DE gene" between replicates is a **false call**, which makes this a perfect test case.

What we investigate (examples in the course repository [Froussios2019_batch_effect_series](https://github.com/vierocka/Froussios2019_batch_effect_series)):
- **Batch effects:** do ExpA, ExpB and ExpC separate?
- **rRNA content:** replicates differ in rRNA % (up to 31 %). What does that do?
- **Compositional shifts:** a few dominant genes change the share of all others.
- **False DE calls:** normalisation choice changes how many false genes you get.
- **Splits:** within-group splits, imbalanced groups and hidden structure (bias) produce DE genes from nothing.
- *Touched briefly:* RNA **degradation** (RIN in the lab, TIN from the reads).

Step-by-step links: [`ROADMAP.md`](ROADMAP.md).
