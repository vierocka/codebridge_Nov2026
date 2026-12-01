# gDros – ROADMAP

| File | What | Why |
|---|---|---|
| [`README.md`](README.md) | Guide, questions, take-home messages | Follow the example step by step |
| [`Dyak_2FC_4MC_B6.csv`](Dyak_2FC_4MC_B6.csv) | Raw counts, 2 F + 4 M | Input for the whole pipeline |
| [`annotation/fb.gaf.gz`](annotation/fb.gaf.gz) | FlyBase GO annotation file | Gene symbols and GO terms |
| [`gDros_DESeq2_analysis.R`](gDros_DESeq2_analysis.R) | Full pipeline in R | Reproduce every result below |
| [`results/count_matrix.tsv`](results/count_matrix.tsv) | Clean gene × sample count matrix | Checked, tidy input |
| [`results/log2CPM_histograms.png`](results/log2CPM_histograms.png) | log2 CPM distribution per sample | Decide on low-count filtering |
| [`results/RR_plots.png`](results/RR_plots.png) | Replicate vs. replicate scatter plots | Judge replicate quality, outliers |
| [`results/PCA.png`](results/PCA.png) | PCA of samples (VST) | See main structure: sex? |
| [`results/PCA_normalisation_comparison.png`](results/PCA_normalisation_comparison.png) | PCA under three normalisations | Does normalisation change the picture? |
| [`results/normalisation_comparison_summary.tsv`](results/normalisation_comparison_summary.tsv) | PC1 genes: expression, DE, overlap | Biology or expression level? |
| [`results/PC1_top50_genes_by_normalisation.tsv`](results/PC1_top50_genes_by_normalisation.tsv) | Top 50 PC1 genes per method | Inspect genes behind PC1 |
| [`results/GO_BP_PC1top50_by_normalisation.tsv`](results/GO_BP_PC1top50_by_normalisation.tsv) | GO of PC1 gene sets | Compare biological interpretation |
| [`results/DESeq2_M_vs_F_all_genes.tsv`](results/DESeq2_M_vs_F_all_genes.tsv) | DESeq2 results, all genes | Full DE table, ranked |
| [`results/DESeq2_M_vs_F_top50.tsv`](results/DESeq2_M_vs_F_top50.tsv) | Top 50 DE genes | Quick look at strongest genes |
| [`results/GO_BP_top50_DE.tsv`](results/GO_BP_top50_DE.tsv) | GO of top 50 DE | Biological meaning of DE |
| [`results/DE_sets_summary.tsv`](results/DE_sets_summary.tsv) | Six DE sets compared | Effect of shrinkage and cut-offs |
| [`results/GO_BP_DE_sets_shrinkage_cutoffs.tsv`](results/GO_BP_DE_sets_shrinkage_cutoffs.tsv) | GO of six DE sets | Does GO story change? |
| [`results/sessionInfo.txt`](results/sessionInfo.txt) | R and package versions | Reproducibility |
