# Svulg_toy – ROADMAP

| File / folder | What | Why |
|---|---|---|
| [`README.md`](README.md) | Step-by-step guide | Follow reads to DE genes |
| [`SS_fastq/`](SS_fastq/) | Paired-end reads, 6 samples | Raw input data |
| [`SileneVulgaris_SS_root_example.fa`](SileneVulgaris_SS_root_example.fa) | 13 reference transcripts | Mapping target, BLAST queries |
| [`SV_toy.SAF`](SV_toy.SAF) | Feature coordinates per transcript | Tells featureCounts what to count |
| [`run_STAR_featureCounts.sh`](run_STAR_featureCounts.sh) | Index, mapping, counting | Reads → count table |
| [`run_DESeq2.R`](run_DESeq2.R) | DESeq2 analysis and plots | Counts → DE genes, figures |
| [`STAR_results/index/`](STAR_results/index/) | STAR genome index | Needed for mapping |
| [`STAR_results/sam/`](STAR_results/sam/) | Alignments incl. unmapped reads | Inspect where reads map |
| [`STAR_results/logs/`](STAR_results/logs/) | STAR and featureCounts logs | Mapping rate QC |
| [`STAR_results/counts/SS_root_counts.txt`](STAR_results/counts/SS_root_counts.txt) | Transcript × sample count table | DESeq2 input |
| [`STAR_results/counts/featureCounts_raw.txt.summary`](STAR_results/counts/featureCounts_raw.txt.summary) | Assigned vs. unassigned reads | Counting QC |
| [`SS_sam/`](SS_sam/) | Older reference alignments (2019) | Compare with new mapping |
| [`DESeq2_results/DESeq2_Cu_vs_wt_all.tsv`](DESeq2_results/DESeq2_Cu_vs_wt_all.tsv) | DE statistics, all transcripts | Full result table |
| [`DESeq2_results/DESeq2_Cu_vs_wt_DE_padj0.05_LFC1.tsv`](DESeq2_results/DESeq2_Cu_vs_wt_DE_padj0.05_LFC1.tsv) | 7 DE transcripts | Final DE list |
| [`DESeq2_results/DE_condition_means_rlog.tsv`](DESeq2_results/DE_condition_means_rlog.tsv) | Mean rlog per condition | Size of differences |
| [`DESeq2_results/PCA_rlog.png`](DESeq2_results/PCA_rlog.png) | PCA of samples | Condition separation, outliers |
| [`DESeq2_results/sample_distance_heatmap.png`](DESeq2_results/sample_distance_heatmap.png) | Sample-to-sample distances | Replicate similarity |
| [`DESeq2_results/sample_dendrogram.png`](DESeq2_results/sample_dendrogram.png) | Hierarchical clustering of samples | Do replicates group together? |
| [`DESeq2_results/volcano_Cu_vs_wt.png`](DESeq2_results/volcano_Cu_vs_wt.png) | Fold change vs. significance | Spot strong, reliable changes |
| [`DESeq2_results/heatmap_DE_Cu_vs_wt.png`](DESeq2_results/heatmap_DE_Cu_vs_wt.png) | DE heatmap with dendrograms | Pattern of DE transcripts |
| [`DESeq2_results/heatmap_DE_condition_means.png`](DESeq2_results/heatmap_DE_condition_means.png) | Condition means heatmap | Compare Cu vs. wt directly |
| [`DESeq2_results/sessionInfo.txt`](DESeq2_results/sessionInfo.txt) | R and package versions | Reproducibility |
