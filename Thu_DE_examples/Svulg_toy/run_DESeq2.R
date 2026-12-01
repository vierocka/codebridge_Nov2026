#!/usr/bin/env Rscript
# DESeq2: Cu vs wt (wt = reference), design ~ condition (no batch term)
# DE cut-off: |log2FC| > 1 and padj (FDR, BH) < 0.05; heatmap of DE transcripts only
suppressPackageStartupMessages({ library(DESeq2); library(pheatmap); library(ggplot2); library(ggrepel) })

# Run from this folder:  cd Thu_DE_examples/Svulg_toy && Rscript run_DESeq2.R
base   <- "."
outdir <- file.path(base, "DESeq2_results")
dir.create(outdir, showWarnings = FALSE)

counts <- as.matrix(read.delim(file.path(base, "STAR_results/counts/SS_root_counts.txt"),
                               row.names = 1, check.names = FALSE))
coldata <- data.frame(condition = factor(sub("SS_root_(Cu|wt)_s[0-9]+", "\\1", colnames(counts)),
                                         levels = c("wt", "Cu")),
                      row.names = colnames(counts))
print(coldata)

dds <- DESeqDataSetFromMatrix(counts, coldata, design = ~ condition)
dds <- DESeq(dds)

res <- results(dds, contrast = c("condition", "Cu", "wt"), alpha = 0.05)
summary(res, alpha = 0.05)
res <- res[order(res$padj), ]

norm <- counts(dds, normalized = TRUE)
full <- data.frame(TranscriptID = rownames(res), as.data.frame(res),
                   round(norm[rownames(res), ], 2), check.names = FALSE)
write.table(full, file.path(outdir, "DESeq2_Cu_vs_wt_all.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

de <- full[!is.na(full$padj) & full$padj < 0.05 & abs(full$log2FoldChange) > 1, ]
write.table(de, file.path(outdir, "DESeq2_Cu_vs_wt_DE_padj0.05_LFC1.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cat("\n=== DE transcripts (Cu vs wt; |log2FC| > 1, padj < 0.05):", nrow(de), "===\n")
options(width = 200)
print(data.frame(de[, c("TranscriptID", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj")],
                 direction = ifelse(de$log2FoldChange > 0, "up in Cu", "down in Cu"),
                 row.names = NULL), digits = 4)

# Heatmap: DE transcripts only, rlog values (vst needs >1000 genes), row z-scores,
# hierarchical clustering with dendrograms on transcripts and samples
if (nrow(de) >= 2) {
  rld <- rlog(dds, blind = FALSE)
  mat <- assay(rld)[de$TranscriptID, ]
  ann <- data.frame(condition = coldata$condition, row.names = rownames(coldata))
  for (f in c("pdf", "png")) {
    pheatmap(mat, scale = "row", cluster_rows = TRUE, cluster_cols = TRUE,
             clustering_distance_rows = "euclidean", clustering_distance_cols = "euclidean",
             clustering_method = "complete", annotation_col = ann,
             annotation_colors = list(condition = c(wt = "#4C72B0", Cu = "#DD8452")),
             main = sprintf("DE transcripts Cu vs wt (|log2FC|>1, FDR<0.05), n=%d\nrlog, row z-score", nrow(de)),
             filename = file.path(outdir, paste0("heatmap_DE_Cu_vs_wt.", f)),
             width = 8, height = 6)
  }
}
# ---------- Volcano plot (all transcripts) ----------
vol <- full
vol$padj_plot <- ifelse(is.na(vol$padj), 1, vol$padj)
vol$status <- ifelse(vol$padj_plot < 0.05 & vol$log2FoldChange >  1, "up in Cu",
              ifelse(vol$padj_plot < 0.05 & vol$log2FoldChange < -1, "down in Cu", "not significant"))
p_vol <- ggplot(vol, aes(log2FoldChange, -log10(padj_plot), colour = status)) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "grey50") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey50") +
  geom_point(size = 3) +
  geom_text_repel(aes(label = TranscriptID), size = 3, show.legend = FALSE, max.overlaps = Inf) +
  scale_colour_manual(values = c("up in Cu" = "#C44E52", "down in Cu" = "#4C72B0", "not significant" = "grey60")) +
  labs(title = "Volcano plot: Cu vs wt", subtitle = "dashed lines: |log2FC| = 1, padj = 0.05",
       x = "log2 fold change (Cu / wt)", y = "-log10(padj)", colour = NULL) +
  theme_bw(base_size = 12)
ggsave(file.path(outdir, "volcano_Cu_vs_wt.pdf"), p_vol, width = 7, height = 6)
ggsave(file.path(outdir, "volcano_Cu_vs_wt.png"), p_vol, width = 7, height = 6, dpi = 300)

# ---------- PCA (all transcripts, rlog) ----------
rld_all <- rlog(dds, blind = FALSE)
pca <- plotPCA(rld_all, intgroup = "condition", ntop = nrow(rld_all), returnData = TRUE)
pv  <- round(100 * attr(pca, "percentVar"), 1)
p_pca <- ggplot(pca, aes(PC1, PC2, colour = condition)) +
  geom_point(size = 4) +
  geom_text_repel(aes(label = sub("SS_root_", "", name)), size = 3.5, show.legend = FALSE) +
  scale_colour_manual(values = c(wt = "#4C72B0", Cu = "#DD8452")) +
  labs(title = "PCA (rlog, all transcripts)", x = paste0("PC1: ", pv[1], "% variance"),
       y = paste0("PC2: ", pv[2], "% variance")) +
  theme_bw(base_size = 12)
ggsave(file.path(outdir, "PCA_rlog.pdf"), p_pca, width = 7, height = 5.5)
ggsave(file.path(outdir, "PCA_rlog.png"), p_pca, width = 7, height = 5.5, dpi = 300)

# ---------- Heatmap of condition means (DE transcripts) ----------
# Mean rlog (log2 scale) per condition; not row-scaled, because with 2 columns a row
# z-score is always +/-0.71 and hides the size of the difference.
if (nrow(de) >= 2) {
  m <- assay(rld_all)[de$TranscriptID, ]
  means <- cbind(wt = rowMeans(m[, coldata$condition == "wt"]),
                 Cu = rowMeans(m[, coldata$condition == "Cu"]))
  write.table(data.frame(TranscriptID = rownames(means), round(means, 3),
                         log2FC_DESeq2 = round(de$log2FoldChange, 3), padj = signif(de$padj, 3)),
              file.path(outdir, "DE_condition_means_rlog.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  row_ann <- data.frame(direction = ifelse(de$log2FoldChange > 0, "up in Cu", "down in Cu"),
                        row.names = de$TranscriptID)
  for (f in c("pdf", "png")) {
    pheatmap(means, scale = "none", cluster_rows = TRUE, cluster_cols = FALSE,
             display_numbers = TRUE, number_format = "%.1f", number_color = "black",
             color = colorRampPalette(c("#F7FBFF", "#FDD49E", "#D7301F"))(100),
             annotation_row = row_ann,
             annotation_colors = list(direction = c("up in Cu" = "#C44E52", "down in Cu" = "#4C72B0")),
             main = sprintf("DE transcripts: mean rlog per condition (n=%d)", nrow(de)),
             angle_col = 0, cellwidth = 70, cellheight = 28,
             filename = file.path(outdir, paste0("heatmap_DE_condition_means.", f)),
             width = 7, height = 5)
  }
}

# ---------- Sample clustering: distance heatmap + dendrogram (all transcripts, rlog) ----------
# Do replicates cluster by condition? Euclidean distance between samples, complete linkage.
sd <- dist(t(assay(rld_all)))
sdm <- as.matrix(sd); dimnames(sdm) <- list(sub("SS_root_", "", rownames(sdm)), sub("SS_root_", "", colnames(sdm)))
ann_s <- data.frame(condition = coldata$condition, row.names = sub("SS_root_", "", rownames(coldata)))
for (f in c("pdf", "png")) {
  pheatmap(sdm, clustering_distance_rows = sd, clustering_distance_cols = sd,
           clustering_method = "complete", annotation_col = ann_s, annotation_row = ann_s,
           annotation_colors = list(condition = c(wt = "#4C72B0", Cu = "#DD8452")),
           color = colorRampPalette(c("#08306B", "#6BAED6", "#F7FBFF"))(100),
           display_numbers = TRUE, number_format = "%.1f",
           main = "Sample-to-sample distances (rlog, all transcripts)",
           filename = file.path(outdir, paste0("sample_distance_heatmap.", f)), width = 7, height = 6)
}
hc <- hclust(sd, method = "complete")
hc$labels <- sub("SS_root_", "", hc$labels)
for (f in c("pdf", "png")) {
  if (f == "pdf") pdf(file.path(outdir, "sample_dendrogram.pdf"), width = 7, height = 5) else
                  png(file.path(outdir, "sample_dendrogram.png"), width = 7, height = 5, units = "in", res = 300)
  plot(hc, main = "Sample dendrogram (rlog, Euclidean, complete linkage)", xlab = "", sub = "",
       ylab = "Euclidean distance")
  dev.off()
}

writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
