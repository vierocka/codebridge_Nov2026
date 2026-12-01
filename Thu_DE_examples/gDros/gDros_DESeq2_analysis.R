#!/usr/bin/env Rscript
# Drosophila yakuba carcass RNA-seq, batch 6: male vs female.
# Input : Dyak_2FC_4MC_B6.csv (tab-separated despite .csv)
#         rows 1-4 = sample annotation (strain/region, species, tissue code, batch),
#         row 5 = header (geneID + sample names), then counts.
#         Tissue code: F = female, M = male, C = carcass; B6 = batch 6.
#         annotation/fb.gaf.gz  (FlyBase GO annotation, current.geneontology.org)
# Steps : 1 count matrix -> 2 log2 CPM histograms (filtering?) -> 3 R-R plots ->
#         4 DESeq2 (~ sex, M vs F), apeglm shrinkage, BH FDR -> top 50 DE genes ->
#         5 PCA (vst) -> 6 GO BP enrichment (topGO) of the top 50 DE genes ->
#         7 three normalisations (log2(CPM+1), VST, size factors) -> PCA ->
#           top 50 genes by |PC1 loading| -> GO BP  (notes a: does normalisation change the story?)
#         8 GO BP of six DE gene sets: without / with apeglm x
#           {FDR < 0.05; FDR < 0.05 & |log2FC| > 1; |log2FC| > 2 only}   (notes d)
# Usage : cd Thu_DE_examples/gDros && Rscript gDros_DESeq2_analysis.R

suppressPackageStartupMessages({
  library(data.table); library(edgeR); library(DESeq2); library(ggplot2)
  library(ggrepel); library(topGO); library(patchwork)
})
set.seed(1)
in_file <- "Dyak_2FC_4MC_B6.csv"
dir.create("results", showWarnings = FALSE)
out <- function(f) file.path("results", f)
col_sex <- c(F = "#2a6ebb", M = "#e08a2c")
th <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "grey92"),
        plot.subtitle = element_text(size = 8.5, colour = "grey35"))

# ---- 1. Parse annotation rows and counts -----------------------------------
hdr <- fread(in_file, nrows = 5, header = FALSE, sep = "\t")
cnt_dt <- fread(in_file, skip = 5, header = FALSE, sep = "\t")
samples <- unlist(hdr[5, -1])
meta <- data.frame(sample = samples, strain = unlist(hdr[1, -1]), species = unlist(hdr[2, -1]),
                   tissue_code = unlist(hdr[3, -1]), batch = unlist(hdr[4, -1]),
                   row.names = samples)
stopifnot(all(meta$tissue_code %in% c("FC", "MC")))
meta$sex    <- factor(substr(meta$tissue_code, 1, 1), levels = c("F", "M"))   # F = reference
meta$tissue <- ifelse(substr(meta$tissue_code, 2, 2) == "C", "carcass", NA)
print(meta)

cnt <- as.matrix(cnt_dt[, -1]); rownames(cnt) <- cnt_dt$V1; colnames(cnt) <- samples
stopifnot(!anyNA(cnt), all(cnt >= 0), all(cnt == round(cnt)), !anyDuplicated(rownames(cnt)))
storage.mode(cnt) <- "integer"
fwrite(data.table(geneID = rownames(cnt), cnt), out("count_matrix.tsv"), sep = "\t")
cat(sprintf("Count matrix: %d genes x %d samples; zero in all samples: %d\n",
            nrow(cnt), ncol(cnt), sum(rowSums(cnt) == 0)))
print(data.frame(lib_size_M = round(colSums(cnt) / 1e6, 2)))

# ---- 2. log2 CPM histograms per sample (edgeR) -----------------------------
dge  <- DGEList(cnt, group = meta$sex)
keep_e <- filterByExpr(dge)
lcpm_all <- cpm(dge, log = TRUE, prior.count = 2)
h <- rbindlist(lapply(samples, function(s) data.table(
  sample = sprintf("%s  (%s, %s)", s, meta[s, "strain"], meta[s, "sex"]),
  log2cpm = lcpm_all[, s],
  status = factor(ifelse(keep_e, "kept by filterByExpr", "removed (low count)"),
                  levels = c("removed (low count)", "kept by filterByExpr")))))
h[, sample := factor(sample, levels = unique(sample))]
p_h <- ggplot(h, aes(log2cpm, fill = status)) +
  geom_histogram(binwidth = 0.25, boundary = 0, colour = "white", linewidth = 0.1) +
  facet_wrap(~ sample, ncol = 2) +
  scale_fill_manual(values = c("removed (low count)" = "#b8bcc2", "kept by filterByExpr" = "#2a6ebb"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "log2 CPM (prior.count = 2)", y = "Number of genes",
       title = "D. yakuba carcass (B6): log2 CPM distribution per sample",
       subtitle = sprintf("All %s genes; filterByExpr keeps %s", format(nrow(cnt), big.mark = ","),
                          format(sum(keep_e), big.mark = ","))) +
  th + theme(legend.position = "top", legend.justification = "left",
             panel.grid.major.x = element_blank(), strip.text = element_text(face = "bold", hjust = 0))
ggsave(out("log2CPM_histograms.png"), p_h, width = 9, height = 8, dpi = 200, bg = "white")

# log2 CPM on filtered, TMM-normalised data (for R-R plots)
dgf  <- normLibSizes(dge[keep_e, , keep.lib.sizes = FALSE], method = "TMM")
lcpm <- cpm(dgf, log = TRUE, prior.count = 2)

# ---- 3. R-R plots ----------------------------------------------------------
fem <- samples[meta$sex == "F"]; mal <- samples[meta$sex == "M"]
pairs <- list(c(fem[1], fem[2]), c(mal[1], mal[2]), c(fem[1], mal[1]))
rr <- rbindlist(lapply(pairs, function(pp) {
  x <- lcpm[, pp[1]]; y <- lcpm[, pp[2]]
  data.table(panel = sprintf("%s (%s) vs %s (%s)\nr = %.3f, ρ = %.3f",
                             pp[2], meta[pp[2], "sex"], pp[1], meta[pp[1], "sex"],
                             cor(x, y), cor(x, y, method = "spearman")), x = x, y = y)
}))
rr[, panel := factor(panel, levels = unique(panel))]
lims <- range(c(rr$x, rr$y))
p_rr <- ggplot(rr, aes(x, y)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey55", linetype = "dashed", linewidth = 0.5) +
  geom_point(colour = "#2a6ebb", alpha = 0.3, size = 0.8, stroke = 0) +
  facet_wrap(~ panel, nrow = 1) + coord_equal(xlim = lims, ylim = lims) +
  labs(x = "log2 CPM, first sample in panel title (x)", y = "log2 CPM, second sample (y)",
       title = "D. yakuba carcass (B6): replicate vs replicate (R-R) plots",
       subtitle = sprintf("edgeR log2 CPM (TMM, prior.count = 2), %s genes passing filterByExpr; dashed = y = x",
                          format(nrow(lcpm), big.mark = ","))) +
  th + theme(panel.border = element_rect(colour = "grey80", fill = NA, linewidth = 0.4),
             strip.text = element_text(face = "bold", size = 9.5))
ggsave(out("RR_plots.png"), p_rr, width = 13, height = 5.2, dpi = 200, bg = "white")
cat("\nR-R correlations:\n"); for (lv in levels(rr$panel)) cat(" ", gsub("\n", "  ", lv), "\n")

# ---- 4. DESeq2: ~ sex, M vs F ----------------------------------------------
keep_d <- rowSums(cnt >= 10) >= min(table(meta$sex))
cat(sprintf("\nDESeq2 pre-filter (>= 10 counts in >= %d samples): %d of %d genes\n",
            min(table(meta$sex)), sum(keep_d), nrow(cnt)))
dds <- DESeqDataSetFromMatrix(cnt[keep_d, ], colData = meta, design = ~ sex)
dds <- DESeq(dds, quiet = TRUE)
cat("Size factors:\n"); print(round(sizeFactors(dds), 3))

res <- results(dds, contrast = c("sex", "M", "F"), alpha = 0.05, pAdjustMethod = "BH")
summary(res)
shr <- lfcShrink(dds, coef = "sex_M_vs_F", type = "apeglm", quiet = TRUE)

# Gene symbols from the FlyBase GAF
gaf <- fread(cmd = "zcat annotation/fb.gaf.gz | grep -v '^!'", sep = "\t", header = FALSE, quote = "")
sym <- unique(gaf[, .(geneID = V2, symbol = V3)])[!duplicated(geneID)]

tab <- data.table(geneID = rownames(res), baseMean = res$baseMean,
                  log2FC_M_vs_F = res$log2FoldChange, log2FC_shrunk = shr$log2FoldChange,
                  lfcSE = res$lfcSE, stat = res$stat, pvalue = res$pvalue, FDR = res$padj)
tab <- merge(tab, sym, by = "geneID", all.x = TRUE, sort = FALSE)
tab[, higher_in := fifelse(log2FC_shrunk > 0, "M", "F")]
tab[, rank := frank(-abs(stat), na.last = "keep", ties.method = "first")]
setorder(tab, rank, na.last = TRUE)
setcolorder(tab, c("rank", "geneID", "symbol"))
fwrite(tab, out("DESeq2_M_vs_F_all_genes.tsv"), sep = "\t")

top50 <- head(tab[!is.na(FDR) & FDR < 0.05], 50)
fwrite(top50, out("DESeq2_M_vs_F_top50.tsv"), sep = "\t")
cat(sprintf("\nFDR < 0.05: %d genes (%d higher in M, %d higher in F); |shrunk LFC| >= 1 among them: %d\n",
            sum(tab$FDR < 0.05, na.rm = TRUE),
            sum(tab$FDR < 0.05 & tab$log2FC_shrunk > 0, na.rm = TRUE),
            sum(tab$FDR < 0.05 & tab$log2FC_shrunk < 0, na.rm = TRUE),
            sum(tab$FDR < 0.05 & abs(tab$log2FC_shrunk) >= 1, na.rm = TRUE)))
cat("\nTop 50 DE genes (ranked by |Wald stat|, all FDR < 0.05):\n")
print(top50[, .(rank, geneID, symbol, baseMean = round(baseMean), log2FC_shrunk = round(log2FC_shrunk, 2),
                FDR = signif(FDR, 3), higher_in)], nrows = 60, class = FALSE)

# ---- 5. PCA (vst, blind) ---------------------------------------------------
vsd <- vst(dds, blind = TRUE, nsub = min(1000, sum(keep_d)))
pc_df <- plotPCA(vsd, intgroup = "sex", ntop = 500, returnData = TRUE)
pv <- round(100 * attr(pc_df, "percentVar"), 1)
pc_df$strain <- meta[rownames(pc_df), "strain"]
p_pca <- ggplot(pc_df, aes(PC1, PC2, colour = sex)) +
  geom_point(size = 3.5) +
  geom_text_repel(aes(label = sprintf("%s (%s)", name, strain)), size = 3.2, colour = "grey20",
                  box.padding = 0.5, seed = 1) +
  scale_colour_manual(values = col_sex, labels = c(F = "Female", M = "Male"), name = NULL) +
  labs(x = sprintf("PC1 (%.1f%% variance)", pv[1]), y = sprintf("PC2 (%.1f%% variance)", pv[2]),
       title = "D. yakuba carcass (B6): PCA of samples",
       subtitle = "DESeq2 vst (blind = TRUE), 500 most variable genes") +
  th + theme(legend.position = "top", legend.justification = "left")
ggsave(out("PCA.png"), p_pca, width = 7, height = 6, dpi = 200, bg = "white")
cat(sprintf("\nPCA: PC1 %.1f%%, PC2 %.1f%%\n", pv[1], pv[2]))

# ---- 6. GO BP enrichment of the top 50 DE genes ----------------------------
# GO helper (topGO, Fisher test, weight01 algorithm + classic with BH FDR).
# Universe = all genes tested by DESeq2 that carry a BP annotation.
g <- gaf[V9 == "P" & !grepl("NOT", V4), .(gene = V2, go = V5)] |> unique()
gene2GO <- split(g$go, g$gene)
universe <- intersect(tab[!is.na(FDR), geneID], names(gene2GO))
symmap <- setNames(sym$symbol, sym$geneID)
run_go <- function(genes, label) {
  gl <- factor(as.integer(universe %in% genes), levels = 0:1); names(gl) <- universe
  if (sum(gl == 1) < 2) { cat(sprintf("  [%s] < 2 annotated genes, GO skipped\n", label)); return(NULL) }
  tg <- suppressMessages(new("topGOdata", ontology = "BP", allGenes = gl,
                             annot = annFUN.gene2GO, gene2GO = gene2GO, nodeSize = 5))
  w  <- suppressMessages(runTest(tg, algorithm = "weight01", statistic = "fisher"))
  cl <- suppressMessages(runTest(tg, algorithm = "classic",  statistic = "fisher"))
  go <- as.data.table(GenTable(tg, weight01 = w, classic = cl, orderBy = "weight01",
                               topNodes = length(score(w)), numChar = 200))
  go[, weight01 := as.numeric(sub("<", "", weight01))]
  go[, classic := as.numeric(sub("<", "", classic))]
  go[, classic_FDR := p.adjust(score(cl)[GO.ID], "BH")]
  go[, fold := round(Significant / Expected, 2)]
  sig <- go[weight01 < 0.01, GO.ID]
  gt <- genesInTerm(tg, sig)
  go[weight01 < 0.01, DE_genes := vapply(GO.ID, function(t)
       paste(symmap[sort(intersect(gt[[t]], genes))], collapse = ","), "")]
  setnames(go, c("Annotated", "Significant", "Expected"), c("n_annotated", "n_in_set", "n_expected"))
  go[, set := label]
  cat(sprintf("  [%s] genes: %d, annotated: %d, GO BP terms weight01 p < 0.01: %d\n",
              label, length(genes), sum(gl == 1), length(sig)))
  go
}

de <- top50$geneID
cat(sprintf("\nGO universe: %d tested genes with BP annotation (of %d tested)\n",
            length(universe), sum(!is.na(tab$FDR))))
go <- run_go(de, "top50_DE")
fwrite(go, out("GO_BP_top50_DE.tsv"), sep = "\t")
print(go[weight01 < 0.01, .(GO.ID, Term, n_annotated, n_in_set, fold, weight01 = signif(weight01, 2),
                            classic_FDR = signif(classic_FDR, 2), DE_genes)], nrows = 50, class = FALSE)

# helper: top terms of a GO table as one short string (for the summary tables)
top_terms <- function(go, n = 5) if (is.null(go)) NA_character_ else
  paste(head(go[weight01 < 0.01, Term], n), collapse = " | ")

# ---- 7. Normalisation comparison: log2(CPM+1) vs VST vs size factors ------
# Same genes for all three (DESeq2 pre-filter), same PCA settings (500 most variable genes,
# centred, not scaled). Question: are the top 50 PC1 genes about biology (sex), about the most
# transcribed genes, or about a few extreme genes?
# Size factors: DESeq2-normalised counts are used WITHOUT a log, i.e. on the count scale
# (as some AI tools suggest). Set SF_LOG <- TRUE to use log2(normalised counts + 1) instead.
SF_LOG <- FALSE
cnt_f  <- cnt[keep_d, ]
norms <- list(
  "log2(CPM+1)"  = log2(t(t(cnt_f) / colSums(cnt)) * 1e6 + 1),          # library size = all genes
  "VST"          = assay(vsd),
  "size factors" = if (SF_LOG) log2(counts(dds, normalized = TRUE) + 1) else counts(dds, normalized = TRUE))
pca_norm <- lapply(names(norms), function(nm) {
  m  <- norms[[nm]]
  v  <- apply(m, 1, var)
  mt <- m[order(v, decreasing = TRUE)[1:min(500, nrow(m))], ]
  pc <- prcomp(t(mt), center = TRUE, scale. = FALSE)
  pv <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
  ld <- pc$rotation[, 1]
  top <- names(sort(abs(ld), decreasing = TRUE))[1:50]
  list(name = nm, pv = pv,
       scores = data.table(method = nm, sample = rownames(pc$x), PC1 = pc$x[, 1], PC2 = pc$x[, 2],
                           sex = meta[rownames(pc$x), "sex"]),
       top = data.table(method = nm, geneID = top, PC1_loading = ld[top]))
})
names(pca_norm) <- names(norms)

sc <- rbindlist(lapply(pca_norm, function(x) x$scores[, method := sprintf("%s\nPC1 %.1f%%, PC2 %.1f%%",
                                                         x$name, x$pv[1], x$pv[2])]))
sc[, method := factor(method, levels = unique(method))]
p_pn <- ggplot(sc, aes(PC1, PC2, colour = sex)) +
  geom_point(size = 3.2) +
  geom_text_repel(aes(label = sample), size = 2.8, colour = "grey30", seed = 1) +
  facet_wrap(~ method, scales = "free", nrow = 1) +
  scale_colour_manual(values = col_sex, labels = c(F = "Female", M = "Male"), name = NULL) +
  labs(title = "Same data, three normalisations: PCA of samples",
       subtitle = sprintf("%s genes (DESeq2 pre-filter); PCA on the 500 most variable genes per method; size factors %s",
                          format(nrow(cnt_f), big.mark = ","), if (SF_LOG) "log2(x+1)" else "on count scale (no log)")) +
  th + theme(legend.position = "top", legend.justification = "left",
             panel.border = element_rect(colour = "grey80", fill = NA, linewidth = 0.4),
             strip.text = element_text(face = "bold"))
ggsave(out("PCA_normalisation_comparison.png"), p_pn, width = 14, height = 5.2, dpi = 200, bg = "white")

# top 50 PC1 genes per method: expression level, DE status, overlap
bm_pct <- setNames(100 * rank(tab$baseMean) / nrow(tab), tab$geneID)   # 100 = most expressed
top_pc <- rbindlist(lapply(pca_norm, `[[`, "top"))
top_pc <- merge(top_pc, tab[, .(geneID, symbol, baseMean, baseMean_percentile = round(bm_pct[geneID], 1),
                                log2FC_shrunk, FDR)], by = "geneID", all.x = TRUE, sort = FALSE)
setorder(top_pc, method, -PC1_loading)
fwrite(top_pc, out("PC1_top50_genes_by_normalisation.tsv"), sep = "\t")

go_norm <- lapply(names(norms), function(nm) run_go(top_pc[method == nm, geneID], paste0("PC1top50_", nm)))
fwrite(rbindlist(go_norm, fill = TRUE), out("GO_BP_PC1top50_by_normalisation.tsv"), sep = "\t")

sets <- split(top_pc$geneID, top_pc$method)
norm_sum <- rbindlist(lapply(seq_along(norms), function(i) {
  nm <- names(norms)[i]; d <- top_pc[method == nm]
  data.table(method = nm, PC1_var_pct = pca_norm[[nm]]$pv[1], PC2_var_pct = pca_norm[[nm]]$pv[2],
             median_baseMean_percentile = median(d$baseMean_percentile),
             n_FDR005 = sum(d$FDR < 0.05, na.rm = TRUE),
             n_higher_in_M = sum(d$FDR < 0.05 & d$log2FC_shrunk > 0, na.rm = TRUE),
             overlap_logCPM = length(intersect(sets[[nm]], sets[["log2(CPM+1)"]])),
             overlap_VST    = length(intersect(sets[[nm]], sets[["VST"]])),
             overlap_SF     = length(intersect(sets[[nm]], sets[["size factors"]])),
             top_GO_terms = top_terms(go_norm[[i]]))
}))
fwrite(norm_sum, out("normalisation_comparison_summary.tsv"), sep = "\t")
cat("\nNormalisation comparison (top 50 genes by |PC1 loading|):\n")
print(norm_sum[, -"top_GO_terms"], class = FALSE)

# ---- 8. GO BP of six DE gene sets: without / with apeglm shrinkage --------
# Note: '|log2FC| > 2 only' deliberately ignores the FDR. Without shrinkage it picks up many
# noisy low-count genes with huge but unreliable fold changes; apeglm shrinks those towards 0.
lfc_sets <- list(
  "noShrink_FDR0.05"         = tab[!is.na(FDR) & FDR < 0.05, geneID],
  "noShrink_FDR0.05_LFC1"    = tab[!is.na(FDR) & FDR < 0.05 & abs(log2FC_M_vs_F) > 1, geneID],
  "noShrink_LFC2_only"       = tab[!is.na(log2FC_M_vs_F) & abs(log2FC_M_vs_F) > 2, geneID],
  "apeglm_FDR0.05"           = tab[!is.na(FDR) & FDR < 0.05, geneID],
  "apeglm_FDR0.05_LFC1"      = tab[!is.na(FDR) & FDR < 0.05 & abs(log2FC_shrunk) > 1, geneID],
  "apeglm_LFC2_only"         = tab[!is.na(log2FC_shrunk) & abs(log2FC_shrunk) > 2, geneID])
cat("\nGO BP of DE gene sets:\n")
go_de <- lapply(names(lfc_sets), function(nm) run_go(lfc_sets[[nm]], nm))
fwrite(rbindlist(go_de, fill = TRUE), out("GO_BP_DE_sets_shrinkage_cutoffs.tsv"), sep = "\t")
de_sum <- rbindlist(lapply(seq_along(lfc_sets), function(i) {
  gs <- lfc_sets[[i]]; d <- tab[geneID %in% gs]
  data.table(set = names(lfc_sets)[i], n_genes = length(gs),
             median_baseMean = round(median(d$baseMean)),
             pct_FDR005 = round(100 * mean(d$FDR < 0.05, na.rm = TRUE), 1),
             n_GO_terms_p001 = if (is.null(go_de[[i]])) 0L else sum(go_de[[i]]$weight01 < 0.01),
             top_GO_terms = top_terms(go_de[[i]]))
}))
fwrite(de_sum, out("DE_sets_summary.tsv"), sep = "\t")
print(de_sum[, -"top_GO_terms"], class = FALSE)
cat("(apeglm only changes fold changes, not p-values: the two 'FDR0.05' sets are identical by design)\n")

writeLines(capture.output(sessionInfo()), out("sessionInfo.txt"))
cat("\nAll outputs in ./results/\n")
