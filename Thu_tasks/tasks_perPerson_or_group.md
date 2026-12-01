# Thursday tasks – individual and group projects

> **Use AI, but understand the biology of the system, the technical biases, and the methods you choose.**
> **Output:** a short presentation or poster at the end of the day.

---

## L.K. – Mapping tools, reference-dependent differences and the DESeq2 pipeline
**Input:** HCT116 samples ([`HCT116/`](HCT116/))
**Tools:** AI, scripts, SRA Toolkit, kallisto, STAR, featureCounts (Rsubread), DESeq2

HCT116: 2 conditions (wild type vs. knockout) × 2 technical replicates.
- Find the SRA studies from the SRR numbers (NCBI) and learn how the samples differ.
- Reads of each sample were mapped to MANE v1.5 and to the whole human genome GRCh38.p14.
- Each run folder contains counts, summary information and a mapping log.
- Check replicate–replicate (R-R) plots.
- Check the count distributions.
- Per condition, compare the MANE and GRCh38.p14 results.
- Per condition, compare kallisto with STAR + featureCounts.
- Apply three different normalisations and investigate their impact.
- Estimate the number of DE genes between conditions.

## J.S. – Impact of filtering in a single-cell RNA-seq pipeline
**Input:** skin scRNA-seq, Jupyter notebook with Scanpy ([`Hsap_skin_scRNA_test/`](Hsap_skin_scRNA_test/))
**Tools:** SRA Toolkit, AI, scripts

Skin scRNA-seq sample:
- Find the study details (NCBI GEO) from the sample ID (GSM3892582).
- Check the impact of each filtering step; vary the cut-offs.
- Identify the most variable genes.
- Compare the cell-type composition with values reported in classical histological studies.
- Discuss why skin histology and scRNA-seq results differ.

## K.L.M. and J.V. – Batch effects in proteomics
**Input:** datasets accompanying the proBatch package (R) ([`Hsap_proteomics/`](Hsap_proteomics/))
**Tools:** AI, scripts, Shiny

proBatch data:
- Learn the experimental design and its structure.
- Is filtering needed? Check zeros and missing values.
- Apply standard transformations; investigate their impact and differences.
- Is the batch effect visible in basic diagnostic plots?
- Apply different batch-correction methods. Which performs best, and why?
- Run DE analysis. Do the results correlate with diet or sex?

## E. – Population structure of classical HLA class I alleles
**Input:** <https://www.allelefrequencies.net/>
**Tools:** AI, scripts
- Download HLA-A/-B/-C allele frequencies per population.
- If needed, normalise them (z-scores?).
- Run PCA and try to distinguish populations.
- Correlate with autoimmune diseases.

---

## *Yarrowia lipolytica* team (SB): does it matter which reference is used?
**Input:** three *Y. lipolytica* references, the *S. cerevisiae* reference ([`Scer/ref/`](Scer/ref/)), SRA study PRJNA1035025, ONT run SRR32918129 ([`Scer/ONT/`](Scer/ONT/))
**Tools:** `wget`, SRA Toolkit, FastQC, fastqp, cutadapt, Trimmomatic, wgsim, STAR, minimap2, featureCounts, samtools, bcftools, vcftools, DESeq2

**Shared workflow (whole team)**
1. Download three *Y. lipolytica* references (try `wget` in the terminal):
   - ATCC: <https://genomes.atcc.org/genomes?text=Yarrowia+lipolytica>
   - NCBI: <https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_001761485.1/>
   - ENA: <https://www.ebi.ac.uk/ena/browser/view/GCA_003367965.1>
   - Ensembl: <https://www.ensembl.org/genome-selector/search?species_taxonomy_id=4952>
2. Compare the reference metadata (number of chromosomes/contigs, genome size, GC %, number of genes). How do ONT-based and Illumina-only assemblies differ?
3. Download SRA study PRJNA1035025 with the SRA Toolkit (see [`SRAtools_download_instructions.txt`](../Thu_DE_examples/SRAtools_download_instructions.txt)).
4. Check read quality (fastqp, FastQC).
5. Filter reads (cutadapt, Trimmomatic). To keep computation light, subsample the first 10,000 reads.
6. Map the filtered 10,000 reads to all three references (STAR, minimap2).
7. Count mapped reads per transcript with featureCounts. **Check the sequencing protocol first:** paired-end? stranded? multimappers?
8. Compare the results: find overlaps and identify divergent loci. Check the evolutionary distance between *S. cerevisiae* and *Y. lipolytica*: would a contaminant this distant disrupt mapping, or would it only lower the proportion of usable *Y. lipolytica* reads per run?

**Individual focus (simulated reads, wgsim)**
- **N.M.:** impact of intragenomic homology and reference quality on mapping. Do paralogs, homologs and pseudogenes change mapping efficiency?
- **K.:** impact of contamination on mapping and DE gene counts. Do evolutionarily distant contaminants affect ONT processing and the mapping pipeline?
- **R.H.:** impact of evolution (mismatch-focused view) on mapping (`wgsim -r`). Can the reference of an evolved strain be improved?
- **E.:** impact of sequencing errors on mapping (`wgsim -e`).
