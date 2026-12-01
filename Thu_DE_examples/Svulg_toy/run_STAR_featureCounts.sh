#!/usr/bin/env bash
# STAR index + paired-end alignment (SAM, unmapped reads kept) + featureCounts (uniquely mapped only)
# Silene vulgaris toy data: SS = sample, root = tissue, Cu/wt = condition, s1-s3 = replicates, _1/_2 = mates
set -euo pipefail

# Paths are relative to this script's folder; STAR and featureCounts are taken from PATH.
# Override if needed, e.g.:  STAR=/path/to/STAR THREADS=4 bash run_STAR_featureCounts.sh
STAR=${STAR:-STAR}
BASE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
FASTA=$BASE/SileneVulgaris_SS_root_example.fa
SAF_IN=$BASE/SV_toy.SAF
FQ=$BASE/SS_fastq
OUT=$BASE/STAR_results
THREADS=${THREADS:-8}

mkdir -p "$OUT"/{index,sam,logs,counts}

# ---------- 1. Genome index ----------
# Reference is tiny (13 transcripts, 17,194 bp), so the index parameters must be scaled down:
#   genomeSAindexNbases = min(14, log2(GenomeLength)/2 - 1)          -> 6
#   genomeChrBinNbits   = min(18, log2(max(GenomeLength/Nrefs, readLen))) -> 10
"$STAR" --runMode genomeGenerate \
        --runThreadN $THREADS \
        --genomeDir "$OUT/index" \
        --genomeFastaFiles "$FASTA" \
        --genomeSAindexNbases 6 \
        --genomeChrBinNbits 10 \
        --outFileNamePrefix "$OUT/logs/index_"

# ---------- 2. Alignment ----------
# Reference = transcript sequences, so no introns: --alignIntronMax 1 disables spliced alignment.
# --outSAMunmapped Within KeepPairs : unmapped reads (and unmapped mates) are written into the SAM.
for R1 in "$FQ"/SS_root_*_1.fq; do
    S=$(basename "$R1" _1.fq)
    R2="$FQ/${S}_2.fq"
    echo ">>> aligning $S"
    "$STAR" --runThreadN $THREADS \
            --genomeDir "$OUT/index" \
            --readFilesIn "$R1" "$R2" \
            --alignIntronMax 1 \
            --outSAMtype SAM \
            --outSAMunmapped Within KeepPairs \
            --outSAMattributes Standard \
            --outFileNamePrefix "$OUT/sam/${S}_"
    mv "$OUT/sam/${S}_Aligned.out.sam" "$OUT/sam/${S}.sam"
    mv "$OUT/sam/${S}_Log.final.out"   "$OUT/logs/${S}_Log.final.out"
    mv "$OUT/sam/${S}_Log.out"         "$OUT/logs/${S}_Log.out"
    rm -f "$OUT/sam/${S}_Log.progress.out" "$OUT/sam/${S}_SJ.out.tab"
    rm -rf "$OUT/sam/${S}__STARtmp"
done

# ---------- 3. featureCounts (uniquely mapped reads only) ----------
# The SAF header is space-delimited; write a clean tab-delimited copy.
printf "GeneID\tChr\tStart\tEnd\tStrand\n" > "$OUT/counts/SV_toy.tab.SAF"
tail -n +2 "$SAF_IN" >> "$OUT/counts/SV_toy.tab.SAF"

# Multi-mapping reads are excluded because -M is NOT given; -Q 255 additionally keeps only
# STAR's unique-mapper MAPQ (255). -p --countReadPairs counts read pairs (fragments). -s 0 = unstranded.
featureCounts -F SAF -a "$OUT/counts/SV_toy.tab.SAF" \
              -p --countReadPairs -Q 255 -s 0 -T $THREADS \
              -o "$OUT/counts/featureCounts_raw.txt" \
              "$OUT"/sam/SS_root_{Cu,wt}_s{1,2,3}.sam \
              > "$OUT/logs/featureCounts.log" 2>&1

# ---------- 4. One count table: transcript ID + count columns ----------
tail -n +2 "$OUT/counts/featureCounts_raw.txt" \
  | cut -f1,7- \
  | awk 'BEGIN{OFS="\t"} NR==1{for(i=2;i<=NF;i++){n=split($i,a,"/"); sub(/\.sam$/,"",a[n]); $i=a[n]}} {print}' \
  > "$OUT/counts/SS_root_counts.txt"

echo "Done. Count table: $OUT/counts/SS_root_counts.txt"
