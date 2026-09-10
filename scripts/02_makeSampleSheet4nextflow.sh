#!/bin/bash
# Auto-generate the nf-core/methylseq samplesheet from rtable.tsv sample names
# and the raw FASTQ directory tree. One row per lane per sample — the pipeline
# concatenates rows sharing the same `sample` value automatically.
#
# Usage: ./02_makeSampleSheet4nextflow.sh

set -euo pipefail

RTABLE="/myriadfs/home/ucbt021/Scratch/porpoise_data/rawFastq/rtable.tsv"
RAWDIR="/myriadfs/home/ucbt021/Scratch/porpoise_data/rawFastq/Raw"
OUT="/home/ucbt021/Scratch/2026_porpoisePollution/samplesheet.csv"

echo "sample,fastq_1,fastq_2" > "$OUT"

tail -n +2 "$RTABLE" | cut -f5 | while read -r SAMPLE; do
    [ -z "$SAMPLE" ] && continue
    SAMPLE_DIR="$RAWDIR/Sample_${SAMPLE}"

    if [ ! -d "$SAMPLE_DIR" ]; then
        echo "WARNING: no directory for sample $SAMPLE ($SAMPLE_DIR), skipping" >&2
        continue
    fi

    for R1 in "$SAMPLE_DIR"/*_R1.fastq.gz; do
        [ -e "$R1" ] || continue
        R2="${R1/_R1.fastq.gz/_R2.fastq.gz}"

        if [ ! -f "$R2" ]; then
            echo "WARNING: $R1 has no matching R2 yet, skipping (likely still downloading)" >&2
            continue
        fi

        echo "${SAMPLE},${R1},${R2}" >> "$OUT"
    done
done

echo "Wrote $(($(wc -l < "$OUT") - 1)) fastq rows to $OUT"
