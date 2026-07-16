#!/bin/bash
#$ -S /bin/bash
#$ -N wgbs_batch
#$ -l h_rt=48:0:0
#$ -l mem=6G
#$ -pe smp 8
#$ -l tmpfs=150G
#$ -wd /home/ucbt021/Scratch/2026_porpoisePollution/logs
#$ -j y

## To launch on each batch downloaded with previous script with:
## qsub 03_process_batch.sh /home/ucbt021/Scratch/2026_porpoisePollution/scripts/sample_lists/batch_00

set -euo pipefail

source ~/Scratch/miniforge3/etc/profile.d/conda.sh
conda activate /myriadfs/home/ucbt021/Scratch/conda_envs/wgbs

TRIMMED_ROOT=/acfs/users/ucbt021/porpoise_data/trimmed/Trimmed
GENOME_DIR=/acfs/users/ucbt021/porpoise_data/reference/bismark_genome

## ACFS is read only, we write to Scratch, then transfer manually to ACFS after
## in /acfs/users/ucbt021/porpoise_data/methylation_calls
RESULTS_ROOT=/myriadfs/home/ucbt021/Scratch/porpoise_data/methylation_calls

SAMPLE_LIST=${1:?Usage: qsub 03_process_batch.sh <sample_list_file>}

mkdir -p "$RESULTS_ROOT"

while read -r SAMPLE_DIR; do
    [ -z "$SAMPLE_DIR" ] && continue
    SAMPLE=${SAMPLE_DIR#Sample_}        # e.g. "1-SW200020"
    SRC="${TRIMMED_ROOT}/${SAMPLE_DIR}"
    WORK="${TMPDIR}/${SAMPLE}"
    mkdir -p "$WORK/lanes" "$WORK/dedup" "$WORK/methylation"

    echo "=== Processing $SAMPLE ==="

    # Align each lane separately. Read input straight from ACFS (sequential
    # read, fine on shared storage); write output to local $TMPDIR (heavy
    # random I/O, belongs on fast local disk).
    for R1 in "${SRC}"/*_R1.fastq.gz; do
        R2=${R1/_R1.fastq.gz/_R2.fastq.gz}
        echo "  aligning $(basename "$R1")"
        bismark --genome "$GENOME_DIR" --bam \
		-1 "$R1" -2 "$R2" \
		-o "$WORK/lanes" --temp_dir "$WORK/lanes/tmp" \
		--multicore 1
    done

    # Merge the 4 lane BAMs into one per-sample BAM before deduplication
    samtools merge -@ "${NSLOTS:-1}" "$WORK/merged.bam" "$WORK/lanes/"*_bismark_bt2_pe.bam

    # Deduplicate on the merged, per-sample BAM (not per-lane)
    deduplicate_bismark --bam --output_dir "$WORK/dedup" "$WORK/merged.bam"

    # Methylation extraction - unfiltered per-CpG coverage, filter later downstream
    bismark_methylation_extractor --paired-end --comprehensive --gzip \
        --cytosine_report --CX \
        --genome_folder "$GENOME_DIR" \
        --output "$WORK/methylation" \
        "$WORK/dedup/"*.deduplicated.bam

    # Copy only the small, permanent outputs back to Scratch
    RESDIR="${RESULTS_ROOT}/${SAMPLE}"
    mkdir -p "$RESDIR"
    cp "$WORK/lanes/"*_PE_report.txt "$RESDIR/" 2>/dev/null || true
    cp "$WORK/dedup/"*.deduplication_report.txt "$RESDIR/"
    cp "$WORK/methylation/"*CX_report.txt.gz "$RESDIR/"
    cp "$WORK/methylation/"*splitting_report.txt "$RESDIR/"
    cp "$WORK/methylation/"*M-bias.txt "$RESDIR/"

    # Free Scratch space now that this sample is safely processed
    rm -rf "$SRC"
    rm -rf "$WORK"   # clear per-sample TMPDIR work before the next sample

    echo "=== Done $SAMPLE - trimmed FASTQ deleted, results in $RESDIR ==="

done < "$SAMPLE_LIST"

echo "To do manually: move results from ${RESULTS_ROOT} into /acfs/users/ucbt021/porpoise_data/methylation_calls outside the job run, because ACFS is read only"
