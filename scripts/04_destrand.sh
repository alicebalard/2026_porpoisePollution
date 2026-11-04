#!/bin/bash -l
#$ -l h_rt=2:00:00
#$ -l mem=16G
#$ -l tmpfs=15G
#$ -N Destranding
#$ -wd /home/ucbt021/Scratch/workspace
#$ -t 1-27

REFGENDIR="/myriadfs/home/ucbt021/Scratch/porpoise_data/reference"
COVDIR="/myriadfs/home/ucbt021/Scratch/porpoise_data/methylseq_out_24G/bismark/methylation_calls/methylation_coverage"
OUTDIR="/myriadfs/home/ucbt021/Scratch/porpoise_data/destrandedCov"
IMG="/home/ucbt021/Scratch/.apptainer/pull/depot.galaxyproject.org-singularity-bismark-0.24.0--hdfd78af_0.img"

mkdir -p "$OUTDIR"
cd "$TMPDIR"

file=$(ls "$COVDIR"/*deduplicated.bismark.cov.gz | sed -n "${SGE_TASK_ID}p")
base=$(basename "$file")
prefix="${base%.cov.gz}.destranded"

echo "Task $SGE_TASK_ID: $file"

apptainer exec -B /myriadfs "$IMG" \
    coverage2cytosine \
    --genome_folder "$REFGENDIR" \
    --merge_CpG \
    --gzip \
    --dir "$TMPDIR" \
    -o "$prefix" \
    "$file" || { echo "coverage2cytosine failed for $file"; exit 1; }

cp "$TMPDIR"/"$prefix"* "$OUTDIR"/
echo "Copied outputs for $prefix to $OUTDIR"
ls -lh "$OUTDIR"/"$prefix"*
