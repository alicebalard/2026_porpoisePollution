#!/bin/bash
#$ -S /bin/bash
#$ -N bismark_genome_prep
#$ -l h_rt=6:0:0
#$ -l mem=8G
#$ -pe smp 4
#$ -l tmpfs=20G
#$ -wd /home/ucbt021/Scratch/2026_porpoisePollution/logs
#$ -j y

set -euo pipefail

conda activate /myriadfs/home/ucbt021/Scratch/conda_envs/wgbs # try mamba if doesn't work
module load bowtie2/2.2.5

REFDIR=/acfs/users/ucbt021/porpoise_data/reference
GENOME_FA_GZ=${REFDIR}/GCF_963924675.1_mPhoPho1.1_genomic.fna.gz

# Do the I/O-heavy indexing work on fast local disk, not on ACFS/Scratch
WORKDIR=${TMPDIR}/bismark_genome
mkdir -p "$WORKDIR"

zcat "$GENOME_FA_GZ" > "$WORKDIR/genome.fa"

bismark_genome_preparation --bowtie2 "$WORKDIR"

# Copy the finished index back to permanent storage - everything in
# $TMPDIR disappears when the job ends
mkdir -p "${REFDIR}/bismark_genome"
cp -r "$WORKDIR"/* "${REFDIR}/bismark_genome/"

echo "Done. Bisulfite_Genome index copied to ${REFDIR}/bismark_genome/Bisulfite_Genome/"
