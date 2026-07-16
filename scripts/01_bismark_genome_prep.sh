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

source ~/Scratch/miniforge3/etc/profile.d/conda.sh
conda activate /myriadfs/home/ucbt021/Scratch/conda_envs/wgbs

REFDIR=/acfs/users/ucbt021/porpoise_data/reference
GENOME_FA_GZ=${REFDIR}/GCF_963924675.1_mPhoPho1.1_genomic.fna.gz

# Do the I/O-heavy indexing work on fast local disk, not on ACFS/Scratch
WORKDIR=${TMPDIR}/bismark_genome
mkdir -p "$WORKDIR"

zcat "$GENOME_FA_GZ" > "$WORKDIR/genome.fa"

bismark_genome_preparation --bowtie2 "$WORKDIR"

# Copy the finished index back to permanent storage - Scratch, not ACFS
# (ACFS is read-only from compute nodes; only the login node can write there)
INDEX_DEST=/home/ucbt021/Scratch/porpoise_data/reference/bismark_genome
mkdir -p "$INDEX_DEST"
cp -r "$WORKDIR"/* "$INDEX_DEST/"

echo "Done. Bisulfite_Genome index copied to ${INDEX_DEST}/Bisulfite_Genome/"
echo "To do: move Bisulfite_Genome index from ${INDEX_DEST}/Bisulfite_Genome/ to ${REFDIR}/bismark_genome/Bisulfite_Genome/ outside of the job"
