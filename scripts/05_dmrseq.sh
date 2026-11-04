#!/bin/bash -l
## =============================================================================
## 05_dmrseq.sh -- submit R02_dmrseq.R on Myriad
##
## NOT an array job, deliberately. dmrseq builds ONE permutation null pooled
## across all candidate regions genome-wide, so the genome cannot be split
## across tasks without invalidating the q-values. dmrseq parallelises across
## chromosomes internally, so what it wants is a single multi-core job.
##
## Usage:
##   qsub 05_dmrseq.sh              # genome-wide run
##   DMRSEQ_PILOT=TRUE qsub -V 05_dmrseq.sh   # one-chromosome timing run
## =============================================================================

#$ -l h_rt=48:00:00
#$ -l mem=8G              # per core => 8G x 12 = 96G total
#$ -pe smp 12             # dmrseq parallelises over chromosomes across these
#$ -l tmpfs=50G
#$ -N dmrseq
#$ -wd /home/ucbt021/Scratch/workspace

PROJ="/myriadfs/home/ucbt021/Scratch/2026_porpoisePollution"

set -euo pipefail

module -f unload compilers mpi gcc-libs
module load r/recommended

## NSLOTS is set by SGE from -pe smp above; R02_dmrseq.R reads it to size its
## parallel backend, so the two can never drift apart.
echo "Running on ${NSLOTS} cores"

## HDF5 scratch: the cached BSseq objects are large, so keep them on Scratch
## rather than in $HOME (which has a quota).
export HDF5_USE_FILE_LOCKING=FALSE   # lustre/NFS filesystems need this

cd "$PROJ" || exit 1

Rscript scripts/R02_dmrseq.R

echo "Finished at $(date)"
