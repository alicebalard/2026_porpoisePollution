#!/bin/bash -l
## ===========================================================================
## 05_run_R02_dss.sh -- submit R02_dss.R on Myriad
##
## Usage:
##   qsub 05_run_R02_dss.sh         # primary analysis only
##   qsub -v DSS_PERM=5 05_run_R02_dss.sh    # plus the permutation FDR
##
## Run the primary analysis first. It prints how long the model fit took,
## and each permutation costs about the same again -- so 5 permutations
## means roughly 6x the primary runtime. The model fit is cached, so the
## second submission skips straight to the permutations.
##
## Use -v (one variable) and never -V (the whole login environment), which
## would carry a loaded R into the job and break the module swap below.
##
## FORMATTING: lines kept under ~75 characters. A long `Rscript -e '...'`
## line gets hard-wrapped when pasted, which splits the quoted R code and
## breaks the shell parse.
## ===========================================================================

#$ -l h_rt=24:00:00
#$ -l mem=8G
#$ -pe smp 8
#$ -l tmpfs=50G
#$ -N dss
#$ -wd /home/ucbt021/Scratch/workspace

## Fail loudly. Without this a missing interpreter still lets the script
## reach its final echo and exit 0 -- the job looks like it succeeded.
set -euo pipefail

PROJ="/myriadfs/home/ucbt021/Scratch/2026_porpoisePollution"

## Pin the R version. R_LIBS_USER is version-specific, so the personal
## library holding DSS is only visible to the R it was installed under.
R_MODULE="r/4.2.0-openblas/gnu-10.2.0"

## ---------------------------------------------------------------------------
## R environment
## ---------------------------------------------------------------------------
## Myriad's default module set is Intel-based and contains no R. Loading R
## means first swapping the Intel toolchain for the GNU one it is built
## against. Safe only from a clean default set -- hence never `qsub -V`, and
## hence the explicit check below, because `module load` returns 0 even when
## it puts nothing on PATH.

echo "--- Modules at job start ---"
module list 2>&1 || true

module -f unload compilers mpi gcc-libs
module load "$R_MODULE"

## ---------------------------------------------------------------------------
## Pre-flight checks -- seconds now instead of an hour wasted later
## ---------------------------------------------------------------------------

if ! command -v Rscript >/dev/null 2>&1; then
    echo "ERROR: Rscript not on PATH after loading $R_MODULE" >&2
    module avail r/ 2>&1 | grep -i '^r/' >&2 || true
    exit 1
fi

echo "--- R ---"
echo "Using: $(command -v Rscript)"

PKG_CHECK='
pkgs <- c("DSS", "bsseq", "HDF5Array", "DelayedMatrixStats",
          "readxl", "here", "data.table", "ggplot2")
for (p in pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) stop("missing package: ", p)
  cat(p, as.character(packageVersion(p)), "\n")
}
'
if ! Rscript -e "$PKG_CHECK"; then
    echo "ERROR: required R packages missing." >&2
    echo 'Install with: BiocManager::install("DSS")' >&2
    exit 1
fi

## here() needs an anchor, or it resolves to the working directory and every
## project path in the script points somewhere unintended.
if [ ! -f "$PROJ/.here" ]; then
    RPROJ=$(find "$PROJ" -maxdepth 1 -name '*.Rproj' -print -quit)
    if [ -z "$RPROJ" ]; then
        echo "ERROR: no .here or .Rproj in $PROJ" >&2
        echo "Fix with: touch $PROJ/.here" >&2
        exit 1
    fi
fi

## ---------------------------------------------------------------------------
## Run
## ---------------------------------------------------------------------------

## HDF5 locking is unreliable on networked filesystems.
export HDF5_USE_FILE_LOCKING=FALSE

## DSS is single-threaded; stop OpenBLAS spawning threads underneath it,
## which only adds contention on a shared node.
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

echo "--- Permutations: ${DSS_PERM:-0} ---"

cd "$PROJ"

Rscript scripts/R02_dss.R

echo "Finished at $(date)"
