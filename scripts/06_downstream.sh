#!/bin/bash -l
## ===========================================================================
## 06_downstream.sh -- run R03 (global methylation) and R04 (promoter edgeR)
##
## Both scripts reuse the bs_filt cache built by R02_dmrseq.R, so neither
## re-reads the coverage files. Much lighter than the dmrseq job: no
## permutations, a handful of sweeps over the count matrices.
##
## Usage:
##   qsub 06_downstream.sh
##
## FORMATTING: lines kept under ~75 characters. A long `Rscript -e '...'`
## line gets hard-wrapped when pasted, which splits the quoted R code and
## breaks the shell parse.
## ===========================================================================

## 2 h is generous: expect ~15-40 min in total, most of it summing read
## counts over promoter windows in R04.
#$ -l h_rt=2:00:00
#$ -l mem=16G
#$ -pe smp 4
#$ -l tmpfs=20G
#$ -N methyl_downstream
#$ -wd /home/ucbt021/Scratch/workspace

set -euo pipefail

PROJ="/myriadfs/home/ucbt021/Scratch/2026_porpoisePollution"

## Pin the R version: R_LIBS_USER is version-specific, so the personal
## library holding dmrseq/edgeR is only visible to the R it was built under.
R_MODULE="r/4.2.0-openblas/gnu-10.2.0"

## ---------------------------------------------------------------------------
## R environment
## ---------------------------------------------------------------------------
## Myriad's default module set is Intel-based and contains no R. Swap the
## Intel toolchain for the GNU one R is built against. Safe only from a clean
## default set -- never submit with `qsub -V`.

echo "--- Modules at job start ---"
module list 2>&1 || true

module -f unload compilers mpi gcc-libs
module load "$R_MODULE"

## ---------------------------------------------------------------------------
## Pre-flight checks
## ---------------------------------------------------------------------------

if ! command -v Rscript >/dev/null 2>&1; then
    echo "ERROR: Rscript not on PATH after loading $R_MODULE" >&2
    module avail r/ 2>&1 | grep -i '^r/' >&2 || true
    exit 1
fi

echo "--- R ---"
echo "Using: $(command -v Rscript)"

## edgeR and rtracklayer are new dependencies for R04. Check them here
## rather than discovering a missing package after R03 has run.
PKG_CHECK='
pkgs <- c("dmrseq", "bsseq", "HDF5Array", "DelayedMatrixStats",
          "readxl", "here", "data.table", "ggplot2",
          "edgeR", "rtracklayer")
for (p in pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) stop("missing package: ", p)
  cat(p, as.character(packageVersion(p)), "\n")
}
'
if ! Rscript -e "$PKG_CHECK"; then
    echo "ERROR: required R packages missing." >&2
    echo 'Install with:' >&2
    echo '  BiocManager::install(c("edgeR","rtracklayer"))' >&2
    exit 1
fi

## here() anchor: without it, here() resolves to the working directory and
## every path in the scripts points somewhere unintended.
if [ ! -f "$PROJ/.here" ]; then
    RPROJ=$(find "$PROJ" -maxdepth 1 -name '*.Rproj' -print -quit)
    if [ -z "$RPROJ" ]; then
        echo "ERROR: no .here or .Rproj in $PROJ" >&2
        echo "Fix with: touch $PROJ/.here" >&2
        exit 1
    fi
fi

## The bs_filt cache must already exist -- these scripts do not build it.
if [ ! -d "$PROJ/gitignore/cache/bs_filt" ]; then
    echo "ERROR: no bs_filt cache in $PROJ/gitignore/cache/" >&2
    echo "Run R02_dmrseq.R first." >&2
    exit 1
fi

## ---------------------------------------------------------------------------
## Run
## ---------------------------------------------------------------------------

export HDF5_USE_FILE_LOCKING=FALSE
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

cd "$PROJ"

echo "=== R03: global methylation ==="
Rscript scripts/R03_globalMethylation.R

echo "=== R04: promoter-level edgeR ==="
Rscript scripts/R04_promoterEdgeR.R

echo "Finished at $(date)"
