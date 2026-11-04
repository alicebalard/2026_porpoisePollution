#!/bin/bash -l
## ===========================================================================
## 05_dmrseq.sh -- submit R02_dmrseq.R on Myriad
##
## NOT an array job, deliberately. dmrseq builds ONE permutation null pooled
## across all candidate regions genome-wide, so the genome cannot be split
## across tasks without invalidating the q-values. dmrseq parallelises across
## chromosomes internally, so what it wants is a single multi-core job.
##
## Usage:
##   qsub 05_dmrseq.sh                        # genome-wide run
##   qsub -v DMRSEQ_PILOT=TRUE 05_dmrseq.sh   # one-chromosome timing run
##     (-v passes ONE variable; -V would export the whole login environment
##      into the job, which breaks the module swap below.)
##
## NOTE ON FORMATTING: every line here is kept under ~75 characters. A long
## `Rscript -e '...'` line gets hard-wrapped by editors and paste buffers,
## which splits the quoted R code and leaves the `||` on a line of its own --
## bash then fails with "syntax error near unexpected token". The R snippets
## therefore live in shell variables rather than inline.
## ===========================================================================

#$ -l h_rt=1:00:00 ##48:00:00
#$ -l mem=8G              # per core => 8G x 12 = 96G total
#$ -pe smp 12             # dmrseq parallelises over chromosomes
#$ -l tmpfs=50G
#$ -N dmrseq
#$ -wd /home/ucbt021/Scratch/workspace

## Fail loudly. Without this, a missing interpreter still lets the script
## reach its final echo and exit 0 -- the job looks like it succeeded.
set -euo pipefail

PROJ="/myriadfs/home/ucbt021/Scratch/2026_porpoisePollution"

## Pin the R version explicitly rather than using the `r/recommended` alias.
## R_LIBS_USER is version-specific, so the personal library holding dmrseq is
## only visible to the R it was installed under.
R_MODULE="r/4.2.0-openblas/gnu-10.2.0"

## ---------------------------------------------------------------------------
## R environment
## ---------------------------------------------------------------------------
## Myriad's default module set (default-modules/2018) is Intel-based and
## contains no R. Loading R means swapping the Intel toolchain for the GNU
## one that R is built against.
##
## This force-unload is only safe from a CLEAN default module set. Run against
## an environment that already has GNU compilers and R loaded (e.g. a job that
## inherited a login session via `qsub -V`), it unloads R as a dependent and
## the following load does not restore it -- and `module load` returns 0
## either way, so `set -e` never fires.

echo "--- Modules at job start ---"
module list 2>&1 || true

module -f unload compilers mpi gcc-libs
module load "$R_MODULE"

echo "--- Modules after loading R ---"
module list 2>&1 || true

## ---------------------------------------------------------------------------
## Pre-flight checks -- cheap, and they fail in seconds rather than in hours
## ---------------------------------------------------------------------------

## -- 1. Did the module load actually put R on PATH? ----
if ! command -v Rscript >/dev/null 2>&1; then
    echo "ERROR: Rscript not on PATH after loading $R_MODULE" >&2
    echo "Available R modules:" >&2
    module avail r/ 2>&1 | grep -i '^r/' >&2 || true
    exit 1
fi

echo "--- R ---"
echo "Using: $(command -v Rscript)"

## Report the version and library paths. Note: no --vanilla here. It implies
## --no-environ, which would skip ~/.Renviron and could change R_LIBS_USER --
## i.e. the check would not be testing the same library the real run uses.
R_INFO='
cat(R.version.string, "\n")
cat("libPaths:\n")
cat(paste(" ", .libPaths()), sep = "\n")
'
Rscript -e "$R_INFO"

## -- 2. Are the packages visible to THIS R, with THIS library path? ----
## This catches a wrong R version: the module may load fine while R_LIBS_USER
## points at a library for a different R, in which case dmrseq is simply not
## there. Much better to find out now than after the 1-hour read.bismark step.
PKG_CHECK='
pkgs <- c("dmrseq", "bsseq", "HDF5Array", "DelayedMatrixStats",
          "readxl", "here", "data.table", "ggplot2")
for (p in pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) stop("missing package: ", p)
  cat(p, as.character(packageVersion(p)), "\n")
}
'
if ! Rscript -e "$PKG_CHECK"; then
    echo "ERROR: required R packages missing from this environment." >&2
    echo "If R loaded but packages did not, the module version likely" >&2
    echo "differs from the one they were installed under." >&2
    exit 1
fi

## -- 3. here() needs an anchor ----
## Without a .here or .Rproj at the project root, here() falls back to the
## working directory and the paths in R02_dmrseq.R point somewhere else.
HAS_ANCHOR=0
[ -f "$PROJ/.here" ] && HAS_ANCHOR=1
if [ "$HAS_ANCHOR" -eq 0 ]; then
    RPROJ=$(find "$PROJ" -maxdepth 1 -name '*.Rproj' -print -quit)
    [ -n "$RPROJ" ] && HAS_ANCHOR=1
fi
if [ "$HAS_ANCHOR" -eq 0 ]; then
    echo "ERROR: no .here or .Rproj in $PROJ" >&2
    echo "Fix with: touch $PROJ/.here" >&2
    exit 1
fi

## ---------------------------------------------------------------------------
## Run
## ---------------------------------------------------------------------------

## NSLOTS is set by SGE from -pe smp above; R02_dmrseq.R reads it to size its
## parallel backend, so the two can never drift apart.
echo "--- Running on ${NSLOTS} cores ---"

## The cached BSseq objects are large HDF5 files on a networked filesystem,
## where HDF5's default locking is unreliable.
export HDF5_USE_FILE_LOCKING=FALSE

## Stop OpenBLAS spawning its own threads on top of the 12 BiocParallel
## workers -- oversubscription on a shared node slows everything down.
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

cd "$PROJ"

Rscript scripts/R02_dmrseq.R

echo "Finished at $(date)"
