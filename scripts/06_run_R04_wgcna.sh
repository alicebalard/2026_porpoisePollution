#!/bin/bash -l
## =============================================================================
## 09_run_R04_wgcna.sh -- co-methylation network analysis on Myriad
##
## Submit with:   qsub 09_run_R04_wgcna.sh
##
## RESOURCES
##   mem is PER CORE on Myriad, so 8G x 8 slots = 64 GB total.
##   The two peaks are:
##     (a) region aggregation -- two 26.3M x 22 integer matrices, ~4.6 GB
##     (b) blockwiseModules -- per block, the correlation matrix AND the TOM
##         are each 8 * maxBlockSize^2 bytes. At maxBlockSize = 20000 that is
##         3.2 GB each, and with working copies the peak is ~12 GB.
##   64 GB leaves comfortable headroom.
##
## =============================================================================

#$ -N wgcna
#$ -S /bin/bash
#$ -l h_rt=10:00:00
#$ -l mem=8G
#$ -pe smp 8
#$ -l tmpfs=20G
#$ -wd /myriadfs/home/ucbt021/Scratch/2026_porpoisePollution
#$ -o logs/
#$ -e logs/

set -euo pipefail

echo "=========================================="
echo "Job:      ${JOB_ID:-interactive}"
echo "Host:     $(hostname)"
echo "Started:  $(date)"
echo "Slots:    ${NSLOTS:-1}"
echo "Workdir:  $(pwd)"
echo "=========================================="

## -----------------------------------------------------------------------------
## Modules
## -----------------------------------------------------------------------------
## Myriad's default module set (default-modules/2018) is Intel-based and
## contains NO R at all, so the unload is required, not optional. It is only
## safe from a clean default set -- never submit this with `qsub -V`.
##
## `module load` returns 0 even when it puts nothing on PATH, so `set -e` will
## not catch a failed load. The explicit check below is doing real work.

module -f unload compilers mpi gcc-libs
module load r/4.2.0-openblas/gnu-10.2.0

if ! command -v Rscript >/dev/null 2>&1; then
    echo "ERROR: Rscript is not on PATH after the module load." >&2
    module list 2>&1 >&2 || true
    exit 1
fi
echo "Rscript: $(command -v Rscript)"

## -----------------------------------------------------------------------------
## Threading
## -----------------------------------------------------------------------------
## WGCNA parallelises its correlation routines through its own thread pool;
## the TOM matrix products go through OpenBLAS. Both are set to NSLOTS so the
## job stays inside its allocation -- leaving OpenBLAS unset lets it grab every
## core on the node, which is how shared nodes get oversubscribed.
export OMP_NUM_THREADS="${NSLOTS:-1}"
export OPENBLAS_NUM_THREADS="${NSLOTS:-1}"
export MKL_NUM_THREADS="${NSLOTS:-1}"
echo "Threads: OMP=${OMP_NUM_THREADS} OPENBLAS=${OPENBLAS_NUM_THREADS}"

## -----------------------------------------------------------------------------
## Pre-flight checks
## -----------------------------------------------------------------------------
## All cheap, and all of them have cost us a wasted job before. Held in shell
## variables so a long `Rscript -e '...'` cannot hard-wrap on paste into a
## syntax error.

R_INFO='
cat("R:        ", R.version.string, "\n")
cat("libPaths: ", paste(.libPaths(), collapse = ", "), "\n")
'

PKG_CHECK='
pkgs <- c("WGCNA", "bsseq", "HDF5Array", "GenomicRanges", "data.table",
          "readxl", "matrixStats", "ggplot2", "here")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  cat("ERROR: missing packages:", paste(missing, collapse = ", "), "\n")
  quit(status = 1)
}
for (p in pkgs) cat(sprintf("  %-14s %s\n", p, as.character(packageVersion(p))))

if (!file.exists(here::here(".here")))
  cat("WARNING: no .here anchor found; here() may resolve somewhere unexpected\n")

need <- c(here::here("gitignore/cache/bs_filt"),
          here::here("dataIn/Table1_sample_metadataFINAL.xlsx"),
          here::here("dataOut/dss/dss_candidate_DMRs.csv"),
          here::here("dataOut/dss/dss_DML_per_sample.csv"))
ok <- file.exists(need) | dir.exists(need)
if (any(!ok)) {
  cat("ERROR: missing input(s):\n"); cat(paste0("  ", need[!ok], collapse = "\n"), "\n")
  cat("Run R02_dss.R (including section 5b) first.\n")
  quit(status = 1)
}
cat("All inputs present.\n")

## The PCB concentration column is read by name in R04; fail here rather than
## 40 minutes into the region aggregation.
m <- as.data.frame(readxl::read_excel(need[2]))
if (!"PCBConcentration" %in% names(m)) {
  cat("ERROR: no PCBConcentration column. Columns found:\n  ",
      paste(names(m), collapse = ", "), "\n")
  quit(status = 1)
}
if (!is.numeric(m$PCBConcentration)) {
  cat("ERROR: PCBConcentration is not numeric (class ",
      class(m$PCBConcentration), ").\n")
  quit(status = 1)
}
cat("PCBConcentration: numeric, range ",
    paste(round(range(m$PCBConcentration, na.rm = TRUE), 2), collapse = " - "), "\n")
'

echo "--- R environment ---"
Rscript -e "$R_INFO"

echo "--- package and input check ---"
if ! Rscript -e "$PKG_CHECK"; then
    echo "ERROR: pre-flight check failed. Not launching the analysis." >&2
    exit 1
fi

## -----------------------------------------------------------------------------
## Run
## -----------------------------------------------------------------------------

mkdir -p logs dataOut/wgcna gitignore/cache

echo "--- running R04_WGCNA.R ---"
if ! Rscript /myriadfs/home/ucbt021/Scratch/2026_porpoisePollution/scripts/R04_WGCNA.R; then
    echo "ERROR: R04_WGCNA.R exited non-zero." >&2
    echo "Finished (failed): $(date)" >&2
    exit 1
fi

echo "=========================================="
echo "Finished: $(date)"
echo "Outputs:"
ls -lh dataOut/wgcna/ || true
echo "=========================================="
