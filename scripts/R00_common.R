## =============================================================================
## R00_common.R -- shared setup for the downstream methylation analyses
## Nov 2026
##
## Sourced by R03_globalMethylation.R and R04_promoterEdgeR.R so that the
## sample filtering, factor levels and cache paths cannot drift between
## scripts. R02_dmrseq.R predates this file and still carries its own copy of
## the same logic -- if you edit the sample filtering here, edit it there too
## (or refactor R02 to source this file).
##
## This file defines paths, parameters and three functions. It runs no
## analysis and writes nothing.
## =============================================================================

suppressPackageStartupMessages({
  library(here)                 # project-root-relative paths
  library(readxl)               # metadata
  library(data.table)           # fast table I/O
  library(bsseq)                # BSseq container
  library(HDF5Array)            # on-disk backend for the cached objects
  library(DelayedMatrixStats)   # streaming row/col stats on HDF5 matrices
  library(GenomicRanges)
  library(S4Vectors)
  library(ggplot2)
})


## -----------------------------------------------------------------------------
## PATHS
## -----------------------------------------------------------------------------

meta_file  <- here("dataIn/Table1_sample_metadataFINAL.xlsx")
cache_dir  <- here("gitignore/cache")

ref_dir    <- "/myriadfs/home/ucbt021/Scratch/porpoise_data/reference"
asm_report <- file.path(ref_dir,
                        "GCF_963924675.1_mPhoPho1.1_assembly_report.txt")
gff_file   <- file.path(ref_dir,
                        "GCF_963924675.1_mPhoPho1.1_genomic.gff.gz")


## -----------------------------------------------------------------------------
## PARAMETERS
## -----------------------------------------------------------------------------
## These MUST match R02_dmrseq.R, so that all three analyses describe the same
## set of animals and the same set of CpGs.

## Samples with markedly lower CpG coverage (see R01 / Fig. S1A).
excluded_samples <- c(5, 11, 14)

## Minimum per-CpG coverage required in EVERY retained sample. Only used to
## label outputs here -- the actual filtering already happened when the
## bs_filt cache was built by R02.
min_cov <- 5


## -----------------------------------------------------------------------------
## CACHE HELPER
## -----------------------------------------------------------------------------
## Small objects as .rds. Delete the file to force a recompute.

cached_rds <- function(name, expr, refresh = FALSE) {
  f <- file.path(cache_dir, paste0(name, ".rds"))
  if (!refresh && file.exists(f)) {
    message("[cache] hit  : ", name)
    return(readRDS(f))
  }
  message("[cache] build: ", name)
  x <- expr                 # promise evaluated here, not before
  saveRDS(x, f)
  x
}


## -----------------------------------------------------------------------------
## FUNCTION: load_coldata()
## -----------------------------------------------------------------------------
## Reads the metadata sheet and returns the per-sample table used by every
## downstream analysis, with the same filtering and factor levels as R02.
##
## Returns a data.frame with rownames "S1", "S2", ... in sample order.

load_coldata <- function() {

  metadata <- readxl::read_excel(meta_file)

  ## Males only. Both females fall in the low-PCB group (females offload PCBs
  ## to their calves through lactation), so sex cannot be separated from
  ## exposure and is handled by restriction rather than adjustment.
  metadata <- metadata[metadata$Sex %in% "M", ]

  ## Drop the low-coverage samples.
  metadata <- metadata[!metadata$sample %in% excluded_samples, ]

  ## Drop anything with a missing value for a model variable.
  model_vars <- c("PCB", "AgeGroup")
  incomplete <- !stats::complete.cases(metadata[, model_vars])
  if (any(incomplete)) {
    message("Dropping ", sum(incomplete), " sample(s) with missing ",
            paste(model_vars, collapse = "/"), ": ",
            paste(metadata$sample[incomplete], collapse = ", "))
    metadata <- metadata[!incomplete, ]
  }

  ## Explicit factor levels, so the direction of every effect is unambiguous:
  ## the PCB coefficient is always "high relative to low", and the age
  ## coefficient "juvenile relative to adult".
  metadata$PCB      <- factor(metadata$PCB,      levels = c("low", "high"))
  metadata$AgeGroup <- factor(metadata$AgeGroup,
                              levels = c("adult", "juvenile"))

  ## log10 PCB concentration, for continuous-exposure analyses.
  metadata$logPCB <- log10(metadata$PCBConcentration)

  cd <- as.data.frame(metadata[, c("sample", "CSIPRefNumber", "PCB",
                                   "PCBConcentration", "logPCB", "AgeGroup",
                                   "Year", "Latitude", "Longitude",
                                   "CauseOfDeath")])

  ## dmrseq matches covariate names against pData() columns by SUBSTRING, so
  ## "PCB" would also match "PCBConcentration" and "logPCB". The renaming is
  ## only strictly needed for dmrseq, but keeping the names identical across
  ## all scripts avoids confusion when comparing outputs.
  names(cd)[names(cd) == "PCBConcentration"] <- "conc"
  names(cd)[names(cd) == "logPCB"]           <- "log_conc"

  rownames(cd) <- paste0("S", metadata$sample)
  cd
}


## -----------------------------------------------------------------------------
## FUNCTION: load_bs_filt()
## -----------------------------------------------------------------------------
## Loads the filtered BSseq object that R02_dmrseq.R cached: CpGs on assembled
## chromosomes only, covered at >= min_cov in every sample, sorted.
##
## The cache stores colData as it stood when the object was built, so fresh
## colData is re-attached here. That way corrections to the metadata sheet
## take effect without rebuilding the (expensive) HDF5 cache.
##
## in_memory = TRUE pulls the count matrices into RAM. For the analyses in
## R03/R04 the matrices are only swept once or twice, so the on-disk default
## is fine and much lighter.

load_bs_filt <- function(in_memory = FALSE) {

  d <- file.path(cache_dir, "bs_filt")
  if (!dir.exists(d)) {
    stop("No bs_filt cache at ", d,
         "\nRun R02_dmrseq.R first -- it builds this object.")
  }

  bs <- HDF5Array::loadHDF5SummarizedExperiment(dir = d)

  ## Re-attach fresh colData, matched by sample number (never by position).
  cd <- load_coldata()
  m  <- match(as.character(pData(bs)$sample), as.character(cd$sample))
  if (anyNA(m)) {
    stop("Cached object holds sample(s) absent from the metadata: ",
         paste(pData(bs)$sample[is.na(m)], collapse = ", "))
  }
  pData(bs) <- S4Vectors::DataFrame(cd[m, , drop = FALSE])

  if (in_memory) {
    message("Realising assays in memory...")
    assays(bs) <- lapply(assays(bs), as.matrix)
  }

  message("bs_filt: ", format(nrow(bs), big.mark = ","), " CpGs x ",
          ncol(bs), " samples")
  bs
}


## -----------------------------------------------------------------------------
## FUNCTION: main_chromosomes()
## -----------------------------------------------------------------------------
## RefSeq accessions of the assembled chromosomes (NC_*), excluding the long
## tail of unplaced scaffolds (NW_*). Used to restrict the gene annotation to
## the same sequences the methylation data were filtered to.

main_chromosomes <- function() {
  asm <- data.table::fread(asm_report, skip = "# Sequence-Name",
                           sep = "\t", header = TRUE)
  data.table::setnames(asm, make.names(names(asm)))
  asm[asm$Sequence.Role == "assembled-molecule", ]$RefSeq.Accn
}
