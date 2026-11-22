## =============================================================================
## R02_dss.R -- DMR discovery with DSS
## Nov 2026
##
## QUESTION: which genomic regions show methylation differences between
##           high- and low-PCB male porpoises, adjusting for age class?
##
## PURPOSE: MARKER DISCOVERY, not confirmatory testing. This is a noisy
##          ecological dataset with 22 animals, so the aim is a ranked
##          shortlist of candidate regions for follow-up, not a set of
##          findings that stand on their own statistics.
##
## METHOD: DSS (Park & Wu 2016, Bioinformatics 32:1446-1453).
##   - Fits a beta-binomial model at every CpG, so read depth is used as
##     information rather than discarded.
##   - DMLfit.multiFactor accepts any design formula, so age class goes in
##     as a covariate.
##   - callDMR then merges runs of significant CpGs into regions.
##
## Input : destranded Bismark coverage files, or the bs_filt HDF5 cache if a
##         previous script already built it.
## Output: dataOut/dss/ -- candidate DMR table, BED, diagnostic plots.
## =============================================================================

## -----------------------------------------------------------------------------
## 0. SETUP
## -----------------------------------------------------------------------------

## Install once:
##   BiocManager::install(c("DSS", "bsseq", "HDF5Array", "DelayedMatrixStats"))
suppressPackageStartupMessages({
  library(here)                 # project-root-relative paths
  library(readxl)               # metadata spreadsheet
  library(data.table)           # fast reading of the assembly report
  library(bsseq)                # BSseq container and read.bismark
  library(DSS)                  # the DMR caller
  library(HDF5Array)            # on-disk backend for the cached object
  library(DelayedMatrixStats)   # streaming row stats for the coverage filter
  library(GenomicRanges)
  library(ggplot2)
})

set.seed(1234)

## -- Paths --------------------------------------------------------------------

cov_dir    <- "/myriadfs/home/ucbt021/Scratch/porpoise_data/destrandedCov/"
ref_dir    <- "/myriadfs/home/ucbt021/Scratch/porpoise_data/reference"
asm_report <- file.path(ref_dir,
                        "GCF_963924675.1_mPhoPho1.1_assembly_report.txt")

meta_file  <- here("dataIn/Table1_sample_metadataFINAL.xlsx")
out_dir    <- here("dataOut/dss")
cache_dir  <- here("gitignore/cache")

dir.create(out_dir,   recursive = TRUE, showWarnings = FALSE)
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

## -- Parameters ----------------------------------------------------------------

## Samples excluded for markedly lower CpG coverage (see R01 / Fig. S1A).
excluded_samples <- c(5, 11, 14)

## Minimum read depth required at a CpG in EVERY retained sample.
## 5x keeps ~84% of CpGs on assembled chromosomes in this dataset.
min_cov <- 5

## SMOOTHING. DSS borrows information from neighbouring CpGs within this
## window before testing. For sparse, noisy data this is especially important
## because a lone badly measured CpG stops dominating its neighbourhood.
## 500 bp is the DSS default.
use_smoothing   <- TRUE
smoothing_span  <- 500

## callDMR SETTINGS -- these define what counts as a candidate region.
##
## p_threshold is the CpG-level p-value cut-off. The DSS default is 1e-5,
## which suits a well-powered designed experiment. With 22 wild animals and
## a modest exposure contrast that threshold returns almost nothing, so 1e-3
## is used here for discovery. This is a DELIBERATE loosening and the reason
## the permutation check in section 8 exists -- a looser filter is only
## defensible if you measure what it lets through.
p_threshold <- 1e-3

## NEW -- thresholds to calibrate in section 8. The expensive part of a
## permutation is the model fit; once fitted, calling callDMR at additional
## thresholds costs nothing. So one permutation run calibrates all of these,
## and the operating point can be chosen with a false-discovery estimate in
## hand instead of guessed beforehand.
##
## This is not threshold-shopping PROVIDED the whole table is reported. The
## list is fixed here, before the permutations run, and every row goes in the
## paper -- not just the row that looks best.
p_thresholds <- c(1e-3, 1e-4, 1e-5)

## A region needs at least this many CpGs and this many base pairs.
## 3 CpGs is permissive by design: short regions are noisier but are the ones
## a 5-CpG minimum makes permanently invisible.
min_cpg   <- 3
min_len   <- 50

## Significant CpGs closer than this are merged into one region.
dis_merge <- 100

## At least this fraction of the CpGs in a region must be significant.
pct_sig   <- 0.5

## PERMUTATIONS for the empirical false-discovery estimate (section 8).
## 0 skips it. Each permutation costs about as much as the main analysis, so
## run the primary analysis first to time it, then rerun with e.g. 5.
n_perm <- as.integer(Sys.getenv("DSS_PERM", unset = "0"))

## -----------------------------------------------------------------------------
## 1. SAMPLE TABLE
## -----------------------------------------------------------------------------

metadata <- readxl::read_excel(meta_file)

## Males only:
metadata <- metadata[metadata$Sex %in% "M", ]

## Drop the low-coverage samples:
metadata <- metadata[!metadata$sample %in% excluded_samples, ]

## Drop anything missing a model variable:
keep_rows <- stats::complete.cases(metadata[, c("PCB", "AgeGroup")])
if (any(!keep_rows)) {
  message("Dropping ", sum(!keep_rows), " sample(s) with missing PCB/AgeGroup: ",
          paste(metadata$sample[!keep_rows], collapse = ", "))
  metadata <- metadata[keep_rows, ]
}

## Explicit factor levels, so the sign of every coefficient is unambiguous.
## With these levels, a POSITIVE PCB statistic means HIGHER methylation in
## the high-PCB group.
metadata$PCB      <- factor(metadata$PCB,      levels = c("low", "high"))
metadata$AgeGroup <- factor(metadata$AgeGroup, levels = c("adult", "juvenile"))

message("\n--- Design ---")
message("n = ", nrow(metadata), " males")
print(table(PCB = metadata$PCB, AgeGroup = metadata$AgeGroup))

## Stop on a design that cannot be fitted: an empty cell means age class is
## collinear with PCB and the two effects cannot be separated.
stopifnot(all(table(metadata$PCB, metadata$AgeGroup) > 0))

## -----------------------------------------------------------------------------
## 2. LOAD THE METHYLATION DATA
## -----------------------------------------------------------------------------
## Reuses the filtered HDF5 cache if built earlier
## Otherwise builds it from the coverage files.
## Result: CpGs on assembled chromosomes, covered at >= min_cov in every sample.

h5_filt <- file.path(cache_dir, "bs_filt")

if (dir.exists(h5_filt)) {

  message("\nUsing existing filtered cache: ", h5_filt)
  bs <- HDF5Array::loadHDF5SummarizedExperiment(dir = h5_filt)

} else {

  message("\nNo cache found -- reading coverage files (slow, ~1 h)")

  cov_files <- list.files(cov_dir, pattern = "\\.cov\\.gz$", full.names = TRUE)
  stopifnot(length(cov_files) > 0)

  ## File names begin with the sample number, e.g.
  ##   "10-SW2006112_..._merged_CpG_evidence.cov.gz"
  ## Match on that number EXPLICITLY. list.files() sorts alphabetically, so
  ## "10-" precedes "2-" and positional matching would attach the wrong
  ## metadata to the wrong animal without any error.
  file_sample <- as.integer(sub("-.*$", "", basename(cov_files)))
  idx <- match(metadata$sample, file_sample)
  if (anyNA(idx)) {
    stop("No coverage file for sample(s): ",
         paste(metadata$sample[is.na(idx)], collapse = ", "))
  }

  bs_raw <- bsseq::read.bismark(
    files          = cov_files[idx],
    colData        = as.data.frame(metadata),
    rmZeroCov      = TRUE,
    strandCollapse = FALSE,   # files are ALREADY destranded by
                              # coverage2cytosine --merge_CpG
    BACKEND        = "HDF5Array",
    dir            = file.path(cache_dir, "bs_raw_dss"),
    replace        = TRUE
  )

  ## Assembled chromosomes only: the assembly's unplaced scaffolds are short
  ## and repeat-rich, and contribute little usable signal.
  asm <- data.table::fread(asm_report, skip = "# Sequence-Name",
                           sep = "\t", header = TRUE)
  data.table::setnames(asm, make.names(names(asm)))
  main_chroms <- asm[asm$Sequence.Role == "assembled-molecule", ]$RefSeq.Accn

  bs <- bs_raw[as.character(seqnames(bs_raw)) %in% main_chroms, ]
  message("After chromosome filter: ", format(nrow(bs), big.mark = ","))

  ## Require min_cov in every sample. DSS needs each CpG observed in all
  ## samples for the regional model to be identifiable there.
  cov_mat <- bsseq::getCoverage(bs, type = "Cov")
  bs <- bs[DelayedMatrixStats::rowSums2(cov_mat >= min_cov) == ncol(bs), ]
  bs <- sort(bs)

  HDF5Array::saveHDF5SummarizedExperiment(bs, dir = h5_filt, replace = TRUE)
}

## Re-attach the sample table, matched by sample number. The cache stores
## colData as it was when it was written, so this is what makes a metadata
## correction take effect without rebuilding the cache.
m <- match(as.character(pData(bs)$sample), as.character(metadata$sample))
stopifnot(!anyNA(m), length(m) == ncol(bs))

## REMOVE -- pData must be attached AFTER the assays are realised in
## section 3, not before. See the note there.
# pData(bs) <- S4Vectors::DataFrame(as.data.frame(metadata)[m, , drop = FALSE])

## NEW -- hold the sample table in `pd`, in BSseq column order. Section 3
## attaches it to the object, and everything downstream (the design, the group
## means, the plots) reads it from here, so sample order has one source of
## truth.
pd <- as.data.frame(metadata)[m, , drop = FALSE]
rownames(pd) <- paste0("S", pd$sample)

message("Data: ", format(nrow(bs), big.mark = ","), " CpGs x ",
        ncol(bs), " samples")

## -----------------------------------------------------------------------------
## 3. MOVE THE COUNTS INTO MEMORY
## -----------------------------------------------------------------------------
## DSS's model fitting runs over ordinary matrices. Left HDF5-backed, every
## pass re-reads from disk and the fit becomes impractically slow. Two integer
## matrices of 26M x 22 are roughly 4.5 GB, which the job requests comfortably.

## REMOVE -- replacing the WHOLE assays list resets colData to zero rows.
## The object still reports 22 columns, so nothing complains here; the damage
## only surfaces later, as pData(bs)$PCB returning NULL, a zero-row design,
## and DSS reporting "Dimension of data and design don't match".
# message("\nRealising count matrices in memory...")
# assays(bs) <- lapply(assays(bs), as.matrix)

## NEW -- replace the assays ONE AT A TIME instead. `assay(x, name) <- value`
## is the single-assay setter and leaves rowRanges and colData untouched.
## pData is then attached afterwards. This exact order was confirmed to work
## end to end (construction, DMLfit, DMLtest, smoothing) on a 50k subset.
message("\nRealising count matrices in memory...")
assay(bs, "M")   <- as.matrix(assay(bs, "M"))
assay(bs, "Cov") <- as.matrix(assay(bs, "Cov"))

pData(bs) <- S4Vectors::DataFrame(pd)

invisible(gc())

message("In memory: ", format(nrow(bs), big.mark = ","), " CpGs x ",
        ncol(bs), " samples; assay class ", class(assay(bs, "M"))[1])

## -----------------------------------------------------------------------------
## 4. FIT THE MODEL
## -----------------------------------------------------------------------------
## One beta-binomial model per CpG:  methylation ~ PCB + AgeGroup
##
## The design is a plain data.frame whose rows are in the same order as the
## samples in `bs`; the formula refers to its columns.

## REMOVE -- read the design out of the object.
# design_df <- data.frame(
#   PCB      = pData(bs)$PCB,
#   AgeGroup = pData(bs)$AgeGroup
# )

## NEW -- build the design from `pd`, the same table attached to the object,
## so the two cannot disagree even if the object is restructured again.
design_df <- data.frame(
  PCB      = pd$PCB,
  AgeGroup = pd$AgeGroup
)

## NEW -- DSS's first action is to compare these two numbers, and its error
## message says only that they differ. Print them, and the design itself, so
## that any future mismatch is readable straight from the log.
message("\n--- Design handed to DSS ---")
message("design rows: ", nrow(design_df), "   BSseq columns: ", ncol(bs))
str(design_df)
stopifnot(nrow(design_df) == ncol(bs))

message("\n--- Fitting DSS model (smoothing = ", use_smoothing, ") ---")
t0 <- Sys.time()

fit_file <- file.path(cache_dir, "dss_fit.rds")
if (file.exists(fit_file)) {
  message("[cache] hit: dss_fit")
  DMLfit <- readRDS(fit_file)
} else {
  DMLfit <- DSS::DMLfit.multiFactor(
    bs,
    design         = design_df,
    formula        = ~ PCB + AgeGroup,
    smoothing      = use_smoothing,
    smoothing.span = smoothing_span
  )
  saveRDS(DMLfit, fit_file)
}

message("Fit took ", format(round(difftime(Sys.time(), t0), 1)))

## Confirm the coefficient we intend to test actually exists. Without this
## check a renamed or reordered design column would silently test the wrong
## hypothesis.
message("\nModel coefficients: ", paste(colnames(DMLfit$X), collapse = ", "))
coef_name <- "PCBhigh"
if (!coef_name %in% colnames(DMLfit$X)) {
  stop("Coefficient '", coef_name, "' not found. Available: ",
       paste(colnames(DMLfit$X), collapse = ", "))
}

## -----------------------------------------------------------------------------
## 5. TEST THE PCB COEFFICIENT AT EVERY CpG (DML)
## -----------------------------------------------------------------------------
## Returns one row per CpG: chr, pos, stat, pvals, fdrs.
## The age-class coefficient is adjusted for but not reported -- it is a
## nuisance covariate, not a result (reporting covariate coefficients from an
## exposure model is the "Table 2 fallacy", Westreich & Greenland 2013).

## REMOVE -- recomputed on every rerun.
# dmlTest <- DSS::DMLtest.multiFactor(DMLfit, coef = coef_name)
#
# ## Drop the few CpGs where the model failed to converge.
# dmlTest <- dmlTest[!is.na(dmlTest$pvals), ]

## NEW -- cache the CpG-level test as well as the fit. callDMR settings are
## the part you will want to vary, and with both cached a rerun takes a few
## minutes instead of the best part of an hour.
test_file <- file.path(cache_dir, "dss_dmlTest.rds")
if (file.exists(test_file)) {
  message("[cache] hit: dss_dmlTest")
  dmlTest <- readRDS(test_file)
} else {
  dmlTest <- DSS::DMLtest.multiFactor(DMLfit, coef = coef_name)
  ## Drop the few CpGs where the model failed to converge.
  dmlTest <- dmlTest[!is.na(dmlTest$pvals), ]
  saveRDS(dmlTest, test_file)
}

message("\n--- CpG-level results ---")
message("CpGs tested        : ", format(nrow(dmlTest), big.mark = ","))
message("p < 0.001          : ", sum(dmlTest$pvals < 1e-3),
        "  (chance expectation: ", round(1e-3 * nrow(dmlTest)), ")")
message("p < 0.05           : ", sum(dmlTest$pvals < 0.05),
        "  (chance expectation: ", round(0.05 * nrow(dmlTest)), ")")
message("CpG-level FDR < 0.05: ", sum(dmlTest$fdrs < 0.05, na.rm = TRUE))
message("Smallest FDR       : ", signif(min(dmlTest$fdrs, na.rm = TRUE), 3))

## READ THESE TWO NUMBERS TOGETHER. If the count at p < 0.001 is close to the
## chance expectation printed beside it, the CpG-level signal is at noise
## level and any regions called below are mostly clustering of noise. If it is
## several-fold above, there is real enrichment to go after.
##
## NOTE: smoothing correlates neighbouring CpGs, so these tests are not
## independent and the "chance expectation" beside each count is not a strict
## null. Treat it as a direction check (is there inflation or not?) rather
## than a calibration. The permutation check in section 8 is the real one.

## REMOVE -- dmlTest is now saved inside the cache block above.
# saveRDS(dmlTest, file.path(cache_dir, "dss_dmlTest.rds"))


## -----------------------------------------------------------------------------
## 6. CALL CANDIDATE REGIONS
## -----------------------------------------------------------------------------
## callDMR takes the CpGs below p_threshold, merges neighbours within
## dis_merge bp, and keeps the merged regions that meet the length, CpG-count
## and pct_sig requirements.
##
## `areaStat` (the summed test statistic) is the ranking score.

message("\n--- Calling DMRs (p < ", p_threshold, ") ---")

## REMOVE -- DSS calls this argument `minCG`, not `minCpG`; the mismatch
## gave "unused argument (minCpG = min_cpg)". The `nCG` column in the output
## is the giveaway.
# dmrs <- DSS::callDMR(dmlTest,
#                      p.threshold = p_threshold,
#                      minlen      = min_len,
#                      minCpG      = min_cpg,
#                      dis.merge   = dis_merge,
#                      pct.sig     = pct_sig)

## NEW
dmrs <- DSS::callDMR(dmlTest,
                     p.threshold = p_threshold,
                     minlen      = min_len,
                     minCG       = min_cpg,
                     dis.merge   = dis_merge,
                     pct.sig     = pct_sig)

if (is.null(dmrs) || nrow(dmrs) == 0) {
  message("No regions passed. Nothing further to compute.")
  message("Options: raise p_threshold (and permute to calibrate it), or ",
          "accept this as a null result.")
  writeLines(capture.output(sessionInfo()),
             file.path(out_dir, "sessionInfo.txt"))
  quit(save = "no", status = 0)
}

message("Candidate regions: ", nrow(dmrs))

## -----------------------------------------------------------------------------
## 7. ADD AN INTERPRETABLE EFFECT SIZE
## -----------------------------------------------------------------------------
## DSS's multi-factor output carries no methylation difference -- only the
## test statistic. A region with a large areaStat can still be a very low methyl
## difference, which matters when deciding what to follow up, so we compute the
## observed group means directly.

dmr_gr <- GenomicRanges::GRanges(
  seqnames = dmrs$chr,
  ranges   = IRanges::IRanges(start = dmrs$start, end = dmrs$end)
)

## what = "perRegion" averages the raw per-CpG methylation across each region,
## giving a regions x samples matrix.
region_meth <- bsseq::getMeth(bs, regions = dmr_gr,
                              type = "raw", what = "perRegion")
region_meth <- as.matrix(region_meth)

## REMOVE -- these two read the sample table back out of the object. They
## would work now, but going through `pd` keeps one source of truth.
# colnames(region_meth) <- paste0("S", pData(bs)$sample)
#
# is_high <- pData(bs)$PCB == "high"

## NEW
colnames(region_meth) <- rownames(pd)

is_high <- pd$PCB == "high"

dmrs$meth_low_pct  <- 100 * rowMeans(region_meth[, !is_high, drop = FALSE],
                                     na.rm = TRUE)
dmrs$meth_high_pct <- 100 * rowMeans(region_meth[,  is_high, drop = FALSE],
                                     na.rm = TRUE)
dmrs$diff_pct      <- dmrs$meth_high_pct - dmrs$meth_low_pct
dmrs$direction     <- ifelse(dmrs$diff_pct > 0, "hyper", "hypo")

## A noisy-data guard: how many animals in each group actually have
## methylation on the same side of the overall mean? A region driven by one
## or two individuals will show a lopsided count here even with a large
## areaStat, and is a poor marker candidate.
overall_mean <- rowMeans(region_meth, na.rm = TRUE)
dmrs$n_high_above <- rowSums(region_meth[,  is_high, drop = FALSE] >
                             overall_mean, na.rm = TRUE)
dmrs$n_low_above  <- rowSums(region_meth[, !is_high, drop = FALSE] >
                             overall_mean, na.rm = TRUE)

## Rank by |areaStat|: DSS's own measure of regional evidence.
dmrs <- dmrs[order(abs(dmrs$areaStat), decreasing = TRUE), ]
rownames(dmrs) <- NULL
dmrs$rank <- seq_len(nrow(dmrs))

message("\n--- Candidate summary ---")
message("Regions          : ", nrow(dmrs))
message("  hypermethylated in high-PCB: ", sum(dmrs$diff_pct > 0))
message("  hypomethylated  in high-PCB: ", sum(dmrs$diff_pct < 0))
message("Region width (bp): median ", stats::median(dmrs$length))
message("CpGs per region  : median ", stats::median(dmrs$nCG))
message("|difference|     : median ", round(stats::median(abs(dmrs$diff_pct)), 2),
        " pp, max ", round(max(abs(dmrs$diff_pct)), 2), " pp")

message("\nTop 20 candidates by |areaStat|:")
print(utils::head(dmrs[, c("rank", "chr", "start", "end", "nCG",
                           "meth_low_pct", "meth_high_pct", "diff_pct",
                           "areaStat", "n_low_above", "n_high_above")], 20),
      digits = 3, row.names = FALSE)

write.csv(dmrs, file.path(out_dir, "dss_candidate_DMRs.csv"), row.names = FALSE)

## Per-sample methylation for every candidate, for plotting and follow-up.
write.csv(data.frame(dmrs[, c("rank", "chr", "start", "end")],
                     round(100 * region_meth, 2)),
          file.path(out_dir, "dss_candidate_DMRs_per_sample.csv"),
          row.names = FALSE)

## BED for IGV. BED is 0-based and half-open, hence start - 1.
write.table(
  data.frame(chrom = dmrs$chr,
             start = dmrs$start - 1L,
             end   = dmrs$end,
             name  = paste0("DMR", dmrs$rank, "_", dmrs$direction),
             score = round(pmin(1000, abs(dmrs$areaStat))),
             strand = "."),
  file.path(out_dir, "dss_candidate_DMRs.bed"),
  sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

## -----------------------------------------------------------------------------
## 8. EMPIRICAL FALSE-DISCOVERY CHECK (optional but strongly recommended)
## -----------------------------------------------------------------------------
## callDMR gives no region-level FDR, so the region count in section 6 has no
## reference point on its own. This rebuilds one: shuffle the PCB labels, rerun
## the identical pipeline, and count the regions that appear when there is by
## construction no PCB effect.
##
## Labels are permuted WITHIN age class, so each permuted dataset keeps the
## same PCB/age imbalance as the real one. A free shuffle would break that
## structure and make the null too easy to beat.
##
## Empirical FDR = mean regions under permutation / regions observed.
## A value near 1 means the candidate list is indistinguishable from noise.

if (n_perm > 0) {

  message("\n--- Permutation check: ", n_perm, " permutations ---")

  ## NEW -- count regions at every threshold in p_thresholds, not just the
  ## primary one. One helper, used for both the observed data and each
  ## permutation, so the two can never be counted differently.
  count_regions <- function(test_tab, p) {
    d <- DSS::callDMR(test_tab, p.threshold = p, minlen = min_len,
                      minCG = min_cpg, dis.merge = dis_merge,
                      pct.sig = pct_sig)
    if (is.null(d)) 0L else nrow(d)
  }

  ## Observed counts: cheap, dmlTest is already in hand.
  obs_counts <- vapply(p_thresholds, function(p) count_regions(dmlTest, p),
                       integer(1))
  message("Observed regions by threshold: ",
          paste(p_thresholds, obs_counts, sep = " -> ", collapse = ",  "))

  perm_file <- file.path(cache_dir, paste0("dss_perm_", n_perm, ".rds"))

  null_mat <- if (file.exists(perm_file)) {
    message("[cache] hit: permutations")
    readRDS(perm_file)
  } else {
    mat <- matrix(0L, nrow = n_perm, ncol = length(p_thresholds),
                  dimnames = list(NULL, format(p_thresholds, scientific = TRUE)))
    for (i in seq_len(n_perm)) {
      message("  permutation ", i, " of ", n_perm)

      perm_df <- design_df
      ## Shuffle PCB within each age class.
      for (lev in levels(perm_df$AgeGroup)) {
        j <- perm_df$AgeGroup == lev
        perm_df$PCB[j] <- sample(perm_df$PCB[j])
      }

      fit_i  <- DSS::DMLfit.multiFactor(bs, design = perm_df,
                                        formula = ~ PCB + AgeGroup,
                                        smoothing = use_smoothing,
                                        smoothing.span = smoothing_span)
      test_i <- DSS::DMLtest.multiFactor(fit_i, coef = coef_name)
      test_i <- test_i[!is.na(test_i$pvals), ]

      ## minCG, not minCpG (same fix as section 6).
      mat[i, ] <- vapply(p_thresholds, function(p) count_regions(test_i, p),
                         integer(1))
      message("    regions under permutation: ",
              paste(mat[i, ], collapse = ", "))

      rm(fit_i, test_i); gc()
    }
    saveRDS(mat, perm_file)
    mat
  }

  ## Empirical FDR at each threshold: expected regions under no effect,
  ## divided by regions actually found.
  null_mean <- colMeans(null_mat)
  emp_fdr   <- ifelse(obs_counts > 0, null_mean / obs_counts, NA_real_)

  calib <- data.frame(p_threshold   = p_thresholds,
                      observed      = obs_counts,
                      null_mean     = round(null_mean, 1),
                      null_min      = apply(null_mat, 2, min),
                      null_max      = apply(null_mat, 2, max),
                      empirical_fdr = round(emp_fdr, 3))

  message("\n--- Calibration (", n_perm, " permutations) ---")
  print(calib, row.names = FALSE)
  message("\nprimary threshold in use: ", p_threshold,
          "  -> empirical FDR ",
          round(emp_fdr[match(p_threshold, p_thresholds)], 3))
  message("Report the whole table, not only the row you use.")

  if (all(is.na(emp_fdr)) || min(emp_fdr, na.rm = TRUE) > 0.5) {
    message("\n  >>> Every threshold gives an FDR above 0.5: the candidate ",
            "lists are\n  >>> largely clustered noise. Report this as a null ",
            "result rather than\n  >>> picking a shortlist out of it. <<<")
  }

  write.csv(calib,
            file.path(out_dir, "dss_permutation_calibration.csv"),
            row.names = FALSE)
  write.csv(data.frame(permutation = seq_len(nrow(null_mat)), null_mat),
            file.path(out_dir, "dss_permutation_counts_raw.csv"),
            row.names = FALSE)

} else {
  message("\n*** No permutation check was run (DSS_PERM=0). ***")
  message("*** The ", nrow(dmrs), " regions above have NO false-discovery ",
          "estimate. ***")
  ## NEW -- point at the renamed submit script.
  message("*** Before reporting a count, rerun with: ",
          "qsub -v DSS_PERM=5 05_run_R02_dss.sh ***")
}


## -----------------------------------------------------------------------------
## 9. DIAGNOSTIC PLOTS
## -----------------------------------------------------------------------------

## -- 9a. CpG-level p-value histogram ----
## The quickest read on whether there is any signal at all. Flat means none;
## a spike against the left edge means real enrichment. Thinned to 200k points
## because 26M rows makes an unnecessarily heavy PDF.
set.seed(1)
p_sub <- dmlTest$pvals[sample.int(nrow(dmlTest), min(2e5, nrow(dmlTest)))]

p_hist <- ggplot(data.frame(p = p_sub), aes(x = p)) +
  geom_histogram(binwidth = 0.02, boundary = 0,
                 fill = "grey40", colour = "white") +
  geom_hline(yintercept = length(p_sub) * 0.02,
             linetype = "dashed", colour = "firebrick") +
  labs(x = "CpG-level p-value", y = "CpGs (random 200k)",
       title = "Is there any PCB signal at CpG level?",
       subtitle = "Dashed line = flat, no-effect expectation") +
  theme_minimal(base_size = 12)
ggsave(file.path(out_dir, "QC_pvalue_histogram.pdf"), p_hist,
       width = 6.5, height = 4.5)

## -- 9b. Effect size against evidence ----
## Candidates in the upper corners -- large areaStat AND a methylation
## difference worth measuring -- are the ones to follow up.
p_vol <- ggplot(dmrs, aes(x = diff_pct, y = abs(areaStat))) +
  geom_point(aes(size = nCG), alpha = 0.55, colour = "grey25") +
  geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.3) +
  scale_size_continuous(range = c(0.8, 3.5)) +
  labs(x = "Methylation difference, high - low PCB (percentage points)",
       y = "|areaStat|", size = "CpGs",
       title = "Candidate DMRs",
       subtitle = paste0(nrow(dmrs), " regions at CpG p < ", p_threshold,
                         "; no region-level FDR")) +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank())
ggsave(file.path(out_dir, "candidate_DMRs.pdf"), p_vol,
       width = 7, height = 5.5)

## -- 9c. Per-sample methylation at the top candidates ----
## The plot that protects you from noise. Every animal is drawn, so a region
## that looks significant only because one individual is extreme is obvious
## on sight. Check this before committing to any marker.
n_show <- min(12, nrow(dmrs))
top_long <- do.call(rbind, lapply(seq_len(n_show), function(i) {
  data.frame(
    region = factor(paste0("DMR", dmrs$rank[i], " (", dmrs$chr[i], ":",
                           dmrs$start[i], ")")),
    sample = colnames(region_meth),
    meth   = 100 * region_meth[i, ],
    ## REMOVE -- same reason as section 7: use `pd`, not the object.
    # PCB    = pData(bs)$PCB,
    # Age    = pData(bs)$AgeGroup
    ## NEW
    PCB    = pd$PCB,
    Age    = pd$AgeGroup
  )
}))
top_long$region <- factor(top_long$region,
                          levels = unique(top_long$region))

p_top <- ggplot(top_long, aes(x = PCB, y = meth)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, colour = "grey60") +
  geom_jitter(aes(shape = Age), width = 0.15, height = 0, size = 1.8,
              alpha = 0.85) +
  facet_wrap(~ region, scales = "free_y", ncol = 4) +
  labs(x = "PCB group", y = "Region methylation (%)", shape = "Age class",
       title = paste0("Top ", n_show, " candidate DMRs, every animal shown"),
       subtitle = "A region driven by one or two individuals is not a marker") +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank())
ggsave(file.path(out_dir, "top_candidates_per_sample.pdf"), p_top,
       width = 11, height = 7)


## -----------------------------------------------------------------------------
## 10. RECORD
## -----------------------------------------------------------------------------

saveRDS(list(n_samples      = ncol(bs),
             n_cpgs         = nrow(bs),
             min_cov        = min_cov,
             smoothing      = use_smoothing,
             smoothing_span = smoothing_span,
             p_threshold    = p_threshold,
             min_cpg        = min_cpg,
             min_len        = min_len,
             dis_merge      = dis_merge,
             pct_sig        = pct_sig,
             n_regions      = nrow(dmrs),
             n_perm         = n_perm),
        file.path(out_dir, "run_parameters.rds"))

writeLines(capture.output(sessionInfo()),
           file.path(out_dir, "sessionInfo.txt"))

message("\nDone. Results in: ", out_dir)

## NEXT: annotate the candidates against the GFF to see which genes they sit
## in or near, then decide which handful are worth validating.
