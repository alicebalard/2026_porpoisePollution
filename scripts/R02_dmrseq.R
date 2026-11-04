## =============================================================================
## R02_dmrseq.R  --  Differential methylation (DMR) analysis
## Nov 2026
##
## Goal: understanding the biology of PCB impact on methylation in harbour
##       porpoise (Phocoena phocoena, mPhoPho1.1).
##
## Design: methylation ~ PCB (high/low) + AgeGroup, restricted to males.
##   - PCB      = test covariate (the biological question)
##   - AgeGroup = adjustment covariate (confounder: PCBs bioaccumulate with age,
##                and age is a strong driver of DNA methylation)
##   - males only: both females sit in the low-PCB group, so Sex is confounded
##                 with exposure and cannot be separated from it
##
## Method: dmrseq (Korthauer et al. 2019, Biostatistics 20:367-383).
##   Tests whole REGIONS and controls the region-level FDR by permuting the
##   test covariate. It also models the raw methylated/unmethylated read counts
##   directly, so coverage is used as information rather than thrown away by an
##   M-value conversion.
##
## Input : destranded Bismark coverage files (from 04_destrand.sh,
##         coverage2cytosine --merge_CpG), one per sample.
## Output: dataOut/dmrseq/ -- DMR table, QC plots, cached objects.
##
## RUN ORDER: this script is written to be run top-to-bottom, but every
## expensive step is cached to disk (see "CACHING" below), so re-running it
## after a crash or a tweak only recomputes what actually changed.
## =============================================================================

## -----------------------------------------------------------------------------
## 0. SETUP
## -----------------------------------------------------------------------------

## -- Packages ----
## Install once (Bioconductor):
##   BiocManager::install(c("dmrseq", "bsseq", "HDF5Array", "DelayedMatrixStats"))
suppressPackageStartupMessages({
  library(here)                 # project-root-relative paths
  library(readxl)               # metadata
  library(data.table)           # fast table I/O (assembly report)
  library(bsseq)                # BSseq container + read.bismark
  library(dmrseq)               # the DMR caller
  library(BiocParallel)         # parallel backend used by read.bismark + dmrseq
  library(HDF5Array)            # on-disk backend, keeps peak RAM manageable
  library(DelayedMatrixStats)   # row-wise stats that work on HDF5-backed matrices
  library(ggplot2)
})

## -- Reproducibility ----
## dmrseq's inference is permutation-based, so the seed genuinely matters
set.seed(1234)

## -- Paths ----
cov_dir    <- "/myriadfs/home/ucbt021/Scratch/porpoise_data/destrandedCov/"
meta_file  <- here("dataIn/Table1_sample_metadataFINAL.xlsx")
asm_report <- "/myriadfs/home/ucbt021/Scratch/porpoise_data/reference/GCF_963924675.1_mPhoPho1.1_assembly_report.txt"
out_dir    <- here("dataOut/dmrseq")
cache_dir  <- here("gitignore/cache")          # gitignored: big, regenerable
dir.create(out_dir,   recursive = TRUE, showWarnings = FALSE)
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

## -- Analysis parameters (all the knobs in one place) ----
excluded_samples <- c(5, 11, 14)  # markedly lower coverage (see R01 / Fig. S1A)

## Minimum coverage required at a CpG *in every retained sample*.
## dmrseq's own recommendation is simply "no zero-coverage samples" (min_cov = 1):
## its beta-binomial model already weights each CpG by its depth, so a 3x site
## contributes less than a 30x site without needing to be discarded. Raising this
## to 5 or 10 is more conservative but discards a large share of the genome -- see
## the yield curve in R01 (Fig. S1B) for exactly how much we lose at each value.
min_cov <- 5  # conservative

## dmrseq candidate-region cutoff, on the scale of the single-CpG methylation
## difference. 0.10 is the package default and is the faster first pass;
## 0.05 picks up smaller-effect regions but generates many more candidate
## regions and so takes substantially longer.
dmr_cutoff <- 0.10

## Minimum number of CpGs a candidate region must contain.
min_num_region <- 5

## Number of permutations used to build the null distribution.
## 10 is the dmrseq default; the null is pooled across all candidate regions
## genome-wide, so 10 permutations already give a well-populated null.
max_perms <- 10

## Cores. dmrseq parallelises internally across chromosomes.
n_cores <- as.integer(Sys.getenv("NSLOTS", unset = "4"))   # NSLOTS is set by SGE

## PILOT mode: subset to a single chromosome to measure runtime and sanity-check
## the design before committing to a genome-wide run.
## *** q-values from a pilot run are NOT valid to report *** -- dmrseq builds one
## pooled null across the whole run, so a one-chromosome null is not the
## genome-wide null. Use pilot runs for timing and for "does it run at all", then
## we set PILOT <- FALSE for the real analysis.
PILOT <- as.logical(Sys.getenv("DMRSEQ_PILOT", unset = "FALSE"))

## Keep the filtered BSseq object in RAM rather than on disk. In-memory is
## several times faster for dmrseq, but needs the RAM to hold it (see the
## printed size estimate in step 4 before switching this on).
REALIZE_IN_MEMORY <- as.logical(Sys.getenv("DMRSEQ_INMEM", unset = "FALSE"))

## -- CACHING -----------------------------------------------------------------
## Small objects are cached as .rds; the big BSseq objects are cached as HDF5
## directories (saveHDF5SummarizedExperiment), which is far faster than
## serialising a multi-gigabyte matrix and lets us load it back lazily.
## Delete the relevant folder under gitignore/cache/ to force a recompute.
cached_rds <- function(name, expr, refresh = FALSE) {
  f <- file.path(cache_dir, paste0(name, ".rds"))
  if (!refresh && file.exists(f)) {
    message("[cache] hit  : ", name)
    return(readRDS(f))
  }
  message("[cache] build: ", name)
  x <- expr                      # promise is evaluated here, not before
  saveRDS(x, f)
  x
}

cached_bsseq <- function(name, expr, refresh = FALSE) {
  d <- file.path(cache_dir, name)
  if (!refresh && dir.exists(d)) {
    message("[cache] hit  : ", name)
    return(HDF5Array::loadHDF5SummarizedExperiment(dir = d))
  }
  message("[cache] build: ", name)
  x <- expr
  HDF5Array::saveHDF5SummarizedExperiment(x, dir = d, replace = TRUE)
  HDF5Array::loadHDF5SummarizedExperiment(dir = d)
}

## Guard against dmrseq's grep-substring covariate matching.
check_covariate <- function(x, pd) {
  hits <- grep(x, colnames(pd), value = TRUE)
  if (length(hits) != 1) {
    stop("Covariate '", x, "' matches ", length(hits),
         " pData columns: ", paste(hits, collapse = ", "),
         ". dmrseq matches by substring, so it must be unique.")
  }
  invisible(TRUE)
}## Guard against dmrseq's grep-substring covariate matching.
check_covariate <- function(x, pd) {
  hits <- grep(x, colnames(pd), value = TRUE)
  if (length(hits) != 1) {
    stop("Covariate '", x, "' matches ", length(hits),
         " pData columns: ", paste(hits, collapse = ", "),
         ". dmrseq matches by substring, so it must be unique.")
  }
  invisible(TRUE)
}

## -----------------------------------------------------------------------------
## 1. METADATA
## -----------------------------------------------------------------------------

metadata <- readxl::read_excel(meta_file)

## Keep only males
metadata <- metadata[metadata$Sex %in% "M", ]

## Drop the three low-coverage samples, if they are present in the sheet at all
metadata <- metadata[!metadata$sample %in% excluded_samples, ]

## Keep only animals with complete data for the two model variables.
## Anything with a missing PCB group or AgeGroup cannot enter the model, and
## dmrseq would error out rather than silently dropping it.
model_vars <- c("PCB", "AgeGroup")
incomplete <- !stats::complete.cases(metadata[, model_vars])
if (any(incomplete)) {
  message("Dropping ", sum(incomplete), " sample(s) with missing ",
          paste(model_vars, collapse = "/"), ": ",
          paste(metadata$sample[incomplete], collapse = ", "))
  metadata <- metadata[!incomplete, ]
}

## Set factor levels explicitly so the direction of the effect is unambiguous.
## With these levels, a POSITIVE dmrseq beta means HIGHER methylation in the
## high-PCB group (dmrseq contrasts the second level against the first).
metadata$PCB      <- factor(metadata$PCB,      levels = c("low", "high"))
metadata$AgeGroup <- factor(metadata$AgeGroup, levels = c("adult", "juvenile"))

## log10 PCB concentration, for the continuous sensitivity analysis in step 8.
metadata$logPCB <- log10(metadata$PCBConcentration)

## -- Design check ------------------------------------------------------------
## Print the cross-tabulation before doing anything expensive. If a cell is
## empty, AgeGroup is collinear with PCB and the model is not estimable; if a
## cell has 1-2 animals, that coefficient is fragile and worth flagging in the
## paper.
message("\n--- Design ---")
message("n = ", nrow(metadata), " males")
print(table(PCB = metadata$PCB, AgeGroup = metadata$AgeGroup))
print(summary(metadata$PCBConcentration))

## Hard stop on a design that cannot be fitted.
stopifnot(
  nlevels(droplevels(metadata$PCB)) == 2,
  all(table(metadata$PCB, metadata$AgeGroup) > 0)
)

## -----------------------------------------------------------------------------
## 2. MATCH COVERAGE FILES TO SAMPLES
## -----------------------------------------------------------------------------

cov_files <- list.files(cov_dir, pattern = "\\.cov\\.gz$", full.names = TRUE)
stopifnot(length(cov_files) > 0)

## File names look like:
##   "10-SW2006112_1_val_1_bismark_bt2_pe.deduplicated.bismark.destranded.cov.gz"
## The leading number before the first "-" is the sample number.
file_sample <- as.integer(sub("-.*$", "", basename(cov_files)))

## Match EXPLICITLY by sample number, never by position: list.files() sorts
## alphabetically, so "10-" comes before "2-" and positional matching would
## silently attach the wrong metadata to the wrong animal.
idx <- match(metadata$sample, file_sample)
if (anyNA(idx)) {
  stop("No coverage file found for sample(s): ",
       paste(metadata$sample[is.na(idx)], collapse = ", "))
}
cov_files_use <- cov_files[idx]

## colData for the BSseq object -- rows must be in the same order as the files.
coldata <- as.data.frame(metadata[, c("sample", "CSIPRefNumber", "PCB",
                                      "PCBConcentration", "logPCB",
                                      "AgeGroup", "Year", "Latitude",
                                      "Longitude", "CauseOfDeath")])

## dmrseq matches testCovariate against pData() column names with grep(),
## i.e. by SUBSTRING. "PCB" therefore also matches "PCBConcentration" and
## "logPCB", and dmrseq aborts with "matches more than one column".
## Rename the concentration columns so that "PCB" is unique.
names(coldata)[names(coldata) == "PCBConcentration"] <- "conc"
names(coldata)[names(coldata) == "logPCB"]           <- "log_conc"

rownames(coldata) <- paste0("S", metadata$sample)

message("\n--- Files ---")
print(data.frame(sample = metadata$sample,
                 PCB    = metadata$PCB,
                 Age    = metadata$AgeGroup,
                 file   = basename(cov_files_use)))

## -----------------------------------------------------------------------------
## 3. READ COVERAGE FILES INTO A BSseq OBJECT   [CACHED]
## -----------------------------------------------------------------------------
## This is the slow I/O step: ~34 million CpGs x ~21 samples.
##
## Key arguments:
##   strandCollapse = FALSE -- the files are ALREADY destranded by
##       coverage2cytosine --merge_CpG, so collapsing again would be wrong.
##   rmZeroCov = TRUE -- drop CpGs with zero coverage in every sample. These
##       carry no information at all and removing them early saves a lot of
##       memory downstream.
##   BACKEND = "HDF5Array" -- write the count matrices to disk instead of
##       holding them in RAM. This is what makes the step survivable on a
##       machine with modest memory.

h5_raw <- file.path(cache_dir, "bs_raw")

bs_raw <- if (dir.exists(h5_raw)) {
  message("[cache] hit  : bs_raw")
  HDF5Array::loadHDF5SummarizedExperiment(dir = h5_raw)
} else {
  message("[cache] build: bs_raw  (this takes a while -- go and have a coffee)")
  bsseq::read.bismark(
    files          = cov_files_use,
    colData        = coldata,
    rmZeroCov      = TRUE,
    strandCollapse = FALSE,
    BACKEND        = "HDF5Array",
    dir            = h5_raw,
    replace        = TRUE,
    nThread        = 1,                       # data.table threads per file
    BPPARAM        = MulticoreParam(workers = min(n_cores, length(cov_files_use)))
  )
}

message("\n--- Raw BSseq ---")
message("CpGs : ", format(nrow(bs_raw), big.mark = ","))
message("Samples: ", ncol(bs_raw))

## -----------------------------------------------------------------------------
## 4. FILTER CpGs   [CACHED]
## -----------------------------------------------------------------------------

## -- 4a. Restrict to assembled chromosomes ----
## The RefSeq assembly contains the chromosomes (NC_*) plus a long tail of
## unplaced scaffolds (NW_*). The scaffolds are short, often repeat-rich, and
## give dmrseq many tiny chromosome-like units to model; dropping them is
## standard practice and speeds the run up noticeably.
asm <- data.table::fread(asm_report, skip = "# Sequence-Name", sep = "\t",
                         header = TRUE)
setnames(asm, make.names(names(asm)))
main_chroms <- asm[`X..Sequence.Name` != "" & Sequence.Role == "assembled-molecule",
                   RefSeq.Accn]
message("\nAssembled molecules in the reference: ", length(main_chroms))

## -- 4b. Require min_cov reads in EVERY sample ----
## dmrseq needs each CpG to be observed in all samples: a missing sample at a
## CpG makes the region-level model unidentifiable there.
h5_filt <- file.path(cache_dir, "bs_filt")

bs_filt <- if (dir.exists(h5_filt)) {
  message("[cache] hit  : bs_filt")
  HDF5Array::loadHDF5SummarizedExperiment(dir = h5_filt)
} else {
  message("[cache] build: bs_filt")

  bs <- bs_raw[as.character(GenomeInfoDb::seqnames(bs_raw)) %in% main_chroms, ]
  message("After chromosome filter: ", format(nrow(bs), big.mark = ","), " CpGs")

  ## rowSums2 from DelayedMatrixStats streams the HDF5 matrix in chunks, so
  ## this does not pull the whole thing into memory.
  cov_mat <- bsseq::getCoverage(bs, type = "Cov")
  keep    <- DelayedMatrixStats::rowSums2(cov_mat >= min_cov) == ncol(bs)
  bs      <- bs[keep, ]
  message("After coverage filter (>=", min_cov, "x in all ", ncol(bs),
          " samples): ", format(nrow(bs), big.mark = ","), " CpGs")

  ## dmrseq assumes loci are in order within each chromosome.
  bs <- sort(bs)

  HDF5Array::saveHDF5SummarizedExperiment(bs, dir = h5_filt, replace = TRUE)
  HDF5Array::loadHDF5SummarizedExperiment(dir = h5_filt)
}

## Report how much of the genome survived, and what it would cost in RAM.
n_loci <- nrow(bs_filt)
ram_gb <- n_loci * ncol(bs_filt) * 2 * 4 / 1024^3   # 2 integer matrices, 4 bytes each
message("\n--- Filtered BSseq ---")
message("CpGs retained: ", format(n_loci, big.mark = ","))
message("Approx. RAM if held in memory: ", round(ram_gb, 1), " GB ",
        "(dmrseq's working copies need several times this)")

## Optionally pull into RAM. Only do this if the figure above is comfortably
## below your available memory -- dmrseq allocates well beyond the raw matrices.
if (REALIZE_IN_MEMORY) {
  message("Realising assays in memory...")
  assays(bs_filt) <- lapply(assays(bs_filt), as.matrix)
}

## The cache stores colData as it was when the object was built. Re-attach
## the freshly built coldata so that metadata edits -- renamed columns,
## corrected values, new factor levels -- take effect without rebuilding
## the (expensive) HDF5 cache.
m <- match(as.character(pData(bs_filt)$sample),
           as.character(coldata$sample))
stopifnot(!anyNA(m), length(m) == ncol(bs_filt))
pData(bs_filt) <- S4Vectors::DataFrame(coldata[m, , drop = FALSE])

check_covariate("PCB", pData(bs_filt))
check_covariate("AgeGroup", pData(bs_filt))

## PILOT: cut down to one chromosome for a timing run. Flagged loudly because
## the resulting q-values must not be reported.
if (PILOT) {
  pilot_chr <- main_chroms[1]
  warning("PILOT MODE: restricting to ", pilot_chr,
          " -- q-values from this run are NOT genome-wide and must not be reported.")
  bs_filt <- bs_filt[as.character(GenomeInfoDb::seqnames(bs_filt)) == pilot_chr, ]
  message("Pilot CpGs: ", format(nrow(bs_filt), big.mark = ","))
}

## -----------------------------------------------------------------------------
## 5. PRE-FLIGHT QC
## -----------------------------------------------------------------------------
## Two cheap checks that are much easier to interpret BEFORE a long dmrseq run
## than after one that returns nothing.

## -- 5a. Empirical methylation distribution by PCB group ----
## Should show the usual bimodal WGBS shape (most CpGs near 0 or near 1), with
## the two groups broadly overlapping. A group that looks wholly different here
## usually means a technical problem, not biology.
pdf(file.path(out_dir, "QC_empirical_distribution.pdf"), width = 7, height = 5)
dmrseq::plotEmpiricalDistribution(bs_filt, testCovariate = "PCB")
dev.off()

## -- 5b. Sample clustering on a random subset of CpGs ----
## Subsetting keeps this cheap; 2e5 CpGs is ample to see global structure.
## What to look for: do samples separate by PCB, by AgeGroup, or by neither?
## If the dominant axis is something we are not modelling (a batch, a year),
## that is worth knowing now.
pca_df <- cached_rds("pca_df", {
  set.seed(1)
  sub_idx <- sort(sample.int(nrow(bs_filt), min(2e5, nrow(bs_filt))))
  meth    <- as.matrix(bsseq::getMeth(bs_filt[sub_idx, ], type = "raw"))
  meth    <- meth[stats::complete.cases(meth), ]
  pc      <- stats::prcomp(t(meth), scale. = FALSE)
  var_pct <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
  data.frame(
    sample   = rownames(coldata),
    PC1      = pc$x[, 1],
    PC2      = pc$x[, 2],
    PCB      = coldata$PCB,
    AgeGroup = coldata$AgeGroup,
    var1     = var_pct[1],
    var2     = var_pct[2]
  )
})

p_pca <- ggplot(pca_df, aes(PC1, PC2, colour = PCB, shape = AgeGroup)) +
  geom_point(size = 3) +
  geom_text(aes(label = sample), vjust = -1, size = 3, show.legend = FALSE) +
  labs(x = paste0("PC1 (", pca_df$var1[1], "%)"),
       y = paste0("PC2 (", pca_df$var2[1], "%)"),
       title = "Global methylation structure",
       subtitle = "Random subset of CpGs, raw methylation") +
  theme_minimal(base_size = 12)
ggsave(file.path(out_dir, "QC_pca.pdf"), p_pca, width = 7, height = 6)


## -----------------------------------------------------------------------------
## 6. DMR CALLING   [CACHED]
## -----------------------------------------------------------------------------
## ONE genome-wide call, not one call per chromosome.
##
## This matters: dmrseq assesses significance by permuting the PCB labels and
## pooling the resulting null statistics across ALL candidate regions in the
## run. Splitting the genome into separate dmrseq jobs would build a separate
## null per chromosome, and those q-values could not be combined afterwards.
## dmrseq already parallelises across chromosomes internally via BPPARAM, so a
## single call on a multi-core node is both correct and fast.

message("\n--- Running dmrseq on ", n_cores, " cores ---")
t0 <- Sys.time()

regions <- cached_rds(
  if (PILOT) "dmrseq_regions_PILOT" else "dmrseq_regions",
  dmrseq::dmrseq(
    bs              = bs_filt,
    testCovariate   = "PCB",         # the question
    adjustCovariate = "AgeGroup",    # the confounder
    cutoff          = dmr_cutoff,
    minNumRegion    = min_num_region,
    maxPerms        = max_perms,
    BPPARAM         = MulticoreParam(workers = n_cores),
    verbose         = TRUE
  )
)

message("dmrseq runtime: ",
        format(round(difftime(Sys.time(), t0), 1)))

## -----------------------------------------------------------------------------
## 7. RESULTS
## -----------------------------------------------------------------------------

## dmrseq returns a GRanges of CANDIDATE regions, ordered by significance, with:
##   beta  -- effect size; here, positive = more methylated in high-PCB
##   stat  -- the region-level test statistic
##   pval  -- permutation p-value
##   qval  -- FDR-adjusted (this is the number to threshold on)
##   L     -- number of CpGs in the region
##   area  -- sum of the per-CpG statistics across the region
res <- as.data.frame(regions)

## Convert beta to an interpretable methylation difference in percentage points.
res$meth_diff_pct <- res$beta * 100

sig <- res[res$qval < 0.05, ]
message("\n--- Results ---")
message("Candidate regions tested : ", nrow(res))
message("Significant at FDR < 0.05: ", nrow(sig))
if (nrow(sig) > 0) {
  message("  hypermethylated in high-PCB: ", sum(sig$beta > 0))
  message("  hypomethylated  in high-PCB: ", sum(sig$beta < 0))
  message("  region width (bp)  : median ", stats::median(sig$width))
  message("  CpGs per region    : median ", stats::median(sig$L))
}

write.csv(res, file.path(out_dir, "dmrseq_all_candidate_regions.csv"),
          row.names = FALSE)
write.csv(sig, file.path(out_dir, "dmrseq_significant_FDR05.csv"),
          row.names = FALSE)

## -- Plot the top regions ----
## Each panel shows smoothed per-sample methylation across the region, coloured
## by PCB group. Always eyeball these: a "significant" region driven by one
## animal, or sitting in a coverage desert, is a red flag.
if (nrow(sig) > 0) {
  pdf(file.path(out_dir, "top_DMRs.pdf"), width = 9, height = 5)
  dmrseq::plotDMRs(
    bs_filt,
    regions       = regions[seq_len(min(20, nrow(sig)))],
    testCovariate = "PCB",
    annoTrack     = NULL      # replaced with CpG-island / gene tracks in R03
  )
  dev.off()
}

## -- Export as BED, for IGV and for the annotation step ----
if (nrow(sig) > 0) {
  bed <- data.frame(
    chrom      = sig$seqnames,
    chromStart = sig$start - 1L,         # BED is 0-based, half-open
    chromEnd   = sig$end,
    name       = paste0("DMR", seq_len(nrow(sig))),
    score      = round(pmin(1000, -10 * log10(pmax(sig$qval, 1e-100)))),
    strand     = ".",
    beta       = sig$beta,
    qval       = sig$qval
  )
  write.table(bed, file.path(out_dir, "dmrseq_significant_FDR05.bed"),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}

## -----------------------------------------------------------------------------
## 8. SENSITIVITY ANALYSIS: continuous PCB   [CACHED]
## -----------------------------------------------------------------------------
## The high/low split is justified by the data -- the groups do not overlap
## (low tops out at 12.6, high starts at 43.9), and the gap straddles published
## marine-mammal PCB toxicity thresholds. But dichotomising a continuous
## exposure discards information (Altman & Royston 2006, BMJ 332:1080), so it is
## worth confirming that the conclusion does not depend on where the line was
## drawn. dmrseq accepts a continuous test covariate directly.
##
## Run this AFTER the primary analysis; it roughly doubles total runtime.
RUN_SENSITIVITY <- as.logical(Sys.getenv("DMRSEQ_SENSITIVITY", unset = "FALSE"))

if (RUN_SENSITIVITY) {
  regions_cont <- cached_rds("dmrseq_regions_logPCB", {
    dmrseq::dmrseq(
      bs              = bs_filt,
      testCovariate   = "log_conc",
      adjustCovariate = "AgeGroup",
      cutoff          = dmr_cutoff,
      minNumRegion    = min_num_region,
      maxPerms        = max_perms,
      BPPARAM         = MulticoreParam(workers = n_cores),
      verbose         = TRUE
    )
  })

  res_cont <- as.data.frame(regions_cont)
  write.csv(res_cont, file.path(out_dir, "dmrseq_logPCB_candidate_regions.csv"),
            row.names = FALSE)

  ## The useful comparison is overlap: do the binary-PCB DMRs reappear when PCB
  ## is treated as continuous? Low overlap means the result is sensitive to the
  ## cut-point and should be reported as such.
  if (nrow(sig) > 0) {
    ov <- GenomicRanges::findOverlaps(
      regions[regions$qval < 0.05],
      regions_cont[regions_cont$qval < 0.05]
    )
    message("Binary-PCB DMRs also significant with continuous log10 PCB: ",
            length(unique(S4Vectors::queryHits(ov))), " / ", nrow(sig))
  }
}

## -----------------------------------------------------------------------------
## 9. SESSION RECORD
## -----------------------------------------------------------------------------
## Write the full environment to disk -- Bioconductor versions move fast and
## this is what makes the analysis reproducible a year from now.
writeLines(capture.output(sessionInfo()),
           file.path(out_dir, "sessionInfo.txt"))

saveRDS(list(min_cov        = min_cov,
             dmr_cutoff     = dmr_cutoff,
             min_num_region = min_num_region,
             max_perms      = max_perms,
             n_samples      = ncol(bs_filt),
             n_loci         = nrow(bs_filt),
             pilot          = PILOT),
        file.path(out_dir, "run_parameters.rds"))

message("\nDone. Results in: ", out_dir)

## NEXT: R03_annotateDMRs.R
##   - map DMRs to genes using GCF_963924675.1_mPhoPho1.1_genomic.gff.gz
##   - GO enrichment using GCF_963924675.1-RS_2024_06_gene_ontology.gaf.gz
##     (background = genes near the CANDIDATE regions, not all genes -- the
##      candidate set is already biased towards CpG-dense, well-covered regions)
