
## =============================================================================
## R02_dss.R -- DMS & DMR discovery with DSS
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
## is used here for discovery.
p_threshold <- 1e-3

## A region needs at least this many CpGs and this many base pairs.
## 3 CpGs is permissive by design: short regions are noisier but are the ones
## a 5-CpG minimum makes permanently invisible.
min_cpg   <- 3
min_len   <- 50

## Significant CpGs closer than this are merged into one region.
dis_merge <- 100

## At least this fraction of the CpGs in a region must be significant.
pct_sig   <- 0.5

## -----------------------------------------------------------------------------
## CHROMOSOME TABLE
## -----------------------------------------------------------------------------
## One source of truth for (a) which sequences are assembled chromosomes,
## (b) their human-readable names, (c) their lengths for Manhattan plots.
##
## Accessions are kept everywhere a genomic operation happens; the simplified
## name is ONLY added as an extra column for tables and figures. Renaming
## seqlevels would break every findOverlaps against the GFF and every BED file
## IGV tries to match to the reference FASTA.

## NCBI sequence report: maps RefSeq accessions to chromosome names and
## carries sequence lengths. Replaces assembly_report.txt, which has the roles
## but not a usable chromosome-name column.
seqrep_file <- here("dataIn/sequence_report.tsv")

seqrep <- data.table::fread(seqrep_file, sep = "\t", header = TRUE)
data.table::setnames(seqrep, make.names(names(seqrep)))

chr_tab <- seqrep[seqrep$Role == "assembled-molecule",
                  .(refseq = RefSeq.seq.accession,
                    chrom  = as.character(Chromosome.name),
                    len    = as.numeric(Seq.length))]

## The report already lists 1..21 then X; keep that order for plotting.
chr_tab[, idx := seq_len(.N)]

main_chroms <- chr_tab$refseq
chr_map     <- setNames(chr_tab$chrom, chr_tab$refseq)

message("Assembled chromosomes: ", nrow(chr_tab),
        " (", paste(utils::head(chr_tab$chrom, 3), collapse = ", "),
        " ... ", utils::tail(chr_tab$chrom, 1), ")")
## Assembled chromosomes: 22 (1, 2, 3 ... X)

## NOTE: X is included and the design is males only, so X CpGs are hemizygous --
## half the effective coverage and no X-inactivation. None of the 42 FDR-passing
## sites is on X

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
##       AgeGroup
## PCB    adult juvenile
## low      6        4
## high    10        2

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

  bs <- bs_raw[as.character(seqnames(bs_raw)) %in% main_chroms, ]
  message("After chromosome filter: ", format(nrow(bs), big.mark = ","))

  ## Require min_cov in every sample. DSS needs each CpG observed in all
  ## samples for the regional model to be identifiable there.
  cov_mat <- bsseq::getCoverage(bs, type = "Cov")
  bs <- bs[DelayedMatrixStats::rowSums2(cov_mat >= min_cov) == ncol(bs), ]
  bs <- sort(bs)

  HDF5Array::saveHDF5SummarizedExperiment(bs, dir = h5_filt, replace = TRUE)
}
## Using existing filtered cache: /myriadfs/home/ucbt021/Scratch/2026_porpoisePollution/gitignore/cache/bs_filt

## Re-attach the sample table, matched by sample number. The cache stores
## colData as it was when it was written, so this is what makes a metadata
## correction take effect without rebuilding the cache.
m <- match(as.character(pData(bs)$sample), as.character(metadata$sample))
stopifnot(!anyNA(m), length(m) == ncol(bs))

## Hold the sample table in `pd`, in BSseq column order. Section 3
## attaches it to the object, and everything downstream (the design, the group
## means, the plots) reads it from here, so sample order has one source of
## truth.
pd <- as.data.frame(metadata)[m, , drop = FALSE]
rownames(pd) <- paste0("S", pd$sample)

## One definition, used by Section 5b and Section 7 alike.
is_high <- pd$PCB == "high"

message("Data: ", format(nrow(bs), big.mark = ","), " CpGs x ",
        ncol(bs), " samples")
## Data: 26,333,203 CpGs x 22 samples

## -----------------------------------------------------------------------------
## 3. MOVE THE COUNTS INTO MEMORY
## -----------------------------------------------------------------------------
## DSS's model fitting runs over ordinary matrices. Left HDF5-backed, every
## pass re-reads from disk and the fit becomes impractically slow. Two integer
## matrices of 26M x 22 are roughly 4.5 GB, which the job requests comfortably.

## Replace the assays ONE AT A TIME instead. `assay(x, name) <- value`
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
## In memory: 26,333,203 CpGs x 22 samples; assay class matrix

## -----------------------------------------------------------------------------
## 4. FIT THE MODEL
## -----------------------------------------------------------------------------
## One beta-binomial model per CpG:  methylation ~ PCB + AgeGroup
##
## The design is a plain data.frame whose rows are in the same order as the
## samples in `bs`; the formula refers to its columns.

## Build the design from `pd`, the same table attached to the object,
## so the two cannot disagree even if the object is restructured again.
design_df <- data.frame(
  PCB      = pd$PCB,
  AgeGroup = pd$AgeGroup
)

## DSS's first action is to compare these two numbers, and its error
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
## Model coefficients: (Intercept), PCBhigh, AgeGroupjuvenile

## -----------------------------------------------------------------------------
## 5. TEST THE PCB COEFFICIENT AT EVERY CpG (DML)
## -----------------------------------------------------------------------------
## Returns one row per CpG: chr, pos, stat, pvals, fdrs.
## The age-class coefficient is adjusted for but not reported

## Cache the CpG-level test as well as the fit. callDMR settings are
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

## --- CpG-level results ---
## CpGs tested        : 26,333,203
## p < 0.001          : 10650  (chance expectation: 26333)
## p < 0.05           : 465765  (chance expectation: 1316660)
## CpG-level FDR < 0.05: 42
## Smallest FDR       : 1.77e-06

## -----------------------------------------------------------------------------
## 5b. PER-SAMPLE METHYLATION AT THE FDR-PASSING CpGs
## -----------------------------------------------------------------------------
## DMLtest returns a statistic but no methylation difference, so these sites
## have no interpretable effect size until we compute one. Same logic as
## Section 7 does for regions, one CpG at a time.

dml <- dmlTest[!is.na(dmlTest$fdrs) & dmlTest$fdrs < 0.05, ]
message("\nFDR-passing CpGs (DMLs): ", nrow(dml))

if (nrow(dml) > 0) {

  dml_gr <- GenomicRanges::GRanges(dml$chr, IRanges::IRanges(dml$pos, dml$pos))

  ## type = "equal" rather than match(): exact, and it fails loudly rather
  ## than returning NA if the coordinate conventions ever drift apart.
  ## Check the hits are one-to-one AND in query order -- equal lengths alone
  ## would not catch one CpG matching twice while another matched not at all.
  ov <- GenomicRanges::findOverlaps(dml_gr, bsseq::granges(bs), type = "equal")
  stopifnot(length(ov) == nrow(dml),
            identical(S4Vectors::queryHits(ov), seq_len(nrow(dml))))
  idx <- S4Vectors::subjectHits(ov)

  dml_meth <- assay(bs, "M")[idx, , drop = FALSE] /
              assay(bs, "Cov")[idx, , drop = FALSE]
  colnames(dml_meth) <- rownames(pd)

  dml$meth_low_pct  <- 100 * rowMeans(dml_meth[, !is_high, drop = FALSE])
  dml$meth_high_pct <- 100 * rowMeans(dml_meth[,  is_high, drop = FALSE])
  dml$diff_pct      <- dml$meth_high_pct - dml$meth_low_pct
  dml$direction     <- ifelse(dml$diff_pct > 0, "hyper", "hypo")
  dml$chrom         <- unname(chr_map[dml$chr])
  dml$mean_cov      <- rowMeans(assay(bs, "Cov")[idx, , drop = FALSE])

  ## Reorder BOTH together. Sorting dml alone would leave the per-sample
  ## columns appended below belonging to different CpGs than their rows.
  o        <- order(dml$fdrs)
  dml      <- dml[o, , drop = FALSE]
  dml_meth <- dml_meth[o, , drop = FALSE]
  rownames(dml) <- NULL

  write.csv(data.frame(dml, round(100 * dml_meth, 2)),
            file.path(out_dir, "dss_DML_per_sample.csv"), row.names = FALSE)

  message("  hyper in high-PCB: ", sum(dml$diff_pct > 0),
          " / hypo: ", sum(dml$diff_pct < 0))
  message("  |difference|: median ", round(median(abs(dml$diff_pct)), 2),
          " pp, max ", round(max(abs(dml$diff_pct)), 2), " pp")
}
## --- Calling DMRs (p < 0.001) ---
##  hyper in high-PCB: 13 / hypo: 29
##  |difference|: median 32.01 pp, max 60.38 pp

## -----------------------------------------------------------------------------
## 6. CALL CANDIDATE REGIONS
## -----------------------------------------------------------------------------
## callDMR takes the CpGs below p_threshold, merges neighbours within
## dis_merge bp, and keeps the merged regions that meet the length, CpG-count
## and pct_sig requirements.
##
## `areaStat` (the summed test statistic) is the ranking score.

message("\n--- Calling DMRs (p < ", p_threshold, ") ---")
## --- Calling DMRs (p < 0.001) ---

dmrs <- DSS::callDMR(dmlTest,
                     p.threshold = p_threshold,
                     minlen      = min_len,
                     minCG       = min_cpg,
                     dis.merge   = dis_merge,
                     pct.sig     = pct_sig)

if (is.null(dmrs) || nrow(dmrs) == 0) {
  message("No regions passed. Nothing further to compute.")
  writeLines(capture.output(sessionInfo()),
             file.path(out_dir, "sessionInfo.txt"))
  quit(save = "no", status = 0)
}

message("Candidate regions: ", nrow(dmrs))
## Candidate regions: 390                                                                                                                                                               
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

colnames(region_meth) <- rownames(pd)

dmrs$meth_low_pct  <- 100 * rowMeans(region_meth[, !is_high, drop = FALSE],
                                     na.rm = TRUE)
dmrs$meth_high_pct <- 100 * rowMeans(region_meth[,  is_high, drop = FALSE],
                                     na.rm = TRUE)
dmrs$diff_pct      <- dmrs$meth_high_pct - dmrs$meth_low_pct
dmrs$direction     <- ifelse(dmrs$diff_pct > 0, "hyper", "hypo")

## human-readable chromosome, for the CSV and the figures. dmrs$chr
## keeps the accession so the GRanges and BED below stay valid.
dmrs$chrom <- unname(chr_map[dmrs$chr])
stopifnot(!anyNA(dmrs$chrom))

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
message("  hypomethylated  in high-PCB: ", sum(dmrs$diff_pcgt < 0))
message("Region width (bp): median ", stats::median(dmrs$length))
message("CpGs per region  : median ", stats::median(dmrs$nCG))
message("|difference|     : median ", round(stats::median(abs(dmrs$diff_pct)), 2),
        " pp, max ", round(max(abs(dmrs$diff_pct)), 2), " pp")

## --- Candidate summary ---
## Regions          : 390
##   hypermethylated in high-PCB: 88
##   hypomethylated  in high-PCB: 302
## Region width (bp): median 196.5
## CpGs per region  : median 4
## |difference|     : median 11.84 pp, max 33.7 pp

message("\nTop 20 candidates by |areaStat|:")
print(utils::head(dmrs[, c("rank", "chrom", "start", "end", "nCG",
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
## 8. PLOTS
## -----------------------------------------------------------------------------

## -- Effect size against evidence ----
## Candidates in the upper corners -- large areaStat AND a methylation
## difference worth measuring -- are the ones to follow up.
p_vol <- ggplot(dmrs, aes(x = diff_pct, y = abs(areaStat))) +
  geom_point(aes(size = nCG), alpha = 0.55, colour = "grey25") +
  geom_vline(xintercept = 0, colour = "grey50", size = 0.3) +
  scale_size_continuous(range = c(0.8, 3.5)) +
  labs(x = "Methylation difference, high - low PCB (percentage points)",
       y = "|areaStat|", size = "CpGs",
       title = "Candidate DMRs",
       subtitle = paste0(nrow(dmrs), " regions at CpG p < ", p_threshold)) +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank())
ggsave(file.path(out_dir, "candidate_DMRs.pdf"), p_vol,
       width = 7, height = 5.5)

## -- Per-sample methylation at the top candidates ----
## Every animal is drawn, so a region that looks significant only
## because one individual is extreme is obvious on sight.
## Check this before committing to any marker.
n_show <- min(20, nrow(dmrs))
top_long <- do.call(rbind, lapply(seq_len(n_show), function(i) {
  data.frame(
    region = factor(paste0("DMR", dmrs$rank[i], " (", dmrs$chr[i], ":",
                           dmrs$start[i], ")")),
    sample = colnames(region_meth),
    meth   = 100 * region_meth[i, ],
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
       width = 11, height = 12)

## -----------------------------------------------------------------------------
## RECORD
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
             n_regions      = nrow(dmrs)),
        file.path(out_dir, "run_parameters.rds"))

writeLines(capture.output(sessionInfo()),
           file.path(out_dir, "sessionInfo.txt"))

message("\nDone. Results in: ", out_dir)
