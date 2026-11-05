## =============================================================================
## R03_globalMethylation.R -- global (genome-wide average) methylation test
## Nov 2026
##
## QUESTION: does overall DNA methylation differ between high- and low-PCB
##           males, after adjusting for age class?
##
## WHY THIS COMPLEMENTS THE DMR ANALYSIS
##   dmrseq asks "is any particular region differentially methylated?" and so
##   pays a large multiple-testing cost. This script asks a single question
##   with a single test, so it has far more power -- at the price of only
##   being able to detect a shift in the genome-wide average. The two are
##   different questions, not stricter and looser versions of one question.
##
## PRE-SPECIFICATION
##   Primary outcome : coverage-weighted global methylation.
##   Secondary       : unweighted mean of per-CpG methylation proportions.
##   Model           : global ~ PCB + AgeGroup  (same design as R02).
##   Only these two outcomes are tested. Nothing else is added afterwards.
##
## Input : the bs_filt cache built by R02_dmrseq.R.
## Output: dataOut/global/ -- test results, a figure, a power statement.
## =============================================================================

source(here::here("scripts/R00_common.R"))

out_dir <- here("dataOut/global")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


## -----------------------------------------------------------------------------
## 1. LOAD THE FILTERED CpG SET
## -----------------------------------------------------------------------------
## Same 26.3M CpGs and same 22 males as the dmrseq analysis. Left on disk:
## this script sweeps the matrices only twice, so HDF5 streaming is fine and
## uses a fraction of the memory.

bs <- load_bs_filt(in_memory = FALSE)
cd <- as.data.frame(pData(bs))

message("\n--- Design ---")
print(table(PCB = cd$PCB, AgeGroup = cd$AgeGroup))


## -----------------------------------------------------------------------------
## 2. COMPUTE PER-SAMPLE GLOBAL METHYLATION   [CACHED]
## -----------------------------------------------------------------------------
## Two summaries, both one number per sample.
##
## (a) Coverage-WEIGHTED (primary): total methylated reads / total reads.
##     This is what "global methylation level" normally means in the BS-seq
##     literature. Deeply covered CpGs contribute more, which is desirable --
##     they are measured more precisely.
##
## (b) UNWEIGHTED (secondary): mean across CpGs of (meth / total) at that CpG.
##     Every CpG counts equally regardless of depth. Reported because the
##     weighted version could in principle be swayed by a subset of very
##     deeply covered sites.
##
## colSums2/colMeans2 stream the HDF5 matrices in chunks rather than loading
## them, so peak memory stays low.

glob <- cached_rds("global_methylation", {

  M   <- bsseq::getCoverage(bs, type = "M")     # methylated read counts
  Cov <- bsseq::getCoverage(bs, type = "Cov")   # total read counts

  weighted <- DelayedMatrixStats::colSums2(M) /
              DelayedMatrixStats::colSums2(Cov)

  ## getMeth(type = "raw") is the elementwise M/Cov proportion. Every CpG has
  ## coverage >= min_cov in every sample by construction, so there are no NAs.
  unweighted <- DelayedMatrixStats::colMeans2(
    bsseq::getMeth(bs, type = "raw")
  )

  data.frame(
    sample     = rownames(cd),
    weighted   = weighted,
    unweighted = unweighted,
    total_cov  = DelayedMatrixStats::colSums2(Cov)
  )
})

## Join on the covariates.
d <- cbind(glob, cd[, c("PCB", "AgeGroup", "conc", "log_conc", "Year")])

message("\n--- Global methylation per sample ---")
print(d[, c("sample", "PCB", "AgeGroup", "weighted", "unweighted")],
      digits = 4)

write.csv(d, file.path(out_dir, "global_methylation_per_sample.csv"),
          row.names = FALSE)


## -----------------------------------------------------------------------------
## 3. THE TEST
## -----------------------------------------------------------------------------
## A linear model on 22 observations. The response is a mean over tens of
## millions of CpGs, so it is effectively continuous and well behaved; no
## transformation or beta regression is needed at this scale.
##
## The coefficient of interest is PCBhigh: the difference in global
## methylation between high- and low-PCB males, holding age class constant.

fit_and_report <- function(response, label) {

  f   <- stats::as.formula(paste(response, "~ PCB + AgeGroup"))
  m   <- stats::lm(f, data = d)
  s   <- summary(m)
  ci  <- stats::confint(m)

  est <- stats::coef(m)["PCBhigh"]
  se  <- stats::coef(s)["PCBhigh", "Std. Error"]
  p   <- stats::coef(s)["PCBhigh", "Pr(>|t|)"]

  ## MINIMUM DETECTABLE EFFECT, in percentage points.
  ## With the observed residual variability, the smallest PCB difference this
  ## design could have detected with 80% power at a two-sided alpha of 0.05.
  ## This is what turns a null result into an informative one: it says what
  ## the study could and could not have seen.
  dfree <- m$df.residual
  mde   <- (stats::qt(0.975, dfree) + stats::qt(0.80, dfree)) * se

  message("\n=== ", label, " ===")
  print(s)
  message("PCB effect (high - low): ", round(100 * est, 3), " pp")
  message("  95% CI: ", round(100 * ci["PCBhigh", 1], 3), " to ",
          round(100 * ci["PCBhigh", 2], 3), " pp")
  message("  p = ", signif(p, 3))
  message("  Minimum detectable difference at 80% power: +/- ",
          round(100 * mde, 3), " pp")

  data.frame(
    outcome      = label,
    mean_low     = mean(d[[response]][d$PCB == "low"]),
    mean_high    = mean(d[[response]][d$PCB == "high"]),
    effect_pp    = 100 * est,
    ci_low_pp    = 100 * ci["PCBhigh", 1],
    ci_high_pp   = 100 * ci["PCBhigh", 2],
    p_value      = p,
    mde_80pct_pp = 100 * mde,
    row.names    = NULL
  )
}

res_w <- fit_and_report("weighted",   "PRIMARY: coverage-weighted global methylation")
res_u <- fit_and_report("unweighted", "SECONDARY: unweighted mean per-CpG methylation")

results <- rbind(res_w, res_u)
write.csv(results, file.path(out_dir, "global_methylation_tests.csv"),
          row.names = FALSE)


## -----------------------------------------------------------------------------
## 4. FIGURE
## -----------------------------------------------------------------------------
## Every animal plotted, not a bar of means: with n = 22 the reader should be
## able to see the spread and whether any single sample drives the comparison.
## Age class is shown by shape, since it is in the model.

p_glob <- ggplot(d, aes(x = PCB, y = 100 * weighted)) +
  geom_boxplot(width = 0.45, outlier.shape = NA, colour = "grey50") +
  geom_jitter(aes(shape = AgeGroup), width = 0.12, height = 0,
              size = 2.6, alpha = 0.85) +
  labs(x = "PCB exposure group",
       y = "Global CpG methylation (%)",
       shape = "Age class",
       title = "Global methylation by PCB exposure",
       subtitle = paste0("n = ", nrow(d), " males; ",
                         format(nrow(bs), big.mark = ","),
                         " CpGs covered >=", min_cov,
                         "x in all samples")) +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank())

ggsave(file.path(out_dir, "global_methylation.pdf"), p_glob,
       width = 6, height = 5)


## -- Exposure-response view -------------------------------------------------
## The same data against the continuous PCB concentration. Not a formal test
## (that is the pre-specified continuous dmrseq sensitivity analysis), but a
## dose-response trend here would be more persuasive than a group difference,
## and its absence is equally informative.

p_dose <- ggplot(d, aes(x = conc, y = 100 * weighted)) +
  geom_point(aes(shape = AgeGroup, colour = PCB), size = 2.6) +
  scale_x_log10() +
  labs(x = "PCB concentration (log scale)",
       y = "Global CpG methylation (%)",
       shape = "Age class", colour = "PCB group",
       title = "Global methylation vs PCB concentration") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank())

ggsave(file.path(out_dir, "global_methylation_dose.pdf"), p_dose,
       width = 6.5, height = 5)


## -----------------------------------------------------------------------------
## 5. SESSION RECORD
## -----------------------------------------------------------------------------

writeLines(capture.output(sessionInfo()),
           file.path(out_dir, "sessionInfo.txt"))

message("\nDone. Results in: ", out_dir)
