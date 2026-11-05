## =============================================================================
## R04_promoterEdgeR.R -- promoter-level differential methylation with edgeR
## Nov 2026
##
## QUESTION: is methylation at gene promoters associated with PCB exposure,
##           adjusting for age class?
##
## WHY THIS COMPLEMENTS THE DMR ANALYSIS
##   dmrseq searches the whole genome for regions it discovers from the data,
##   which means ~1200 candidate regions drawn from 26 million CpGs. Here the
##   regions are defined in ADVANCE from the gene annotation -- roughly 20k
##   promoters -- so the multiple-testing burden is far smaller and the test
##   is correspondingly more powerful. It also tests a biologically specific
##   hypothesis: promoter methylation is the form most directly linked to
##   transcriptional silencing.
##
##   The trade-off is that it can only find what it looks at. A real DMR in an
##   intron or an enhancer is invisible here.
##
## METHOD: the edgeR BS-seq workflow of Chen, Pal, Visvader & Smyth (2017),
##   F1000Research 6:2055. Methylated and unmethylated read counts are
##   modelled jointly with a negative binomial GLM; modelMatrixMeth() builds
##   a design with one intercept per sample (absorbing coverage differences)
##   plus the covariate effects on the methylated fraction.
##
## Install once:
##   BiocManager::install(c("edgeR", "rtracklayer"))
##
## Input : the bs_filt cache built by R02_dmrseq.R, and the RefSeq GFF.
## Output: dataOut/promoters/ -- results table, QC and volcano plots.
## =============================================================================

source(here::here("scripts/R00_common.R"))

suppressPackageStartupMessages({
  library(edgeR)
  library(rtracklayer)
})

out_dir <- here("dataOut/promoters")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


## -- Parameters (all the knobs in one place) --------------------------------

## Promoter window relative to the transcription start site. 2 kb upstream to
## 500 bp downstream is a common definition and captures the CpG-island
## promoters where methylation is most informative.
prom_upstream   <- 2000
prom_downstream <- 500

## A promoter must contain at least this many measured CpGs to be tested.
## Fewer than 5 and the regional estimate is dominated by single-site noise.
min_cpgs_per_promoter <- 5

## A promoter must have at least this much total coverage in EVERY sample.
## With 5 CpGs at >=5x the floor is already 25, so this mainly removes
## promoters that are only just scraping the CpG threshold.
min_total_cov_per_sample <- 30


## -----------------------------------------------------------------------------
## 1. LOAD THE FILTERED CpG SET
## -----------------------------------------------------------------------------

bs <- load_bs_filt(in_memory = FALSE)
cd <- as.data.frame(pData(bs))

message("\n--- Design ---")
print(table(PCB = cd$PCB, AgeGroup = cd$AgeGroup))


## -----------------------------------------------------------------------------
## 2. BUILD THE PROMOTER REGIONS FROM THE GFF   [CACHED]
## -----------------------------------------------------------------------------
## One promoter per gene, taken from the gene feature's TSS. Using genes
## rather than every transcript keeps the test count down and makes the
## results directly interpretable per gene; the cost is that alternative
## promoters are missed.

promoters_gr <- cached_rds("promoters_gr", {

  message("Reading gene annotation...")
  genes <- rtracklayer::import(gff_file, feature.type = "gene")

  ## Protein-coding genes only. Non-coding biotypes (tRNA, pseudogene, ...)
  ## have less well-defined promoters and add tests without adding much
  ## interpretable biology.
  if ("gene_biotype" %in% names(mcols(genes))) {
    genes <- genes[genes$gene_biotype == "protein_coding"]
  } else {
    warning("No gene_biotype in the GFF -- keeping all gene features.")
  }
  message("Protein-coding genes: ", length(genes))

  ## Restrict to the assembled chromosomes, matching the CpG filtering in R02.
  genes <- genes[as.character(seqnames(genes)) %in% main_chromosomes()]
  message("On assembled chromosomes: ", length(genes))

  ## promoters() is strand-aware: it takes the TSS as start() on the plus
  ## strand and end() on the minus strand, so the window is always upstream
  ## of the gene in the direction of transcription.
  prom <- GenomicRanges::promoters(genes,
                                   upstream   = prom_upstream,
                                   downstream = prom_downstream)

  ## A promoter window near a sequence start can run off the edge; trim it.
  prom <- GenomicRanges::trim(prom)

  ## Carry a readable gene symbol through to the results table.
  sym <- if ("gene" %in% names(mcols(prom))) {
    as.character(prom$gene)
  } else if ("Name" %in% names(mcols(prom))) {
    as.character(prom$Name)
  } else {
    rep(NA_character_, length(prom))
  }
  mcols(prom) <- S4Vectors::DataFrame(gene = sym)

  prom
})

message("Promoter windows: ", length(promoters_gr))

## SANITY CHECK: the GFF and the coverage files must use the same sequence
## names. Both come from the same RefSeq assembly, so they should -- but a
## silent mismatch here would produce zero counts everywhere rather than an
## error, which is much harder to spot.
shared <- intersect(as.character(unique(seqnames(promoters_gr))),
                    as.character(unique(seqnames(bs))))
if (length(shared) == 0) {
  stop("No sequence names shared between the GFF and the methylation data. ",
       "GFF example: ", as.character(seqnames(promoters_gr))[1],
       " / data example: ", as.character(seqnames(bs))[1])
}
message("Sequences shared between annotation and data: ", length(shared))


## -----------------------------------------------------------------------------
## 3. AGGREGATE READ COUNTS PER PROMOTER   [CACHED]
## -----------------------------------------------------------------------------
## For each promoter and each sample, sum the methylated and total read counts
## over all CpGs inside the window. Summing COUNTS (not averaging
## proportions) is what lets edgeR weight each promoter by how well it was
## actually measured.

counts_list <- cached_rds("promoter_counts", {

  message("Summing read counts per promoter (this takes a few minutes)...")

  ## what = "perRegionTotal" gives a regions x samples matrix of summed counts.
  Me  <- bsseq::getCoverage(bs, regions = promoters_gr, type = "M",
                            what = "perRegionTotal")
  Cov <- bsseq::getCoverage(bs, regions = promoters_gr, type = "Cov",
                            what = "perRegionTotal")

  ## Number of measured CpGs per promoter, for filtering.
  nCpG <- GenomicRanges::countOverlaps(promoters_gr, SummarizedExperiment::rowRanges(bs))

  list(Me = as.matrix(Me), Cov = as.matrix(Cov), nCpG = nCpG)
})

Me   <- counts_list$Me
Cov  <- counts_list$Cov
nCpG <- counts_list$nCpG

## getCoverage returns NA for a region containing no CpGs at all; treat as 0.
Me[is.na(Me)]   <- 0
Cov[is.na(Cov)] <- 0
colnames(Me)  <- rownames(cd)
colnames(Cov) <- rownames(cd)


## -----------------------------------------------------------------------------
## 4. FILTER PROMOTERS
## -----------------------------------------------------------------------------
## Done BEFORE testing and without reference to the PCB groups, so it cannot
## bias the comparison.

keep <- nCpG >= min_cpgs_per_promoter &
        DelayedMatrixStats::rowMins(Cov) >= min_total_cov_per_sample

message("\n--- Promoter filtering ---")
message("Promoters with >=", min_cpgs_per_promoter, " CpGs and >=",
        min_total_cov_per_sample, "x in all samples: ",
        sum(keep), " / ", length(keep))

Me   <- Me[keep, , drop = FALSE]
Cov  <- Cov[keep, , drop = FALSE]
prom <- promoters_gr[keep]
nCpG <- nCpG[keep]

if (nrow(Me) < 100) {
  stop("Only ", nrow(Me), " promoters passed filtering -- check the ",
       "annotation and the coverage thresholds before going further.")
}


## -----------------------------------------------------------------------------
## 5. ASSEMBLE THE edgeR OBJECT
## -----------------------------------------------------------------------------
## The edgeR methylation workflow needs TWO columns per sample, interleaved:
##   sample1_Me, sample1_Un, sample2_Me, sample2_Un, ...
## modelMatrixMeth() relies on that ordering.

n  <- ncol(Me)
Un <- Cov - Me

cnt <- matrix(0L, nrow = nrow(Me), ncol = 2 * n)
cnt[, seq(1, 2 * n, by = 2)] <- as.integer(Me)   # methylated
cnt[, seq(2, 2 * n, by = 2)] <- as.integer(Un)   # unmethylated
colnames(cnt) <- paste0(rep(colnames(Me), each = 2), c("_Me", "_Un"))

## Per-promoter annotation carried through to the results.
gene_info <- data.frame(
  gene   = prom$gene,
  chr    = as.character(seqnames(prom)),
  start  = start(prom),
  end    = end(prom),
  strand = as.character(strand(prom)),
  nCpG   = nCpG,
  stringsAsFactors = FALSE
)

y <- edgeR::DGEList(counts = cnt, genes = gene_info)

## LIBRARY SIZES: both columns of a sample are given that sample's TOTAL
## coverage, not the column sum. This is the key step in the Chen et al.
## workflow -- it makes the Me and Un columns of a sample share one offset,
## so the model estimates the methylated PROPORTION rather than being
## confounded by how deeply each sample was sequenced.
total_cov <- colSums(Cov)
y$samples$lib.size <- rep(total_cov, each = 2)

## No TMM normalisation: methylation proportions are already internally
## normalised by the Me/Un pairing, and composition bias does not apply.


## -----------------------------------------------------------------------------
## 6. DESIGN AND TEST
## -----------------------------------------------------------------------------
## Same design as the dmrseq analysis: PCB tested, age class adjusted for.
## modelMatrixMeth() expands it into the per-sample intercepts plus the
## covariate effects on methylation.

design_samples <- stats::model.matrix(~ PCB + AgeGroup, data = cd)
design <- edgeR::modelMatrixMeth(design_samples)

message("\n--- Design matrix columns ---")
print(colnames(design))

## The PCB coefficient must exist by the name we expect, or the wrong
## hypothesis would be tested silently.
coef_name <- "PCBhigh"
if (!coef_name %in% colnames(design)) {
  stop("Coefficient '", coef_name, "' not in the design. Columns are: ",
       paste(colnames(design), collapse = ", "))
}

## trend = "none": edgeR's default trends dispersion against abundance, which
## is appropriate for RNA-seq. For methylation, abundance is sequencing depth
## rather than expression, so a trend would model an artefact.
y   <- edgeR::estimateDisp(y, design, trend = "none")
fit <- edgeR::glmFit(y, design)
lrt <- edgeR::glmLRT(fit, coef = coef_name)

message("Common dispersion: ", round(y$common.dispersion, 4))

tt <- edgeR::topTags(lrt, n = Inf, sort.by = "PValue")$table


## -----------------------------------------------------------------------------
## 7. ADD AN INTERPRETABLE EFFECT SIZE
## -----------------------------------------------------------------------------
## edgeR's logFC here is a log2 odds ratio of methylated to unmethylated
## reads, which is correct for the model but hard to read. The observed
## difference in mean methylation percentage is what belongs in a paper.

meth_prop <- Me / Cov
mean_low  <- rowMeans(meth_prop[, cd$PCB == "low",  drop = FALSE])
mean_high <- rowMeans(meth_prop[, cd$PCB == "high", drop = FALSE])

obs <- data.frame(
  row_id        = rownames(Me),
  meth_low_pct  = 100 * mean_low,
  meth_high_pct = 100 * mean_high,
  diff_pct      = 100 * (mean_high - mean_low),
  stringsAsFactors = FALSE
)

## topTags reorders rows, so join by row name rather than assuming order.
tt$row_id <- rownames(tt)
tt <- merge(tt, obs, by = "row_id", all.x = TRUE, sort = FALSE)
tt <- tt[order(tt$PValue), ]

message("\n--- Results ---")
message("Promoters tested       : ", nrow(tt))
message("Significant at FDR<0.05: ", sum(tt$FDR < 0.05))
message("Significant at FDR<0.10: ", sum(tt$FDR < 0.10))
message("Nominally p<0.05       : ", sum(tt$PValue < 0.05),
        "  (chance expectation: ", round(0.05 * nrow(tt)), ")")
message("Smallest FDR           : ", signif(min(tt$FDR), 3))

message("\nTop 15 promoters by p-value:")
print(utils::head(
  tt[, c("gene", "chr", "start", "nCpG", "meth_low_pct",
         "meth_high_pct", "diff_pct", "PValue", "FDR")], 15),
  digits = 3, row.names = FALSE)

write.csv(tt, file.path(out_dir, "promoter_edgeR_all.csv"), row.names = FALSE)
write.csv(tt[tt$FDR < 0.05, ],
          file.path(out_dir, "promoter_edgeR_FDR05.csv"), row.names = FALSE)


## -----------------------------------------------------------------------------
## 8. DIAGNOSTIC AND RESULT PLOTS
## -----------------------------------------------------------------------------

## -- 8a. P-value histogram --------------------------------------------------
## The single most informative plot for a null result. Under no true effect
## the bars should be flat; a spike near zero indicates real signal, and a
## slope towards 1 suggests the model is conservative or misspecified.
p_hist <- ggplot(tt, aes(x = PValue)) +
  geom_histogram(binwidth = 0.025, boundary = 0,
                 fill = "grey40", colour = "white") +
  geom_hline(yintercept = nrow(tt) * 0.025, linetype = "dashed",
             colour = "firebrick") +
  labs(x = "p-value", y = "Promoters",
       title = "Promoter-level p-value distribution",
       subtitle = "Dashed line = uniform (no-effect) expectation") +
  theme_minimal(base_size = 12)
ggsave(file.path(out_dir, "QC_pvalue_histogram.pdf"), p_hist,
       width = 6.5, height = 4.5)

## -- 8b. Volcano ------------------------------------------------------------
## Methylation difference in percentage points against significance, so both
## effect size and evidence are visible at once.
tt$sig <- ifelse(tt$FDR < 0.05, "FDR < 0.05", "n.s.")

p_volc <- ggplot(tt, aes(x = diff_pct, y = -log10(PValue))) +
  geom_point(aes(colour = sig), alpha = 0.5, size = 1.1) +
  scale_colour_manual(values = c("FDR < 0.05" = "firebrick",
                                 "n.s." = "grey65")) +
  geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.3) +
  labs(x = "Methylation difference, high - low PCB (percentage points)",
       y = expression(-log[10](p)),
       colour = NULL,
       title = "Promoter methylation vs PCB exposure",
       subtitle = paste0(nrow(tt), " promoters; adjusted for age class")) +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank())
ggsave(file.path(out_dir, "volcano.pdf"), p_volc, width = 7, height = 5.5)

## -- 8c. MDS of promoter methylation ---------------------------------------
## Does any global structure separate the PCB groups at promoters? This is the
## promoter-level counterpart of the genome-wide PCA in R02.
mds_df <- cached_rds("promoter_mds", {
  lm_prop <- log2((Me + 1) / (Un + 1))          # logit-like, NA-safe
  pc      <- stats::prcomp(t(lm_prop), scale. = FALSE)
  vp      <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
  data.frame(sample = rownames(cd), PC1 = pc$x[, 1], PC2 = pc$x[, 2],
             PCB = cd$PCB, AgeGroup = cd$AgeGroup,
             var1 = vp[1], var2 = vp[2])
})

p_mds <- ggplot(mds_df, aes(PC1, PC2, colour = PCB, shape = AgeGroup)) +
  geom_point(size = 3) +
  geom_text(aes(label = sample), vjust = -1, size = 3, show.legend = FALSE) +
  labs(x = paste0("PC1 (", mds_df$var1[1], "%)"),
       y = paste0("PC2 (", mds_df$var2[1], "%)"),
       title = "Promoter methylation structure") +
  theme_minimal(base_size = 12)
ggsave(file.path(out_dir, "QC_promoter_pca.pdf"), p_mds,
       width = 7, height = 6)


## -----------------------------------------------------------------------------
## 9. SESSION RECORD
## -----------------------------------------------------------------------------

writeLines(capture.output(sessionInfo()),
           file.path(out_dir, "sessionInfo.txt"))

saveRDS(list(prom_upstream            = prom_upstream,
             prom_downstream          = prom_downstream,
             min_cpgs_per_promoter    = min_cpgs_per_promoter,
             min_total_cov_per_sample = min_total_cov_per_sample,
             n_promoters_tested       = nrow(tt),
             n_samples                = ncol(Me),
             common_dispersion        = y$common.dispersion),
        file.path(out_dir, "run_parameters.rds"))

message("\nDone. Results in: ", out_dir)
