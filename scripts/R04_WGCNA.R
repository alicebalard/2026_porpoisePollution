## =============================================================================
## R04_WGCNA.R -- co-methylation network, module-PCB association, and whether
##                the DMRs/DMSs cluster into particular modules
## A. Balard
## Dec 2026
##
## METHOD
##   Regions are CpG clusters as defined by Comethyl (Mordaunt et al. 2022,
##   Brief Bioinform 23:bbab554), i.e. runs of >= 3 CpGs separated by <= 150 bp.
##   Network construction follows WGCNA (Langfelder & Horvath 2008).
##
## INPUT   gitignore/cache/bs_filt, dataIn metadata, dataIn/sequence_report.tsv,
##         reference GFF, dataOut/dss/*.csv
## OUTPUT  dataOut/wgcna/
##
## CHANGES SINCE RUN 115619
##   (1) Robustness of every module-trait correlation: Spearman alongside
##       Pearson, and a full leave-one-animal-out range (section 9).
##   (2) Gene annotation of all network regions, and of the hub clusters of the
##       PCB-associated modules (section 11).
##   (3) Per-DMR test of whether the PCB effect survives adjustment for each
##       animal's global methylation (section 12).
##   (4) Threshold-sensitivity table moved BEFORE the coverage filter, so it is
##       no longer vacuous, and made ~12x faster.
##   Plus: readable chromosome names in every output; correct DMR count;
##   correct feature label in the module-enrichment message.
## =============================================================================

suppressPackageStartupMessages({
  library(here); library(data.table); library(readxl)
  library(GenomicRanges); library(bsseq); library(HDF5Array)
  library(rtracklayer)
  library(WGCNA); library(ggplot2)
})

if (as.integer(Sys.getenv("NSLOTS", "1")) > 1){
  WGCNA::enableWGCNAThreads(nThreads = as.integer(Sys.getenv("NSLOTS", "1")))
}

options(stringsAsFactors = FALSE)
set.seed(1234)

## -- Progress reporting -------------------------------------------------------
## One line per step, with a clock and elapsed minutes, so the .o log reads as a
## narrative of what the job is doing.

.t0 <- Sys.time()
step <- function(n, msg)
  message("\n[", format(Sys.time(), "%H:%M:%S"), " | +",
          sprintf("%5.1f min", as.numeric(difftime(Sys.time(), .t0, units = "mins"))),
          "]  STEP ", n, " -- ", msg)
note <- function(...) message("    ", ...)

## -- Paths --------------------------------------------------------------------

cache_dir <- here("gitignore/cache")
meta_file <- here("dataIn/Table1_sample_metadataFINAL.xlsx")
seqrep_file <- here("dataIn/sequence_report.tsv")
ref_dir   <- "/myriadfs/home/ucbt021/Scratch/porpoise_data/reference"
gff_file  <- file.path(ref_dir, "GCF_963924675.1_mPhoPho1.1_genomic.gff.gz")
dmr_file  <- here("dataOut/dss/dss_candidate_DMRs.csv")
dml_file  <- here("dataOut/dss/dss_DML_per_sample.csv")
out_dir   <- here("dataOut/wgcna")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## -- Parameters ---------------------------------------------------------------

## Region definition (Comethyl defaults)
min_cpg_region <- 3L
max_gap        <- 150L

## Region filters
min_cov_region <- 100L     # 1,153,631 regions, reliability ~0.5
target_n_reg   <- 100000L
max_block      <- 20000L

## Network. "signed hybrid" keeps the sign of correlation without wasting
## resolution on negatives. WGCNA's FAQ table gives power 8 for a signed
## hybrid network with 20-30 samples when scale-free fit never reaches 0.8,
## which with n = 22 it usually will not.
network_type   <- "signed hybrid"
fallback_power <- 8L
min_module     <- 30L
merge_height   <- 0.25

n_perm <- 10000L

## Gene annotation (same windows and precedence rules as R03, so the two
## scripts assign the same gene to the same coordinate).
prom_up     <- 1500
prom_down   <- 500
max_dist_bp <- 10000

## Hub definition for section 11. A "hub cluster" is >= 3 hub regions within
## 100 kb of each other -- a local co-methylated block, like the one at
## NC_089227.1:68.39-68.43 Mb in run 115619.
hub_kme          <- 0.70
hub_top_n        <- 25L
hub_cluster_gap  <- 100000L
hub_cluster_min  <- 3L
hub_module_p     <- 0.10    # modules taken forward to hub annotation

## Section 12 must reproduce R02's model, which was  ~ PCB + AgeGroup  with PCB
## the high/low factor. `juvenile` below is the 0/1 indicator of that same
## two-level AgeGroup factor, so the two fits are identical.
## PCB enters as the BINARY variable, because that is the contrast that called
## these DMRs. Set dmr_pcb_var to "PCB_log" to repeat the test on dose instead.
dmr_pcb_var     <- "PCB_high"
dmr_base_covars <- c("juvenile")

dmr_min_cov     <- 50L      # per-animal read depth required across a whole DMR

pcb_conc_col <- "PCBConcentration"

## -----------------------------------------------------------------------------
## 1. SAMPLES AND TRAITS
## -----------------------------------------------------------------------------
## Continuous PCB as primary test. Concentrations are strongly right-skewed, so
## we use log10. The binary variable is kept only as a consistency check
## against R02.

step(1, "Loading the 22 animals, their PCB concentrations and their ages.")

bs <- HDF5Array::loadHDF5SummarizedExperiment(file.path(cache_dir, "bs_filt"))
meta <- as.data.frame(readxl::read_excel(meta_file))
pd   <- meta[match(as.character(pData(bs)$sample), as.character(meta$sample)), ]
stopifnot(!anyNA(pd$sample), nrow(pd) == ncol(bs))
rownames(pd) <- paste0("S", pd$sample)

note("Samples: ", ncol(bs), " | CpGs: ", format(nrow(bs), big.mark = ","))
print(table(PCB = pd$PCB, AgeGroup = pd$AgeGroup))

##      AgeGroup
## CB    adult juvenile
##  high    10        2
##  low      6        4

## -----------------------------------------------------------------------------
## 2. CHROMOSOME TABLE AND GENE MODELS
## -----------------------------------------------------------------------------
## Loaded up front so that every table this script writes carries a readable
## chromosome name, not a RefSeq accession. Gene models are the same subset R03
## uses: protein-coding, assembled chromosomes, one record per unique symbol.

step(2, "Reading the chromosome name table and the protein-coding gene models.")

seqrep <- data.table::fread(seqrep_file, sep = "\t", header = TRUE)
data.table::setnames(seqrep, make.names(names(seqrep)))
chr_tab <- seqrep[seqrep$Role == "assembled-molecule",
                  .(refseq = RefSeq.seq.accession,
                    chrom  = as.character(Chromosome.name),
                    len    = as.numeric(Seq.length))]
main_chroms <- chr_tab$refseq
chr_map     <- setNames(chr_tab$chrom, chr_tab$refseq)
note("Assembled chromosomes: ", length(main_chroms))

genes <- rtracklayer::import(gff_file, feature.type = "gene")
if ("gene_biotype" %in% names(mcols(genes)))
  genes <- genes[genes$gene_biotype == "protein_coding"]
genes <- genes[as.character(seqnames(genes)) %in% main_chroms]

gene_symbol <- if ("gene" %in% names(mcols(genes))) as.character(genes$gene) else
                                                    as.character(genes$Name)
geneDesc <- data.frame(Name = gene_symbol,
                       description = as.character(genes$description))
geneDesc <- geneDesc[!duplicated(geneDesc$Name), ]

mcols(genes) <- S4Vectors::DataFrame(symbol = gene_symbol)
genes <- genes[!is.na(genes$symbol) & genes$symbol != ""]
genes <- genes[!duplicated(genes$symbol)]
seqlevels(genes) <- GenomeInfoDb::seqlevelsInUse(genes)
proms <- GenomicRanges::trim(
  GenomicRanges::promoters(genes, upstream = prom_up, downstream = prom_down))
note("Protein-coding genes with a unique symbol: ", length(genes))

## Same precedence as R03: promoter beats gene body beats nearest-within-10kb.
annotate_gr <- function(gr) {
  ov_p <- suppressWarnings(GenomicRanges::findOverlaps(gr, proms))
  ov_g <- suppressWarnings(GenomicRanges::findOverlaps(gr, genes))
  nr   <- suppressWarnings(GenomicRanges::distanceToNearest(gr, genes))
  pg <- bg <- ng <- rep(NA_character_, length(gr)); nd <- rep(NA_integer_, length(gr))
  pg[S4Vectors::queryHits(ov_p)] <- genes$symbol[S4Vectors::subjectHits(ov_p)]
  bg[S4Vectors::queryHits(ov_g)] <- genes$symbol[S4Vectors::subjectHits(ov_g)]
  ng[S4Vectors::queryHits(nr)]   <- genes$symbol[S4Vectors::subjectHits(nr)]
  nd[S4Vectors::queryHits(nr)]   <- mcols(nr)$distance
  ag <- ifelse(!is.na(pg), pg, ifelse(!is.na(bg), bg,
        ifelse(!is.na(nd) & nd <= max_dist_bp, ng, NA_character_)))
  data.frame(
    chrom = unname(chr_map[as.character(seqnames(gr))]),
    start = start(gr), end = end(gr),
    assigned_gene = ag,
    assignment = ifelse(!is.na(pg), "promoter", ifelse(!is.na(bg), "gene_body",
                 ifelse(!is.na(ag), "nearby", "distal_intergenic"))),
    nearest_gene = ng, dist_to_gene = nd,
    geneDescription = geneDesc$description[match(ng, geneDesc$Name)])
}

## -----------------------------------------------------------------------------
## 3. REGIONS AND PER-REGION METHYLATION
## -----------------------------------------------------------------------------
## Comethyl's CpG-cluster definition. reduce(min.gapwidth) merges CpGs that
## are within max_gap of each other; we then keep clusters with enough CpGs.
## Clusters beat fixed tiles because a 1 kb window cuts CpG islands in half.

step(3, "Grouping the 26.3 million CpGs into co-methylated clusters.")

cpg_gr  <- bsseq::granges(bs)
clust   <- GenomicRanges::reduce(cpg_gr, min.gapwidth = max_gap)
regions <- clust[GenomicRanges::countOverlaps(clust, cpg_gr) >= min_cpg_region]
note("CpG clusters with >=", min_cpg_region, " CpGs and <=", max_gap,
     " bp gaps: ", format(length(regions), big.mark = ","))
## [run 115619] 2,115,627

step(4, "Pooling reads within each cluster to get one methylation value per cluster per animal.")

## Coverage-weighted region methylation = sum(M)/sum(Cov), the ML estimate
## under a shared binomial. Far less noisy than a mean of per-CpG ratios.
## Memory: realises only the CpGs inside regions, ~2.3 GB per integer matrix.
ov  <- GenomicRanges::findOverlaps(cpg_gr, regions)
grp <- rep(NA_integer_, length(cpg_gr))
grp[S4Vectors::queryHits(ov)] <- S4Vectors::subjectHits(ov)
keep <- !is.na(grp)

Msum <- rowsum(as.matrix(assay(bs, "M")[keep, , drop = FALSE]),   grp[keep])
Csum <- rowsum(as.matrix(assay(bs, "Cov")[keep, , drop = FALSE]), grp[keep])
regions <- regions[as.integer(rownames(Msum))]   # guarantee row alignment
colnames(Msum) <- colnames(Csum) <- rownames(pd)
invisible(gc())

## Global methylation and depth per animal -- needed as confounders below.
glob_meth  <- colSums(Msum) / colSums(Csum)
mean_depth <- colSums(Csum) / sum(keep)
note("Global methylation across animals: ",
     paste(round(range(glob_meth), 3), collapse = " - "))
note("Mean read depth across animals: ",
     paste(round(range(mean_depth), 1), collapse = " - "), "x")

## -----------------------------------------------------------------------------
## 4. THRESHOLD SENSITIVITY
## -----------------------------------------------------------------------------
## FIX (4). In run 115619 this block sat AFTER the coverage filter, so every
## covMin at or below the filter returned the same count and the table was
## uninterpretable. It now runs on the unfiltered clusters. Also vectorised:
## rowMins/rowSds are computed once rather than once per row of the grid.

step(5, "Counting how many clusters survive each combination of coverage and variability thresholds.")

cmin <- matrixStats::rowMins(Csum)
bsd  <- matrixStats::rowSds(Msum / Csum)
sens <- expand.grid(covMin = c(15, 30, 50, 100, 200, 400),
                    sdMin  = c(0, 0.02, 0.05, 0.10))
sens$n_regions <- mapply(function(cv, sv) sum(cmin >= cv & bsd >= sv),
                         sens$covMin, sens$sdMin)
print(sens, row.names = FALSE)
write.csv(sens, file.path(out_dir, "threshold_sensitivity.csv"), row.names = FALSE)
note("For reference, Comethyl kept 251,717 regions in 74 samples at sdMin = 0.05.")
rm(bsd); invisible(gc())

## -----------------------------------------------------------------------------
## 5. FILTER, TRANSFORM, SELECT
## -----------------------------------------------------------------------------

step(6, "Keeping only clusters covered deeply in every animal, then picking the most variable ones.")

ok <- cmin >= min_cov_region
note("Clusters with >=", min_cov_region, "x in every animal: ",
     format(sum(ok), big.mark = ","))
## [run 115619] 1,153,631

Msum <- Msum[ok, , drop = FALSE]
Csum <- Csum[ok, , drop = FALSE]
regions <- regions[ok]
rm(cmin); invisible(gc())

## M-values. Beta values are heteroscedastic (variance peaks at 0.5), so
## ranking betas by variance just finds the intermediate-methylation regions.
## The M-value is the log ratio of methylated to unmethylated reads.
beta <- Msum / Csum
mval <- log2((Msum + 1) / (Csum - Msum + 1))

## WGCNA's memory grows as the square of the number of features, so we must
## reduce. Variance selection MATCHED ON COVERAGE: observed variance = biology
## + binomial noise, and the noise term scales as 1/coverage, so a naive top-N
## selects badly measured regions and builds the network out of measurement
## error. Same trap as the CpG-count bias in R03, different axis: we bin on
## total coverage and take the most variable within each bin.
tot <- rowSums(Csum); v <- matrixStats::rowVars(mval)
bin <- cut(log10(tot), quantile(log10(tot), seq(0, 1, 0.05)), include.lowest = TRUE)
frac <- target_n_reg / length(v)
sel <- sort(unlist(lapply(split(seq_along(v), bin), function(i)
   i[order(v[i], decreasing = TRUE)][seq_len(max(1L, ceiling(length(i) * frac)))]),
   use.names = FALSE))
note("Selected ", length(sel), " clusters; median coverage ", round(median(tot[sel])),
     " vs ", round(median(tot)), " for all clusters (close = coverage matching worked).")

## Force-include every region containing a DMR or FDR-passing CpG, regardless
## of variance. A real effect with low between-animal spread would otherwise be
## filtered out, and section 10 is only valid if the DMR-containing regions are
## actually in the network.
dmr <- data.table::fread(dmr_file); dml <- data.table::fread(dml_file)
feat <- list(DMR = GRanges(dmr$chr, IRanges(dmr$start, dmr$end)),
             DML = GRanges(dml$chr, IRanges(dml$pos, dml$pos)))
known <- which(GenomicRanges::countOverlaps(regions, c(feat$DMR, feat$DML)) > 0)
note("Forcing in ", length(setdiff(known, sel)),
     " further clusters because they contain a DMR or an FDR-passing CpG.")
sel <- sort(union(sel, known))

datExpr <- t(mval[sel, , drop = FALSE])    # WGCNA wants samples in ROWS
colnames(datExpr) <- paste0(seqnames(regions)[sel], ":",
                            start(regions)[sel], "-", end(regions)[sel])
reg_sel  <- regions[sel]
beta_sel <- beta[sel, , drop = FALSE]
rownames(beta_sel) <- colnames(datExpr)    # section 11 indexes beta_sel by name
note("Network input: ", nrow(datExpr), " animals x ", ncol(datExpr), " clusters.")

## -----------------------------------------------------------------------------
## 6. SAMPLE QC AND PRINCIPAL COMPONENTS
## -----------------------------------------------------------------------------

step(7, "Checking whether any animal is an outlier, and what the main axes of variation are.")

pdf(file.path(out_dir, "sample_dendrogram.pdf"), width = 7, height = 5)
plot(hclust(dist(datExpr), method = "average"), cex = 0.8,
     main = "Sample clustering on region methylation", xlab = "", sub = "")
dev.off()

traits <- data.frame(
  PCB_log  = log10(pd[[pcb_conc_col]]),
  PCB_high = as.numeric(pd$PCB == "high"),
  juvenile = as.numeric(pd$AgeGroup == "juvenile"),
  global   = as.numeric(glob_meth),
  depth    = as.numeric(mean_depth),
  row.names = rownames(pd))

## comethyl removes top PCs as technical structure. Do NOT copy that blindly:
## in these animals PC1 is global methylation and PC4 carries the PCB signal,
## so removing PCs would delete the result. Hence 0.
n_pc_remove <- 0L

pca <- prcomp(datExpr, center = TRUE, scale. = FALSE)
note("Variance explained by PC1-5: ",
     paste0(round(100 * (pca$sdev^2 / sum(pca$sdev^2))[1:5], 1), "%", collapse = ", "),
     "  (noise floor with 22 animals is 4.8%)")
note("Correlation of each PC with the traits:")
print(round(cor(pca$x[, 1:5], traits), 2))

if (n_pc_remove > 0L) {
  datExpr <- WGCNA::removePrincipalComponents(datExpr, n = n_pc_remove)
  note("Removed top ", n_pc_remove, " PCs.")
} else note("No principal components removed, by design.")

## -----------------------------------------------------------------------------
## 7. NETWORK
## -----------------------------------------------------------------------------

step(8, "Choosing the soft-thresholding power on a 20,000-cluster subset.")

## The scale-free topology estimate is stable at that size and this turns hours
## into minutes.
set.seed(1234)
sft_sub <- sample(ncol(datExpr), min(20000, ncol(datExpr)))
sft <- WGCNA::pickSoftThreshold(datExpr[, sft_sub],
                                powerVector = c(1:10, seq(12, 30, 2)),
                                networkType = network_type, verbose = 0)
power <- sft$powerEstimate
if (is.na(power)) {
    power <- fallback_power
    note("Scale-free fit never reached the 0.8 threshold (expected at n = ",
         nrow(datExpr), "), so using WGCNA's tabulated default: power = ", power, ".")
} else note("Chosen power: ", power, ".")

step(9, "Building the co-methylation network and cutting it into modules.")

## Re-seeded here so module colours reproduce regardless of how many random
## draws the steps above happen to make.
set.seed(1234)
net <- WGCNA::blockwiseModules(
                  datExpr, power = power, networkType = network_type, TOMType = "signed",
                  corType = "bicor", maxPOutliers = 0.1, minModuleSize = min_module,
                  mergeCutHeight = merge_height, maxBlockSize = max_block,
                  numericLabels = TRUE, pamRespectsDendro = FALSE, saveTOMs = FALSE, verbose = 1)

mod <- WGCNA::labels2colors(net$colors); names(mod) <- colnames(datExpr)
note("Found ", length(setdiff(unique(mod), "grey")), " modules; ",
     sum(mod == "grey"), " of ", length(mod),
     " clusters (", round(100 * mean(mod == "grey")), "%) joined no module.")
print(sort(table(mod), decreasing = TRUE))

MEs <- WGCNA::orderMEs(WGCNA::moduleEigengenes(datExpr, colors = mod)$eigengenes)
MEs <- MEs[, colnames(MEs) != "MEgrey", drop = FALSE]

## -----------------------------------------------------------------------------
## 8. MODULE-TRAIT ASSOCIATION
## -----------------------------------------------------------------------------
## Confounders are printed in the SAME table on purpose. These animals have a
## dominant global-methylation axis; WGCNA will find it as a large module, and
## the only way to see that is to look at r_global beside r_PCB.

step(10, "Testing each module's eigengene against PCB, with age-stratified permutations.")

ME <- as.matrix(MEs)
r  <- cor(ME, traits, use = "pairwise.complete.obs")

## Exact null: modules were built without seeing PCB, so holding them fixed and
## shuffling the trait within age stratum is valid. p_fwer uses the maximum |r|
## per draw, which absorbs the multiple testing across modules.
shuf <- function(x, g) { for (l in unique(g)) { i <- which(g == l); x[i] <- sample(x[i]) }; x }
perm_p <- function(tr, M = ME) {
    obs <- abs(cor(M, tr)[, 1])
    nul <- replicate(n_perm, abs(cor(M, shuf(tr, pd$AgeGroup))[, 1]))
    list(p  = (1 + rowSums(nul >= obs)) / (1 + n_perm),
         fw = (1 + colSums(outer(matrixStats::colMaxs(nul), obs, ">="))) / (1 + n_perm))
}
pc <- perm_p(traits$PCB_log); pb <- perm_p(traits$PCB_high)

mt <- data.frame(
    module   = sub("^ME", "", colnames(ME)),
    n_region = as.integer(table(mod)[sub("^ME", "", colnames(ME))]),
    r_PCBlog = round(r[, "PCB_log"],  3), p_perm = round(pc$p,  4), p_fwer = round(pc$fw, 4),
    r_PCBbin = round(r[, "PCB_high"], 3), p_bin  = round(pb$p,  4),
    r_global = round(r[, "global"],   3),
    r_depth  = round(r[, "depth"],    3),
    r_age    = round(r[, "juvenile"], 3),
    row.names = NULL)

## PCB association with global methylation partialled out. If it survives, the
## module is locus-specific; if it vanishes, the module is reading out the
## overall shift reported elsewhere.
rp <- resid(lm(traits$PCB_log ~ traits$global))
mt$r_PCB_adjGlobal <- round(apply(ME, 2, function(m)
    cor(resid(lm(m ~ traits$global)), rp)), 3)

## -----------------------------------------------------------------------------
## 9. ROBUSTNESS: SPEARMAN AND LEAVE-ONE-ANIMAL-OUT      ## CHANGE (1)
## -----------------------------------------------------------------------------
## With n = 22 a single animal can carry a correlation. Two cheap checks:
##   Spearman  -- does the association survive if only the ORDER of PCB matters?
##                (log10 is monotone, so this equals Spearman on raw PCB.)
##   LOO       -- refit r 22 times, each time dropping one animal, and report
##                the weakest of those 22 values. If r_loo_weakest is close to
##                r, no single animal is responsible.
## Spearman is computed as Pearson on ranks. Permuting positions commutes with
## a global monotone transform, so the permutation null stays exact.

step(11, "Re-testing every module with Spearman and with each animal dropped in turn.")

ME_rank <- apply(ME, 2, rank)
ps <- perm_p(rank(traits$PCB_log), M = ME_rank)
mt$r_spear   <- round(cor(ME, traits$PCB_log, method = "spearman")[, 1], 3)
mt$p_spear   <- round(ps$p, 4)

loo <- vapply(seq_len(ncol(ME)), function(j)
  vapply(seq_len(nrow(ME)), function(i)
    cor(ME[-i, j], traits$PCB_log[-i]), numeric(1)),
  numeric(nrow(ME)))                       # 22 animals x n modules
colnames(loo) <- colnames(ME)
rownames(loo) <- rownames(pd)

## Weakest = the leave-one-out fit with the smallest |r|, i.e. the worst case.
wi <- apply(abs(loo), 2, which.min)
mt$r_loo_weakest  <- round(loo[cbind(wi, seq_len(ncol(loo)))], 3)
mt$r_loo_strongest<- round(loo[cbind(apply(abs(loo), 2, which.max), seq_len(ncol(loo)))], 3)
mt$loo_driver     <- rownames(loo)[wi]     # animal whose removal weakens r most

mt <- mt[order(mt$p_perm), ]
## Printed in two narrow blocks: 16 columns wrap unreadably in an SGE log.
## The full table goes to module_trait.csv.
message("\n--- Module-trait: PCB association ---")
print(mt[, c("module", "n_region", "r_PCBlog", "p_perm", "p_fwer",
             "r_PCBbin", "p_bin", "r_spear", "p_spear")], row.names = FALSE)
message("\n--- Module-trait: confounders and robustness ---")
print(mt[, c("module", "r_global", "r_depth", "r_age", "r_PCB_adjGlobal",
             "r_loo_weakest", "r_loo_strongest", "loo_driver")], row.names = FALSE)
write.csv(mt, file.path(out_dir, "module_trait.csv"), row.names = FALSE)
write.csv(data.frame(sample = rownames(loo), loo, check.names = FALSE),
          file.path(out_dir, "module_trait_leaveOneOut.csv"), row.names = FALSE)

## Checkpoint. Everything expensive (the network) is now built; a crash in a
## later section should not cost the whole run.
saveRDS(list(MEs = MEs, modules = mod, regions = reg_sel, traits = traits,
             power = power, mt = mt, loo = loo),
        file.path(cache_dir, "wgcna_checkpoint.rds"))

best <- mt$module[1]
note("Strongest module: ", best, " (r = ", mt$r_PCBlog[1],
     ", permutation p = ", mt$p_perm[1], ", FWER p = ", mt$p_fwer[1], ").")
note("Leave-one-out range for ", best, ": ", mt$r_loo_weakest[1], " to ",
     mt$r_loo_strongest[1], "; weakest when ", mt$loo_driver[1], " is dropped.")

## Leave-one-out plot for the strongest module: 22 refits, one per dropped animal.
ggsave(file.path(out_dir, "best_module_leaveOneOut.pdf"),
  ggplot(data.frame(sample = rownames(loo), r = loo[, paste0("ME", best)]),
         aes(stats::reorder(sample, r), r)) +
    geom_hline(yintercept = mt$r_PCBlog[1], linetype = 2, colour = "grey40") +
    geom_hline(yintercept = 0, colour = "grey80") +
    geom_point(size = 2) + coord_flip() +
    labs(x = "Animal dropped", y = "Pearson r with log10 PCB",
         title = paste0("Module ", best, ": leave-one-animal-out"),
         subtitle = paste0("Dashed line = full-sample r (", mt$r_PCBlog[1], ")")) +
    theme_minimal(base_size = 11),
  width = 5, height = 5.5)

## -----------------------------------------------------------------------------
## 10. DO THE DMRs / DMSs CLUSTER INTO PARTICULAR MODULES?
## -----------------------------------------------------------------------------
## Per module: how many of its regions contain at least one DMR (or DML),
## against the rate across all regions in the network.
##
## This is NOT circular: module membership is defined by co-methylation across
## all 22 animals and never sees PCB, so "the DMRs fall in one module" is a real
## statement about correlation structure. What IS partly circular is combining
## it with section 8 -- a module both enriched for DMRs and correlated with PCB
## draws both facts from the same contrast. Report the two separately.

step(12, "Testing whether the DMRs and DMLs are concentrated in particular modules.")

mod_enrich <- function(gr, label) {
  hit <- GenomicRanges::countOverlaps(reg_sel, gr) > 0
  lw  <- log10(width(reg_sel))
  note(label, ": ", sum(hit), " of ", length(reg_sel),
       " network clusters contain one (", length(gr), " features in total).")
  if (!sum(hit)) return(NULL)
  note("  median cluster width ", round(median(width(reg_sel))), " bp; ",
       label, "-containing clusters ", round(median(width(reg_sel)[hit])), " bp.")

  ## Logistic regression rather than Fisher: clusters span 242 bp to 18.8 kb,
  ## so a wide cluster is far more likely to contain a DMR by geometry alone.
  ## log10(width) absorbs that; the module coefficient is the width-adjusted
  ## enrichment.
  res <- do.call(rbind, lapply(setdiff(unique(mod), "grey"), function(m) {
    x  <- as.integer(mod == m)
    s  <- summary(glm(hit ~ x + lw, family = binomial))$coefficients
    data.frame(feature = label, module = m, n_region = sum(x),
               n_with = sum(hit & x == 1),
               pct = round(100 * mean(hit[x == 1]), 2),
               pct_bg = round(100 * mean(hit), 2),
               OR_adj = round(exp(s["x", "Estimate"]), 2),
               p = s["x", "Pr(>|z|)"])
  }))
  res$FDR <- p.adjust(res$p, "BH")
  res <- res[order(res$p), ]
  print(res, row.names = FALSE, digits = 3)
  res
}

enr <- rbind(mod_enrich(feat$DMR, "DMR"), mod_enrich(feat$DML, "DML"))
if (!is.null(enr)) write.csv(enr, file.path(out_dir, "module_DMR_enrichment.csv"),
                             row.names = FALSE)

## Which module does each DMR land in?
ov_d <- GenomicRanges::findOverlaps(feat$DMR, reg_sel)
dmr_mod <- data.frame(
    dmr_rank = dmr$rank[S4Vectors::queryHits(ov_d)],
    chrom    = dmr$chrom[S4Vectors::queryHits(ov_d)],
    start    = dmr$start[S4Vectors::queryHits(ov_d)],
    diff_pct = round(dmr$diff_pct[S4Vectors::queryHits(ov_d)], 2),
    module   = mod[S4Vectors::subjectHits(ov_d)])
write.csv(dmr_mod, file.path(out_dir, "DMR_module_assignment.csv"), row.names = FALSE)
## Count DMRs, not overlap pairs: a DMR spanning two clusters appears twice.
note(length(unique(dmr_mod$dmr_rank)), " of ", nrow(dmr),
     " DMRs fall inside a network cluster (", nrow(dmr_mod), " overlaps).")
print(sort(tapply(dmr_mod$dmr_rank, dmr_mod$module, function(x) length(unique(x))),
           decreasing = TRUE))

## Effect size and direction by module: the headline from run 115619 was that
## the turquoise DMRs were 100% hypomethylated and twice the size of the rest.
dsum <- do.call(rbind, lapply(split(dmr_mod, dmr_mod$module), function(d)
  data.frame(module = d$module[1], n_DMR = length(unique(d$dmr_rank)),
             pct_hypo = round(100 * mean(d$diff_pct < 0)),
             median_diff_pct = round(median(d$diff_pct), 1))))
dsum <- dsum[order(-dsum$n_DMR), ]
message("\n--- DMR effect size and direction, by module ---")
print(dsum, row.names = FALSE)
write.csv(dsum, file.path(out_dir, "DMR_direction_by_module.csv"), row.names = FALSE)

## -----------------------------------------------------------------------------
## 11. HUB REGIONS, GENE ANNOTATION AND HUB CLUSTERS      ## CHANGE (2)
## -----------------------------------------------------------------------------
## kME ranks regions by centrality: a handful of hubs usually reproduces the
## eigengene, and those are what you would design probes against. Every network
## region now carries its chromosome, gene and effect size, so the hub list is
## directly readable.

step(13, "Ranking regions by centrality and annotating every one with its nearest gene.")

kME <- WGCNA::signedKME(datExpr, MEs, corFnc = "bicor",
                        corOptions = "maxPOutliers = 0.1")
hi <- traits$PCB_high == 1
hubs <- do.call(rbind, lapply(mt$module, function(m) {
                           t_ <- names(mod)[mod == m]
                           k  <- kME[t_, paste0("kME", m)]
                           o  <- order(abs(k), decreasing = TRUE)
                           data.frame(module = m, region = t_[o],
                                      rank_in_module = seq_along(o),
                                      kME = round(k[o], 3),
                                      diff_pct = round(100 * (rowMeans(beta_sel[t_[o], hi, drop = FALSE]) -
                                                              rowMeans(beta_sel[t_[o], !hi, drop = FALSE])), 2))
                       }))
## Annotate in region order, then re-order to match `hubs`.
ann_all <- annotate_gr(reg_sel)
rownames(ann_all) <- colnames(datExpr)
hubs <- cbind(hubs[, c("module", "region", "rank_in_module", "kME", "diff_pct")],
              ann_all[hubs$region, ])
write.csv(hubs, file.path(out_dir, "module_regions_kME.csv"), row.names = FALSE)
note("Wrote ", nrow(hubs), " annotated network regions (grey excluded).")

## Hub clusters: contiguous blocks of hub regions, which is what a biomarker
## assay would actually target. Restricted to modules with a PCB association.
step(14, "Finding contiguous blocks of hub regions in the PCB-associated modules.")

pcb_mods <- mt$module[mt$p_perm <= hub_module_p]
if (!length(pcb_mods)) pcb_mods <- mt$module[1:3]
note("Modules taken forward (permutation p <= ", hub_module_p, "): ",
     paste(pcb_mods, collapse = ", "), ".")

hub_tab <- do.call(rbind, lapply(pcb_mods, function(m) {
                              ## Top-N per module only. An absolute kME cutoff is not scale-invariant:
                              ## a 10,000-region module has thousands of regions above kME 0.70, which
                              ## floods the hub set and produced 351 "blocks" in the first attempt.
                              h  <- hubs[hubs$module == m & hubs$rank_in_module <= hub_top_n, ]
                              if (!nrow(h)) return(NULL)
                              gr <- reg_sel[match(h$region, colnames(datExpr))]
                              cl <- GenomicRanges::reduce(gr, min.gapwidth = hub_cluster_gap)
                              cl <- cl[GenomicRanges::countOverlaps(cl, gr) >= hub_cluster_min]
                              if (!length(cl)) return(NULL)
                              a  <- annotate_gr(cl)
                              ## Every gene overlapping the block, not just the nearest one.
                              og <- GenomicRanges::findOverlaps(cl, genes)
                              gl <- tapply(genes$symbol[S4Vectors::subjectHits(og)],
                                           factor(S4Vectors::queryHits(og), levels = seq_along(cl)),
                                           function(s) paste(unique(s), collapse = ";"))
                              a$genes_in_block <- ifelse(is.na(gl), "", as.character(gl))
                              data.frame(module = m, n_hub_regions = GenomicRanges::countOverlaps(cl, gr),
                                         width_kb = round(width(cl) / 1000, 1), a)
                          }))

if (is.null(hub_tab)) {
  note("No hub block met the >= ", hub_cluster_min, "-regions-within-",
       hub_cluster_gap / 1000, "kb criterion.")
} else {
  hub_tab <- hub_tab[order(hub_tab$module, -hub_tab$n_hub_regions), ]
  message("\n--- Hub blocks in the PCB-associated modules ---")
  print(hub_tab[, c("module", "chrom", "start", "end", "width_kb",
                    "n_hub_regions", "assigned_gene", "assignment")], row.names = FALSE)
  write.csv(hub_tab, file.path(out_dir, "hub_blocks_annotated.csv"), row.names = FALSE)
  note("Wrote ", nrow(hub_tab), " hub blocks -- these are the candidate biomarker loci.")
}

## The top hubs of the single strongest module, as a standalone table.
top_hubs <- hubs[hubs$module == best, ][1:min(hub_top_n, sum(hubs$module == best)), ]
message("\n--- Top hub regions of module ", best, " ---")
print(top_hubs[, c("chrom", "start", "end", "kME", "diff_pct",
                   "assigned_gene", "assignment", "dist_to_gene")], row.names = FALSE)
write.csv(top_hubs, file.path(out_dir, paste0("top_hubs_", best, ".csv")), row.names = FALSE)

## -----------------------------------------------------------------------------
## 12. IS THE DMR SIGNAL LOCUS-SPECIFIC, OR THE GLOBAL SHIFT?   ## CHANGE (3)
## -----------------------------------------------------------------------------
## Run 115619 put a third of the placed DMRs in turquoise, the module whose
## eigengene IS global methylation (r = 0.92), and those DMRs were 100%
## hypomethylated with twice the effect size of the rest. Two readings:
##   (a) they are a local readout of the genome-wide hypomethylation, or
##   (b) they are a coordinated programme that also drives the global average.
## This section separates them: for each DMR, fit PCB with and without each
## animal's global methylation as a covariate, and see how much of the effect
## survives.
##
## NOTE this is a region-level approximation of a DSS re-run: pooled
## methylation and ordinary least squares, not a smoothed beta-binomial. The
## unadjusted p-values will therefore NOT equal DSS's. What is interpretable is
## the PAIRED change between the two fits on identical data.

step(15, "Testing whether each DMR's PCB effect survives adjustment for global methylation.")

dmr_gr <- feat$DMR
ov_r   <- GenomicRanges::findOverlaps(cpg_gr, dmr_gr)
g2     <- rep(NA_integer_, length(cpg_gr))
g2[S4Vectors::queryHits(ov_r)] <- S4Vectors::subjectHits(ov_r)
k2     <- !is.na(g2)
Md <- rowsum(as.matrix(assay(bs, "M")[k2, , drop = FALSE]),   g2[k2])
Cd <- rowsum(as.matrix(assay(bs, "Cov")[k2, , drop = FALSE]), g2[k2])
idx_d <- as.integer(rownames(Md))
okd   <- matrixStats::rowMins(Cd) >= dmr_min_cov
note(sum(okd), " of ", nrow(dmr), " DMRs have >=", dmr_min_cov,
     "x pooled coverage in every animal and can be tested.")

Md <- Md[okd, , drop = FALSE]; Cd <- Cd[okd, , drop = FALSE]; idx_d <- idx_d[okd]
mvd <- log2((Md + 1) / (Cd - Md + 1))

X0 <- data.frame(pcb = traits[[dmr_pcb_var]], traits[, dmr_base_covars, drop = FALSE])
X1 <- cbind(X0, global = traits$global)
note("PCB entered as '", dmr_pcb_var, "'; covariates: ",
     if (length(dmr_base_covars)) paste(dmr_base_covars, collapse = ", ") else "none", ".")
fit_p <- function(y, D) tryCatch({
    s <- summary(lm(y ~ ., data = D))$coefficients
    c(b = s["pcb", "Estimate"], p = s["pcb", "Pr(>|t|)"])
  }, error = function(e) c(b = NA_real_, p = NA_real_))
u <- t(apply(mvd, 1, fit_p, D = X0))
a <- t(apply(mvd, 1, fit_p, D = X1))

## Which module does each tested DMR sit in? NA = it never entered the network.
mi <- GenomicRanges::findOverlaps(dmr_gr[idx_d], reg_sel, select = "first")

adj <- data.frame(
  dmr_rank = dmr$rank[idx_d], chrom = dmr$chrom[idx_d],
  start = dmr$start[idx_d], end = dmr$end[idx_d],
  diff_pct = round(dmr$diff_pct[idx_d], 2),
  module = ifelse(is.na(mi), "not_in_network", mod[mi]),
  beta_unadj = round(u[, "b"], 3), p_unadj = signif(u[, "p"], 3),
  beta_adj   = round(a[, "b"], 3), p_adj   = signif(a[, "p"], 3))
## Undefined when the unadjusted effect is itself ~0, so blank those rather
## than printing a meaningless ratio.
adj$pct_effect_retained <- ifelse(abs(adj$beta_unadj) < 0.01, NA_real_,
                                  round(100 * adj$beta_adj / adj$beta_unadj))
adj$survives <- !is.na(adj$p_adj) & adj$p_adj < 0.05 &
                sign(adj$beta_adj) == sign(adj$beta_unadj)
adj <- adj[order(adj$p_adj), ]
write.csv(adj, file.path(out_dir, "DMR_global_adjustment.csv"), row.names = FALSE)

note(sum(adj$p_unadj < 0.05, na.rm = TRUE),
     " DMRs show p<0.05 for PCB before adjustment; ",
     sum(adj$survives), " still do after adjusting for global methylation.")
message("\n--- Survival after global-methylation adjustment, by module ---")
print(do.call(rbind, lapply(split(adj, adj$module), function(d)
  data.frame(module = d$module[1], n = nrow(d),
             n_sig_unadj = sum(d$p_unadj < 0.05, na.rm = TRUE),
             n_sig_adj   = sum(d$survives),
             median_pct_retained = round(median(d$pct_effect_retained, na.rm = TRUE))))),
  row.names = FALSE)
note("A module where the effect largely vanishes is reading out the genome-wide shift; one where it persists is locus-specific.")

ggsave(file.path(out_dir, "DMR_global_adjustment.pdf"),
  ggplot(adj, aes(-log10(p_unadj), -log10(p_adj))) +
    geom_abline(slope = 1, linetype = 2, colour = "grey60") +
    geom_hline(yintercept = -log10(0.05), linetype = 3, colour = "grey40") +
    geom_point(aes(colour = module == "turquoise"), alpha = 0.7, size = 1.8) +
    scale_colour_manual(values = c("grey60", "#1b9e77"),
                        labels = c("other / unassigned", "turquoise module"),
                        name = NULL) +
    labs(x = expression(-log[10]~italic(p)~"for PCB, unadjusted"),
         y = expression(-log[10]~italic(p)~"for PCB, adjusted for global methylation"),
         title = "Does each DMR survive adjustment for global methylation?",
         subtitle = "Points below the diagonal are attenuated by the adjustment") +
    theme_minimal(base_size = 11) + theme(legend.position = "bottom"),
  width = 6, height = 5.5)

## -----------------------------------------------------------------------------
## 13. DIAGNOSTIC PLOTS AND SAVE
## -----------------------------------------------------------------------------

step(16, "Drawing the diagnostic plots and saving everything.")

pdf(file.path(out_dir, "wgcna_diagnostics.pdf"), width = 8, height = 6)
plot(sft$fitIndices$Power, -sign(sft$fitIndices$slope) * sft$fitIndices$SFT.R.sq,
     xlab = "Power", ylab = "Scale-free fit R^2", type = "b"); abline(h = 0.8, lty = 2)
for (b in seq_along(net$dendrograms))
    WGCNA::plotDendroAndColors(net$dendrograms[[b]], mod[net$blockGenes[[b]]],
                               "Module", dendroLabels = FALSE, addGuide = TRUE,
                               main = paste("Region clustering, block", b))
par(mar = c(7, 9, 3, 1))
WGCNA::labeledHeatmap(r, xLabels = colnames(traits), yLabels = rownames(r),
                      ySymbols = rownames(r), colors = WGCNA::blueWhiteRed(50),
                      textMatrix = signif(r, 2), setStdMargins = FALSE,
                      cex.text = 0.5, zlim = c(-1, 1), main = "Module-trait r")
dev.off()

d <- data.frame(ME = ME[, paste0("ME", best)], PCB = traits$PCB_log,
                grp = pd$PCB, Age = pd$AgeGroup)
ggsave(file.path(out_dir, "best_module.pdf"),
       ggplot(d, aes(PCB, ME)) +
       geom_point(aes(shape = Age, colour = grp), size = 3) +
       geom_smooth(method = "lm", se = TRUE, colour = "grey40", linetype = 2) +
       scale_colour_grey(start = 0.1, end = 0.6) +
       labs(x = expression(log[10]~"PCB concentration"),
            y = paste0("Eigengene, module ", best), colour = "PCB class",
            title = paste0("Module ", best, ": r = ", mt$r_PCBlog[1],
                           " (Spearman ", mt$r_spear[1], "), permutation p = ", mt$p_perm[1]),
            subtitle = paste0("FWER across ", ncol(ME), " modules: p = ", mt$p_fwer[1],
                              "; r with global methylation = ", mt$r_global[1],
                              "; leave-one-out r from ", mt$r_loo_weakest[1],
                              " to ", mt$r_loo_strongest[1])) +
       theme_minimal(base_size = 11),
       width = 6.5, height = 4.5)

saveRDS(list(MEs = MEs, modules = mod, regions = reg_sel, traits = traits,
             power = power, mt = mt, loo = loo, kME = kME,
             hubs = hubs, dmr_adjust = adj),
        file.path(cache_dir, "wgcna.rds"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

step(17, "Finished.")
note("Outputs in ", out_dir)
note("Total runtime: ", round(as.numeric(difftime(Sys.time(), .t0, units = "mins")), 1), " min")
