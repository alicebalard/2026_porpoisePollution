## =============================================================================
## R04_wgcna.R -- co-methylation network, module-PCB association, and whether
##                the DMRs/DMSs cluster into particular modules
## A. Balard
## Dec 2026
## WGCNA on methylation data using Comethyl R package,
## developped for extension of Horvath WGCNA to methylation
##
## METHOD
##   Regions are CpG clusters as defined by Comethyl (Mordaunt et al. 2022,
##   Brief Bioinform 23:bbab554), i.e. runs of >= 3 CpGs separated by <= 150 bp.
##   Network construction follows WGCNA (Langfelder & Horvath 2008).
##
## INPUT   gitignore/cache/bs_filt, dataIn metadata, dataOut/dss/*.csv
## OUTPUT  dataOut/wgcna/
## =============================================================================

## Installed on login node
## install.packages(c("BiocManager", "remotes"))
## BiocManager::install("cemordaunt/comethyl")

## Ran on interactive node:
## qrsh -pe smp 4 -l mem=8G,h_rt=10:00:00
suppressPackageStartupMessages({
  library(here); library(data.table); library(readxl)
  library(GenomicRanges); library(bsseq); library(HDF5Array)
  library(WGCNA); library(ggplot2)
})

if (Sys.getenv("NSLOTS", "1") > 1){
    WGCNA::enableWGCNAThreads(nThreads = as.integer(Sys.getenv("NSLOTS", "1")))
}

options(stringsAsFactors = FALSE)
set.seed(1234)

cache_dir <- here("gitignore/cache")
meta_file <- here("dataIn/Table1_sample_metadataFINAL.xlsx")
dmr_file  <- here("dataOut/dss/dss_candidate_DMRs.csv")
dml_file  <- here("dataOut/dss/dss_DML_per_sample.csv")
out_dir   <- here("dataOut/wgcna")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## -- Parameters ---------------------------------------------------------------

## Region definition (Comethyl defaults)
min_cpg_region <- 3L
max_gap        <- 150L
 
## Region filters

## bs_filt already guarantees >=5x per CpG per sample and regions need
## >=3 CpGs, so the effective floor is 15 reads per region per sample.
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

## -----------------------------------------------------------------------------
## 1. SAMPLES AND TRAITS
## -----------------------------------------------------------------------------
## Continuous PCB as primary test
## Concentrations are strongly right-skewed, so we use log10.
## The binary variable is kept only as a consistency check against R02.

bs <- HDF5Array::loadHDF5SummarizedExperiment(file.path(cache_dir, "bs_filt"))
meta <- as.data.frame(readxl::read_excel(meta_file))
pd   <- meta[match(as.character(pData(bs)$sample), as.character(meta$sample)), ]
stopifnot(!anyNA(pd$sample), nrow(pd) == ncol(bs))
rownames(pd) <- paste0("S", pd$sample)

pcb_conc_col <- "PCBConcentration"
 message("Using '", pcb_conc_col, "' as the continuous PCB variable.")

message("Samples: ", ncol(bs), " | CpGs: ", format(nrow(bs), big.mark = ","))
print(table(PCB = pd$PCB, AgeGroup = pd$AgeGroup))

##      AgeGroup
## CB    adult juvenile
##  high    10        2
##  low      6        4
 
## -----------------------------------------------------------------------------
## 2. REGIONS AND PER-REGION METHYLATION
## -----------------------------------------------------------------------------
## Comethyl's CpG-cluster definition. reduce(min.gapwidth) merges CpGs that
## are within max_gap of each other; we then keep clusters with enough CpGs.
## Clusters beat fixed tiles because a 1 kb window cuts CpG islands in half.

## Regions are defined as CpG clusters containing at least three CpGs separated by at most 150 bp

cpg_gr  <- bsseq::granges(bs)
clust   <- GenomicRanges::reduce(cpg_gr, min.gapwidth = max_gap)
regions <- clust[GenomicRanges::countOverlaps(clust, cpg_gr) >= min_cpg_region]

message("\nCpG clusters with >=", min_cpg_region, " CpGs, and ", max_gap, "bp max gaps: ",
        format(length(regions), big.mark = ","))

## CpG clusters with >=3 CpGs, and 150bp max gaps: 2,115,627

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

summary(glob_meth); range(glob_meth)
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
##  0.8324  0.8418  0.8508  0.8487  0.8559  0.8635 
## [1] 0.8324149 0.8635218

mean_depth <- colSums(Csum) / sum(keep)

summary(mean_depth); range(mean_depth)
##   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
##  21.84   24.14   25.08   25.59   27.05   30.66 
## [1] 21.84458 30.66109

## -----------------------------------------------------------------------------
## 3. FILTER, TRANSFORM, SELECT
## -----------------------------------------------------------------------------

ok <- matrixStats::rowMins(Csum) >= min_cov_region
message("Regions with >=", min_cov_region, "x in every sample: ",
        format(sum(ok), big.mark = ","))
## Regions with >=5x in every sample: 2,115,627
Msum <- Msum[ok, , drop = FALSE]; Csum <- Csum[ok, , drop = FALSE]
regions <- regions[ok]

## M-values. Beta values are heteroscedastic (variance peaks at 0.5), so
# ranking betas by variance just finds the intermediate-methylation regions.
## The M-value is the log ratio of methylated to unmethylated reads.
beta <- Msum / Csum
mval <- log2((Msum + 1) / (Csum - Msum + 1))

## WGCNA's memory grows as the square of the number of features, so we must reduce to ~25,000
## Variance selection MATCHED ON COVERAGE. Observed variance = biology +
## binomial noise, and the noise term scales as 1/coverage, so a naive top-N
## selects badly measured regions and builds the network out of measurement
## error. Same trap as the CpG-count bias in R03, different axis: we bin on
## total coverage and take the most variable within each bin.
tot <- rowSums(Csum); v <- matrixStats::rowVars(mval)
bin <- cut(log10(tot), quantile(log10(tot), seq(0, 1, 0.05)), include.lowest = TRUE)
frac <- target_n_reg / length(v)
sel <- sort(unlist(lapply(split(seq_along(v), bin), function(i)
   i[order(v[i], decreasing = TRUE)][seq_len(max(1L, ceiling(length(i) * frac)))]),
   use.names = FALSE))

message("Selected: ", length(sel),
        " | median coverage selected ", round(median(tot[sel])),
        " vs all ", round(median(tot)),
        "  (close = matching worked)")

## Selected: 100009 | median coverage selected 6687 vs all 6687  (close = matching worked)

datExpr <- t(mval[sel, , drop = FALSE]) # 22 animals x 25,000 regions -- WGCNA wants samples in ROWS
colnames(datExpr) <- paste0(seqnames(regions)[sel], ":",
                            start(regions)[sel], "-", end(regions)[sel])
reg_sel  <- regions[sel]
beta_sel <- beta[sel, , drop = FALSE]

## -- Sample QC (comethyl getDendro equivalent) ------------------------------
pdf(file.path(out_dir, "sample_dendrogram.pdf"), width = 7, height = 5)
plot(hclust(dist(datExpr), method = "average"), cex = 0.8,
     main = "Sample clustering on region methylation", xlab = "", sub = "")
dev.off()

## -- Threshold sensitivity (comethyl getRegionTotals equivalent) ------------
## Report how the region count moves with the filters, so the thresholds in
## the methods are shown to be a choice rather than asserted.
sens <- expand.grid(covMin = c(5, 10, 20), sdMin = c(0.02, 0.05, 0.10))
sens$n_regions <- apply(sens, 1, function(x)
  sum(matrixStats::rowMins(Csum) >= x[1] &
      matrixStats::rowSds(beta)  >= x[2]))
print(sens, row.names = FALSE)
write.csv(sens, file.path(out_dir, "threshold_sensitivity.csv"), row.names = FALSE)

## -- Principal components: nuisance or signal? ------------------------------
## comethyl removes top PCs as technical structure. Do NOT copy that blindly:
## in these animals the dominant axis is global methylation, which may BE the
## PCB effect. Inspect this table first.
##   PC1 loading on depth/batch  -> remove it
##   PC1 loading on PCB/global   -> removing it deletes the signal
n_pc_remove <- 0L          # change only after reading the table below

pca <- prcomp(datExpr, center = TRUE, scale. = FALSE)
message("\nVariance explained by PC1-5: ",
        paste(round(100 * (pca$sdev^2 / sum(pca$sdev^2))[1:5], 1), collapse = ", "), "%")
message("PC correlations with traits:")
print(round(cor(pca$x[, 1:5], traits), 2))

if (n_pc_remove > 0L) {
  datExpr <- WGCNA::removePrincipalComponents(datExpr, n = n_pc_remove)
  message("Removed top ", n_pc_remove, " PCs.")
}

x

## 
## ## -----------------------------------------------------------------------------
## ## 4. NETWORK
## ## -----------------------------------------------------------------------------
## 
## sft <- WGCNA::pickSoftThreshold(datExpr, powerVector = c(1:10, seq(12, 30, 2)),
##                                 networkType = network_type, verbose = 0)
## power <- sft$powerEstimate
## if (is.na(power)) {
##   power <- fallback_power
##   message("\nScale-free fit never reached threshold (expected at n = ",
##           nrow(datExpr), "); using WGCNA's tabulated default: power = ", power)
## } else message("\nChosen power: ", power)
## 
## net <- WGCNA::blockwiseModules(
##   datExpr, power = power, networkType = network_type, TOMType = "signed",
##   corType = "bicor", maxPOutliers = 0.1, minModuleSize = min_module,
##   mergeCutHeight = merge_height, maxBlockSize = max_block,
##   numericLabels = TRUE, pamRespectsDendro = FALSE, saveTOMs = FALSE, verbose = 1)
## 
## mod <- WGCNA::labels2colors(net$colors); names(mod) <- colnames(datExpr)
## message("\nModules: ", length(setdiff(unique(mod), "grey")),
##         " | unassigned (grey): ", sum(mod == "grey"), " of ", length(mod))
## print(sort(table(mod), decreasing = TRUE))
## 
## MEs <- WGCNA::orderMEs(WGCNA::moduleEigengenes(datExpr, colors = mod)$eigengenes)
## MEs <- MEs[, colnames(MEs) != "MEgrey", drop = FALSE]
## 
## ## -----------------------------------------------------------------------------
## ## 5. MODULE-TRAIT ASSOCIATION
## ## -----------------------------------------------------------------------------
## ## Confounders are printed in the SAME table on purpose. R03 showed a dominant
## ## global-methylation axis in these animals; WGCNA will find it as a large
## ## module, and the only way to see that is to look at r_global beside r_PCB.
## 
## traits <- data.frame(
##   PCB_log  = log10(pd[[pcb_conc_col]]),
##   PCB_high = as.numeric(pd$PCB == "high"),
##   juvenile = as.numeric(pd$AgeGroup == "juvenile"),
##   global   = as.numeric(glob_meth),
##   depth    = as.numeric(mean_depth),
##   row.names = rownames(pd))
## 
## ME <- as.matrix(MEs)
## r  <- cor(ME, traits, use = "pairwise.complete.obs")
## 
## ## Exact null: modules were built without seeing PCB, so holding them fixed
## ## and shuffling the trait within age stratum is valid. p_fwer uses the
## ## maximum |r| per draw, which absorbs the multiple testing across modules.
## shuf <- function(x, g) { for (l in unique(g)) { i <- which(g == l); x[i] <- sample(x[i]) }; x }
## perm_p <- function(tr) {
##   obs <- abs(cor(ME, tr)[, 1])
##   nul <- replicate(n_perm, abs(cor(ME, shuf(tr, pd$AgeGroup))[, 1]))
##   list(p  = (1 + rowSums(nul >= obs)) / (1 + n_perm),
##        fw = (1 + colSums(outer(matrixStats::colMaxs(nul), obs, ">="))) / (1 + n_perm))
## }
## pc <- perm_p(traits$PCB_log); pb <- perm_p(traits$PCB_high)
## 
## mt <- data.frame(
##   module   = sub("^ME", "", colnames(ME)),
##   n_region = as.integer(table(mod)[sub("^ME", "", colnames(ME))]),
##   r_PCBlog = round(r[, "PCB_log"],  3), p_perm = round(pc$p,  4), p_fwer = round(pc$fw, 4),
##   r_PCBbin = round(r[, "PCB_high"], 3), p_bin  = round(pb$p,  4),
##   r_global = round(r[, "global"],   3),
##   r_depth  = round(r[, "depth"],    3),
##   r_age    = round(r[, "juvenile"], 3),
##   row.names = NULL)
## 
## ## PCB association with global methylation partialled out. If it survives,
## ## the module is locus-specific; if it vanishes, the module is reading out
## ## the overall shift you already report elsewhere.
## rp <- resid(lm(traits$PCB_log ~ traits$global))
## mt$r_PCB_adjGlobal <- round(apply(ME, 2, function(m)
##   cor(resid(lm(m ~ traits$global)), rp)), 3)
## 
## mt <- mt[order(mt$p_perm), ]
## message("\n--- Module-trait ---")
## print(mt, row.names = FALSE)
## write.csv(mt, file.path(out_dir, "module_trait.csv"), row.names = FALSE)
## 
## best <- mt$module[1]
## 
## ## -----------------------------------------------------------------------------
## ## 6. DO THE DMRs / DMSs CLUSTER INTO PARTICULAR MODULES?
## ## -----------------------------------------------------------------------------

mod_enrich <- function(gr, label) {
  hit <- GenomicRanges::countOverlaps(reg_sel, gr) > 0
  lw  <- log10(width(reg_sel))
  message("\n--- ", label, ": ", sum(hit), " of ", length(reg_sel),
          " network regions contain one (", length(gr), " features) ---")
  message("  region width: median ", round(median(width(reg_sel))),
          " bp; DMR-containing regions: ", round(median(width(reg_sel)[hit])), " bp")
  if (!sum(hit)) return(NULL)

  ## Logistic regression rather than Fisher: regions span 242 bp to 18.8 kb,
  ## so a wide region is far more likely to contain a DMR by geometry alone.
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



## ## Per module: how many of its regions contain at least one DMR (or DMS),
## ## against the rate across all regions in the network. Fisher, BH-corrected.
## ##
## ## This is NOT circular: module membership is defined by co-methylation across
## ## all 22 animals and never sees PCB, so "the DMRs fall in one module" is a
## ## real statement about correlation structure. What IS partly circular is
## ## combining it with section 5 -- a module both enriched for DMRs and
## ## correlated with PCB draws both facts from the same contrast. Report the two
## ## separately and say so.
## 
## dmr <- data.table::fread(dmr_file)
## dml <- data.table::fread(dml_file)
## feat <- list(
##   DMR = GRanges(dmr$chr, IRanges(dmr$start, dmr$end)),
##   DML = GRanges(dml$chr, IRanges(dml$pos, dml$pos)))
## 
## mod_enrich <- function(gr, label) {
##   hit <- GenomicRanges::countOverlaps(reg_sel, gr) > 0
##   message("\n--- ", label, ": ", sum(hit), " of ", length(reg_sel),
##           " network regions contain one (", length(gr), " features total) ---")
##   if (!sum(hit)) return(NULL)
##   res <- do.call(rbind, lapply(setdiff(unique(mod), "grey"), function(m) {
##     i <- mod == m
##     tab <- matrix(c(sum(hit & i), sum(!hit & i), sum(hit & !i), sum(!hit & !i)), 2)
##     ft  <- fisher.test(tab)
##     data.frame(feature = label, module = m, n_region = sum(i),
##                n_with = sum(hit & i),
##                pct = round(100 * mean(hit[i]), 2),
##                pct_bg = round(100 * mean(hit), 2),
##                odds_ratio = round(unname(ft$estimate), 2),
##                p = ft$p.value)
##   }))
##   res$FDR <- p.adjust(res$p, "BH")
##   res <- res[order(res$p), ]
##   print(res, row.names = FALSE, digits = 3)
##   res
## }
## enr <- rbind(mod_enrich(feat$DMR, "DMR"), mod_enrich(feat$DML, "DML"))
## if (!is.null(enr)) write.csv(enr, file.path(out_dir, "module_DMR_enrichment.csv"),
##                              row.names = FALSE)
## 
## ## Which module does each DMR land in? Useful follow-up table.
## ov_d <- GenomicRanges::findOverlaps(feat$DMR, reg_sel)
## dmr_mod <- data.frame(
##   dmr_rank = dmr$rank[S4Vectors::queryHits(ov_d)],
##   chrom    = dmr$chrom[S4Vectors::queryHits(ov_d)],
##   start    = dmr$start[S4Vectors::queryHits(ov_d)],
##   diff_pct = round(dmr$diff_pct[S4Vectors::queryHits(ov_d)], 2),
##   module   = mod[S4Vectors::subjectHits(ov_d)])
## write.csv(dmr_mod, file.path(out_dir, "DMR_module_assignment.csv"), row.names = FALSE)
## message("\nDMRs falling in a network region: ", nrow(dmr_mod), " of ", nrow(dmr))
## print(sort(table(dmr_mod$module), decreasing = TRUE))
## 
## ## -----------------------------------------------------------------------------
## ## 7. HUB REGIONS AND PLOTS
## ## -----------------------------------------------------------------------------
## ## kME ranks regions by centrality: a handful of hubs usually reproduces the
## ## eigengene, and those are what you would design probes against.
## 
## kME <- WGCNA::signedKME(datExpr, MEs, corFnc = "bicor",
##                         corOptions = "maxPOutliers = 0.1")
## hi <- traits$PCB_high == 1
## hubs <- do.call(rbind, lapply(mt$module, function(m) {
##   t_ <- names(mod)[mod == m]
##   k  <- kME[t_, paste0("kME", m)]
##   o  <- order(abs(k), decreasing = TRUE)
##   data.frame(module = m, region = t_[o], kME = round(k[o], 3),
##              diff_pct = round(100 * (rowMeans(beta_sel[t_[o], hi, drop = FALSE]) -
##                                      rowMeans(beta_sel[t_[o], !hi, drop = FALSE])), 2))
## }))
## write.csv(hubs, file.path(out_dir, "module_regions_kME.csv"), row.names = FALSE)
## 
## pdf(file.path(out_dir, "wgcna_diagnostics.pdf"), width = 8, height = 6)
## plot(sft$fitIndices$Power, -sign(sft$fitIndices$slope) * sft$fitIndices$SFT.R.sq,
##      xlab = "Power", ylab = "Scale-free fit R^2", type = "b"); abline(h = 0.8, lty = 2)
## for (b in seq_along(net$dendrograms))
##   WGCNA::plotDendroAndColors(net$dendrograms[[b]], mod[net$blockGenes[[b]]],
##                              "Module", dendroLabels = FALSE, addGuide = TRUE,
##                              main = paste("Region clustering, block", b))
## par(mar = c(7, 9, 3, 1))
## WGCNA::labeledHeatmap(r, xLabels = colnames(traits), yLabels = rownames(r),
##                       ySymbols = rownames(r), colors = WGCNA::blueWhiteRed(50),
##                       textMatrix = signif(r, 2), setStdMargins = FALSE,
##                       cex.text = 0.5, zlim = c(-1, 1), main = "Module-trait r")
## dev.off()
## 
## d <- data.frame(ME = ME[, paste0("ME", best)], PCB = traits$PCB_log,
##                 grp = pd$PCB, Age = pd$AgeGroup)
## ggsave(file.path(out_dir, "best_module.pdf"),
##        ggplot(d, aes(PCB, ME)) +
##          geom_point(aes(shape = Age, colour = grp), size = 3) +
##          geom_smooth(method = "lm", se = TRUE, colour = "grey40", linetype = 2) +
##          scale_colour_grey(start = 0.1, end = 0.6) +
##          labs(x = expression(log[10]~"PCB concentration"),
##               y = paste0("Eigengene, module ", best), colour = "PCB class",
##               title = paste0("Module ", best, ": r = ", mt$r_PCBlog[1],
##                              ", permutation p = ", mt$p_perm[1]),
##               subtitle = paste0("FWER across ", ncol(ME), " modules: p = ",
##                                 mt$p_fwer[1], "; r with global methylation = ",
##                                 mt$r_global[1])) +
##          theme_minimal(base_size = 11),
##        width = 6, height = 4.5)
## 
## saveRDS(list(MEs = MEs, modules = mod, regions = reg_sel, traits = traits,
##              power = power, mt = mt),
##         file.path(cache_dir, "wgcna.rds"))
## writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
## message("\nDone. ", out_dir)
