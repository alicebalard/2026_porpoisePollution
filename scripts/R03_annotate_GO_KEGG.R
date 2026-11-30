## =============================================================================
## R03_annotate_GO_KEGG.R -- annotate DMRs/DMSs and test functional enrichment
## Nov 2026
##
## INPUT
##   - dataOut/dss/dss_candidate_DMRs.csv   from R02_dss.R
##   - dataOut/dss/dss_DML_per_sample.csv   from R02_dss.R section 5b
##   - gitignore/cache/dss_dmlTest.rds      CpG-level test, from R02_dss.R
##   - gitignore/cache/bs_filt              the filtered CpG set
##   - reference GFF and the NCBI GO annotation (GAF) already downloaded
##   - dataIn/sequence_report.tsv           RefSeq accession -> chromosome name
##
## OUTPUT dataOut/annotation/
##   - DMR, DMS and DML gene annotation tables
##   - feature enrichment / depletion tests
##   - the four-panel candidate figure
##   - GO enrichment (DMR-genes and DMS-genes, separately) + dot plot
##   - KEGG enrichment + pathway gene lists + dot plot
##   - bias-fit diagnostic plots
##
## ORDER OF OPERATIONS -- do not shuffle these:
##   gene models -> universe/bias -> features -> annotation -> enrichment tests
##   -> gene lists -> FIGURE -> GO -> KEGG
## The figure needs dml_ann / dmr_ann, so it cannot sit before section 4.
## =============================================================================


## -----------------------------------------------------------------------------
## 0. SETUP
## -----------------------------------------------------------------------------

## Install once:
##   BiocManager::install(c("goseq", "rtracklayer", "limma"))
##   install.packages(c("ggrepel", "patchwork"))
## goseq pulls in BiasedUrn and geneLenDataBase; we never use the built-in
## gene-length tables because we supply our own bias vector.
suppressPackageStartupMessages({
  library(here)
  library(data.table)
  library(GenomicRanges)
  library(rtracklayer)     # read the GFF
  library(bsseq)           # to count measured CpGs per gene
  library(HDF5Array)
  library(goseq)           # bias-corrected enrichment
  library(ggplot2)
  library(dplyr)
})

set.seed(1234)

## -- Paths --------------------------------------------------------------------

ref_dir    <- "/myriadfs/home/ucbt021/Scratch/porpoise_data/reference"
## DL from https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/963/924/675/GCF_963924675.1_mPhoPho1.1/
gff_file   <- file.path(ref_dir, "GCF_963924675.1_mPhoPho1.1_genomic.gff.gz")
gaf_file   <- file.path(ref_dir, "GCF_963924675.1-RS_2024_06_gene_ontology.gaf.gz")
asm_report <- file.path(ref_dir, "GCF_963924675.1_mPhoPho1.1_assembly_report.txt")

cache_dir  <- here("gitignore/cache")
dmr_file   <- here("dataOut/dss/dss_candidate_DMRs.csv")
out_dir    <- here("dataOut/annotation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

seqrep_file <- here("dataIn/sequence_report.tsv")
dml_ps_file <- here("dataOut/dss/dss_DML_per_sample.csv")   # from R02 Section 5b

## -- Parameters ----------------------------------------------------------------

## Promoter window, relative to the TSS: 1.5 kb upstream / 500 bp downstream
prom_up   <- 1500
prom_down <- 500

## CpG-level threshold defining a "DMS".
##   1e-3  -> 10,650 CpGs. Enough genes for enrichment to be computable.
##            To be treated as a discovery set
dms_p_threshold <- 1e-3

## The DML set: CpGs passing the FDR threshold, as opposed to the looser
## discovery threshold above. These 42 sites are the only result in the
## project that survives a formal multiple-testing correction, so they get
## annotated individually. They are NOT run through GO/KEGG -- ~13 genes is
## far too few for enrichment to mean anything.
dml_fdr_threshold <- 0.05

## Maximum distance (bp) from a DMR/DMS to a gene for "nearest gene"
## assignment to be reported as plausibly regulatory: 10kb
max_dist_bp <- 10000

## FIX: moved here from section 2, so every tunable sits in one place.
## A gene enters the universe if at least one of its CpGs was measured.
## Genes with ZERO covered CpGs cannot be hits by construction, so leaving them
## in inflates the denominator and, more importantly, places points at bias = 0
## where nullp()'s monotone spline is least stable.
min_cpg_per_gene <- 1

## KEGG species. KEGG has a native harbour porpoise genome: pphc
## see https://www.genome.jp/kegg/catalog/org_list.html
## FIX: moved here from section 8, same reason.
kegg_species <- "pphc"

## Display filters shared by the GO and KEGG dot plots. Single-gene categories
## otherwise dominate, because genePercent = 100% for a 1/1 term.
plot_p_max      <- 0.05
plot_min_in_cat <- 5
plot_min_hits   <- 2


## -----------------------------------------------------------------------------
## 1. GENE MODELS FROM THE GFF
## -----------------------------------------------------------------------------
## One record per protein-coding gene, on assembled chromosomes only, so the
## annotation matches the CpG set R02 analysed.

message("\n=== 1. Gene models ===")

## Same chromosome table as R02. Accessions stay on every GRanges;
## chrom (=human readable) is an extra column for tables and figures only.
seqrep <- data.table::fread(seqrep_file, sep = "\t", header = TRUE)
data.table::setnames(seqrep, make.names(names(seqrep)))
chr_tab <- seqrep[seqrep$Role == "assembled-molecule",
                  .(refseq = RefSeq.seq.accession,
                    chrom  = as.character(Chromosome.name),
                    len    = as.numeric(Seq.length))]
chr_tab[, idx := seq_len(.N)]
main_chroms <- chr_tab$refseq
chr_map     <- setNames(chr_tab$chrom, chr_tab$refseq)

genes <- rtracklayer::import(gff_file, feature.type = "gene")
message("Gene features in GFF: ", length(genes))
## Gene features in GFF: 22045

if ("gene_biotype" %in% names(mcols(genes))) {
  genes <- genes[genes$gene_biotype == "protein_coding"]
}
genes <- genes[as.character(seqnames(genes)) %in% main_chroms]
message("Protein-coding genes on assembled chromosomes: ", length(genes))
## Protein-coding genes on assembled chromosomes: 18243

## Gene symbol. NCBI GFFs carry it in the `gene` attribute.
gene_symbol <- if ("gene" %in% names(mcols(genes))) {
  as.character(genes$gene)
} else {
  as.character(genes$Name)
}

## Keep a gene description table for later.
## FIX: keyed on `gene_symbol`, the same identifier that ends up in
## genes_univ$symbol and therefore in nearest_gene. Keying on genes$Name worked
## only because Name and gene happen to agree in this GFF -- it is not
## guaranteed, and a silent mismatch would empty the geneDescription column.
geneDesc <- data.frame(Name        = gene_symbol,
                       description = as.character(genes$description),
                       stringsAsFactors = FALSE)
geneDesc <- geneDesc[!duplicated(geneDesc$Name), ]

## NCBI GeneID, pulled out of Dbxref (e.g. "GeneID:123456"). The GAF file may
## key on either symbol or GeneID, so we keep both and match on whichever
## works (checked in section 6).
dbx <- mcols(genes)$Dbxref
gene_entrez <- vapply(as.list(dbx), function(x) {
  h <- grep("^GeneID:", x, value = TRUE)
  if (length(h)) sub("^GeneID:", "", h[1]) else NA_character_
}, character(1))

mcols(genes) <- S4Vectors::DataFrame(symbol = gene_symbol,
                                     entrez = gene_entrez)

## Drop genes with no usable symbol, and collapse duplicate symbols to the
## first occurrence: enrichment works on genes, and a symbol appearing twice
## would be double-counted.
genes <- genes[!is.na(genes$symbol) & genes$symbol != ""]
genes <- genes[!duplicated(genes$symbol)]
message("Genes with a unique symbol: ", length(genes))
## Genes with a unique symbol: 18243

## Promoters: strand-aware, so the window is always upstream in the direction
## of transcription.
proms <- GenomicRanges::trim(
  GenomicRanges::promoters(genes, upstream = prom_up, downstream = prom_down)
)

## "Regulatory domain" per gene = promoter + gene body, as one range.
## punion with fill.gap=TRUE joins them even though they only abut.
domains <- GenomicRanges::punion(genes, proms, fill.gap = TRUE)
mcols(domains) <- mcols(genes)


## -----------------------------------------------------------------------------
## 2. THE UNIVERSE AND THE BIAS VARIABLE
## -----------------------------------------------------------------------------

message("\n=== 2. Universe and bias ===")

bs <- HDF5Array::loadHDF5SummarizedExperiment(file.path(cache_dir, "bs_filt"))
cpg_gr <- bsseq::granges(bs)
message("Measured CpGs: ", format(length(cpg_gr), big.mark = ","))
## 26,333,203

## How many measured CpGs does each gene's regulatory domain contain?
## This single number is the bias variable: it is exactly "how many chances
## did this gene have to contain a DMR".
n_cpg_gene <- GenomicRanges::countOverlaps(domains, cpg_gr)
names(n_cpg_gene) <- domains$symbol

message("CpGs per gene: median ", stats::median(n_cpg_gene),
        ", range ", min(n_cpg_gene), "-", max(n_cpg_gene))
## CpGs per gene: median 263, range 0-21217

message("Genes with 0 measured CpGs (excluded): ", sum(n_cpg_gene == 0))
universe <- names(n_cpg_gene)[n_cpg_gene >= min_cpg_per_gene]
message("Universe (genes with >=", min_cpg_per_gene, " measured CpG): ",
        length(universe), " of ", length(n_cpg_gene))
## Universe (genes with >=1 measured CpG): 18117 of 18243

## Keep the gene objects aligned to the universe for everything downstream.
keep_idx    <- match(universe, domains$symbol)
dom_univ    <- domains[keep_idx]
genes_univ  <- genes[keep_idx]
proms_univ  <- proms[keep_idx]
bias_univ   <- as.numeric(n_cpg_gene[keep_idx])


## -----------------------------------------------------------------------------
## 3. LOAD THE DMRs AND DMSs
## -----------------------------------------------------------------------------

message("\n=== 3. Features to annotate ===")

## -- DMRs ----
dmrs <- data.table::fread(dmr_file)
dmr_gr <- GenomicRanges::GRanges(
  seqnames = dmrs$chr,
  ranges   = IRanges::IRanges(dmrs$start, dmrs$end)
)
mcols(dmr_gr) <- dmrs[, c("rank", "nCG", "areaStat", "diff_pct", "direction")]
message("DMRs: ", length(dmr_gr))
## DMRs: 390

## -- DMSs ----
## The CpG-level test from R02. One row per CpG: chr, pos, stat, pvals, fdrs.
dmlTest <- readRDS(file.path(cache_dir, "dss_dmlTest.rds"))
dms <- dmlTest[dmlTest$pvals < dms_p_threshold, ]
dms_gr <- GenomicRanges::GRanges(
  seqnames = dms$chr,
  ranges   = IRanges::IRanges(dms$pos, dms$pos)
)
mcols(dms_gr) <- S4Vectors::DataFrame(stat  = dms$stat,
                                      pval  = dms$pvals,
                                      fdr   = dms$fdrs)
message("DMSs at p < ", dms_p_threshold, ": ", length(dms_gr))
message("  (of these, FDR < 0.05: ", sum(dms$fdrs < 0.05, na.rm = TRUE), ")")
## DMSs at p < 0.001: 10650
##  (of these, FDR < 0.05: 42)

## -- DMLs ----
## Same object, stricter threshold. Kept separate from the DMS set so the
## two never get conflated in the output.
dml <- dmlTest[!is.na(dmlTest$fdrs) & dmlTest$fdrs < dml_fdr_threshold, ]
dml_gr <- GenomicRanges::GRanges(
  seqnames = dml$chr,
  ranges   = IRanges::IRanges(dml$pos, dml$pos)
)
mcols(dml_gr) <- S4Vectors::DataFrame(stat = dml$stat,
                                      pval = dml$pvals,
                                      fdr  = dml$fdrs)
message("DMLs at FDR < ", dml_fdr_threshold, ": ", length(dml_gr))
## DMLs at FDR < 0.05: 42


## -----------------------------------------------------------------------------
## 4. ANNOTATE FEATURES TO GENES
## -----------------------------------------------------------------------------
## Three pieces of evidence per feature, reported separately rather than
## collapsed, because they mean different things:
##   - promoter overlap : strongest case for a regulatory effect
##   - gene-body overlap: real but weaker, and common by chance in long genes
##   - nearest gene     : context only; an intergenic DMR 50 kb from a gene is
##                        not evidence about that gene

message("\n=== 4. Annotation ===")

annotate_features <- function(feat_gr, label) {
    ## Promoter hits
    ov_p <- suppressWarnings({GenomicRanges::findOverlaps(feat_gr, proms_univ)})
    ## Gene-body hits
    ov_g <- suppressWarnings({GenomicRanges::findOverlaps(feat_gr, genes_univ)})
    ## Nearest gene, whatever the distance
    nr   <- suppressWarnings({GenomicRanges::distanceToNearest(feat_gr, genes_univ)})
    prom_gene <- rep(NA_character_, length(feat_gr))
    prom_gene[S4Vectors::queryHits(ov_p)] <-
        genes_univ$symbol[S4Vectors::subjectHits(ov_p)]
    body_gene <- rep(NA_character_, length(feat_gr))
    body_gene[S4Vectors::queryHits(ov_g)] <-
        genes_univ$symbol[S4Vectors::subjectHits(ov_g)]
    near_gene <- rep(NA_character_, length(feat_gr))
    near_dist <- rep(NA_integer_,   length(feat_gr))
    near_gene[S4Vectors::queryHits(nr)] <-
        genes_univ$symbol[S4Vectors::subjectHits(nr)]
    near_dist[S4Vectors::queryHits(nr)] <- mcols(nr)$distance
    out <- data.frame(
        chr          = as.character(seqnames(feat_gr)),
        chrom        = unname(chr_map[as.character(seqnames(feat_gr))]),   ## readable chromosome names
        start        = start(feat_gr),
        end          = end(feat_gr),
        as.data.frame(mcols(feat_gr)),
        promoter_gene = prom_gene,
        body_gene     = body_gene,
        nearest_gene  = near_gene,
        dist_to_gene  = near_dist,
        stringsAsFactors = FALSE
    )
    ## A single "assigned gene" for enrichment: promoter beats body beats
    ## nearest-within-max_dist_bp. Anything further away gets no gene, which is
    ## the honest answer for a distal intergenic feature.
    out$assigned_gene <- ifelse(
        !is.na(out$promoter_gene), out$promoter_gene,
                         ifelse(!is.na(out$body_gene), out$body_gene,
                         ifelse(!is.na(out$dist_to_gene) & out$dist_to_gene <= max_dist_bp,
                                out$nearest_gene, NA_character_)))
    out$assignment <- ifelse(
        !is.na(out$promoter_gene), "promoter",
                      ifelse(!is.na(out$body_gene), "gene_body",
                      ifelse(!is.na(out$assigned_gene), "nearby", "distal_intergenic")))
    message(label, " assignment:")
    print(table(out$assignment))
    ## add gene description based on previous object geneDesc
    out$geneDescription <- geneDesc$description[match(out$nearest_gene, geneDesc$Name)]
    out
}

dml_ann <- annotate_features(dml_gr, "42 DML")

dms_ann <- annotate_features(dms_gr, "10 650 DMS")

dmr_ann <- annotate_features(dmr_gr, "390 DMR")

## 42 DML assignment:
## distal_intergenic         gene_body            nearby
##               23                17                 2

## 10 650 DMS assignment:
## distal_intergenic         gene_body            nearby          promoter
##             6417              3468               692                73

## 390 DMR assignment:
## distal_intergenic         gene_body            nearby          promoter
##              210               137                36                 7

## FIX: DSS reports region length as end - start + 1, so the +1 keeps this
## column consistent with the median width quoted by R02 (196.5, not 195.5).
dmr_ann$length <- dmr_ann$end - dmr_ann$start + 1L


## -----------------------------------------------------------------------------
## 4b. FEATURE ENRICHMENT / DEPLETION
## -----------------------------------------------------------------------------
## Null = where we COULD have found something, i.e. the annotation categories of
## all tested CpGs. Using genomic bp instead would confound the result with the
## coverage filter, which preferentially retains CpG-dense promoters.

message("\n=== 4b. Feature enrichment (chi-square) ===")

## Category only -- a 26.3M-row data.frame would not fit, and we only need the
## factor. Precedence matches annotate_features(): promoter > body > nearby.
classify <- function(gr) {
  cls <- rep("distal_intergenic", length(gr))
  nr  <- suppressWarnings(GenomicRanges::distanceToNearest(gr, genes_univ))
  d   <- rep(NA_integer_, length(gr))
  d[S4Vectors::queryHits(nr)] <- mcols(nr)$distance
  cls[!is.na(d) & d <= max_dist_bp]          <- "nearby"
  cls[IRanges::overlapsAny(gr, genes_univ)]  <- "gene_body"
  cls[IRanges::overlapsAny(gr, proms_univ)]  <- "promoter"
  factor(cls, levels = c("promoter", "gene_body", "nearby", "distal_intergenic"))
}

bg_p <- prop.table(table(classify(cpg_gr)))
message("Background, all ", format(length(cpg_gr), big.mark = ","), " tested CpGs (%):")
print(round(100 * bg_p, 2))

## Background, all 26,333,203 tested CpGs (%):
##       promoter         gene_body            nearby distal_intergenic
##           1.97             42.55             10.18             45.30

feature_enrichment <- function(ann, label) {
  obs <- table(factor(ann$assignment, levels = names(bg_p)))
  exp <- as.numeric(bg_p) * sum(obs)

  ## Monte Carlo, because the promoter cell has an expected count near 4 --
  ## below where the chi-square approximation is trustworthy.
  cs <- chisq.test(as.numeric(obs), p = as.numeric(bg_p),
                   simulate.p.value = TRUE, B = 1e5)

  out <- data.frame(
    category  = names(obs),
    observed  = as.integer(obs),
    expected  = round(exp, 1),
    obs_exp   = round(as.integer(obs) / exp, 2),
    std_resid = round(as.numeric(cs$residuals), 2),
    p_binom   = vapply(seq_along(obs), function(i)
                  stats::binom.test(as.integer(obs)[i], sum(obs),
                                    as.numeric(bg_p)[i])$p.value, numeric(1)),
    stringsAsFactors = FALSE)
  ## Bonferroni, not BH: only four cells, and they are constrained to sum to a
  ## fixed total, so they are not independent.
  out$p_adj <- stats::p.adjust(out$p_binom, "bonferroni")

  message("\n--- ", label, " (n = ", sum(obs), ") ---")
  message("Overall chi-square = ", round(cs$statistic, 1),
          ", Monte Carlo p = ", signif(cs$p.value, 3))
  print(out, row.names = FALSE, digits = 3)
  invisible(out)
}

enr_dmr <- feature_enrichment(dmr_ann, "390 DMRs")
## --- 390 DMRs (n = 390) ---
## Overall chi-square = 11.8, Monte Carlo p = 0.00894
##           category observed expected obs_exp std_resid  p_binom   p_adj
##           promoter        7      7.7    0.91     -0.25 1.000000 1.00000
##          gene_body      137    166.0    0.83     -2.25 0.002951 0.01180
##             nearby       36     39.7    0.91     -0.58 0.615007 1.00000
## distal_intergenic      210    176.7    1.19      2.51 0.000771 0.00308

## slow so commented
## enr_dms <- feature_enrichment(dms_ann, "10,650 DMSs")
## --- 10,650 DMSs (n = 10650) ---
## Overall chi-square = 1007.1, Monte Carlo p = 1e-05
##           category observed expected obs_exp std_resid   p_binom     p_adj
##           promoter       73      210    0.35     -9.47  5.53e-28  2.21e-27
##          gene_body     3468     4532    0.77    -15.81  3.19e-99  1.28e-98
##             nearby      692     1084    0.64    -11.90  1.34e-40  5.35e-40
##  distal_intergenic     6417     4824    1.33     22.94 3.10e-210 1.24e-209
## NOTE: smoothing correlates neighbouring CpGs, so these 10,650 sites are
## nowhere near independent and the p-values here are anti-conservative by a
## wide margin. We report the obs_exp ratios descriptively; the DMR test above,
## whose 390 regions sit at distinct loci, is the inferential one.

enr_dml <- feature_enrichment(dml_ann, "42 DMLs") ## too few to have power unless effects are massive
## --- 42 DMLs (n = 42) ---
## Overall chi-square = 2.9, Monte Carlo p = 0.379
##           category observed expected obs_exp std_resid p_binom p_adj
##           promoter        0      0.8    0.00     -0.91   1.000     1
##          gene_body       17     17.9    0.95     -0.21   0.876     1
##             nearby        2      4.3    0.47     -1.10   0.315     1
##  distal_intergenic       23     19.0    1.21      0.91   0.278     1

write.csv(enr_dmr, file.path(out_dir, "feature_enrichment_DMR.csv"), row.names = FALSE)
## Too big. write.csv(enr_dms, file.path(out_dir, "feature_enrichment_DMS.csv"), row.names = FALSE)
write.csv(enr_dml, file.path(out_dir, "feature_enrichment_DML.csv"), row.names = FALSE)


## -----------------------------------------------------------------------------
## 4c. WRITE ANNOTATION TABLES AND BUILD GENE LISTS
## -----------------------------------------------------------------------------

write.csv(dmr_ann, file.path(out_dir, "DMR390_gene_annotation.csv"),
          row.names = FALSE)
write.csv(dml_ann, file.path(out_dir, "DML42_gene_annotation.csv"),
          row.names = FALSE)
## don't save dms_ann, too big

dmr_genes <- unique(stats::na.omit(dmr_ann$assigned_gene))
dms_genes <- unique(stats::na.omit(dms_ann$assigned_gene))
dml_genes <- unique(stats::na.omit(dml_ann$assigned_gene))

message("\nGenes with >=1 DMR (390 DMRs): ", length(dmr_genes))
message("Genes with >=1 DMS (10 650 DMSs): ", length(dms_genes))
message("Genes with >=1 DML (42 DMLs): ", length(dml_genes))
## Genes with >=1 DMR (390 DMRs): 153
## Genes with >=1 DMS (10 650 DMSs): 1544
## Genes with >=1 DML (42 DMLs): 13

## Does any DML sit inside a called DMR? Overlap means the two analyses agree
## on that locus, which is the strongest evidence in the dataset.
## FIX: > 0 rather than == 1, and computed once. DMRs do not currently overlap
## one another, but == 1 would silently drop any DML that fell in two.
dml_in_dmr <- GenomicRanges::countOverlaps(dml_gr, dmr_gr) > 0
message("\nDMLs falling inside a called DMR: ", sum(dml_in_dmr),
        " of ", length(dml_gr))
## DMLs falling inside a called DMR: 14 of 42

## dml_ann rows are in dml_gr order (annotate_features does not reorder), so
## dml_in_dmr indexes it directly. Do not sort dml_ann above this line.
print(dml_ann[dml_in_dmr, c("chrom", "start", "nearest_gene",
                            "assignment", "geneDescription")],
      row.names = FALSE)

## Which genes carry BOTH a DMR and an FDR-passing DML? These are the loci on
## which the two levels of the analysis agree.
both_genes <- sort(intersect(dmr_genes, dml_genes))
message("\nGenes with both a DMR and a DML: ", length(both_genes), " -- ",
        paste(both_genes, collapse = ", "))
## Genes with both a DMR and a DML: 9 -- GRK3, LOC136139078, LOC136140315, RAB3C, SDK1, SGCZ, TSGA10, UNC80, WIZ

## -----------------------------------------------------------------------------
## 5. MAIN FIGURE -- effect vs evidence, and genomic distribution
## -----------------------------------------------------------------------------
## MOVED: this block previously sat before section 4 and referenced dml_ann /
## dmr_ann, which did not exist yet. It must run after the annotation.
##
##   A  the 42 FDR-passing CpGs: effect size vs evidence
##   B  the 390 candidate regions: the same view
##   C  Manhattan of the 42 CpGs, genic sites labelled
##   D  Manhattan of the 390 regions, strongest genic regions labelled

message("\n=== 5. Main figure ===")

## ggrepel is used for all four panels. Panels C and D anchor each gene's label
## at its strongest feature and link the anchor to that gene's other features.
##   install.packages("ggrepel")
has_repel <- requireNamespace("ggrepel", quietly = TRUE)
if (!has_repel)
  message("ggrepel not installed -- labels will be plain and may overlap. ",
          'install.packages("ggrepel")')

## -- alternating chromosome colours -----------------------------------------
## Soft blue / soft amber. Blue-vs-orange is the safest axis for colour-vision
## deficiency, and both are light enough to print without a solid black band.
chr_fill <- c("0" = "#8DB3D9", "1" = "#E0B583")

## -- effect sizes for the DMLs, from R02 Section 5b -------------------------
if (!file.exists(dml_ps_file))
  stop("Missing ", dml_ps_file, " -- add Section 5b to R02_dss.R and rerun it.")
dml_ps <- data.table::fread(dml_ps_file)
dml_ann$diff_pct <- dml_ps$diff_pct[
  match(paste(dml_ann$chr, dml_ann$start), paste(dml_ps$chr, dml_ps$pos))]
stopifnot(!anyNA(dml_ann$diff_pct))

## -- cumulative genomic coordinate and chromosome junctions -----------------
chr_tab[, offset := cumsum(c(0, utils::head(len, -1)))]
chr_off    <- setNames(chr_tab$offset, chr_tab$refseq)
chr_mid    <- chr_tab$offset + chr_tab$len / 2
chr_bounds <- chr_tab$offset[-1]          # left edge of chr 2 .. X

## -- one label per gene, at its strongest feature (scatter panels) ----------
## Several features share a gene -- GRK3, WIZ and SGCZ each carry two DMLs --
## and repeating a label implies more independent evidence than exists.
pick_labels <- function(ann, score, genic_only = TRUE, n_max = Inf) {
  ok  <- !is.na(ann$assigned_gene)
  if (genic_only) ok <- ok & ann$assignment %in% c("promoter", "gene_body")
  lab <- rep(NA_character_, nrow(ann))
  if (!any(ok)) return(lab)
  i    <- which(ok)
  best <- vapply(split(i, ann$assigned_gene[i]),
                 function(j) j[which.max(score[j])], integer(1))
  if (length(best) > n_max) best <- best[order(-score[best])][seq_len(n_max)]
  lab[best] <- ann$assigned_gene[best]
  lab
}

add_repel <- function(p, d) {
  if (!any(!is.na(d$lab))) return(p)
  dl <- d[!is.na(d$lab), ]
  if (has_repel) {
    p + ggrepel::geom_text_repel(
      data = dl, aes(label = lab), size = 2.5, fontface = "italic",
      min.segment.length = 0, segment.size = 0.25, segment.colour = "grey55",
      max.overlaps = Inf, box.padding = 0.4, seed = 1234)
  } else {
    p + geom_text(data = dl, aes(label = lab), size = 2.5,
                  fontface = "italic", vjust = -0.8)
  }
}

## -- gene anchors for the Manhattan panels ----------------------------------
## One label per gene, anchored at that gene's strongest feature so ggrepel can
## place it close to the data. Where a gene carries several features, faint
## segments link the anchor to the others, so the label still clearly belongs
## to the whole cluster and not just to one point.
gene_anchors <- function(d, n_max = Inf) {
  out <- list(lab = NULL, seg = NULL)
  ok  <- !is.na(d$gene) & d$genic
  if (!any(ok)) return(out)

  dd <- d[ok, , drop = FALSE]

  ## rank genes by their strongest feature, keep the top n_max
  best <- sort(tapply(dd$yval, dd$gene, max), decreasing = TRUE)
  keep <- names(best)[seq_len(min(n_max, length(best)))]
  dd   <- dd[dd$gene %in% keep, , drop = FALSE]

  rows     <- split(seq_len(nrow(dd)), dd$gene)
  anchor_i <- vapply(rows, function(j) j[which.max(dd$yval[j])], integer(1))

  out$lab <- data.frame(cum  = dd$cum[anchor_i],
                        yval = dd$yval[anchor_i],
                        lab  = names(rows),
                        stringsAsFactors = FALSE)

  seg <- do.call(rbind, lapply(names(rows), function(g) {
    j <- setdiff(rows[[g]], anchor_i[[g]])
    if (!length(j)) return(NULL)
    data.frame(cum  = dd$cum[j],  yval = dd$yval[j],
               ax   = dd$cum[anchor_i[[g]]],
               ay   = dd$yval[anchor_i[[g]]])
  }))
  out$seg <- seg
  out
}

manhattan <- function(d, ga, ylab, ttl, sub = NULL, top_expand = 0.20) {
  p <- ggplot(d, aes(x = cum, y = yval)) +
    geom_vline(xintercept = chr_bounds, colour = "grey85", size = 0.15) +
    geom_point(aes(colour = shade), size = 1.9, alpha = 0.95,
               show.legend = FALSE) +
    scale_colour_manual(values = chr_fill) +
    scale_x_continuous(breaks = chr_mid, labels = chr_tab$chrom,
                       expand = expansion(mult = 0.01)) +
    scale_y_continuous(expand = expansion(mult = c(0.04, top_expand))) +
    labs(x = "Chromosome", y = ylab, title = ttl, subtitle = sub) +
    theme_minimal(base_size = 10) +
    theme(panel.grid.major.x = element_blank(),
          panel.grid.minor   = element_blank(),
          axis.text.x        = element_text(size = 7))

  ## links from each gene's anchor to its other features, drawn under the label
  if (!is.null(ga$seg))
    p <- p + geom_segment(data = ga$seg,
                          aes(x = cum, y = yval, xend = ax, yend = ay),
                          inherit.aes = FALSE, colour = "grey60", size = 0.22)

  if (!is.null(ga$lab)) {
    p <- if (has_repel) {
      p + ggrepel::geom_text_repel(
        data = ga$lab, aes(x = cum, y = yval, label = lab),
        inherit.aes = FALSE, size = 2.5, fontface = "italic",
        min.segment.length = 0, segment.size = 0.25,
        segment.colour = "grey55", max.overlaps = Inf,
        box.padding = 0.35, point.padding = 0.25,
        direction = "both", seed = 1234)
    } else {
      p + geom_text(data = ga$lab, aes(x = cum, y = yval, label = lab),
                    inherit.aes = FALSE, size = 2.5, fontface = "italic",
                    vjust = -0.8)
    }
  }
  p
}

## -- Panel A: DMLs, effect vs evidence --------------------------------------
dA <- data.frame(
  diff_pct   = dml_ann$diff_pct,
  stat       = abs(dml_ann$stat),
  assignment = factor(dml_ann$assignment,
                      levels = c("promoter", "gene_body", "nearby",
                                 "distal_intergenic")),
  lab        = pick_labels(dml_ann, abs(dml_ann$stat)))

pA <- ggplot(dA, aes(x = diff_pct, y = stat)) +
  geom_vline(xintercept = 0, colour = "grey50", size = 0.3) +
  geom_point(aes(shape = assignment), size = 2.2, alpha = 0.85,
             colour = "grey20") +
  scale_shape_manual(values = c(promoter = 15, gene_body = 16,
                                nearby = 17, distal_intergenic = 1),
                     drop = FALSE) +
  labs(x = "Methylation difference, high - low PCB (pp)",
       y = "|Wald statistic|", shape = NULL,
       title = "A   Differentially methylated CpGs",
       subtitle = paste0(nrow(dA), " sites at FDR < ", dml_fdr_threshold)) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        legend.position = "bottom", legend.key.size = unit(0.4, "cm"))
pA <- add_repel(pA, dA)

## -- Panel B: DMRs, effect vs evidence --------------------------------------
## Built from dmr_ann, not dmrs, because it needs the gene assignment.
dB <- data.frame(
  diff_pct = dmr_ann$diff_pct,
  areaStat = abs(dmr_ann$areaStat),
  nCG      = dmr_ann$nCG,
  lab      = pick_labels(dmr_ann, abs(dmr_ann$areaStat), n_max = 20))

pB <- ggplot(dB, aes(x = diff_pct, y = areaStat)) +
  geom_vline(xintercept = 0, colour = "grey50", size = 0.3) +
  geom_point(aes(size = nCG), alpha = 0.5, colour = "grey25") +
  scale_size_continuous(range = c(0.8, 3.5)) +
  labs(x = "Methylation difference, high - low PCB (pp)",
       y = "|areaStat|", size = "CpGs",
       title = "B   Candidate regions",
       subtitle = paste0(nrow(dB), " regions at CpG p < ", dms_p_threshold,
                         "; 20 strongest genic regions labelled")) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        legend.position = "bottom", legend.key.size = unit(0.4, "cm"))
pB <- add_repel(pB, dB)

## -- Panel C: Manhattan, CpG level ------------------------------------------
dC <- data.frame(
  cum   = unname(chr_off[dml_ann$chr]) + dml_ann$start,
  yval  = -log10(dml_ann$pval),
  shade = factor(chr_tab$idx[match(dml_ann$chr, chr_tab$refseq)] %% 2),
  gene  = dml_ann$assigned_gene,
  genic = dml_ann$assignment %in% c("promoter", "gene_body"))

pC <- manhattan(dC, gene_anchors(dC),
                expression(-log[10](p)), "C   CpG-level",
                "Genic sites labelled; links join multiple sites in one gene")

## -- Panel D: Manhattan, region level ---------------------------------------
dD <- data.frame(
  cum   = unname(chr_off[dmr_ann$chr]) + dmr_ann$start,
  yval  = abs(dmr_ann$areaStat),
  shade = factor(chr_tab$idx[match(dmr_ann$chr, chr_tab$refseq)] %% 2),
  gene  = dmr_ann$assigned_gene,
  genic = dmr_ann$assignment %in% c("promoter", "gene_body"))

pD <- manhattan(dD, gene_anchors(dD, n_max = 20),
                "|areaStat|", "D   Region-level",
                "20 strongest genic genes labelled")

## -- Assemble ---------------------------------------------------------------
fig_file <- file.path(out_dir, "Figure_candidates.pdf")
if (requireNamespace("patchwork", quietly = TRUE)) {
  fig <- (pA | pB) / (pC | pD)
  ggsave(fig_file, fig, width = 11, height = 9)
} else if (requireNamespace("gridExtra", quietly = TRUE)) {
  pdf(fig_file, width = 11, height = 9)
  gridExtra::grid.arrange(pA, pB, pC, pD, ncol = 2)
  dev.off()
} else {
  message('Neither patchwork nor gridExtra installed -- writing panels ',
          'separately. install.packages("patchwork")')
  for (nm in c("A", "B", "C", "D"))
    ggsave(sub("\\.pdf$", paste0("_", nm, ".pdf"), fig_file),
           get(paste0("p", nm)), width = 5.5, height = 4.5)
}
message("Figure written: ", fig_file)
## Figure written: /myriadfs/home/ucbt021/Scratch/2026_porpoisePollution/dataOut/annotation/Figure_candidates.pdf

## -----------------------------------------------------------------------------
## 6. GO ANNOTATION FROM THE NCBI GAF
## -----------------------------------------------------------------------------
## GAF 2.x is 17 tab-separated columns with '!' comment lines. The ones we
## need: 2 = object ID (GeneID), 3 = symbol, 4 = qualifier, 5 = GO ID,
## 7 = evidence code, 9 = aspect (P/F/C).

message("\n=== 6. GO annotation ===")

gaf <- data.table::fread(
  cmd = paste0("zcat ", shQuote(gaf_file), " | grep -v '^!'"),
  sep = "\t", header = FALSE, quote = "", fill = TRUE,
  select = 1:17,
  col.names = c("DB", "object_id", "symbol", "qualifier", "go_id",
                "reference", "evidence", "with_from", "aspect",
                "object_name", "synonym", "object_type", "taxon",
                "date", "assigned_by", "extension", "product_form")
)
message("GAF rows: ", nrow(gaf))
## GAF rows: 84890

## Drop NOT annotations -- they assert a gene is NOT in a term, and treating
## them as membership silently corrupts the gene sets.
gaf <- gaf[!grepl("NOT", qualifier, fixed = TRUE)]

## Keep the three GO aspects separate; mixing them makes results hard to read.
##   P = biological process, F = molecular function, C = cellular component

## The GAF may key on symbol or on GeneID. We test both and use whichever
## matches more of our universe, rather than assuming.
match_sym <- sum(unique(gaf$symbol)    %in% universe)
match_eid <- sum(unique(gaf$object_id) %in% genes_univ$entrez)
message("GAF keys matching universe -- by symbol: ", match_sym,
        ", by GeneID: ", match_eid)
## GAF keys matching universe -- by symbol: 16539, by GeneID: 16539

if (match_eid > match_sym) {
  message("Using GeneID as the GAF key.")
  eid2sym <- setNames(genes_univ$symbol, genes_univ$entrez)
  gaf$gene <- eid2sym[as.character(gaf$object_id)]
} else {
  message("Using symbol as the GAF key.")
  gaf$gene <- gaf$symbol
}

gaf <- gaf[!is.na(gene) & gene %in% universe]
message("GAF rows mapped to the universe: ", nrow(gaf))
## GAF rows mapped to the universe: 84407

if (nrow(gaf) < 1000) {
  stop("Very few GO annotations mapped to the universe (", nrow(gaf), "). ",
       "Check that the GAF and the GFF use the same identifiers before ",
       "trusting anything below.")
}

## goseq wants a two-column gene -> category frame.
go_map <- unique(as.data.frame(gaf[, .(gene, go_id)]))
message("Unique gene-GO pairs: ", nrow(go_map),
        " covering ", length(unique(go_map$gene)), " genes and ",
        length(unique(go_map$go_id)), " terms")
## Unique gene-GO pairs: 74582 covering 16539 genes and 8020 terms

## Number of universe genes with NO GO annotation -- goseq drops these, so this
## is the figure the methods section needs, not the universe size.
message("Universe genes with no GO annotation (dropped by goseq): ",
        length(setdiff(universe, unique(go_map$gene))))
## Universe genes with no GO annotation (dropped by goseq): 1578

## Aspect lookup, for labelling results later.
go_aspect <- unique(as.data.frame(gaf[, .(go_id, aspect)]))
go_aspect <- go_aspect[!duplicated(go_aspect$go_id), ]


## -----------------------------------------------------------------------------
## 7. BIAS-CORRECTED ENRICHMENT  (the core of the analysis)
## -----------------------------------------------------------------------------
## For each gene set collection (GO, then KEGG) and each feature type (DMR,
## DMS), we:
##   1. build a 0/1 vector over the universe
##   2. fit P(gene is a hit) ~ s(number of measured CpGs)      <- nullp()
##   3. test each category against a null that respects that curve <- goseq()
##
## Step 2 is the CpG-density correction. The fitted curve is also saved as a
## plot: if it slopes upward, the bias is real in your data and an uncorrected
## Fisher test would have been wrong (it is the case here -- the curve rises
## roughly 35-fold across the range of CpG counts).

run_goseq <- function(hit_genes, gene2cat, label, method = "Wallenius") {

  ## 0/1 over the universe, in universe order, with the bias aligned.
  de <- as.integer(universe %in% hit_genes)
  names(de) <- universe

  message("\n--- goseq: ", label, " ---")
  message("hits in universe: ", sum(de), " / ", length(de))

  if (sum(de) < 20) {
    warning("Only ", sum(de), " hit genes for ", label,
            " -- enrichment will be unstable. Interpret with great caution.")
  }

  ## nullp fits the probability weighting function. plot.fit=TRUE draws the
  ## bias curve; we capture it to a PDF rather than the default device.
  pdf(file.path(out_dir, paste0("biasfit_", label, ".pdf")),
      width = 6, height = 5)
  pwf <- goseq::nullp(DEgenes = de, bias.data = bias_univ, plot.fit = TRUE)
  dev.off()

  ## Wallenius is goseq's default approximation and is appropriate here.
  ## Use method="Sampling" if we want a slower, assumption-free version.
  res <- goseq::goseq(pwf, gene2cat = gene2cat, method = method,
                      use_genes_without_cat = FALSE)

  ## goseq returns raw p-values; apply BH ourselves so the column is explicit.
  res$FDR_over <- stats::p.adjust(res$over_represented_pvalue, method = "BH")

  ## Also run WITHOUT the bias correction, purely as a diagnostic: the
  ## difference between the two tells you how much the bias was doing.
  pwf_flat <- pwf
  pwf_flat$pwf <- rep(mean(de), length(de))
  res_flat <- goseq::goseq(pwf_flat, gene2cat = gene2cat,
                           method = "Hypergeometric",
                           use_genes_without_cat = FALSE)
  res$pvalue_uncorrected <-
    res_flat$over_represented_pvalue[match(res$category, res_flat$category)]

  ## Keep the PWF: bias-aware fold enrichment needs the per-gene weights, and
  ## recomputing them later would be both wasteful and easy to get wrong.
  attr(res, "pwf") <- pwf

  res
}

## Report the count below a threshold ALONGSIDE the number expected by chance.
## Without the second number a list of terms at p <= 0.05 reads as a result
## when it may be fewer than noise would give.
report_counts <- function(res, label, p_max = 0.05) {
  nt <- sum(res$numDEInCat > 0)
  message(label, ": ", sum(res$FDR_over <= 0.05, na.rm = TRUE),
          " at FDR <= 0.05 | ",
          sum(res$over_represented_pvalue <= p_max, na.rm = TRUE),
          " at p <= ", p_max,
          "  (categories tested: ", nt,
          "; expected at p <= ", p_max, " by chance: ", round(p_max * nt), ")")
  invisible(nt)
}

## From package vignette (how to read our results):
##     goseq returns a data frame with several columns.  The first column
##     gives the name of the category, the second gives the p-value for
##     the associated category being over represented amongst DE genes.
##     The third column gives the p-value for the associated category
##     being under represented amongst DE genes.  The p-values have not
##     been corrected for multiple hypothesis testing. The fourth and
##     fifth columns give the number of differentially expressed genes in
##     the category and total genes in the category respectively. If any
##     of the categories was a GO term, there will be two additional
##     columns for the GO term and its ontology.

## -- 7a. GO, DMR genes ----
go_dmr <- run_goseq(dmr_genes, go_map, "GO_DMR")
go_dmr$aspect <- go_aspect$aspect[match(go_dmr$category, go_aspect$go_id)]
##--- goseq: GO_DMR ---
## hits in universe: 153 / 18117

## -- 7b. GO, DMS genes ----
go_dms <- run_goseq(dms_genes, go_map, "GO_DMS")
go_dms$aspect <- go_aspect$aspect[match(go_dms$category, go_aspect$go_id)]
##--- goseq: GO_DMS ---
## hits in universe: 1544 / 18117

write.csv(go_dmr, file.path(out_dir, "GO_enrichment_DMR.csv"), row.names = FALSE)
write.csv(go_dms, file.path(out_dir, "GO_enrichment_DMS.csv"), row.names = FALSE)

report_counts(go_dmr, "GO / DMR")
report_counts(go_dms, "GO / DMS")
## Nothing passes FDR in either set.

## GO / DMR: 0 at FDR <= 0.05 | 90 at p <= 0.05  (categories tested: 413; expected at p <= 0.05 by chance: 21)
## GO / DMS: 0 at FDR <= 0.05 | 102 at p <= 0.05  (categories tested: 2213; expected at p <= 0.05 by chance: 111)


## -----------------------------------------------------------------------------
## 7c. GO DOT PLOT -- goseq results, raw over-representation p-value
## -----------------------------------------------------------------------------
## Coloured by the uncorrected p-value because every FDR_over is 1. The size
## and hit-count filters are not optional: without them, single-gene categories
## render at genePercent = 100 and dominate the figure.

makeGOdf <- function(res, effect_label, p_max = plot_p_max,
                     min_in_cat = plot_min_in_cat, min_hits = plot_min_hits) {
  keep <- !is.na(res$over_represented_pvalue) &
          !is.na(res$ontology) &                     ## FIX: an NA ontology
          res$over_represented_pvalue <= p_max &     ## would create an empty
          res$numInCat   >= min_in_cat &             ## facet panel
          res$numDEInCat >= min_hits
  nt <- sum(res$numDEInCat > 0)
  message(effect_label, ": ", sum(keep), " terms at p <= ", p_max,
          " with >=", min_hits, " hits in a term of >=", min_in_cat,
          "  (tested: ", nt, "; expected at p <= ", p_max,
          " by chance: ", round(p_max * nt), ")")
  if (!any(keep)) return(NULL)
  d <- res[keep, , drop = FALSE]
  data.frame(
    GO.id       = d$category,
    GO.name     = d$term,
    GO.category = c(BP = "Biological processes",
                    CC = "Cellular components",
                    MF = "Molecular functions")[d$ontology],
    p.value     = d$over_represented_pvalue,
    Count       = d$numDEInCat,
    Size        = d$numInCat,
    genePercent = 100 * d$numDEInCat / d$numInCat,
    Effect      = effect_label,
    stringsAsFactors = FALSE)
}

makeGOplot <- function(dfGO, p_max = plot_p_max, posleg = "top") {
  ## terms ordered by their best p-value across effects, strongest at the top
  best <- tapply(dfGO$p.value, dfGO$GO.name, min)
  dfGO$GO.name     <- factor(dfGO$GO.name,
                             levels = names(sort(best, decreasing = TRUE)))
  dfGO$Effect      <- factor(dfGO$Effect, levels = unique(dfGO$Effect))
  dfGO$GO.category <- factor(dfGO$GO.category,
                             levels = c("Biological processes",
                                        "Cellular components",
                                        "Molecular functions"))

  ggplot(dfGO, aes(x = Effect, y = GO.name)) +
    geom_point(aes(colour = p.value, size = genePercent)) +
    scale_colour_gradient(
      name = "over-representation\np-value (uncorrected)",
      low = "red", high = "blue",
      limits = c(0, p_max),
      breaks = c(0, p_max / 2, p_max),
      labels = c("0", format(p_max / 2), format(p_max))) +
    scale_size_continuous(name = "% of genes in term") +
    theme_bw() + ylab("") + xlab("") +
    theme(legend.box.background = element_rect(fill = "#ebebeb", colour = "#ebebeb"),
          legend.background     = element_rect(fill = "#ebebeb", colour = "#ebebeb"),
          legend.key            = element_rect(fill = "#ebebeb", colour = "#ebebeb"),
          legend.position = posleg,
          axis.text.y = element_text(size = 8),
          axis.text.x = element_text(size = 8, hjust = 1)) +
    facet_wrap(~ GO.category, scales = "free")
}

dfGO <- do.call(rbind, list(makeGOdf(go_dmr, "DMR"),
                            makeGOdf(go_dms, "DMS")))
## DMR: 14 terms at p <= 0.05 with >=2 hits in a term of >=5
## DMS: 49 terms at p <= 0.05 with >=2 hits in a term of >=5

if (!is.null(dfGO)) {
  p_go <- makeGOplot(dfGO)
  ggsave(file.path(out_dir, "GO_dotplot.pdf"), p_go, width = 12, height = 7)
  write.csv(dfGO, file.path(out_dir, "GO_dotplot_data.csv"), row.names = FALSE)
} else {
  message("No term passed the filters -- nothing to plot.")
}


## -----------------------------------------------------------------------------
## 8. KEGG
## -----------------------------------------------------------------------------
## KEGG gene sets are fetched for `kegg_species` and mapped onto porpoise gene
## symbols. The map is run through goseq, so KEGG gets the SAME CpG-count bias
## correction as GO. That is the main reason not to use a stock enrichKEGG().

message("\n=== 8. KEGG ===")

## ON THE LOGIN NODE, interactively, once:
##kegg_links <- limma::getGeneKEGGLinks(species.KEGG = "pphc")
##path_names <- limma::getKEGGPathwayNames(species.KEGG = "pphc",
##                                         remove.qualifier = TRUE)
##saveRDS(list(links = kegg_links, names = path_names),
##        file.path(ref_dir, "kegg_pphc.rds"))

## Read the cached KEGG download instead of hitting the API from a compute
## node, which has no outbound HTTPS.
kegg_cache <- file.path(ref_dir, "kegg_pphc.rds")
kegg_ok <- file.exists(kegg_cache)
if (kegg_ok) {
  .kg        <- readRDS(kegg_cache)
  kegg_links <- .kg$links
  path_names <- .kg$names
} else {
  message("KEGG cache not found at ", kegg_cache,
          " -- run the login-node fetch first. Skipping KEGG.")
  kegg_links <- NULL
  path_names <- NULL
}

if (kegg_ok && !is.null(kegg_links)) {

    ## getGeneKEGGLinks returns Entrez GeneID and PathwayID ("path:pphc04110").
    kegg_links$PathwayID <- sub("^path:", "", kegg_links$PathwayID)

    ## Native species code: GeneIDs are already the organism's own.
    kegg_links$gene <- genes_univ$symbol[
                     match(as.character(kegg_links$GeneID), genes_univ$entrez)]

    kegg_map <- unique(kegg_links[!is.na(kegg_links$gene) &
                                  kegg_links$gene %in% universe,
                                  c("gene", "PathwayID")])
    names(kegg_map) <- c("gene", "pathway")
    message("Gene-pathway pairs in the universe: ", nrow(kegg_map),
            " covering ", length(unique(kegg_map$gene)), " genes and ",
            length(unique(kegg_map$pathway)), " pathways")
    message("Universe genes with no KEGG annotation (dropped by goseq): ",
            length(setdiff(universe, unique(kegg_map$gene))))

    ## FIX: the live re-fetch of path_names that used to sit here overwrote the
    ## cached value. On a compute node it fails, tryCatch returns NULL,
    ## add_names() then silently does nothing, and sections 8c and 8d die on a
    ## missing pathway_name column. path_names already came from the cache.
    add_names <- function(res) {
        if (!is.null(path_names)) {
            pid <- sub("^path:", "", path_names$PathwayID)
            res$pathway_name <- path_names$Description[match(res$category, pid)]
        } else {
            res$pathway_name <- NA_character_
        }
        res
    }

    kegg_dmr <- add_names(run_goseq(dmr_genes, kegg_map, "KEGG_DMR"))
    kegg_dms <- add_names(run_goseq(dms_genes, kegg_map, "KEGG_DMS"))

    write.csv(kegg_dmr, file.path(out_dir, "KEGG_enrichment_DMR.csv"),
              row.names = FALSE)
    write.csv(kegg_dms, file.path(out_dir, "KEGG_enrichment_DMS.csv"),
              row.names = FALSE)

    ## -------------------------------------------------------------------------
    ## 8b. HOW MANY PATHWAYS PASS?
    ## -------------------------------------------------------------------------
    ## FIX: 8b-8d used to sit outside this if(), so a missing KEGG cache made
    ## them error on an undefined kegg_dmr rather than being skipped.
    report_counts(kegg_dmr, "KEGG / DMR")
    report_counts(kegg_dms, "KEGG / DMS")
    ## Nothing passes FDR in either set.
## KEGG / DMR: 0 at FDR <= 0.05 | 4 at p <= 0.05  (categories tested: 188; expected at p <= 0.05 by chance: 9)
## KEGG / DMS: 0 at FDR <= 0.05 | 3 at p <= 0.05  (categories tested: 339; expected at p <= 0.05 by chance: 17)

    ## -------------------------------------------------------------------------
    ## 8c. WHICH GENES PUT EACH PATHWAY ON THE LIST
    ## -------------------------------------------------------------------------
    ## The pathway name is only a label; these genes are the candidates.

    pathway_genes <- function(res, hit_genes, label, p_max = plot_p_max,
                              min_in_cat = plot_min_in_cat,
                              min_hits = plot_min_hits) {
      keep <- !is.na(res$over_represented_pvalue) &
              res$over_represented_pvalue <= p_max &
              res$numInCat >= min_in_cat & res$numDEInCat >= min_hits
      if (!any(keep)) {
        message(label, ": no pathway passed the filters."); return(NULL)
      }
      d <- res[keep, , drop = FALSE]
      d <-
          d[order(d$over_represented_pvalue), ]

      out <- do.call(rbind, lapply(seq_len(nrow(d)), function(i) {
        g <- sort(intersect(kegg_map$gene[kegg_map$pathway == d$category[i]],
                            hit_genes))
        data.frame(pathway      = d$category[i],
                   pathway_name = d$pathway_name[i],
                   p_value      = d$over_represented_pvalue[i],
                   FDR          = d$FDR_over[i],
                   n_hits       = d$numDEInCat[i],
                   n_in_pathway = d$numInCat[i],
                   genePercent  = round(100 * d$numDEInCat[i] / d$numInCat[i], 1),
                   genes        = paste(g, collapse = ", "),
                   stringsAsFactors = FALSE)
      }))
      message("\n--- ", label, " ---")
      print(out[, c("pathway_name", "n_hits", "n_in_pathway", "p_value", "genes")],
            row.names = FALSE, digits = 3)
      out
    }

    kegg_genes_dmr <- pathway_genes(kegg_dmr, dmr_genes, "KEGG / DMR")
    kegg_genes_dms <- pathway_genes(kegg_dms, dms_genes, "KEGG / DMS")
    
    kg_all <- rbind(
      if (!is.null(kegg_genes_dmr)) cbind(set = "DMR", kegg_genes_dmr),
      if (!is.null(kegg_genes_dms)) cbind(set = "DMS", kegg_genes_dms))
    if (!is.null(kg_all))
      write.csv(kg_all, file.path(out_dir, "KEGG_pathway_genes.csv"),
                row.names = FALSE)

## --- KEGG / DMR ---
##                                       pathway_name n_hits n_in_pathway p_value
##  Virion - Ebolavirus, Lyssavirus and Morbillivirus      2           14 0.00519
##                            IL-17 signaling pathway      2           86 0.04158
##                             Olfactory transduction      3          141 0.04318
##                                     Gastric cancer      4          147 0.04533
##                   genes
##           CHRNA1, NCAM1
##            CSF2, ELAVL1
##     CNGA4, GRK3, SLC8A1
##  AKT3, CDH17, MET, SHC4
## 
## --- KEGG / DMS ---
##                                pathway_name n_hits n_in_pathway p_value
##              Primary bile acid biosynthesis      4           17  0.0291
##  Valine, leucine and isoleucine degradation      9           51  0.0341
##                          IgSF CAM signaling     55          300  0.0415

##             genes
##                                                                                                                                                                                                                                                                                                                                                                   AMACR, CYP39A1, CYP7B1, HSD17B4
##                                                                                                                                                                                                                                                                                                                                  ACADM, ACADSB, AOX1, BCKDHB, DBT, HIBADH, HMGCLL1, HMGCS2, OXCT1
##  AKT3, ANK2, APP, CABLES1, CADM1, CADM2, CDH1, CDH2, CNTN1, CNTNAP2, DCC, EPB41L2, EPB41L3, ERC1, GRIP1, IGSF5, IL1RAPL1, IL1RAPL2, ITGA4, JAM3, LRFN5, LRRTM4, MAGI1, MAGI2, MAP2, MAPK9, MPP3, MYH14, NCAM1, NECTIN3, NLGN1, NLGN4X, NRP1, NRP2, NTRK3, PAK3, PARD3, PLXNA2, PPFIA2, PRKCA, PTK2, PTPRD, PTPRZ1, RDX, ROBO1, ROBO2, SLIT2, SRGAP1, TJP1, TRPC6, TUBB6, UNC5C, UNC5D, VAV3, WASL
## DMR: 4 pathways at p <= 0.05 with >=2 hits in a pathway of >=5  (tested: 188; expected at p <= 0.05 by chance: 9)
## DMS: 3 pathways at p <= 0.05 with >=2 hits in a pathway of >=5  (tested: 339; expected at p <= 0.05 by chance: 17)
    ##

## Warning messages:
## 1: In pcls(G) : initial point very close to some inequality constraints
## 2: In pcls(G) : initial point very close to some inequality constraints
    
    ## -------------------------------------------------------------------------
    ## 8d. KEGG DOT PLOT -- same logic as the GO plot, no ontology facet
    ## -------------------------------------------------------------------------

    makeKEGGdf <- function(res, effect_label, p_max = plot_p_max,
                           min_in_cat = plot_min_in_cat,
                           min_hits = plot_min_hits) {
      keep <- !is.na(res$over_represented_pvalue) &
              res$over_represented_pvalue <= p_max &
              res$numInCat >= min_in_cat & res$numDEInCat >= min_hits
      nt <- sum(res$numDEInCat > 0)
      message(effect_label, ": ", sum(keep), " pathways at p <= ", p_max,
              " with >=", min_hits, " hits in a pathway of >=", min_in_cat,
              "  (tested: ", nt, "; expected at p <= ", p_max,
              " by chance: ", round(p_max * nt), ")")
      if (!any(keep)) return(NULL)
      d <- res[keep, , drop = FALSE]
      data.frame(
        KEGG.id     = d$category,
        KEGG.name   = ifelse(is.na(d$pathway_name), d$category, d$pathway_name),
        p.value     = d$over_represented_pvalue,
        Count       = d$numDEInCat,
        Size        = d$numInCat,
        genePercent = 100 * d$numDEInCat / d$numInCat,
        Effect      = effect_label,
        stringsAsFactors = FALSE)
    }

    makeKEGGplot <- function(dfK, p_max = plot_p_max, posleg = "top") {
      best <- tapply(dfK$p.value, dfK$KEGG.name, min)
      dfK$KEGG.name <- factor(dfK$KEGG.name,
                              levels = names(sort(best, decreasing = TRUE)))
      dfK$Effect    <- factor(dfK$Effect, levels = unique(dfK$Effect))

      ggplot(dfK, aes(x = Effect, y = KEGG.name)) +
        geom_point(aes(colour = p.value, size = genePercent)) +
        scale_colour_gradient(
          name = "over-representation\np-value (uncorrected)",
          low = "red", high = "blue",
          limits = c(0, p_max),
          breaks = c(0, p_max / 2, p_max),
          labels = c("0", format(p_max / 2), format(p_max))) +
        scale_size_continuous(name = "% of genes in pathway") +
        theme_bw() + ylab("") + xlab("") +
        theme(legend.box.background = element_rect(fill = "#ebebeb", colour = "#ebebeb"),
              legend.background     = element_rect(fill = "#ebebeb", colour = "#ebebeb"),
              legend.key            = element_rect(fill = "#ebebeb", colour = "#ebebeb"),
              legend.position = posleg,
              axis.text.y = element_text(size = 8),
              axis.text.x = element_text(size = 8, hjust = 1))
    }

    dfKEGG <- do.call(rbind, list(makeKEGGdf(kegg_dmr, "DMR"),
                                  makeKEGGdf(kegg_dms, "DMS")))
    if (!is.null(dfKEGG)) {
      p_kegg <- makeKEGGplot(dfKEGG)
      ggsave(file.path(out_dir, "KEGG_dotplot.pdf"), p_kegg,
             width = 8, height = 7)
      write.csv(dfKEGG, file.path(out_dir, "KEGG_dotplot_data.csv"),
                row.names = FALSE)
    } else {
      message("No KEGG pathway passed the filters -- nothing to plot.")
    }

} else {
    message("Skipping KEGG -- could not retrieve gene sets.")
}


## -----------------------------------------------------------------------------
## 9. RECORD
## -----------------------------------------------------------------------------

saveRDS(list(prom_up          = prom_up,
             prom_down        = prom_down,
             dms_p_threshold  = dms_p_threshold,
             dml_fdr_threshold = dml_fdr_threshold,
             min_cpg_per_gene = min_cpg_per_gene,
             max_dist_bp      = max_dist_bp,
             kegg_species     = kegg_species,
             plot_p_max       = plot_p_max,
             plot_min_in_cat  = plot_min_in_cat,
             plot_min_hits    = plot_min_hits,
             n_universe       = length(universe),
             n_dmr_genes      = length(dmr_genes),
             n_dms_genes      = length(dms_genes),
             n_dml_genes      = length(dml_genes)),
        file.path(out_dir, "annotation_parameters.rds"))

writeLines(capture.output(sessionInfo()),
           file.path(out_dir, "sessionInfo.txt"))

message("\nDone. Results in: ", out_dir)
## Done. Results in: /myriadfs/home/ucbt021/Scratch/2026_porpoisePollution/dataOut/annotation
