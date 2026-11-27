## =============================================================================
## R03_annotate_GO_KEGG.R -- annotate DMRs/DMSs and test functional enrichment
## Nov 2026
##
## INPUT
##   - dataOut/dss/dss_candidate_DMRs.csv   from R02_dss.R
##   - gitignore/cache/dss_dmlTest.rds      CpG-level test, from R02_dss.R
##   - gitignore/cache/bs_filt              the filtered CpG set
##   - reference GFF and the NCBI GO annotation (GAF) already downloaded
##
## OUTPUT dataOut/annotation/
##   - DMR and DMS gene annotation tables
##   - ranked "top genes" table
##   - GO enrichment (DMR-genes and DMS-genes, separately)
##   - KEGG enrichment
##   - a bias-fit diagnostic plot
## =============================================================================


## -----------------------------------------------------------------------------
## 0. SETUP
## -----------------------------------------------------------------------------

## Install once:
##   BiocManager::install(c("goseq", "rtracklayer", "org.Hs.eg.db", "limma"))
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
## annotated individually. They are NOT run through GO/KEGG -- ~30 genes is
## far too few for enrichment to mean anything.
dml_fdr_threshold <- 0.05

## Maximum distance (bp) from a DMR/DMS to a gene for "nearest gene"
## assignment to be reported as plausibly regulatory: 10kb
max_dist_bp <- 10000

## KEGG species. "hsa" routes porpoise gene symbols through their human
## orthologs, which is the standard approach for a non-model mammal: NCBI
## RefSeq symbols for mammals are largely the human ortholog symbol already.
##
## If KEGG has a native harbour porpoise genome: pphc
## see https://www.genome.jp/kegg/catalog/org_list.html
kegg_species <- "pphc"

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

## Keep a gene description table for later:
geneDesc <- data.frame(Name = genes$Name, description = genes$description)

## Gene symbol. NCBI GFFs carry it in the `gene` attribute.
gene_symbol <- if ("gene" %in% names(mcols(genes))) {
  as.character(genes$gene)
} else {
  as.character(genes$Name)
}

## NCBI GeneID, pulled out of Dbxref (e.g. "GeneID:123456"). The GAF file may
## key on either symbol or GeneID, so we keep both and match on whichever
## works (checked in section 5).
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

## The universe: genes we actually had the data to detect.
universe <- names(n_cpg_gene)
message("Universe (genes with measured CpGs in our data): ",
        length(universe))
## Universe (genes with measured CpGs in our data): 18243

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
        chrom        = unname(chr_map[as.character(seqnames(feat_gr))]),   ## for chromosome names readable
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
##             6418              3468               691                73 

## 390 DMR assignment:
## distal_intergenic         gene_body            nearby          promoter 
##              210               137                36                 7 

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
##          1.97             42.55             10.17             45.30 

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
  out$p_adj <- stats::p.adjust(out$p_binom, "bonferroni")

  message("\n--- ", label, " (n = ", sum(obs), ") ---")
  message("Overall chi-square = ", round(cs$statistic, 1),
          ", Monte Carlo p = ", signif(cs$p.value, 3))
  print(out, row.names = FALSE, digits = 3)
  invisible(out)
}

enr_dmr <- feature_enrichment(dmr_ann, "390 DMRs")
## --- 390 DMRs (n = 390) ---
## Overall chi-square = 11.7, Monte Carlo p = 0.00898
##           category observed expected obs_exp std_resid  p_binom   p_adj
##           promoter        7      7.7    0.91     -0.25 1.000000 1.00000
##          gene_body      137    166.0    0.83     -2.25 0.002951 0.01180
##             nearby       36     39.7    0.91     -0.58 0.614980 1.00000
##  distal_intergenic      210    176.7    1.19      2.51 0.000771 0.00309

enr_dms <- feature_enrichment(dms_ann, "10,650 DMSs")
## --- 10,650 DMSs (n = 10650) ---
## Overall chi-square = 1008, Monte Carlo p = 1e-05
##           category observed expected obs_exp std_resid   p_binom     p_adj
##           promoter       73      210    0.35     -9.47  5.53e-28  2.21e-27
##          gene_body     3468     4532    0.77    -15.81  3.19e-99  1.28e-98
##             nearby      691     1083    0.64    -11.92  1.03e-40  4.12e-40
##  distal_intergenic     6418     4824    1.33     22.94 1.75e-210 7.01e-210

enr_dml <- feature_enrichment(dml_ann, "42 DMLs") ## too low to have testing power if not MASSIVE effects
## --- 42 DMLs (n = 42) ---
## Overall chi-square = 2.9, Monte Carlo p = 0.379
##           category observed expected obs_exp std_resid p_binom p_adj
##           promoter        0      0.8    0.00     -0.91   1.000     1
##          gene_body       17     17.9    0.95     -0.21   0.876     1
##             nearby        2      4.3    0.47     -1.10   0.315     1
##  distal_intergenic       23     19.0    1.21      0.91   0.278     1

## Add DMR length on DMR file
dmr_ann$length <- dmr_ann$end - dmr_ann$start

write.csv(dmr_ann, file.path(out_dir, "DMR390_gene_annotation.csv"),
          row.names = FALSE)
write.csv(dml_ann, file.path(out_dir, "DMS42_gene_annotation.csv"),
          row.names = FALSE)

dmr_genes <- unique(stats::na.omit(dmr_ann$assigned_gene))
dms_genes <- unique(stats::na.omit(dms_ann$assigned_gene))
dml_genes <- unique(stats::na.omit(dml_ann$assigned_gene))

message("\nGenes with >=1 DMR (390 DMRs): ", length(dmr_genes))
message("Genes with >=1 DMS (10 650 DMSs): ", length(dms_genes))
message("Genes with >=1 DML (42 DMLs): ", length(dml_genes))
## Genes with >=1 DMR (390 DMRs): 153
## Genes with >=1 DMS (10 650 DMSs): 1543
## Genes with >=1 DML (42 DMLs): 13

## Does any DML sit inside a called DMR? Overlap means the two analyses agree
## on that locus, which is the strongest evidence in the dataset.
dml_in_dmr <- GenomicRanges::countOverlaps(dml_gr, dmr_gr) > 0
message("\nDMLs falling inside a called DMR: ", sum(dml_in_dmr),
        " of ", length(dml_gr))

## DMLs falling inside a called DMR: 14 of 42

dml_ann[GenomicRanges::countOverlaps(dml_gr, dmr_gr) == 1,
        c("nearest_gene", "assignment", "geneDescription")]

##     nearest_gene        assignment                                  geneDescription
## 4         RAB3C         gene_body                RAB3C, member RAS oncogene family
## 6       PRELID2 distal_intergenic                        PRELI domain containing 2
## 7       PRELID2 distal_intergenic                        PRELI domain containing 2
## 8           WIZ         gene_body                                  WIZ zinc finger
## 9           WIZ         gene_body                                  WIZ zinc finger
## 13        UNC80         gene_body    unc-80 homolog, NALCN channel complex subunit
## 25         GRK3         gene_body              G protein-coupled receptor kinase 3
## 26         GRK3         gene_body              G protein-coupled receptor kinase 3
## 30         SDK1         gene_body                sidekick cell adhesion molecule 1
## 32        MAP10 distal_intergenic                microtubule associated protein 10
## 33        MAP10 distal_intergenic                microtubule associated protein 10
## 36 LOC136139078         gene_body leucine-rich repeat-containing protein 37A2-like
## 37 LOC136139078         gene_body leucine-rich repeat-containing protein 37A2-like
## 41         SGCZ         gene_body                                 sarcoglycan zeta

## -----------------------------------------------------------------------------
## 5. GO ANNOTATION FROM THE NCBI GAF
## -----------------------------------------------------------------------------
## GAF 2.x is 17 tab-separated columns with '!' comment lines. The ones we
## need: 2 = object ID (GeneID), 3 = symbol, 4 = qualifier, 5 = GO ID,
## 7 = evidence code, 9 = aspect (P/F/C).

message("\n=== 5. GO annotation ===")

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
## GAF keys matching universe -- by symbol: 16525, by GeneID: 16525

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
## GAF rows mapped to the universe: 84333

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
## Unique gene-GO pairs: 74521 covering 16525 genes and 8020 terms

## Aspect lookup, for labelling results later.
go_aspect <- unique(as.data.frame(gaf[, .(go_id, aspect)]))
go_aspect <- go_aspect[!duplicated(go_aspect$go_id), ]


## -----------------------------------------------------------------------------
## 6. BIAS-CORRECTED ENRICHMENT  (the core of the analysis)
## -----------------------------------------------------------------------------
## For each gene set collection (GO, then KEGG) and each feature type (DMR,
## DMS), we:
##   1. build a 0/1 vector over the universe
##   2. fit P(gene is a hit) ~ s(number of measured CpGs)      <- nullp()
##   3. test each category against a null that respects that curve <- goseq()
##
## Step 2 is the length/density correction. The fitted curve is also saved as
## a plot: if it slopes upward, the bias is real in your data and an
## uncorrected Fisher test would have been wrong (it is the case!).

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

  res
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
##hits in universe: 153 / 18243

## -- 7b. GO, DMS genes ----
go_dms <- run_goseq(dms_genes, go_map, "GO_DMS")
go_dms$aspect <- go_aspect$aspect[match(go_dms$category, go_aspect$go_id)]

##--- goseq: GO_DMS ---
##hits in universe: 1543 / 18243

write.csv(go_dmr, file.path(out_dir, "GO_enrichment_DMR.csv"), row.names = FALSE)
write.csv(go_dms, file.path(out_dir, "GO_enrichment_DMS.csv"), row.names = FALSE)

## How many are significant after mutliple testing?
go_dmr[go_dmr$FDR_over <=0.05,]
go_dms[go_dms$FDR_over <=0.05,]
## None

## How many GO are significant before multiple testing (exploratory)
go_dmr[go_dmr$over_represented_pvalue <= 0.05,] %>% nrow ## 90
go_dms[go_dms$over_represented_pvalue <= 0.05,] %>% nrow ## 103

## -----------------------------------------------------------------------------
## GO DOT PLOT -- goseq results, raw over-representation p-value
## -----------------------------------------------------------------------------
makeGOdf <- function(res, effect_label, p_max = 0.05,
                     min_in_cat = 5, min_hits = 2) {
  keep <- !is.na(res$over_represented_pvalue) &
          res$over_represented_pvalue <= p_max &
          res$numInCat   >= min_in_cat &
          res$numDEInCat >= min_hits
  message(effect_label, ": ", sum(keep), " terms at p <= ", p_max,
          " with >=", min_hits, " hits in a term of >=", min_in_cat)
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

makeGOplot <- function(dfGO, p_max = 0.05, posleg = "top") {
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
## symbols. With kegg_species="hsa" this goes through human orthologs, matched
## on symbol -- acceptable for a mammal, but it silently drops genes with no
## human ortholog, which is a real (and unquantified) bias on top of
## everything else. Say so in the methods.
##
## The resulting map is run through goseq, so KEGG gets the SAME CpG-count
## bias correction as GO. That is the main reason not to use a stock
## enrichKEGG() call here.

message("\n=== 8. KEGG ===")

## ON THE LOGIN NODE, interactively, once:
##kegg_links <- limma::getGeneKEGGLinks(species.KEGG = "pphc")
##path_names <- limma::getKEGGPathwayNames(species.KEGG = "pphc",
##                                         remove.qualifier = TRUE)
##saveRDS(list(links = kegg_links, names = path_names),
##        file.path(ref_dir, "kegg_pphc.rds"))

## read the cached KEGG download instead of hitting the API from a
## compute node, which has no outbound HTTPS.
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
}

if (kegg_ok && !is.null(kegg_links)) {

  ## getGeneKEGGLinks returns Entrez GeneID and PathwayID ("path:hsa04110").
  kegg_links$PathwayID <- sub("^path:", "", kegg_links$PathwayID)

  if (kegg_species == "hsa") {
    ## Map porpoise symbol -> human Entrez. Requires org.Hs.eg.db.
    if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
      stop('org.Hs.eg.db not installed. ',
           'BiocManager::install("org.Hs.eg.db")')
    }
    sym2eg <- suppressMessages(AnnotationDbi::mapIds(
      org.Hs.eg.db::org.Hs.eg.db,
      keys = universe, keytype = "SYMBOL", column = "ENTREZID"))
    sym2eg <- sym2eg[!is.na(sym2eg)]
    message("Porpoise symbols mapped to human Entrez: ",
            length(sym2eg), " / ", length(universe),
            "  (", round(100 * length(sym2eg) / length(universe)), "%)")

    eg2sym <- setNames(names(sym2eg), as.character(sym2eg))
    kegg_links$gene <- eg2sym[as.character(kegg_links$GeneID)]
  } else {
    ## Native species code: GeneIDs should already be the organism's own.
    kegg_links$gene <- genes_univ$symbol[
      match(as.character(kegg_links$GeneID), genes_univ$entrez)]
  }

  kegg_map <- unique(kegg_links[!is.na(kegg_links$gene) &
                                kegg_links$gene %in% universe,
                                c("gene", "PathwayID")])
  names(kegg_map) <- c("gene", "pathway")
  message("Gene-pathway pairs in the universe: ", nrow(kegg_map),
          " covering ", length(unique(kegg_map$gene)), " genes and ",
          length(unique(kegg_map$pathway)), " pathways")

  ## Pathway names, for a readable table.
  path_names <- tryCatch(limma::getKEGGPathwayNames(species.KEGG = kegg_species,
                                                    remove.qualifier = TRUE),
                         error = function(e) NULL)

  add_names <- function(res) {
    if (!is.null(path_names)) {
      pid <- sub("^path:", "", path_names$PathwayID)
      res$pathway_name <- path_names$Description[match(res$category, pid)]
    }
    res
  }

  kegg_dmr <- add_names(run_goseq(dmr_genes, kegg_map, "KEGG_DMR"))
  kegg_dms <- add_names(run_goseq(dms_genes, kegg_map, "KEGG_DMS"))

  write.csv(kegg_dmr, file.path(out_dir, "KEGG_enrichment_DMR.csv"),
            row.names = FALSE)
  write.csv(kegg_dms, file.path(out_dir, "KEGG_enrichment_DMS.csv"),
            row.names = FALSE)

  report_top(kegg_dmr, "KEGG / DMR")
  report_top(kegg_dms, "KEGG / DMS")

} else {
  message("Skipping KEGG -- could not retrieve gene sets.")
}

## + Gene-pathway pairs in the universe: 36986 covering 8055 genes and 369 pathways
## 
## --- goseq: KEGG_DMR ---
## hits in universe: 153 / 18102
## Using manually entered categories.
## For 10047 genes, we could not find any categories. These genes will be excluded.
## To force their use, please run with use_genes_without_cat=TRUE (see documentation).
## This was the default behavior for version 1.15.1 and earlier.
## Calculating the p-values...
## Using manually entered categories.
## For 10047 genes, we could not find any categories. These genes will be excluded.
## To force their use, please run with use_genes_without_cat=TRUE (see documentation).
## This was the default behavior for version 1.15.1 and earlier.
## Calculating the p-values...
## 
## --- goseq: KEGG_DMS ---
## hits in universe: 1543 / 18102
## Using manually entered categories.
## For 10047 genes, we could not find any categories. These genes will be excluded.
## To force their use, please run with use_genes_without_cat=TRUE (see documentation).
## This was the default behavior for version 1.15.1 and earlier.
## Calculating the p-values...
## Using manually entered categories.
## For 10047 genes, we could not find any categories. These genes will be excluded.
## To force their use, please run with use_genes_without_cat=TRUE (see documentation).
## This was the default behavior for version 1.15.1 and earlier.
## Calculating the p-values...
## 
## KEGG / DMR: terms at FDR < 0.05 = 0
##   category numDEInCat numInCat over_represented_pvalue FDR_over pvalue_uncorrected
##  pphc03265          2       14             0.005196341        1        0.004841744
##  pphc04657          2       86             0.041368153        1        0.137946338
##  pphc04740          3      141             0.043092324        1        0.090851168
##  pphc05226          4      147             0.045410932        1        0.024895008
##  pphc05222          3       96             0.068178417        1        0.035918458
##  pphc05100          3       78             0.069026004        1        0.021033869
##  pphc04080          5      348             0.070499262        1        0.122460304
##  pphc05223          3       71             0.072884038        1        0.016400637
##  pphc05208          3      210             0.077741359        1        0.212286372
##  pphc04917          2       69             0.086279482        1        0.095896110
##  pphc04151          6      355             0.087549108        1        0.050987203
##  pphc04518          4      153             0.090251444        1        0.028305362
##  pphc05230          2       68             0.098129748        1        0.093556951
##  pphc01521          3       85             0.099129720        1        0.026314624
##  pphc05218          2       71             0.101067199        1        0.100624640
##  pphc05211          2       70             0.102034405        1        0.098252133
##  pphc05221          2       66             0.103254844        1        0.088930765
##  pphc00900          1       23             0.106646931        1        0.160610568
##  pphc04012          3       84             0.119406193        1        0.025520537
##  pphc04340          2       53             0.120494644        1        0.060765613
## 
## KEGG / DMS: terms at FDR < 0.05 = 0
##   category numDEInCat numInCat over_represented_pvalue FDR_over pvalue_uncorrected
##  pphc00120          4       17              0.02907586        1       5.168868e-02
##  pphc00280          9       51              0.03420659        1       2.750624e-02
##  pphc04517         55      300              0.04176816        1       3.435850e-08
##  pphc00400          2        7              0.05090425        1       1.153050e-01
##  pphc00440          2        6              0.06562384        1       8.717514e-02
##  pphc00600          8       55              0.07656058        1       9.477187e-02
##  pphc04146          9       87              0.08542711        1       3.275016e-01
##  pphc00512          9       34              0.08850347        1       1.747548e-03
##  pphc00982          4       41              0.08991448        1       4.711382e-01
##  pphc04071         19      122              0.09588217        1       7.493123e-03
##  pphc00515          5       23              0.09684377        1       4.184310e-02
##  pphc03015         11       97              0.10192424        1       2.064890e-01
##  pphc04136          6       32              0.10382666        1       5.135230e-02
##  pphc03010         10      290              0.11390103        1       9.998763e-01
##  pphc05222         15       96              0.11703510        1       1.595168e-02
##  pphc00650          4       24              0.12874402        1       1.446668e-01
##  pphc04215          4       35              0.15630442        1       3.521370e-01
##  pphc04911         17       85              0.15847516        1       7.373874e-04
##  pphc00900          3       23              0.16499483        1       3.146597e-01
##  pphc04614          3       24              0.16970726        1       3.389444e-01

## Which genes put each pathway on the list? These are the actual
## biomarker candidates; the pathway name is just the label.
hits_per_path <- function(hit_genes, res, n = 15) {
  top <- utils::head(res[order(res$over_represented_pvalue), ], n)
  for (i in seq_len(nrow(top))) {
    g <- kegg_map$gene[kegg_map$pathway == top$category[i]]
    g <- intersect(g, hit_genes)
    message(sprintf("%-50s  %s", substr(top$pathway_name[i], 1, 50),
                    paste(sort(g), collapse = ", ")))
  }
}
hits_per_path(dms_genes, kegg_dms)
hits_per_path(dmr_genes, kegg_dmr)

##Primary bile acid biosynthesis                      AMACR, CYP39A1, CYP7B1, HSD17B4
##Valine, leucine and isoleucine degradation          ACADM, ACADSB, AOX1, BCKDHB, DBT, HIBADH, HMGCLL1, HMGCS2, OXCT1
##IgSF CAM signaling                                  AKT3, ANK2, APP, CABLES1, CADM1, CADM2, CDH1, CDH2, CNTN1, CNTNAP2, DCC, EPB41L2, EPB41L3, ERC1, GRIP1, IGSF5, IL1RAPL1, IL1RAPL2, ITGA4, JAM3, LRFN5, LRRTM4, MAGI1, MAGI2, MAP2, MAPK9, MPP3, MYH14, NCAM1, NECTIN3, NLGN1, NLGN4X, NRP1, NRP2, NTRK3, PAK3, PARD3, PLXNA2, PPFIA2, PRKCA, PTK2, PTPRD, PTPRZ1, RDX, ROBO1, ROBO2, SLIT2, SRGAP1, TJP1, TRPC6, TUBB6, UNC5C, UNC5D, VAV3, WASL
##Phenylalanine, tyrosine and tryptophan biosynthesi  PAH, TAT
##Phosphonate and phosphinate metabolism              CHPT1, PCYT1B
##Sphingolipid metabolism                             ASAH2, CERK, CERS6, DEGS1, GBA1, PSAP, SPTLC3, UGT8
##Peroxisome                                          ABCD2, AMACR, HMGCLL1, HSD17B4, NUDT7, PEX13, PIPOX, SOD1, SOD2
##Mucin type O-glycan biosynthesis                    C1GALT1C1L, GALNT12, GALNT13, GALNT14, GALNT17, GALNT18, GALNT2, GALNTL6, ST6GALNAC3
##Drug metabolism - cytochrome P450                   AOX1, LOC136129775, LOC136134908, MGST1
##Sphingolipid signaling pathway                      AKT3, ASAH2, BCL2, CERS6, DEGS1, GAB2, GNA13, MAPK9, NFKB1, ORMDL3, PLCB1, PPP2CB, PPP2R2C, PPP2R5A, PPP2R5C, PRKCA, PRKCE, ROCK2, SPTLC3
##Mannose type O-glycan biosynthesis                  B3GALNT2, CRPPA, FUT9, LARGE1, POMK
##mRNA surveillance pathway                           GSPT1, HBS1L, LOC136123183, MSI2, PAPOLA, PAPOLG, PPP2CB, PPP2R2C, PPP2R5A, PPP2R5C, RNGTT
##Autophagy - other                                   ATG2B, ATG4C, ATG5, ATG7, PIK3R4, PPP2CB
##Ribosome                                            LOC136120104, LOC136121705, LOC136128137, LOC136132228, MRPL1, MRPL21, MRPL39, MRPS27, PTCD3, RPS7
##Small cell lung cancer                              AKT3, BCL2, COL4A1, COL4A5, CYCS, FHIT, FN1, LAMA2, LAMA3, LAMA4, LAMB4, LAMC1, NFKB1, PTK2, RARB
##> Virion - Ebolavirus, Lyssavirus and Morbillivirus   CHRNA1, NCAM1
##IL-17 signaling pathway                             CSF2, ELAVL1
##Olfactory transduction                              CNGA4, GRK3, SLC8A1
##Gastric cancer                                      AKT3, CDH17, MET, SHC4
##Small cell lung cancer                              AKT3, FHIT, LAMA4
##Bacterial invasion of epithelial cells              ARHGAP10, MET, SHC4
##Neuroactive ligand-receptor interaction             CHRNA1, GABRA2, GRID2, GRM7, PATE1
##Non-small cell lung cancer                          AKT3, FHIT, MET
##Chemical carcinogenesis - reactive oxygen species   AKT3, MET, SOD2
##Prolactin signaling pathway                         AKT3, SHC4
##PI3K-Akt signaling pathway                          AKT3, LAMA4, MAGI2, MET, PHLPP2, THEM4
##Integrin signaling                                  AKT3, FRAS1, LAMA4, MET
##Central carbon metabolism in cancer                 AKT3, MET
##EGFR tyrosine kinase inhibitor resistance           AKT3, MET, SHC4
##Melanoma                                            AKT3, MET

## -----------------------------------------------------------------------------
## 9. PLOTS
## -----------------------------------------------------------------------------

message("\n=== 9. Plots ===")

message("\n=== DMS/DMR figure ===")

## ggrepel is used for the two scatter panels (A, B) where labels attach to
## single points. Panels C and D place labels deterministically instead, so
## that one gene name can fan out to several sites.
##   install.packages("ggrepel")
has_repel <- requireNamespace("ggrepel", quietly = TRUE)
if (!has_repel)
  message("ggrepel not installed -- A and B labels will be plain and may ",
          'overlap. install.packages("ggrepel")')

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
## Built from dmr_ann, not dmrs, because it now needs the gene assignment.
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
                expression(-log[10](p)), "C   CpG-level")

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









## -- 9c. Top enriched terms ----
## Plotted on raw p-values with the FDR shown, because with an uncalibrated
## input set the FDR here is optimistic and a bar chart of "significant"
## terms would overstate the result.
plot_terms <- function(res, label, n = 15) {
  if (is.null(res) || !nrow(res)) return(invisible(NULL))
  d <- utils::head(res[order(res$over_represented_pvalue), ], n)
  lab_col <- if ("term" %in% names(d)) "term" else
             if ("pathway_name" %in% names(d)) "pathway_name" else "category"
  d$label <- ifelse(is.na(d[[lab_col]]), d$category, d[[lab_col]])
  d$label <- factor(d$label, levels = rev(d$label))
  p <- ggplot(d, aes(x = -log10(over_represented_pvalue), y = label)) +
    geom_col(fill = "grey40") +
    geom_text(aes(label = paste0(numDEInCat, "/", numInCat)),
              hjust = -0.15, size = 3) +
    labs(x = expression(-log[10](p)), y = NULL,
         title = paste0("Top terms: ", label),
         subtitle = "Bias-corrected (goseq); labels = hits/genes in term") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.18))) +
    theme_minimal(base_size = 10)
  ggsave(file.path(out_dir, paste0("terms_", label, ".pdf")), p,
         width = 8, height = 5.5)
}
plot_terms(go_dmr, "GO_DMR")
plot_terms(go_dms, "GO_DMS")
if (exists("kegg_dmr")) plot_terms(kegg_dmr, "KEGG_DMR")
if (exists("kegg_dms")) plot_terms(kegg_dms, "KEGG_DMS")

## -----------------------------------------------------------------------------
## 10. RECORD
## -----------------------------------------------------------------------------

saveRDS(list(prom_up          = prom_up,
             prom_down        = prom_down,
             dms_p_threshold  = dms_p_threshold,
             max_dist_bp      = max_dist_bp,
             kegg_species     = kegg_species,
             n_universe       = length(universe),
             n_dmr_genes      = length(dmr_genes),
             n_dms_genes      = length(dms_genes)),
        file.path(out_dir, "annotation_parameters.rds"))

writeLines(capture.output(sessionInfo()),
           file.path(out_dir, "sessionInfo.txt"))

message("\nDone. Results in: ", out_dir)
## Done. Results in: /myriadfs/home/ucbt021/Scratch/2026_porpoisePollution/dataOut/annotation
