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
#  library(goseq)           # bias-corrected enrichment
  library(ggplot2)
})

set.seed(1234)

## -- Paths --------------------------------------------------------------------

ref_dir    <- "/myriadfs/home/ucbt021/Scratch/porpoise_data/reference"
gff_file   <- file.path(ref_dir, "GCF_963924675.1_mPhoPho1.1_genomic.gff.gz")
gaf_file   <- file.path(ref_dir, "GCF_963924675.1-RS_2024_06_gene_ontology.gaf.gz")
asm_report <- file.path(ref_dir, "GCF_963924675.1_mPhoPho1.1_assembly_report.txt")

cache_dir  <- here("gitignore/cache")
dmr_file   <- here("dataOut/dss/dss_candidate_DMRs.csv")
out_dir    <- here("dataOut/annotation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## -- Parameters ----------------------------------------------------------------

## Promoter window, relative to the TSS: 1.5 kb upstream / 500 bp downstream 
prom_up   <- 1500
prom_down <- 500

## CpG-level threshold defining a "DMS".
##
## Your two options and why:
##   1e-3  -> ~10,650 CpGs. Enough genes for enrichment to be computable.
##            This is the discovery set and what this script defaults to.
##   FDR<0.05 -> 42 CpGs, perhaps ~30 genes. Far too few for GO or KEGG;
##            those 42 are for individual inspection, not enrichment.
dms_p_threshold <- 1e-3

## A gene enters the universe only if it has at least this many measured CpGs
## in its promoter+body.
min_cpg_per_gene <- 3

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

## Assembled chromosomes (NC_*), excluding unplaced scaffolds (NW_*).
asm <- data.table::fread(asm_report, skip = "# Sequence-Name",
                         sep = "\t", header = TRUE)
data.table::setnames(asm, make.names(names(asm)))
main_chroms <- asm[asm$Sequence.Role == "assembled-molecule", ]$RefSeq.Accn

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
universe <- names(n_cpg_gene)[n_cpg_gene >= min_cpg_per_gene]
message("Universe (genes with >=", min_cpg_per_gene, " measured CpGs): ",
        length(universe), " of ", length(n_cpg_gene))
## Universe (genes with >=3 measured CpGs): 18102 of 18243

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
  ov_p <- GenomicRanges::findOverlaps(feat_gr, proms_univ)
  ## Gene-body hits
  ov_g <- GenomicRanges::findOverlaps(feat_gr, genes_univ)
  ## Nearest gene, whatever the distance
  nr   <- GenomicRanges::distanceToNearest(feat_gr, genes_univ)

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
  out
}

dmr_ann <- annotate_features(dmr_gr, "DMR")
dms_ann <- annotate_features(dms_gr, "DMS")

## DMR assignment:
## distal_intergenic         gene_body            nearby          promoter
##              210               137                36                 7

## DMS assignment:
## distal_intergenic         gene_body            nearby          promoter
##              6418              3468               691                73

write.csv(dmr_ann, file.path(out_dir, "DMR_gene_annotation.csv"),
          row.names = FALSE)
write.csv(dms_ann, file.path(out_dir, "DMS_gene_annotation.csv"),
          row.names = FALSE)

dmr_genes <- unique(stats::na.omit(dmr_ann$assigned_gene))
dms_genes <- unique(stats::na.omit(dms_ann$assigned_gene))
message("\nGenes with >=1 DMR: ", length(dmr_genes))
message("Genes with >=1 DMS: ", length(dms_genes))
## Genes with >=1 DMR: 153
## Genes with >=1 DMS: 1543


## -----------------------------------------------------------------------------
## 5. TOP GENES
## -----------------------------------------------------------------------------
## Ranked by the strongest evidence attached to the gene, not by DMR count --
## a long gene accumulating several weak DMRs is the bias at work, not a
## stronger signal. nCpG is carried along so you can see that bias directly.

message("\n=== 5. Top genes ===")

dmr_ok  <- dmr_ann[!is.na(dmr_ann$assigned_gene), ]
top_genes <- data.table::as.data.table(dmr_ok)[
  , .(n_DMR        = .N,
      best_areaStat = max(abs(areaStat)),
      max_abs_diff  = max(abs(diff_pct)),
      directions    = paste(sort(unique(direction)), collapse = "/"),
      assignments   = paste(sort(unique(assignment)), collapse = "/"),
      best_rank     = min(rank)),
  by = .(gene = assigned_gene)]

top_genes$n_CpG_measured <- as.numeric(n_cpg_gene[top_genes$gene])
top_genes <- top_genes[order(-best_areaStat)]

message("Top 25 genes by best |areaStat|:")
print(utils::head(top_genes, 25))

write.csv(top_genes, file.path(out_dir, "top_genes_DMR.csv"), row.names = FALSE)

### TBC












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

## Drop NOT annotations -- they assert a gene is NOT in a term, and treating
## them as membership silently corrupts the gene sets.
gaf <- gaf[!grepl("NOT", qualifier, fixed = TRUE)]

## Keep the three GO aspects separate; mixing them makes results hard to read.
##   P = biological process, F = molecular function, C = cellular component

## The GAF may key on symbol or on GeneID. Test both and use whichever
## matches more of our universe, rather than assuming.
match_sym <- sum(unique(gaf$symbol)    %in% universe)
match_eid <- sum(unique(gaf$object_id) %in% genes_univ$entrez)
message("GAF keys matching universe -- by symbol: ", match_sym,
        ", by GeneID: ", match_eid)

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
## Step 2 is the length/density correction. The fitted curve is also saved as
## a plot: if it slopes upward, the bias is real in your data and an
## uncorrected Fisher test would have been wrong.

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
  ## Use method="Sampling" if you want a slower, assumption-free version.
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

## -- 7a. GO, DMR genes ----
go_dmr <- run_goseq(dmr_genes, go_map, "GO_DMR")
go_dmr$aspect <- go_aspect$aspect[match(go_dmr$category, go_aspect$go_id)]

## -- 7b. GO, DMS genes ----
go_dms <- run_goseq(dms_genes, go_map, "GO_DMS")
go_dms$aspect <- go_aspect$aspect[match(go_dms$category, go_aspect$go_id)]

write.csv(go_dmr, file.path(out_dir, "GO_enrichment_DMR.csv"), row.names = FALSE)
write.csv(go_dms, file.path(out_dir, "GO_enrichment_DMS.csv"), row.names = FALSE)

report_top <- function(res, label, n = 20) {
  message("\n", label, ": terms at FDR < 0.05 = ", sum(res$FDR_over < 0.05))
  cols <- c("category", "aspect", "term", "numDEInCat", "numInCat",
            "over_represented_pvalue", "FDR_over", "pvalue_uncorrected")
  cols <- cols[cols %in% names(res)]
  print(utils::head(res[, cols], n), row.names = FALSE)
}
report_top(go_dmr, "GO / DMR")
report_top(go_dms, "GO / DMS")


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

kegg_ok <- TRUE
kegg_links <- tryCatch(
  limma::getGeneKEGGLinks(species.KEGG = kegg_species),
  error = function(e) { message("KEGG fetch failed: ", conditionMessage(e));
                        kegg_ok <<- FALSE; NULL })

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


## -----------------------------------------------------------------------------
## 9. PLOTS
## -----------------------------------------------------------------------------

message("\n=== 9. Plots ===")

## -- 9a. Where the features fall ----
feat_dist <- rbind(
  data.frame(set = "DMR", assignment = dmr_ann$assignment),
  data.frame(set = "DMS", assignment = dms_ann$assignment))
feat_dist$assignment <- factor(
  feat_dist$assignment,
  levels = c("promoter", "gene_body", "nearby", "distal_intergenic"))

p_dist <- ggplot(feat_dist, aes(x = assignment, fill = set)) +
  geom_bar(position = "dodge") +
  scale_fill_grey(start = 0.3, end = 0.7) +
  labs(x = NULL, y = "Features", fill = NULL,
       title = "Where do the candidate features sit?",
       subtitle = "Promoter overlaps carry the strongest regulatory case") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))
ggsave(file.path(out_dir, "feature_distribution.pdf"), p_dist,
       width = 7, height = 4.5)

## -- 9b. Top enriched terms ----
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
             min_cpg_per_gene = min_cpg_per_gene,
             max_dist_bp      = max_dist_bp,
             kegg_species     = kegg_species,
             n_universe       = length(universe),
             n_dmr_genes      = length(dmr_genes),
             n_dms_genes      = length(dms_genes)),
        file.path(out_dir, "annotation_parameters.rds"))

writeLines(capture.output(sessionInfo()),
           file.path(out_dir, "sessionInfo.txt"))

message("\nDone. Results in: ", out_dir)
