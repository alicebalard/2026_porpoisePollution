## =============================================================================
## R04b_wgcna_figure.R -- publication figure for the co-methylation network
## A. Balard
## Dec 2026
##
## Reads the outputs of R04_WGCNA.R and builds one four-panel main figure plus
## a supplementary figure. Cheap and fast: run it on the login node or in an
## interactive session, it needs no scheduler.
##
##   Rscript R04b_wgcna_figure.R
##
## WHAT EACH PANEL IS FOR
##   A  Which modules track PCB, how much one animal could be driving it, and
##      whether the module is confounded by global methylation or age.
##   B  The raw data behind the single best module -- all 22 animals visible.
##   C  The DMRs are not 390 independent loci: they concentrate in particular
##      modules, and the ones that do are the large, uniformly hypomethylated
##      ones.
##   D  Either (i) whether each DMR's effect survives adjustment for global
##      methylation, or (ii) a locus track of the best hub block. Switch with
##      `panel_D` below.
##
## DESIGN RULES APPLIED THROUGHOUT
##   - WGCNA module NAMES are arbitrary labels from labels2colors(). They are
##     never used as plot colours: "darkgreen"/"green"/"lightgreen" are three
##     different modules and would be indistinguishable, and several are simply
##     ugly. Modules are labelled in text and the figure stays near-monochrome.
##   - Exactly one accent colour per panel, spent on the thing that matters.
##     Okabe-Ito blue and vermillion: both survive deuteranopia and greyscale.
##   - n = 22, so every animal is drawn as its own point wherever possible.
##   - No dual axes anywhere.
##
## INPUT   gitignore/cache/wgcna.rds   (everything except the DMR assignment)
##         dataOut/wgcna/DMR_module_assignment.csv
##         dataOut/wgcna/hub_blocks_annotated.csv   (optional, panel D option ii)
##         reference GFF                            (optional, gene track only)
## OUTPUT  dataOut/wgcna/figures/
## =============================================================================

suppressPackageStartupMessages({
  library(here); library(data.table); library(ggplot2)
  library(patchwork); library(ggrepel)
})

## Fail early and tell the user exactly what to install, rather than dying on
## line 200 with a cryptic namespace error.
.need <- c("ggplot2", "patchwork", "ggrepel", "data.table", "here", "scales")
.miss <- .need[!vapply(.need, requireNamespace, logical(1), quietly = TRUE)]
if (length(.miss))
  stop("Install these on the login node first:\n  install.packages(c(",
       paste0('"', .miss, '"', collapse = ", "), "))")

set.seed(1234)      # the jitter in panel C must be reproducible

## -----------------------------------------------------------------------------
## PARAMETERS
## -----------------------------------------------------------------------------

in_dir   <- here("dataOut/wgcna")
fig_dir  <- file.path(in_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
rds_file <- here("gitignore/cache/wgcna.rds")
dmr_mod_file  <- file.path(in_dir, "DMR_module_assignment.csv")
hub_blk_file  <- file.path(in_dir, "hub_blocks_annotated.csv")
gff_file <- "/myriadfs/home/ucbt021/Scratch/porpoise_data/reference/GCF_963924675.1_mPhoPho1.1_genomic.gff.gz"

## Which fourth panel to use.
##   "adjustment" -- answers "are the DMRs just the genome-wide shift?"
##   "hublocus"   -- shows the candidate biomarker locus as a browser track
## Pick "hublocus" if the top hub block lands in a named gene; "adjustment" if
## it is intergenic, because an intergenic track is much less persuasive.
panel_D <- "adjustment"

## Panel A. Label only modules this significant, so 26 labels do not collide.
label_p      <- 0.05

## Panel C. Modules with fewer DMRs than this are pooled into one "other" row:
## a row holding a single point implies a precision the data does not have.
collapse_min_dmr <- 3L

## Panel D (hublocus). Flanking sequence drawn either side of the block.
locus_flank_kb   <- 20
draw_gene_track  <- TRUE     # set FALSE if the reference GFF is not available

## -- Shared look --------------------------------------------------------------
## Okabe-Ito. col_hi marks the module/feature under discussion in each panel;
## everything else is grey so the eye goes to one place.
col_hi     <- "#0072B2"   # blue
col_hi2    <- "#D55E00"   # vermillion
col_mid    <- "grey45"
col_faint  <- "grey80"
col_div    <- c("#2166AC", "grey96", "#B2182B")   # diverging, neutral midpoint

theme_fig <- function(base = 9)
  theme_minimal(base_size = base) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.25, colour = "grey92"),
        axis.title = element_text(size = base),
        plot.title = element_text(size = base + 1, face = "bold"),
        plot.subtitle = element_text(size = base - 1, colour = col_mid),
        legend.key.size = unit(0.35, "cm"),
        legend.title = element_text(size = base - 1),
        legend.text  = element_text(size = base - 1))

## -----------------------------------------------------------------------------
## LOAD
## -----------------------------------------------------------------------------

message("Reading R04 outputs ...")
stopifnot(file.exists(rds_file), file.exists(dmr_mod_file))
w <- readRDS(rds_file)

mt      <- w$mt                     # module-trait table, already sorted by p_perm
MEs     <- w$MEs                    # module eigengenes, 22 x n_modules
traits  <- w$traits                 # PCB_log, PCB_high, juvenile, global, depth
hubs    <- w$hubs                   # every non-grey region, annotated
adj     <- w$dmr_adjust             # per-DMR global-methylation adjustment
best    <- mt$module[1]             # strongest module by permutation p
dmr_mod <- data.table::fread(dmr_mod_file)

message("  strongest module: ", best, "  (r = ", mt$r_PCBlog[1],
        ", p_perm = ", mt$p_perm[1], ", p_fwer = ", mt$p_fwer[1], ")")
##  strongest module: greenyellow  (r = -0.491, p_perm = 0.0207, p_fwer = 0.3557)

## One module ordering, reused by panel A's forest and its annotation strip so
## the two halves line up row for row.
mod_levels <- mt$module[order(mt$r_PCBlog)]

## -----------------------------------------------------------------------------
## PANEL A -- module-trait forest with leave-one-out ranges
## -----------------------------------------------------------------------------
## The WGCNA default here would be a 26 x 5 heatmap of coloured cells. It gives
## 25 null modules the same visual weight as the one result and cannot show
## uncertainty at all. A forest plot can: the segment is the range of r across
## the 22 leave-one-animal-out refits, which pre-empts the first question any
## reviewer asks of a correlation at n = 22. The idiom is borrowed from
## leave-one-out sensitivity plots in Mendelian randomisation.

message("Panel A: module-trait forest ...")

fA <- data.frame(mt)
fA$module <- factor(fA$module, levels = mod_levels)
fA$sig    <- fA$p_perm < label_p

pA_forest <- ggplot(fA, aes(y = module)) +
  ## Zero line first, so it sits under the data.
  geom_vline(xintercept = 0, colour = col_mid, linewidth = 0.4) +
  ## The leave-one-out range: how far r moves if any single animal is dropped.
  geom_segment(aes(x = r_loo_weakest, xend = r_loo_strongest,
                   y = module, yend = module),
               colour = col_faint, linewidth = 1.6, lineend = "round") +
  ## The full-sample estimate. Size carries module size, which matters because
  ## a strong r in a 85-region module means something different from one in a
  ## 10,000-region module.
  geom_point(aes(x = r_PCBlog, size = n_region, fill = sig),
             shape = 21, colour = "white", stroke = 0.4) +
  scale_fill_manual(values = c(`FALSE` = col_faint, `TRUE` = col_hi),
                    labels = c("ns", paste0("p < ", label_p)), name = NULL) +
  scale_size_continuous(trans = "log10", range = c(1.6, 5.5),
                        name = "regions", breaks = c(100, 1000, 10000),
                        labels = scales::comma) +
  scale_x_continuous(limits = c(-1, 1), breaks = seq(-1, 1, 0.5)) +
  labs(x = expression("Pearson "*italic(r)*" with "*log[10]*" PCB"), y = NULL,
       title = "Module association with PCB burden",
       subtitle = paste0("Bar = range across 22 leave-one-animal-out refits.  ",
                         "No module survives FWER correction (best p = ",
                         mt$p_fwer[1], ").")) +
  theme_fig() + theme(legend.position = "bottom", legend.box = "vertical",
                      legend.margin = margin(t = -4))

## The annotation strip. Two cells per module saying whether its PCB
## correlation is really a global-methylation or an age effect. Put beside the
## forest, this does the confounding argument without a sentence of prose:
## greenyellow's row stays near-white while turquoise's blazes.
strip <- data.table::melt(data.table::as.data.table(fA),
                          id.vars = "module",
                          measure.vars = c("r_global", "r_age"),
                          variable.name = "trait", value.name = "r")
strip$trait <- factor(strip$trait, levels = c("r_global", "r_age"),
                      labels = c("global\nmethylation", "age"))

pA_strip <- ggplot(strip, aes(trait, module, fill = r)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  scale_fill_gradient2(low = col_div[1], mid = col_div[2], high = col_div[3],
                       midpoint = 0, limits = c(-1, 1),
                       name = expression(italic(r)),
                       guide = guide_colourbar(barheight = unit(2, "cm"),
                                               barwidth = unit(0.25, "cm"))) +
  labs(x = NULL, y = NULL) +
  theme_fig() +
  theme(axis.text.y = element_blank(), panel.grid = element_blank(),
        axis.text.x = element_text(size = 7))

pA <- pA_forest + pA_strip + plot_layout(widths = c(1, 0.22))

## -----------------------------------------------------------------------------
## PANEL B -- eigengene of the best module against PCB
## -----------------------------------------------------------------------------
## The single most persuasive panel, because at n = 22 the reader can count the
## points. The marginal boxplot is there on purpose: the relationship is really
## a two-group separation with little gradient inside either group, and the
## regression line alone would imply a dose-response the data does not show.

message("Panel B: eigengene scatter for module ", best, " ...")
## Panel B: eigengene scatter for module greenyellow ...

dB <- data.frame(
  sample = rownames(MEs),
  ME     = MEs[[paste0("ME", best)]],
  PCB    = traits$PCB_log,
  class  = factor(ifelse(traits$PCB_high == 1, "high", "low"), c("low", "high")),
  age    = factor(ifelse(traits$juvenile == 1, "juvenile", "adult"),
                  c("adult", "juvenile")))
## The animal whose removal weakens r most, from R04 section 9. Ringing it lets
## the sensitivity analysis be read off the raw data as well as off panel A.
dB$driver <- dB$sample == mt$loo_driver[1]

pB_main <- ggplot(dB, aes(PCB, ME)) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE,
              colour = col_mid, fill = col_faint, linetype = 2, linewidth = 0.5) +
  geom_point(aes(shape = age, fill = class), size = 2.6,
             colour = "white", stroke = 0.3) +
  ## Open ring, not a text label: marks the animal without adding clutter.
  geom_point(data = subset(dB, driver), shape = 21, size = 5,
             colour = col_hi2, fill = NA, stroke = 0.7) +
  scale_shape_manual(values = c(adult = 21, juvenile = 24), name = "age") +
  scale_fill_manual(values = c(low = col_faint, high = col_hi), name = "PCB class") +
  guides(shape = guide_legend(override.aes = list(fill = col_mid))) +
  labs(x = expression(log[10]*" PCB concentration"),
       y = paste0("Eigengene, module ", best),
       title = paste0("Module ", best, " against PCB burden"),
       subtitle = paste0("r = ", mt$r_PCBlog[1], " (p = ", mt$p_perm[1],
                         "), Spearman = ", mt$r_spear[1],
                         ", FWER p = ", mt$p_fwer[1],
                         "\nring = animal whose removal weakens r most (",
                         mt$loo_driver[1], ")")) +
  theme_fig() + theme(legend.position = "right")

pB_margin <- ggplot(dB, aes(class, ME)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, linewidth = 0.35,
               colour = col_mid, fill = NA) +
  geom_point(aes(fill = class), shape = 21, size = 1.8, colour = "white",
             stroke = 0.3, position = position_jitter(width = 0.12, height = 0)) +
  scale_fill_manual(values = c(low = col_faint, high = col_hi), guide = "none") +
  labs(x = NULL, y = NULL) +
  theme_fig() + theme(axis.text.y = element_blank(),
                      panel.grid.major.x = element_blank())

pB <- pB_main + pB_margin + plot_layout(widths = c(1, 0.22))

## -----------------------------------------------------------------------------
## PANEL C -- DMR effect size, by module
## -----------------------------------------------------------------------------
## The novel result the network bought. One point per DMR, so the reader sees
## both WHERE the DMRs are and HOW BIG they are -- a stacked bar of hypo/hyper
## counts would show direction and throw away effect size, which is half the
## finding. The diamond is the module's own median shift across ALL its
## regions, which is the honest background: it shows the DMRs are displaced
## from their module, not just that the module is displaced.

message("Panel C: DMR effect size by module ...")

dC <- data.frame(dmr_mod)
## Deduplicate: a DMR spanning two network clusters appears twice in the file.
dC <- dC[!duplicated(dC[, c("dmr_rank", "module")]), ]

keep_mod <- names(which(table(dC$module) >= collapse_min_dmr))
dC$grp <- ifelse(dC$module %in% keep_mod, dC$module,
                 paste0("other (", length(unique(dC$module[!dC$module %in% keep_mod])),
                        " modules)"))

## Module background: median shift across every region of that module, from the
## annotated kME table. "grey" is absent there by construction (grey is not a
## module), so its background is left missing rather than faked.
bg <- aggregate(diff_pct ~ module, data = hubs, FUN = median)
names(bg)[2] <- "bg_diff"
dC <- merge(dC, bg, by = "module", all.x = TRUE)

## Order rows by median DMR effect: the most hypomethylated module at the top
## is the story, and sorting makes it readable without a legend.
ord <- aggregate(diff_pct ~ grp, data = dC, FUN = median)
dC$grp <- factor(dC$grp, levels = ord$grp[order(ord$diff_pct)])

## Row labels carry the count, so no separate table is needed.
lab_n <- table(dC$grp)
lab_n <- setNames(paste0(names(lab_n), "  (n=", as.integer(lab_n), ")"), names(lab_n))

pC <- ggplot(dC, aes(diff_pct, grp)) +
  geom_vline(xintercept = 0, colour = col_mid, linewidth = 0.4) +
  geom_point(aes(colour = grp == "turquoise"), size = 1.5, alpha = 0.75,
             position = position_jitter(height = 0.18, width = 0)) +
  ## Module background median. Drawn after the points so it stays visible.
  geom_point(data = unique(dC[!is.na(dC$bg_diff), c("grp", "bg_diff")]),
             aes(x = bg_diff, y = grp), shape = 23, size = 2.4,
             fill = "white", colour = "black", stroke = 0.5) +
  scale_colour_manual(values = c(`FALSE` = col_faint, `TRUE` = col_hi),
                      guide = "none") +
  scale_y_discrete(labels = lab_n) +
  labs(x = "DMR methylation difference, high - low PCB (percentage points)",
       y = NULL,
       title = "Where the DMRs sit in the network",
       subtitle = paste0("One point per DMR; open diamond = that module's ",
                         "median shift across all its regions.\n",
                         "turquoise is the module whose eigengene tracks global ",
                         "methylation (r = ",
                         mt$r_global[mt$module == "turquoise"], ").")) +
  theme_fig() + theme(panel.grid.major.y = element_blank())

## -----------------------------------------------------------------------------
## PANEL D, option (i) -- does each DMR survive global-methylation adjustment?
## -----------------------------------------------------------------------------
## Panel C raises the question "are the turquoise DMRs just the genome-wide
## hypomethylation showing up locally?" and this answers it. Points on the
## diagonal are unaffected by the adjustment; points below it are attenuated.

message("Panel D (adjustment): DMR p-values before and after adjustment ...")

dD <- data.frame(adj)
dD$grp <- ifelse(dD$module == "turquoise", "turquoise module", "other / unassigned")

pD_adj <- ggplot(dD, aes(-log10(p_unadj), -log10(p_adj))) +
  geom_abline(slope = 1, intercept = 0, linetype = 2,
              colour = col_mid, linewidth = 0.4) +
  geom_hline(yintercept = -log10(0.05), linetype = 3, colour = col_mid,
             linewidth = 0.4) +
  geom_vline(xintercept = -log10(0.05), linetype = 3, colour = col_mid,
             linewidth = 0.4) +
  geom_point(aes(colour = grp), size = 1.6, alpha = 0.8) +
  scale_colour_manual(values = c(`other / unassigned` = col_faint,
                                 `turquoise module` = col_hi), name = NULL) +
  labs(x = expression(-log[10]*italic(p)*" for PCB, unadjusted"),
       y = expression(-log[10]*italic(p)*" for PCB, adjusted for global methylation"),
       title = "Is the DMR signal locus-specific?",
       subtitle = paste0("Points below the diagonal are attenuated by the ",
                         "adjustment.\n", sum(dD$survives, na.rm = TRUE), " of ",
                         nrow(dD), " tested DMRs retain p < 0.05.")) +
  theme_fig() + theme(legend.position = "bottom")

## -----------------------------------------------------------------------------
## PANEL D, option (ii) -- locus track of the top hub block
## -----------------------------------------------------------------------------
## The conventional way to present a candidate locus, and what a reader of a
## biomarker paper actually wants: where the regions are, how central each is
## to the module, which way each moves, and what gene they sit in.

pD_hub <- NULL
if (file.exists(hub_blk_file)) {
  blk <- data.frame(data.table::fread(hub_blk_file))
  blk <- blk[blk$module == best, ]
  if (nrow(blk)) {
    message("Panel D (hublocus): building track for the top hub block ...")
    b  <- blk[which.max(blk$n_hub_regions), ]
    x0 <- b$start - locus_flank_kb * 1000
    x1 <- b$end   + locus_flank_kb * 1000

    ## Every network region in the window, not just the hubs, so the reader can
    ## see that the block stands out from its neighbourhood.
    reg <- hubs[hubs$chrom == b$chrom & hubs$end >= x0 & hubs$start <= x1, ]
    reg$mid     <- (reg$start + reg$end) / 2
    reg$in_best <- reg$module == best

    p_top <- ggplot(reg, aes(mid / 1e6, diff_pct)) +
      annotate("rect", xmin = b$start / 1e6, xmax = b$end / 1e6,
               ymin = -Inf, ymax = Inf, fill = col_hi, alpha = 0.07) +
      geom_hline(yintercept = 0, colour = col_mid, linewidth = 0.4) +
      geom_point(aes(size = abs(kME), colour = in_best), alpha = 0.85) +
      scale_colour_manual(values = c(`FALSE` = col_faint, `TRUE` = col_hi),
                          labels = c("other module", paste("module", best)),
                          name = NULL) +
      scale_size_continuous(range = c(0.8, 3.4), name = "|kME|") +
      labs(x = NULL, y = "Methylation difference\nhigh - low PCB (pp)",
           title = paste0("Candidate hub locus: chromosome ", b$chrom, " ",
                          round(b$start / 1e6, 2), "-", round(b$end / 1e6, 2), " Mb"),
           subtitle = paste0(b$n_hub_regions, " hub regions across ", b$width_kb,
                             " kb; shaded band = the block.")) +
      theme_fig() + theme(axis.text.x = element_blank(),
                          legend.position = "right")

    ## Gene models underneath. Optional, because the GFF lives on the cluster.
    p_bot <- NULL
    if (draw_gene_track && file.exists(gff_file) &&
        requireNamespace("rtracklayer", quietly = TRUE)) {
      suppressPackageStartupMessages({library(rtracklayer); library(GenomicRanges)})
      gn <- rtracklayer::import(gff_file, feature.type = "gene")
      if ("gene_biotype" %in% names(mcols(gn)))
        gn <- gn[gn$gene_biotype == "protein_coding"]
      ## Match on the RefSeq accession behind this readable chromosome name.
      acc <- unique(as.character(seqnames(gn)))
      sr  <- data.table::fread(here("dataIn/sequence_report.tsv"))
      data.table::setnames(sr, make.names(names(sr)))
      this_acc <- sr$RefSeq.seq.accession[as.character(sr$Chromosome.name) == b$chrom][1]
      gn <- gn[as.character(seqnames(gn)) == this_acc &
               end(gn) >= x0 & start(gn) <= x1]
      if (length(gn)) {
        gd <- data.frame(start = start(gn), end = end(gn),
                         symbol = if ("gene" %in% names(mcols(gn)))
                                    as.character(gn$gene) else as.character(gn$Name),
                         strand = as.character(strand(gn)))
        gd$y <- seq_len(nrow(gd)) %% 2          # two rows, so labels never collide
        p_bot <- ggplot(gd) +
          geom_rect(aes(xmin = start / 1e6, xmax = end / 1e6,
                        ymin = y - 0.18, ymax = y + 0.18),
                    fill = col_mid, colour = NA) +
          ggrepel::geom_text_repel(aes((start + end) / 2e6, y, label = symbol),
                                   size = 2.4, min.segment.length = 0,
                                   segment.size = 0.2, max.overlaps = 20) +
          scale_y_continuous(limits = c(-0.6, 1.6)) +
          labs(x = "Position (Mb)", y = NULL) +
          theme_fig() + theme(axis.text.y = element_blank(),
                              panel.grid.major.y = element_blank())
      }
    }
    pD_hub <- if (is.null(p_bot)) p_top else
                p_top / p_bot + plot_layout(heights = c(3, 1))
  }
}

if (panel_D == "hublocus" && is.null(pD_hub)) {
  message("  no hub block available for module ", best,
          " -- falling back to the adjustment panel.")
  panel_D <- "adjustment"
}
pD <- if (panel_D == "hublocus") pD_hub else pD_adj

## -----------------------------------------------------------------------------
## ASSEMBLE
## -----------------------------------------------------------------------------
## Saved as one combined figure AND as four separate PDFs, because the final
## arrangement almost always gets nudged in Illustrator or Inkscape, and
## editing a single panel is far easier than regenerating the composite.

message("Assembling ...")

fig <- (pA | pB) / (pC | pD) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 11, face = "bold"))

ggsave(file.path(fig_dir, "Figure_WGCNA.pdf"), fig, width = 13, height = 11)
ggsave(file.path(fig_dir, "Figure_WGCNA.png"), fig, width = 13, height = 11, dpi = 300)

for (p in list(A = pA, B = pB, C = pC, D = pD)) NULL   # (loop below does the work)
invisible(mapply(function(p, nm)
  ggsave(file.path(fig_dir, paste0("panel_", nm, ".pdf")), p, width = 6.5, height = 5.5),
  list(pA, pB, pC, pD), c("A", "B", "C", "D")))

## -----------------------------------------------------------------------------
## SUPPLEMENTARY
## -----------------------------------------------------------------------------
## Everything that demonstrates the pipeline worked rather than what it found.
## Comethyl (Mordaunt et al. 2022) put these in its main figures, but that was
## a methods paper; here they belong in the supplement.
##   S1  threshold sensitivity -- the filters were a choice, not an assertion
##   S2  module sizes
##   S3  full module-trait heatmap, including the confounders
## The scale-free fit curve and the block dendrograms are already in
## wgcna_diagnostics.pdf and are not rebuilt here.

message("Supplementary ...")

sens_file <- file.path(in_dir, "threshold_sensitivity.csv")
pS1 <- if (file.exists(sens_file)) {
  s <- data.frame(data.table::fread(sens_file))
  ggplot(s, aes(covMin, n_regions, colour = factor(sdMin), group = factor(sdMin))) +
    geom_line(linewidth = 0.6) + geom_point(size = 1.8) +
    scale_x_log10() + scale_y_log10(labels = scales::comma) +
    scale_colour_grey(start = 0.75, end = 0.05, name = "minimum SD\nof beta") +
    labs(x = "Minimum coverage required in every animal (x)",
         y = "CpG clusters retained",
         title = "S1. Sensitivity of the region set to the filtering thresholds") +
    theme_fig()
} else NULL

pS2 <- ggplot(mt, aes(stats::reorder(module, n_region), n_region)) +
  geom_col(fill = col_faint, width = 0.7) +
  coord_flip() + scale_y_log10(labels = scales::comma) +
  labs(x = NULL, y = "Regions in module (log scale)",
       title = "S2. Module sizes") +
  theme_fig() + theme(panel.grid.major.y = element_blank())

hm <- data.table::melt(data.table::as.data.table(mt), id.vars = "module",
        measure.vars = c("r_PCBlog", "r_PCBbin", "r_spear", "r_PCB_adjGlobal",
                         "r_global", "r_depth", "r_age"),
        variable.name = "trait", value.name = "r")
hm$module <- factor(hm$module, levels = mod_levels)
pS3 <- ggplot(hm, aes(trait, module, fill = r)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", r)), size = 2.1) +
  scale_fill_gradient2(low = col_div[1], mid = col_div[2], high = col_div[3],
                       midpoint = 0, limits = c(-1, 1), name = expression(italic(r))) +
  labs(x = NULL, y = NULL, title = "S3. Full module-trait correlations") +
  theme_fig() + theme(panel.grid = element_blank(),
                      axis.text.x = element_text(angle = 40, hjust = 1))

supp <- if (is.null(pS1)) (pS2 | pS3) else (pS1 / (pS2 | pS3))
ggsave(file.path(fig_dir, "FigureS_WGCNA_supplementary.pdf"), supp,
       width = 11, height = if (is.null(pS1)) 7 else 12)

message("\nDone. Figures in ", fig_dir)
message("  Figure_WGCNA.pdf              main four-panel figure")
message("  panel_A.pdf ... panel_D.pdf   individual panels for recomposition")
message("  FigureS_WGCNA_supplementary.pdf")

## -----------------------------------------------------------------------------
## 14. RAW CpG METHYLATION ACROSS THE TOP HUB LOCUS
## -----------------------------------------------------------------------------
## Everything above is modelled: eigengenes, pooled region methylation,
## M-values. This plots the raw per-CpG beta values in the hub block so the
## effect can be seen without any transformation standing in the way. If the
## block is real, the high-PCB animals' traces sit below the low-PCB ones
## across the whole window, not at one or two CpGs.
##
## NB loads bs_filt (~1-2 GB). Run under qrsh, not on the login node.

suppressPackageStartupMessages({library(bsseq); library(HDF5Array)})

target_gene <- "IMMP2L"     # gene whose hub block to draw
locus_pad   <- 5000         # bp of flanking sequence either side
hub_top_n   <- 25L          # defined in R04_WGCNA.R; repeated so this block
                            # is self-contained. Restricting to the top 25 by
                            # kME is what excludes the rank-111 IMMP2L region
                            # 190 kb away, which is not part of the block.

## Window from the module's own hub regions, so the coordinates come from the
## analysis rather than being typed in by hand. The accession is recovered from
## the region ID, because `hubs$chrom` holds the readable name and bs_filt is
## keyed on RefSeq accessions.
hb  <- hubs[hubs$module == best & !is.na(hubs$assigned_gene) &
            hubs$assigned_gene == target_gene & hubs$rank_in_module <= hub_top_n, ]
stopifnot(nrow(hb) > 0)
acc <- sub(":.*", "", hb$region[1])
x0  <- min(hb$start) - locus_pad
x1  <- max(hb$end)   + locus_pad
message("Raw CpGs in ", target_gene, " block: ", acc, ":", x0, "-", x1)

## Every covered CpG in the window, not only those inside the hub regions --
## the regions outside the clusters are the internal control.
bs   <- HDF5Array::loadHDF5SummarizedExperiment(here("gitignore/cache/bs_filt"))
cpg  <- bsseq::granges(bs)
i    <- which(as.character(seqnames(cpg)) == acc &
              start(cpg) >= x0 & start(cpg) <= x1)
beta <- as.matrix(assay(bs, "M")[i, , drop = FALSE]) /
        as.matrix(assay(bs, "Cov")[i, , drop = FALSE])
## bs columns are in the same order as the rows of `traits` (R04 built pd by
## matching on pData(bs)$sample), so this alignment is safe.
colnames(beta) <- rownames(traits)
message("  ", length(i), " CpGs x ", ncol(beta), " animals")

dL <- data.frame(pos    = rep(start(cpg)[i], ncol(beta)),
                 sample = rep(colnames(beta), each = length(i)),
                 beta   = as.vector(beta))
dL$PCB <- traits$PCB_log[match(dL$sample, rownames(traits))]
dL$age <- factor(ifelse(traits$juvenile[match(dL$sample, rownames(traits))] == 1,
                        "juvenile", "adult"), c("adult", "juvenile"))

pLocus <- ggplot(dL, aes(pos / 1e6, 100 * beta)) +
  ## Shaded bands = the hub regions themselves.
  annotate("rect", xmin = hb$start / 1e6, xmax = hb$end / 1e6,
           ymin = -Inf, ymax = Inf, fill = "grey70", alpha = 0.25) +
  geom_point(aes(colour = PCB, shape = age), size = 1.1, alpha = 0.6) +
  ## One trace per animal. Without these, 22 x n CpGs is an unreadable cloud;
  ## with them the separation by PCB is immediate.
  geom_smooth(aes(group = sample, colour = PCB), method = "loess",
              formula = y ~ x, span = 0.3, se = FALSE, linewidth = 0.4) +
  scale_colour_viridis_c(option = "plasma", direction = -1,
                         name = expression(log[10]*" PCB")) +
  scale_shape_manual(values = c(adult = 16, juvenile = 17), name = "age") +
  labs(x = paste0("Position on chromosome ", hb$chrom[1], " (Mb)"),
       y = "Methylation (%)",
       title = paste0("Raw CpG methylation across the ", target_gene, " hub block"),
       subtitle = paste0(length(i), " CpGs; shaded bands = the ", nrow(hb),
                         " hub regions of module ", best)) +
  theme_fig()

ggsave(file.path(fig_dir, paste0("locus_rawCpG_", target_gene, ".pdf")),
       pLocus, width = 9, height = 5)

## -- Is the module just this locus? -------------------------------------------
## The quantitative version of the same question: mean methylation across the
## block per animal, against PCB, and against the module eigengene. If the
## second correlation is near 1 the "module" should be reported as a locus.
blk  <- colMeans(beta[start(cpg)[i] >= min(hb$start) &
                      start(cpg)[i] <= max(hb$end), , drop = FALSE], na.rm = TRUE)
ct   <- cor.test(blk, traits$PCB_log)
message("\nBlock mean methylation vs log10 PCB:  r = ", round(ct$estimate, 3),
        ", p = ", signif(ct$p.value, 3))
message("Block mean vs ME", best, ":  r = ",
        round(cor(blk, MEs[[paste0("ME", best)]]), 3),
        "   (near 1 = the module is this locus)")

ggsave(file.path(fig_dir, paste0("locus_mean_vs_PCB_", target_gene, ".pdf")),
  ggplot(data.frame(blk = 100 * blk, PCB = traits$PCB_log, age = dL$age[match(
           rownames(traits), dL$sample)]), aes(PCB, blk)) +
    geom_smooth(method = "lm", formula = y ~ x, colour = col_mid,
                fill = col_faint, linetype = 2, linewidth = 0.5) +
    geom_point(aes(shape = age), size = 2.6, colour = col_hi) +
    scale_shape_manual(values = c(adult = 16, juvenile = 17), name = "age") +
    labs(x = expression(log[10]*" PCB concentration"),
         y = paste0("Mean methylation across the ", target_gene, " block (%)"),
         title = paste0(target_gene, " block methylation against PCB burden"),
         subtitle = paste0("r = ", round(ct$estimate, 3), ", p = ",
                           signif(ct$p.value, 3), ", n = 22")) +
    theme_fig(),
  width = 5.5, height = 4.5)
