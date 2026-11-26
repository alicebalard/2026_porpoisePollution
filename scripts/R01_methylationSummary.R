library(tidyverse)
library(ggrepel)
library(data.table)  
library(here)
library(cowplot)

# ---- Config ----
cov_dir <- here("gitignore/coverageFiles/destrandedCov/") ## on myriad: /myriadfs/home/ucbt021/Scratch/porpoise_data/destrandedCov/
metadata <- readxl::read_xlsx(here("dataIn/Table1_sample_metadataFINAL.xlsx"))
out_file <- here("dataOut/figures/cpg_coverage_per_sample.pdf")
excluded_samples <- c("S5", "S11", "S14")   # low-quality samples, excluded from the "in all samples" stats below

# ---- Find files & extract sample names ----
cov_files <- list.files(cov_dir, pattern = "\\.cov\\.gz$", full.names = TRUE)
stopifnot(length(cov_files) > 0)

length(cov_files) ## 27 

## Select only males (rm females)
cov_files <- cov_files[!sub("-.*$", "", basename(cov_files)) %in% metadata$sample[metadata$Sex %in% "F"]]
length(cov_files) ## 25 males 

# "1-SW200020_1_val_1_bismark_bt2_pe.deduplicated.bismark.cov.gz" -> "S1"
sample_names <- paste0("S", sub("-.*$", "", basename(cov_files)))

# ---- Per-sample: depth -> number of CpGs covered at AT LEAST that depth ----
# cov file columns: chr, start, end, %meth, count_meth, count_unmeth
# depth per CpG = count_meth + count_unmeth
compute_depth_curve <- function(f, sample) {
  dt <- fread(f, select = c(5, 6), header = FALSE, col.names = c("meth", "unmeth"),
              showProgress = FALSE)
  dt[, depth := meth + unmeth]
  by_depth <- dt[, .N, by = depth][order(depth)]
  by_depth[, at_least := rev(cumsum(rev(N)))]   # reverse cumulative sum -> "covered >= depth"
  by_depth[, sample := sample]
  by_depth[, .(sample, depth, at_least)]
}

## Compute
depth_df <- map2(cov_files, sample_names, compute_depth_curve) |>
  bind_rows()

## Maximum number of CpG sampled
max(depth_df$at_least) # 33.906.573
# 25792304/33906573
# 0.7606874

# ---- Label anchor: first depth at which the curve steps below target_y ----
max_depth_display <- 40   # extent of the actual curve data shown
margin_x <- max_depth_display  # dedicated label column beyond the curves
target_y <- 2e7

label_df <- depth_df[
  at_least < target_y,
  .SD[which.min(depth)],
  by = sample
]
label_df <- as_tibble(label_df) |> arrange(sample)

# low-coverage samples: already isolated from the main cluster, so their current local
# placement works fine as-is
low_labels <- label_df |> filter(sample %in% excluded_samples)

## --- staggered anchors: one label per sample, each at its own depth --------
lab_depth_range <- c(6, 42)    # depth window the labels are spread across
nudge_frac      <- 0.1       # label offset above its curve, as a fraction
# of the y range

low_samples  <- unique(low_labels$sample)
main_samples <- setdiff(unique(depth_df$sample), low_samples)

## curve height at a common reference depth, used only to order the samples
ref_depth <- mean(lab_depth_range)
ref_y <- vapply(main_samples, function(s) {
  d <- depth_df[depth_df$sample == s & depth_df$depth <= ref_depth, ]
  if (!nrow(d)) NA_real_ else d$at_least[which.max(d$depth)]
}, numeric(1))

ord <- main_samples[order(ref_y, decreasing = TRUE)]
anchor_depth <- setNames(
  round(seq(lab_depth_range[1], lab_depth_range[2], length.out = length(ord))),
  ord)

## the point on each sample's own curve at its anchor depth
main_labels <- do.call(rbind, lapply(ord, function(s) {
  dd <- depth_df[depth_df$sample == s & depth_df$depth <= anchor_depth[[s]], ]
  if (!nrow(dd)) return(NULL)
  dd[which.max(dd$depth), , drop = FALSE]
}))

y_span <- diff(range(depth_df$at_least))

# ---- Plot ----
cols <- hcl.colors(length(cov_files), palette = "Dark 3")
set.seed(123)

p <- ggplot(depth_df, aes(x = depth, y = at_least, color = sample)) +
  geom_step(direction = "hv", linewidth = 0.6) +
  geom_label_repel(
    data = low_labels,
    aes(label = sample, x = depth, y = at_least),
    hjust = 0,
    nudge_x = 2,
    direction = "y",
    min.segment.length = 0,
    segment.size = 0.2,
    size = 5,
    box.padding = 0.2,
    max.overlaps = Inf
  ) +
  geom_label_repel(
    data = main_labels,
    aes(label = sample, x = depth, y = at_least),
    nudge_y            = nudge_frac * y_span,   # lift it clear of its own curve
    direction          = "both",
    force              = 1.2,
    force_pull         = 0.6,                   # keeps it near its anchor
    min.segment.length = 0,
    segment.size       = .8,
    segment.colour     = "grey55",
    size               = 5,
    label.padding      = unit(0.12, "lines"),
    label.size         = 0.2,
    box.padding        = 0.18,
    max.overlaps       = Inf,
    seed               = 123
  ) +
  scale_color_manual(values = cols) +
  scale_y_continuous(labels = scales::comma) +
  coord_cartesian(
    xlim = c(1, margin_x * 1.5),
    clip = "off"
  ) +
  guides(color = "none") +
  labs(
    x = "Read depth",
    y = "Number of CpGs covered ≥ depth",
    title = "CpG coverage depth per sample"
  ) +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank())

p

##################################################################################################
# ---- Coverage yield curve: CpGs covered >= depth in ALL retained samples, across all depths ----

keep_idx <- !sample_names %in% excluded_samples
cov_files_keep <- cov_files[keep_idx]
sample_names_keep <- sample_names[keep_idx]

compute_min_depth_across_samples <- function(files) {
  running <- NULL
  for (f in files) {
    dt <- fread(f, select = c(1, 2, 5, 6), header = FALSE,
                col.names = c("chr", "start", "meth", "unmeth"), showProgress = FALSE)
    dt[, depth := meth + unmeth]
    dt <- dt[, .(chr, start, depth)]
    if (is.null(running)) {
      running <- dt
    } else {
      running <- merge(running, dt, by = c("chr", "start"), suffixes = c("", ".new"))
      running[, depth := pmin(depth, depth.new)]
      running[, depth.new := NULL]
    }
    rm(dt)
  }
  running
}

min_depth_dt <- compute_min_depth_across_samples(cov_files_keep)

yield_curve <- min_depth_dt[, .N, by = depth][order(depth)]
yield_curve[, n_cpgs_all_samples := rev(cumsum(rev(N)))]
yield_curve <- as_tibble(yield_curve)

# ---- Plot: how many CpGs survive as we raise the depth requirement across all samples ----
candidate_thresholds <- c(5, 10, 15, 20)
candidate_pts <- yield_curve |> filter(depth %in% candidate_thresholds)

p_yield <- ggplot(yield_curve, aes(x = depth, y = n_cpgs_all_samples)) +
  geom_step(direction = "hv", linewidth = 0.7, color = "grey30") +
  geom_point(data = candidate_pts, color = "firebrick", size = 2) +
  geom_text_repel(
    data = candidate_pts,
    aes(label = paste0(depth, "X: ", scales::comma(n_cpgs_all_samples))),
    nudge_y = max(yield_curve$n_cpgs_all_samples) * 0.25,
    direction = "y",
    min.segment.length = 0,
    segment.color = "grey50",
    size = 3.5
  ) +
  scale_y_continuous(labels = scales::comma) +
  coord_cartesian(xlim = c(1, 40)) +
  labs(
    x = "Read depth threshold",
    y = "Number of CpGs covered \u2265 depth in ALL retained samples",
    title = "Coverage yield vs. depth threshold",
    subtitle = paste0(length(cov_files_keep), " samples (excluding ", paste(excluded_samples, collapse = ", "), ")")
  ) +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank())

p_yield

## Save both figures:
ggsave(here("dataOut/figures/FigS1.png"),
       plot_grid(p, p_yield, nrow = 1, labels = c("A", "B")),
       width = 16, height = 6, dpi = 300, bg = "white")
