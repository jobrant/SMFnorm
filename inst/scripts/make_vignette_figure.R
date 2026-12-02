#!/usr/bin/env Rscript

# make_vignette_figure.R
#
# Draws vignettes/real_data_efficiency.png, the efficiency curves of a real
# NOMe-seq experiment shown in the vignette next to those of the small
# simulated example. The data are too large to ship with the package, so the
# figure is drawn once with this script and stored.
#
# The experiment has two conditions, with four and two replicates. The
# figure shows all GpC sites covered at least 10 times in every sample, at
# three stages: raw, after the within-group step, and after the within- and
# between-group steps.
#
# Usage, from the package root (about 10 GB of memory):
#   Rscript inst/scripts/make_vignette_figure.R <data_dir> <sample_sheet> [groups]
#
# data_dir      directory of per-sample files in the format load_data() reads
# sample_sheet  sample sheet naming those files
# groups        two group ids from the sample sheet, comma-separated
#               (default M1,M2)

suppressMessages(library(SMFnorm))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
    stop("Usage: make_vignette_figure.R <data_dir> <sample_sheet> [groups]",
         call. = FALSE)
}
groups <- if (length(args) >= 3) trimws(strsplit(args[3], ",")[[1]]) else c("M1", "M2")
min_coverage <- 10

samples <- load_data(dir_path = args[1], sample_sheet = args[2], groups = groups,
                     min_coverage = min_coverage)
shared <- find_shared_sites(samples, quiet = TRUE)
rm(samples)
raw <- split_by_groups(shared)
rm(shared)

# Neutral names: the figure is about the shape of the curves.
raw <- raw[groups]
names(raw) <- c("Condition A", "Condition B")
for (g in names(raw)) {
    names(raw[[g]]) <- paste0(sub("Condition ", "", g), seq_along(raw[[g]]))
}
n_sites <- nrow(raw[[1]][[1]])
message("Shared sites: ", n_sites)

within <- suppressWarnings(normalize_methylation_data(
    raw, min_coverage = min_coverage, rate_between_groups = FALSE,
    diagnostics = FALSE))
both <- normalize_methylation_data(
    raw, min_coverage = min_coverage, rate_between_groups = TRUE,
    diagnostics = FALSE)

p <- plot_efficiency(list(Raw = raw, "Within groups" = within,
                          "Within and between groups" = both),
                     reference = "all") +
    ggplot2::labs(title = NULL, subtitle = NULL)
ggplot2::ggsave(file.path("vignettes", "real_data_efficiency.png"), p,
                width = 7, height = 4.2, dpi = 150, bg = "white")
message("Wrote vignettes/real_data_efficiency.png (", n_sites, " sites)")
