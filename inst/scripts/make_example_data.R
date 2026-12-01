#!/usr/bin/env Rscript

# make_example_data.R
#
# Creates the small example dataset in inst/extdata/example/, used by the
# examples, the vignette and the tests. The data are simulated; they are not
# measurements.
#
# Two groups of two samples (Control, Treated), 6,000 GpC sites on a 3 Mb
# stretch of chr21. Each site has a true methylation rate shared by all
# samples. The Treated group is 0.25 higher over one 30 kb region (sites in
# chr21:16,000,000-16,030,000), the only real difference between the groups.
# Each sample labels with its own efficiency (observed rate = true rate x
# efficiency): Control 0.92 and 0.80, Treated 0.74 and 0.66, so the groups
# also differ technically. Read counts are binomial at Poisson coverage
# (mean 30).
#
# Files are in the format load_data() reads: tab-separated chr, pos, strand,
# site, mc, cov, with a seventh column that is ignored.
#
# Run from the package root:  Rscript inst/scripts/make_example_data.R

set.seed(20261201)
out <- file.path("inst", "extdata", "example")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

n <- 6000L
pos <- sort(sample(seq(15000000L, 18000000L), n))
strand <- sample(c("+", "-"), n, replace = TRUE)
site <- sample(c("GCA", "GCC", "GCT"), n, replace = TRUE)
# Mostly low rates with an open, highly methylated minority.
true_rate <- ifelse(stats::runif(n) < 0.7, stats::rbeta(n, 2, 8), stats::rbeta(n, 6, 3))
in_region <- pos >= 16000000L & pos <= 16030000L

samples <- data.frame(
    group_id   = c("Control", "Control", "Treated", "Treated"),
    replicate  = c(1L, 2L, 1L, 2L),
    sample_id  = c("Control_1", "Control_2", "Treated_1", "Treated_2"),
    efficiency = c(0.92, 0.80, 0.74, 0.66),
    stringsAsFactors = FALSE)
samples$file_name <- paste0(samples$sample_id, "_GCH.tsv.gz")

for (i in seq_len(nrow(samples))) {
    p <- true_rate
    if (samples$group_id[i] == "Treated") p[in_region] <- pmin(p[in_region] + 0.25, 1)
    cov <- pmax(stats::rpois(n, 30), 1L)
    mc <- stats::rbinom(n, cov, p * samples$efficiency[i])
    d <- data.frame(chr = "chr21", pos = pos, strand = strand, site = site,
                    mc = mc, cov = cov, flag = 1L)
    con <- gzfile(file.path(out, samples$file_name[i]), "w")
    utils::write.table(d, con, sep = "\t", quote = FALSE, row.names = FALSE,
                       col.names = FALSE)
    close(con)
}
utils::write.csv(samples[, c("group_id", "replicate", "sample_id", "file_name")],
                 file.path(out, "sample_sheet.csv"), row.names = FALSE, quote = FALSE)
message("Wrote ", nrow(samples), " samples of ", n, " sites to ", out)
