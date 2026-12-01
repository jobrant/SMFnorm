# create_bigwig() took only the flat list load_data() returns, so the
# package's own normalized output (a list of groups) could not be exported:
# "Sample 'Control_1' not found in data. Available samples: Control,
# Treated". Aggregated tracks were also computed as sum(mc) / sum(cov), which
# for normalized data ignores the normalized rates (the counts are not
# changed by normalization).

skip_if_not_installed("rtracklayer")

.bw_data <- function() {
    mk <- function(rate) data.table::data.table(
        chr = "chr21", pos = c(100L, 200L, 300L), strand = "+", site = "GCA",
        mc = c(5L, 10L, 15L), cov = c(10L, 20L, 30L), rate = rate)
    list(A = list(a1 = mk(c(0.5, 0.5, 0.5)), a2 = mk(c(0.1, 0.3, 0.9))),
         B = list(b1 = mk(c(0.2, 0.2, 0.2)), b2 = mk(c(0.4, 0.4, 0.4))))
}

test_that("a list of groups is exported by sample name", {
    out <- tempfile("bw_"); dir.create(out)
    f <- suppressMessages(create_bigwig(.bw_data(), type = "meth", out = out,
                                        sample_name = "a2"))
    expect_true(file.exists(f))
    bw <- rtracklayer::import(f)
    expect_equal(bw$score, c(0.1, 0.3, 0.9), tolerance = 1e-6)
})

test_that("aggregated tracks use the rate column, not the counts", {
    out <- tempfile("bw_"); dir.create(out)
    d <- .bw_data()
    f <- suppressMessages(create_bigwig(d, type = "meth", out = out,
                                        group_name = "A",
                                        aggregate_replicates = TRUE))
    bw <- rtracklayer::import(f)
    # Equal coverage in both samples, so the plain mean of the two rates;
    # sum(mc) / sum(cov) would give 0.5 everywhere.
    expect_equal(bw$score, c(0.3, 0.4, 0.7), tolerance = 1e-6)
})

test_that("aggregating data as loaded is unchanged", {
    out <- tempfile("bw_"); dir.create(out)
    d <- .bw_data()
    for (g in names(d)) for (s in names(d[[g]])) d[[g]][[s]][, rate := mc / cov]
    f <- suppressMessages(create_bigwig(d, type = "meth", out = out,
                                        group_name = "B",
                                        aggregate_replicates = TRUE))
    expect_equal(rtracklayer::import(f)$score, rep(0.5, 3), tolerance = 1e-6)
})

test_that("duplicate sample names across groups are refused", {
    d <- .bw_data()
    names(d$B) <- names(d$A)
    expect_error(create_bigwig(d, type = "meth", out = tempfile("bw_"),
                               sample_name = "a1"),
                 "unique across groups")
})
