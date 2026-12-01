# SMFnorm 0.99.0

First version prepared for Bioconductor.

## New features

* `plot_efficiency()` shows each sample's methylation rate against a
  reference across rate bins, the quantity the normalization corrects.
* `normalize_methylation_data()` and `normalize_methylation_rates()` accept
  `RangedSummarizedExperiment` and `BSseq` objects and return the same class.
  The plot functions accept them too.
* `create_bigwig()` accepts split and normalized data (a list of groups), and
  aggregated tracks are computed from the `rate` column, so normalized rates
  are the ones exported.
* `group_names` selects the groups to normalize, convert or export.
* A small simulated example dataset in `inst/extdata/example/`, with runnable
  examples for every exported function and a vignette.

## Changes in behaviour

* `rate_between_groups` (`between_groups` in `normalize_methylation_rates()`)
  has no default. With two or more groups it must be chosen: `TRUE` removes
  an efficiency difference between the groups and also a genuine broad
  biological difference; `FALSE` keeps both. See
  `?normalize_methylation_data`.
* `within_alpha` and `between_alpha` default to 1 (no shrinkage). Values
  below 1 shrink sampling noise and inflate false positives in differential
  tests.
* Read counts and coverage are no longer rescaled by normalization.
  `create_bigwig(type = "cov", normalize_coverage = TRUE)` writes
  depth-scaled coverage tracks.
* `visualize_normalization()` shows the efficiency curve and density by
  default and writes files only when asked. `plot_qq()` was removed.
* Diagnostics are written with `message()`.

## Bug fixes

* `create_RSE()` and `convertSE_to_list()` take groups and samples from the
  list structure and `colData`, not from splitting names on underscores.
* `create_bedgraph()` writes UCSC chromosome names and accepts a flat list of
  samples.
* Loading stops with an error on missing, truncated or malformed files.
