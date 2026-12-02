# SMFnorm
Normalization of accessibility methylation data from genome-wide, single molecule, sequence data such as MAPit, NOMe-seq, Fiber-seq, etc..

# SMFnorm: Single Molecule Footprinting Data Normalization Package

## Overview
SMFnorm is a specialized R package designed for normalizing methylation data from genome-wide footprinting, such as MAPit-CpGiant or MAPit-RRBS, NOMe-seq or Fiber-seq. It implements a quantile-bin normalization that removes differences in enzyme labeling efficiency between samples while preserving local biological signals such as differentially accessible regions.

## Core Functions

### Data Loading and Preparation
load_data(): Efficiently loads and processes methylation call files with both C++ and R implementations
- C++ implementation loads files about six times faster than the R one
- Graceful fallback to pure R when C++ compilation isn't available
- Optional parallel processing with multiple cores
- Flexible sample selection through a sample sheet format
- Handles both GCH and HCG methylation contexts
- Supports filtering by group IDs for targeted analysis
- Performs initial data validation and organization
- Returns a structured list of samples with attached metadata

### Performance
The package reads methylation files with a C++ reader. Time to load two files of 2 million sites each on one core (`load_data()`, best of three runs):

| Implementation            | Time        |
|---------------------------|-------------|
| C++ (`use_cpp = TRUE`)    | ~3 seconds  |
| R (`use_cpp = FALSE`)     | ~17 seconds |

Both give identical results. Times scale with the number of sites, and `cores` loads files in parallel. Where the C++ code is not available, the package falls back to the R implementation.

### Example Usage to Load
```r
# Load all samples using C++ implementation (default)
all_samples <- load_data(
  dir_path = "path/to/methylation_files/",
  sample_sheet = "sample_metadata.csv"
)

# Load only specific groups
group_samples <- load_data(
  dir_path = "path/to/methylation_files/",
  sample_sheet = "sample_metadata.csv",
  groups = c("M1", "M2")
)

# Filter by type and use pure R implementation
hcg_samples <- load_data(
  dir_path = "path/to/methylation_files/",
  sample_sheet = "sample_metadata.csv",
  type = "HCG",
  use_cpp = FALSE
)

# Load a single file
single_data <- load_single_file(
  single_file = "path/to/methylation_file.gz"
)

```
### Normalization Process

#### 1. Coverage Filter
- `normalize_methylation_data()` keeps a site only if every sample has at least
  `min_coverage` reads there, so all samples keep the same sites
- Read counts and coverage are not rescaled: `cov` stays the observed depth
- For depth-scaled coverage tracks in a genome browser, use
  `create_bigwig(type = "cov", normalize_coverage = TRUE)`

#### 2. Methylation Rate Normalization (`normalize_methylation_rates`)
- Quantile-bin normalization of labeling-efficiency differences
- Two steps:
  - Within-group: replicates of each group are normalized to one another
  - Between-group (a choice; see below): all samples are normalized together,
    removing global differences between conditions
- Sites are binned by mean rate (dynamic number of equal-count bins). Within a
  bin, sample *s*'s rate at site *i* becomes

  x′ = m̄ + α (x − mₛ)

  where mₛ is sample *s*'s own mean over the bin and m̄ is the average of
  those means across samples.
  - Replacing mₛ by m̄ is the normalization. It shifts each sample, bin by bin,
    to the common level, and is applied in full at every α. Local differences
    such as DMRs survive because their sites are a tiny fraction of any bin.
  - α only scales each site's deviation from its sample's bin mean. At α = 1
    (default) deviations are kept exactly; this is *not* the identity, since
    every sample is still shifted to the common level. At α = 0 sites collapse
    to the bin's common level.
- Within a bin the deviations are mostly sampling noise, so α < 1 shrinks noise
  and makes downstream tests overconfident (more false positives). Keep α = 1
  for differential analysis.
- `rate_between_groups` has no default and must be chosen. Each setting
  carries a risk the other avoids:

  | | `rate_between_groups = TRUE` | `rate_between_groups = FALSE` |
  |---|---|---|
  | Efficiency gap between groups | removed | kept: false positives across the genome, as many as in unnormalized data or more |
  | Broad biological difference | removed, with the opposite shift pushed onto the rest of the genome | kept |
  | Local differences (footprints, DMRs) | kept | kept |

  - An efficiency gap does not need a batch effect. Efficiency varies from
    sample to sample, and with a few samples per group the group means differ
    by chance. In simulated experiments with four samples per group and a
    between-sample efficiency SD of 0.10, about a third gave more than 100
    false-positive regions without the between-group step (the worst over
    1,500), against 20 to 60 with it.
  - The within-group step alone does not protect against such a gap.
  - The cost of `TRUE` grows with the share of the genome that truly differs:
    with 30% differing, 38% of the difference was kept (92% in unnormalized
    data).
  - Use `TRUE` when the groups are expected to have similar overall
    accessibility, the usual case when looking for local differences. Use
    `FALSE` when a broad biological difference is expected or is the
    question.
  - `plot_efficiency(data, reference = "all")` shows a gap between the
    groups. It cannot show whether the gap is technical or biological.

### Visualization and Diagnostics

All plot functions take one dataset or a named list of stages (for example
`list(Before = split_data, After = normalized_data)`), as lists or as
`RangedSummarizedExperiment` / `BSseq` objects, and return ggplot objects.

- `plot_efficiency()`: each sample's methylation rate against a reference
  across rate bins. This is the quantity the normalization corrects.
  `reference = "group"` (default) compares each sample with its own group and
  shows what the within-group step does; `reference = "all"` compares it with
  all samples and shows differences between groups.
- `plot_density()`: distribution of methylation rates per sample.
- `plot_pca()`: PCA or MDS of the samples.
- `plot_ma()`: MA plot of a pair of samples.
- `visualize_normalization()`: several of these together for a set of stages
  (efficiency curve and density by default), written to a PDF when
  `output_file` is given.

### Output

- `create_RSE()` / `convertSE_to_list()`: convert between the list of groups
  and a `RangedSummarizedExperiment`. The normalization functions also take
  a `RangedSummarizedExperiment` or `BSseq` object directly and return the
  same class.
- `create_bedgraph()` and `create_bigwig()`: genome-browser tracks of
  methylation rate or coverage, per sample or with replicates combined.

## Example

A small simulated dataset ships with the package; the vignette
(`vignette("SMFnorm")`) walks through it.

```r
library(SMFnorm)

example_dir <- system.file("extdata", "example", package = "SMFnorm")
all_samples <- load_data(example_dir,
                         file.path(example_dir, "sample_sheet.csv"))
split_data <- split_by_groups(find_shared_sites(all_samples))

# Look at the samples before choosing the between-group step
plot_efficiency(split_data, reference = "all")

normalized_data <- normalize_methylation_data(split_data,
                                              rate_between_groups = TRUE)
plot_efficiency(list(Before = split_data, After = normalized_data),
                reference = "all")
```

## Normalization Parameters

- `rate_between_groups`: no default; see above
- `within_alpha`, `between_alpha`: shrinkage of site-level deviations
  (default 1, none; values below 1 are not recommended for differential
  analysis)
- `sites_per_quantile`: target number of sites per rate bin (default 1000)
- `max_quantiles`: upper limit on the number of rate bins (default 50)
- `min_coverage`: sites must have this coverage in every sample
