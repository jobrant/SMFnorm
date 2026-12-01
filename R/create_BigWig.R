#' Export Methylation Data to BigWig Format
#'
#' Exports single-base resolution methylation data to BigWig format for
#' genome browser visualization. Can export individual samples or aggregate
#' replicates by group. Since BigWig format does not support strand, data
#' is exported as unstranded by default, or optionally split into separate
#' forward and reverse strand files.
#'
#' @param meth_data Methylation data: the list of samples returned by
#'   \code{\link{load_data}} (with its \code{sample_metadata} attribute), or
#'   a list of groups, each a list of samples, as returned by
#'   \code{\link{split_by_groups}} and
#'   \code{\link{normalize_methylation_data}}. Sample names must be unique
#'   across groups.
#' @param type Character string specifying the score to write.
#'   One of \code{"meth"} (methylation rate) or \code{"cov"} (coverage).
#' @param out Directory path for output BigWig files. Created if it does not exist.
#' @param group_name Group ID to aggregate (required if
#'   \code{aggregate_replicates = TRUE}).
#' @param sample_name Sample ID to export (required if
#'   \code{aggregate_replicates = FALSE}).
#' @param genome Genome build. One of \code{"hg38"}, \code{"hg19"},
#'   \code{"mm10"}, \code{"mm39"}. Default is \code{"hg38"}.
#'   Ignored when \code{chrom_sizes_file} is provided.
#' @param chrom_sizes_file Path to a custom chromosome sizes file
#'   (tab-separated: chr, length). If provided, overrides \code{genome}.
#' @param aggregate_replicates Logical. If \code{TRUE}, aggregates replicates
#'   within a group using coverage-weighted mean rates, computed from the
#'   \code{rate} column so that normalized rates are the ones exported.
#'   Default is \code{FALSE}.
#' @param min_coverage Minimum coverage threshold for including sites.
#'   Default is 1.
#' @param split_strand Logical. If \code{TRUE}, creates separate BigWig files
#'   for forward and reverse strands. If \code{FALSE} (default), all data is
#'   exported as unstranded.
#' @param normalize_coverage Logical. Only for \code{type = "cov"}. If
#'   \code{TRUE}, coverage is divided by a depth scaling factor so that tracks
#'   from libraries sequenced to different depths can be compared; see Details.
#'   The file is written with a \code{_covnorm} suffix. Default is \code{FALSE}.
#'
#' @return Character vector of created BigWig file path(s). If
#'   \code{split_strand = TRUE}, returns paths for both strand files.
#'
#' @details
#' BigWig format does not natively support strand information. When
#' \code{split_strand = FALSE} (default), all sites are exported in a single
#' unstranded file. When \code{split_strand = TRUE}, two files are created
#' with \code{_fwd} and \code{_rev} suffixes.
#'
#' For aggregated replicates, methylation rates are calculated as a
#' coverage-weighted mean: \code{sum(mc) / sum(cov)} across all replicates
#' in the group.
#'
#' With \code{normalize_coverage = TRUE}, coverage is divided by
#' \code{total / mean(totals)}, where \code{total} is the summed coverage of
#' the exported sample and \code{totals} are the summed coverages of all
#' samples in \code{meth_data}. With \code{aggregate_replicates = TRUE} the
#' totals are per group. Totals use every site in \code{meth_data}, before
#' the \code{min_coverage} filter, which is applied to the observed coverage.
#' The scaled values are for display only: they are not sequencing depths and
#' should not be used as counts in a statistical test.
#'
#' This function requires the \pkg{rtracklayer} package. Install it from
#' Bioconductor with \code{BiocManager::install("rtracklayer")} if needed.
#'
#' @seealso \code{\link{create_bedgraph}} for bedGraph export,
#'   \code{\link{load_data}} for loading methylation data.
#'
#' @examples
#' example_dir <- system.file("extdata", "example", package = "SMFnorm")
#' all_samples <- load_data(example_dir,
#'                          file.path(example_dir, "sample_sheet.csv"))
#' split_data <- split_by_groups(find_shared_sites(all_samples, quiet = TRUE))
#' normalized_data <- normalize_methylation_data(split_data,
#'                                               rate_between_groups = TRUE,
#'                                               diagnostics = FALSE)
#' out_dir <- tempfile("bigwig_")
#'
#' # Normalized methylation rates of one sample
#' create_bigwig(normalized_data, type = "meth", out = out_dir,
#'               sample_name = "Control_1", genome = "hg38")
#'
#' # Replicates of a group combined
#' create_bigwig(normalized_data, type = "meth", out = out_dir,
#'               group_name = "Treated", aggregate_replicates = TRUE,
#'               genome = "hg38")
#'
#' # Depth-scaled coverage, from the data as loaded
#' create_bigwig(all_samples, type = "cov", out = out_dir,
#'               sample_name = "Control_1", normalize_coverage = TRUE)
#' list.files(out_dir)
#'
#' @export
create_bigwig <- function(
    meth_data,
    type = c("meth", "cov"),
    out,
    group_name = NULL,
    sample_name = NULL,
    genome = "hg38",
    chrom_sizes_file = NULL,
    aggregate_replicates = FALSE,
    min_coverage = 1,
    split_strand = FALSE,
    normalize_coverage = FALSE)
{
  # Check rtracklayer availability
  
  if (!requireNamespace("rtracklayer", quietly = TRUE)) {
    stop(
      "The 'rtracklayer' package is required for BigWig export.\n",
      "Install it with: BiocManager::install('rtracklayer')"
    )
  }
  
  type <- match.arg(type)

  if (!is.logical(normalize_coverage) || length(normalize_coverage) != 1 ||
      is.na(normalize_coverage)) {
    stop("'normalize_coverage' must be TRUE or FALSE.")
  }
  if (normalize_coverage && type != "cov") {
    stop("'normalize_coverage = TRUE' only applies to type = \"cov\".")
  }
  
  # Validate inputs
  if (!is.list(meth_data)) {
    stop("'meth_data' must be a list as returned by load_data().")
  }
  
  if (missing(out)) {
    stop("'out' directory must be specified.")
  }
  
  # Create output directory if needed
  out <- normalizePath(out, mustWork = FALSE)
  if (!dir.exists(out)) {
    dir.create(out, recursive = TRUE)
    message("Created output directory: ", out)
  }
  
  # Load chromosome sizes 
  chrom_sizes <- .load_chrom_sizes(genome, chrom_sizes_file)
  
  # Use NA for genome name when a custom file is provided
  genome_label <- if (!is.null(chrom_sizes_file)) NA_character_ else genome
  
  genome_info <- GenomeInfoDb::Seqinfo(
    seqnames   = chrom_sizes$seqname,
    seqlengths = chrom_sizes$seqlength,
    genome     = genome_label
  )
  
  # A list of groups (split or normalized data) becomes a list of samples,
  # with the groups taken from its structure.
  if (.is_group_list(meth_data)) {
    meth_data <- .flatten_group_list(meth_data)
  }

  # Retrieve sample metadata 
  sample_metadata <- attr(meth_data, "sample_metadata")
  if (is.null(sample_metadata)) {
    stop("No 'sample_metadata' attribute found in meth_data. ",
         "Ensure meth_data was created by load_data().")
  }
  # Ensure metadata is a data.table for consistent syntax
  if (!data.table::is.data.table(sample_metadata)) {
    sample_metadata <- data.table::as.data.table(sample_metadata)
  }
  
  # Extract the data to export 
  if (aggregate_replicates) {
    export_dt <- .aggregate_group(meth_data, sample_metadata, group_name)
    file_base <- group_name
  } else {
    export_dt <- .extract_single_sample(meth_data, sample_name)
    file_base <- sample_name
  }
  
  # Chromosome name harmonisation 
  export_dt <- .harmonize_chr_names(export_dt)
  
  # Coverage filter 
  n_before <- nrow(export_dt)
  export_dt <- export_dt[cov >= min_coverage]
  n_after <- nrow(export_dt)
  
  if (n_after == 0) {
    stop("No sites remaining after filtering at min_coverage = ", min_coverage)
  }
  if (n_before > n_after) {
    message(sprintf("Filtered %d sites below min_coverage = %d (%d sites remaining)",
                    n_before - n_after, min_coverage, n_after))
  }
  
  # Depth scaling for coverage tracks (after filtering on observed coverage)
  file_tag <- type
  if (normalize_coverage) {
    sf <- .coverage_scale_factor(meth_data, sample_metadata,
                                 aggregate_replicates, file_base)
    export_dt[, cov := cov / sf]
    file_tag <- "covnorm"
    message(sprintf("Coverage divided by depth scaling factor %.4f", sf))
  }

  # Write BigWig file(s) 
  if (split_strand) {
    out_files <- .write_bigwig_by_strand(export_dt, type, out, file_base,
                                         genome_info, file_tag = file_tag)
  } else {
    out_file <- .write_bigwig(export_dt, type, out, file_base,
                              genome_info, strand_label = "", file_tag = file_tag)
    out_files <- out_file
  }
  
  message("BigWig export complete.")
  return(invisible(out_files))
}


# Internal helper functions -----------------------------------------------

#' Load chromosome sizes from file or built-in genome
#' @return data.table with seqname and seqlength columns
#' @keywords internal
#' @noRd
.load_chrom_sizes <- function(genome, chrom_sizes_file) {
  if (!is.null(chrom_sizes_file)) {
    if (!file.exists(chrom_sizes_file)) {
      stop("Chromosome sizes file not found: ", chrom_sizes_file)
    }
    return(data.table::fread(chrom_sizes_file,
                             col.names = c("seqname", "seqlength")))
  }
  
  valid_genomes <- c("hg38", "hg19", "mm10", "mm39")
  if (!genome %in% valid_genomes) {
    stop("Unsupported genome: '", genome, "'. ",
         "Use one of: ", paste(valid_genomes, collapse = ", "),
         ", or provide chrom_sizes_file.")
  }
  
  builtin_file <- system.file("extdata",
                              paste0(genome, ".chrom.sizes"),
                              package = "SMFnorm")
  if (builtin_file == "" || !file.exists(builtin_file)) {
    stop("Built-in chromosome sizes file not found for genome: ", genome)
  }
  
  data.table::fread(builtin_file, col.names = c("seqname", "seqlength"))
}


#' Aggregate replicates within a group
#' @return data.table of aggregated methylation data
#' @keywords internal
#' @noRd
.aggregate_group <- function(meth_data, sample_metadata, group_name) {
  if (is.null(group_name)) {
    stop("'group_name' is required when aggregate_replicates = TRUE.")
  }
  
  samples_in_group <- sample_metadata[group_id == group_name, sample_id]
  
  if (length(samples_in_group) == 0) {
    stop("No samples found for group '", group_name, "'. ",
         "Available groups: ",
         paste(unique(sample_metadata$group_id), collapse = ", "))
  }
  
  # Check all requested samples exist in the data
  missing <- setdiff(samples_in_group, names(meth_data))
  if (length(missing) > 0) {
    stop("Samples listed in metadata but missing from data: ",
         paste(missing, collapse = ", "))
  }
  
  message(sprintf("Aggregating %d replicates for group '%s': %s",
                  length(samples_in_group), group_name,
                  paste(samples_in_group, collapse = ", ")))
  
  combined <- data.table::rbindlist(meth_data[samples_in_group])
  
  # Coverage-weighted mean of the rate column. For data as loaded this
  # equals sum(mc) / sum(cov); for normalized data the rates have changed
  # and the counts have not, so the counts must not be used.
  combined[, .(
    rate = sum(rate * cov) / sum(cov),
    cov  = sum(cov),
    mc   = sum(mc)
  ), by = .(chr, pos, strand, site)]
}


#' Is this a list of groups, each a list of samples?
#' @keywords internal
#' @noRd
.is_group_list <- function(x) {
  is.list(x) && !is.data.frame(x) && length(x) > 0 &&
    all(vapply(x, function(g) is.list(g) && !is.data.frame(g) &&
                 length(g) > 0 && all(vapply(g, is.data.frame, logical(1))),
               logical(1)))
}


#' Turn a list of groups into a list of samples with sample metadata
#'
#' Groups and samples are taken from the list structure, which is what
#' normalization keeps; a \code{sample_metadata} attribute may still name
#' samples or groups that were dropped.
#' @return Named list of samples with a \code{sample_metadata} attribute
#'   (\code{group_id}, \code{sample_id}).
#' @keywords internal
#' @noRd
.flatten_group_list <- function(x) {
  if (is.null(names(x)) || any(!nzchar(names(x)))) {
    stop("A list of groups must have group names.", call. = FALSE)
  }
  sample_ids <- unlist(lapply(x, names), use.names = FALSE)
  if (length(sample_ids) != sum(lengths(x)) || any(!nzchar(sample_ids))) {
    stop("Every sample in a list of groups must be named.", call. = FALSE)
  }
  if (anyDuplicated(sample_ids)) {
    stop("Sample names must be unique across groups; duplicated: ",
         paste(unique(sample_ids[duplicated(sample_ids)]), collapse = ", "),
         call. = FALSE)
  }
  flat <- unlist(unname(x), recursive = FALSE)
  names(flat) <- sample_ids
  attr(flat, "sample_metadata") <- data.table::data.table(
    group_id = rep(names(x), lengths(x)), sample_id = sample_ids)
  flat
}


#' Extract a single sample with validation
#' @return data.table copy of the sample
#' @keywords internal
#' @noRd
.extract_single_sample <- function(meth_data, sample_name) {
  if (is.null(sample_name)) {
    stop("'sample_name' is required when aggregate_replicates = FALSE.")
  }
  
  if (!sample_name %in% names(meth_data)) {
    stop("Sample '", sample_name, "' not found in data. ",
         "Available samples: ",
         paste(names(meth_data), collapse = ", "))
  }
  
  message("Exporting sample: ", sample_name)
  data.table::copy(meth_data[[sample_name]])
}


#' Harmonize chromosome names to UCSC style
#' @return data.table with chr column updated in place
#' @keywords internal
#' @noRd
.harmonize_chr_names <- function(dt) {
  sample_chr <- unique(dt$chr)
  has_chr_prefix <- any(grepl("^chr", sample_chr))
  
  if (!has_chr_prefix) {
    message("Converting Ensembl-style chromosome names to UCSC style (adding 'chr' prefix)...")
    dt[, chr := paste0("chr", chr)]
    dt[chr == "chrMT", chr := "chrM"]
  }
  
  return(dt)
}


#' Write a single BigWig file
#' @return File path of created BigWig
#' @keywords internal
#' @noRd
.write_bigwig <- function(dt, type, out, file_base, genome_info, strand_label = "",
                          file_tag = type) {
  score_col <- if (type == "meth") "rate" else "cov"
  
  # BigWig does not support strand — set to unstranded
  gr <- GenomicRanges::GRanges(
    seqnames = dt$chr,
    ranges   = IRanges::IRanges(start = dt$pos, width = 1),
    strand   = "*",
    score    = dt[[score_col]]
  )
  
  # Restrict to chromosomes present in genome info
  shared_levels <- intersect(
    GenomeInfoDb::seqlevels(gr),
    GenomeInfoDb::seqlevels(genome_info)
  )
  
  if (length(shared_levels) == 0) {
    stop("No overlapping chromosome names between data and genome info. ",
         "Check chromosome naming convention.")
  }
  
  dropped <- setdiff(GenomeInfoDb::seqlevels(gr), shared_levels)
  if (length(dropped) > 0) {
    message("Dropping chromosomes not in genome info: ",
            paste(dropped, collapse = ", "))
  }
  
  gr <- GenomeInfoDb::keepSeqlevels(gr, shared_levels, pruning.mode = "coarse")
  GenomeInfoDb::seqinfo(gr) <- genome_info[GenomeInfoDb::seqlevels(gr)]
  
  out_file <- file.path(out, paste0(file_base, strand_label, "_", file_tag, ".bw"))
  
  rtracklayer::export.bw(gr, out_file)
  message("Wrote: ", out_file)
  
  return(out_file)
}


#' Write separate BigWig files for forward and reverse strands
#' @return Character vector of file paths
#' @keywords internal
#' @noRd
.write_bigwig_by_strand <- function(dt, type, out, file_base, genome_info,
                                    file_tag = type) {
  out_files <- character(0)
  
  fwd_dt <- dt[strand == "+"]
  rev_dt <- dt[strand == "-"]
  
  if (nrow(fwd_dt) > 0) {
    fwd_file <- .write_bigwig(fwd_dt, type, out, file_base,
                              genome_info, strand_label = "_fwd",
                              file_tag = file_tag)
    out_files <- c(out_files, fwd_file)
  } else {
    message("No forward-strand sites to export.")
  }
  
  if (nrow(rev_dt) > 0) {
    rev_file <- .write_bigwig(rev_dt, type, out, file_base,
                              genome_info, strand_label = "_rev",
                              file_tag = file_tag)
    out_files <- c(out_files, rev_file)
  } else {
    message("No reverse-strand sites to export.")
  }
  
  # Handle unstranded sites
  unstranded_dt <- dt[!strand %in% c("+", "-")]
  if (nrow(unstranded_dt) > 0) {
    message(sprintf("Note: %d sites with unrecognized strand values exported separately.",
                    nrow(unstranded_dt)))
    unstrand_file <- .write_bigwig(unstranded_dt, type, out, file_base,
                                   genome_info, strand_label = "_unstranded",
                              file_tag = file_tag)
    out_files <- c(out_files, unstrand_file)
  }
  
  if (length(out_files) == 0) {
    stop("No sites to export on any strand.")
  }
  
  return(out_files)
}


#' Depth scaling factor for a coverage track
#'
#' The exported unit's total coverage divided by the mean total coverage of
#' all units: samples, or groups when replicates are aggregated.
#'
#' @param meth_data Flat list of samples.
#' @param sample_metadata data.table with \code{group_id} and \code{sample_id}.
#' @param aggregate_replicates Logical; if \code{TRUE}, units are groups.
#' @param unit Sample ID or group ID being exported.
#' @return Numeric scalar.
#' @keywords internal
#' @noRd
.coverage_scale_factor <- function(meth_data, sample_metadata,
                                   aggregate_replicates, unit) {
  totals <- vapply(meth_data, function(dt) sum(as.numeric(dt$cov)), numeric(1))

  if (aggregate_replicates) {
    in_data <- sample_metadata$sample_id %in% names(meth_data)
    totals <- tapply(totals[sample_metadata$sample_id[in_data]],
                     sample_metadata$group_id[in_data], sum)
  }

  if (anyNA(totals) || any(totals <= 0)) {
    stop("Cannot scale coverage: total coverage is missing or zero for: ",
         paste(names(totals)[is.na(totals) | totals <= 0], collapse = ", "))
  }

  unname(totals[[unit]] / mean(totals))
}
