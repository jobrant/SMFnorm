#' Load and Preprocess Methylation Data
#'
#' Load methylation data from files based on a sample sheet.
#'
#' @param dir_path Path to the directory containing the data files.
#' @param sample_sheet Path to the sample sheet file or a data.frame/data.table containing
#'   sample information with columns: group_id, replicate, sample_id, file_name.
#' @param type Character string specifying which type of files to load.
#'   If NULL (default), it will use file names from the sample sheet as is.
#' @param groups Character vector of group_ids to include. If NULL (default),
#'   all groups will be loaded.
#' @param cores Number of cores to use for parallel processing. Default is 1
#'   (no parallel processing).
#' @param use_cpp Logical, whether to use the C++ implementation for faster loading.
#'   Default is TRUE. Will fall back to R implementation if C++ is not available.
#' @param single_file Optional path to a single methylation file to load directly
#'   When provided, the sample_sheet parameter is ignored.
#' @param min_coverage Integer Minimum coverage threshold. Sites with coverage
#'   below this value are excluded during loading. Default is 0 (no filtering).
#' @return A list of data.tables containing processed methylation data, or a
#'    single data.table if single_file is provided.
#'
#' @details Files are tab-separated (optionally gzipped) with columns chr,
#'   pos, strand, site, mc, cov; further columns are ignored. A first line that
#'   is not a record is treated as a header. Loading stops with an error if a
#'   file named in the sample sheet is missing, is truncated, has no records,
#'   or contains a line that is not a valid record. Any chromosome names are
#'   accepted.
#'
#' @examples
#' example_dir <- system.file("extdata", "example", package = "SMFnorm")
#' all_samples <- load_data(example_dir,
#'                          file.path(example_dir, "sample_sheet.csv"))
#' names(all_samples)
#' head(all_samples[[1]])
#' attr(all_samples, "sample_metadata")
#'
#' # One group only, keeping sites with at least 10 reads
#' controls <- load_data(example_dir,
#'                       file.path(example_dir, "sample_sheet.csv"),
#'                       groups = "Control", min_coverage = 10)
#'
#' @export

load_data <- function(dir_path, sample_sheet, type = NULL, groups = NULL,
                      cores = 1, use_cpp = TRUE, single_file = NULL, 
                      min_coverage = 0L) {

  # Handle single file case
  if (!is.null(single_file)) {
    if (!missing(sample_sheet)) {
      message("Ignoring sample_sheet parameter since single_file is provided")
    }

    # If single_file is a path relative to dir_path, construct the full path
    if (missing(dir_path) || is.null(dir_path)) {
      file_path <- single_file
    } else {
      file_path <- file.path(dir_path, single_file)
    }

    return(load_single_file(file_path, use_cpp = use_cpp, 
                            min_coverage = min_coverage))
  }

  # If we reach here, we're loading multiple files

  if (is.null(sample_sheet)) {
    stop("sample_sheet must be provided when not using single_file")
  }

  # Load sample sheet
  sample_data <- .load_sample_sheet(sample_sheet)

  # Filter by groups if specified
  if (!is.null(groups)) {
    sample_data <- .filter_by_groups(sample_data, groups)
  }

  # Filter by type if specified
  if (!is.null(type)) {
    sample_data <- .filter_by_type(sample_data, type)
  }

  # Construct file paths
  files.list <- file.path(dir_path, sample_data$file_name)
  names(files.list) <- sample_data$sample_id

  # Check file existence (a missing file is an error)
  files.list <- .check_files_exist(files.list)

  # Determine whether to use C++ implementation
  has_rcpp <- requireNamespace("Rcpp", quietly = TRUE) &&
    exists("readMethylationFiles", mode = "function")

  use_cpp_impl <- use_cpp && has_rcpp

  if (use_cpp && !has_rcpp) {
    message("Rcpp package not available. Using R implementation.")
    message("For faster processing, install the Rcpp package.")
    use_cpp_impl <- FALSE
  }

  message(sprintf("Loading %d files using %s implementation...",
                  length(files.list),
                  ifelse(use_cpp_impl, "C++", "R")))

  start_time <- Sys.time()

  # Load data using appropriate implementation
  if (use_cpp_impl) {
    all_samples <- .load_data_cpp(files.list, cores, 
                                  min_coverage = min_coverage)
  } else {
    all_samples <- .load_data_r(files.list, cores, 
                                min_coverage = min_coverage)
  }

  # Post-process and attach metadata
  all_samples <- .post_process_samples(all_samples, sample_data, files.list)

  end_time <- Sys.time()
  elapsed <- end_time - start_time
  message(sprintf("Total loading time: %.2f seconds", as.numeric(elapsed, units="secs")))

  return(all_samples)
}


