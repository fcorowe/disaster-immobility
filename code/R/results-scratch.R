# The three sensitivity samples of the named-location sample (Tier 1) written by
# code/data-engineering/build-results-inputs.R to DD_SCRATCH/results-inputs/: reporting threshold 0.75
# (threshold75.rds), 50 km control distance (buffer50.rds) and events of December 2025 (december.rds,
# with the list of candidate records in december-candidates.csv). manifest.csv holds the SHA-256 of
# each file; the results scripts check the files against it before reading them.
dd_results_files <- c("threshold75.rds", "buffer50.rds", "december.rds", "december-candidates.csv")

dd_results_context <- function() {
  if (!nzchar(Sys.getenv("DD_SCRATCH"))) stop("DD_SCRATCH must name an existing local directory.")
  root <- normalizePath(Sys.getenv("DD_SCRATCH"), mustWork = TRUE)
  list(run = dd_run_base(), scratch = file.path(root, "results-inputs"))
}

dd_verify_results_inputs <- function(folder) {
  path <- file.path(folder, "manifest.csv")
  if (!file.exists(path)) stop("Missing manifest: ", path, ". Run code/data-engineering/build-results-inputs.R first.")
  x <- read.csv(path, colClasses = "character")
  if (!identical(names(x), c("file", "sha256")) || !identical(x$file, dd_results_files)) stop("Invalid manifest: ", path)
  files <- file.path(folder, x$file)
  if (!all(file.exists(files)) || !identical(dd_sha256(files), x$sha256))
    stop("Missing or mismatched sensitivity inputs.")
  dd_sha256(path)
}

dd_verify_results_bundle <- function(folder) dd_verify_results_inputs(folder)
