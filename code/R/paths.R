# Project paths. Source at the top of every script:
#   source(here::here("code", "R", "paths.R"))
# The restricted input data and the intermediate files live outside the repository, in the folder
# named by the environment variable DD_DATA_ROOT. There is no default: set DD_DATA_ROOT in
# ~/.Renviron (see .Renviron.example). The figures and the simulated run do not need it.

dd_data_root <- function() {
  root <- Sys.getenv("DD_DATA_ROOT", "")
  if (!nzchar(root) || !dir.exists(root)) {
    stop("Data root not found: '", root,
         "'. Set DD_DATA_ROOT in ~/.Renviron (see .Renviron.example and docs/data-access.md).", call. = FALSE)
  }
  normalizePath(root)
}

dd_path <- function(...) file.path(dd_data_root(), ...)

dd_raw_mdm     <- function(...) dd_path("raw-input-data", "meta-mdm", ...)
dd_parquet_mdm <- function(...) dd_path("intermediate-data", "meta-mdm-parquet", ...)
dd_output_data <- function(...) dd_path("output-data", ...)

# Input file of a 2023 test extract. The file holds IDMC records and is not supplied.
dd_test_extract <- function(...) here::here("data", "input", ...)
