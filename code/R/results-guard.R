# Outcome mode of the results scripts, set by DD_OUTCOMES:
#   "synthetic" (default)  simulated panel with planted effects; needs no restricted data
#   "placebo"              clean controls relabelled as treated; affected polygons' outcomes are not read
#   "real"                 the results of the paper; needs the restricted data and DD_DATA_ROOT

`%||%` <- function(a, b) if (is.null(a)) b else a

dd_outcome_mode <- function() {
  m <- tolower(Sys.getenv("DD_OUTCOMES", "synthetic"))
  if (!m %in% c("synthetic", "placebo", "real")) stop("DD_OUTCOMES must be synthetic, placebo or real.", call. = FALSE)
  m
}

# Real outcomes: stops, with the reason, unless DD_DATA_ROOT names an existing folder.
dd_check_real_run <- function() invisible(dd_data_root())
