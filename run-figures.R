# Draws every figure of the paper from the tables in data/. No restricted data are needed.
# Run from the repository folder: Rscript run-figures.R
# Output: output/figures/ (PDF and PNG). The map in Fig. 1 also needs GADM 3.6 boundaries, which the
# reader downloads (docs/data-access.md); without them the map is skipped and the rest is drawn.

# The figure text needs a UTF-8 locale (dashes and accents). Set one when the session has none.
if (!isTRUE(l10n_info()[["UTF-8"]])) {
  for (l in c("en_US.UTF-8", "C.UTF-8", "en_GB.UTF-8")) if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", l)))) break
  if (isTRUE(l10n_info()[["UTF-8"]])) Sys.setenv(LANG = l, LC_ALL = l) else warning("No UTF-8 locale found: dashes and accents may be drawn wrongly.", call. = FALSE)
}

t0 <- Sys.time()
rscript <- file.path(R.home("bin"), "Rscript")
for (f in c("fig1-data-design.R", "paper-figures.R", "extended-data.R", "ed-fig9-displacement-ratio.R")) {
  t1 <- Sys.time(); message("\n==== ", f)
  status <- system2(rscript, shQuote(here::here("code", "figures", f)))
  if (status != 0) stop(f, " failed (exit ", status, ")", call. = FALSE)
  message(sprintf("==== %s done in %.0f s", f, as.numeric(difftime(Sys.time(), t1, units = "secs"))))
}
files <- list.files(here::here("output", "figures"), pattern = "[.]png$")
message(sprintf("\n%d figures in output/figures/ (%.1f minutes)", length(files), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
