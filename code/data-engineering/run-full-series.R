# Run Stages 1-2 on the full IDMC series. Afterwards run, in this order: s2t-01-tier2-stacks.R,
# s2-05-named-location-sample.R, s3-01-covariates.R and build-results-inputs.R (see docs/code-map.md).
#
#   Rscript code/data-engineering/run-full-series.R          # Stage 1 and Stage 2
#   Rscript code/data-engineering/run-full-series.R s1       # Stage 1 only (no Meta extract needed)
#
# Before Stage 2, put the Meta extract's Hive folders (country=XXX/*.parquet) in
# $DD_DATA_ROOT/intermediate-data/event-meta-join/stage0/mdm-wide-full/ and the IDMC
# export in $DD_DATA_ROOT/raw-input-data/covariates/idmc-export/.
# s1-11 reads Meta's level per country from the full extract when it is present,
# so run Stage 1 again once the extract is available.
#
# Reproducibility and safe publishing:
#   - the locale is set to UTF-8 once, here, logged, and passed to every step (LANG/LC_ALL);
#     the run fails if any written table contains "<U+XXXX>" escapes;
#   - every run writes into its own new directory, event-meta-join/runs/<run id>/ (DD_RUN_DIR
#     for the steps), so live outputs are never deleted or overwritten and concurrent runs
#     cannot collide. A full run starts empty (a clean run by construction); a partial run
#     (step arguments) starts from a verified copy of the live stage folders;
#   - when every step and check has passed, the run writes MANIFEST.csv (SHA-256 of every file),
#     sha256sums.txt and run-info.txt, re-reads every file against the manifest
#     and only then points event-meta-join/CURRENT at the run.
#     DD_NO_SWITCH=true leaves CURRENT unchanged. The previous run stays on disk; go back to it by
#     writing its run id in event-meta-join/CURRENT;
#   - an interrupted run leaves its directory marked RUNNING and is never switched to;
#   - validation tables are written inside the run directory (<run>/validation/) and are
#     covered by its manifest;
#   - DD_SCRATCH=<local folder> makes DuckDB write Parquet locally first (a network share cannot hold
#     DuckDB's file locks); outputs are then copied with SHA-256 checks (dd_parquet_publish).
#     On a network share the runner refuses to start without it;
#   - package versions are pinned in renv.lock; the runner refuses other R or package versions
#     unless DD_ALLOW_VERSION_MISMATCH=true;
#   - time-zone offsets and Pacific dates come from clock/tzdb; the runner refuses to start
#     if their self-test fails (known offsets, including Los Angeles in winter and summer and
#     zones without daylight saving); tzdb's version is recorded in run-info.txt.

Sys.setenv(DD_SERIES = "full")
steps <- c(
  s1 = "s1-10-full-series-places.R",
  s1 = "s1-11-full-series-bridge.R",
  s2 = "s1-12-full-series-target-layer.R",
  s2 = "s2-00-buffer-exposure.R",
  s2 = "s2-01-panel-and-treatment.R",
  s2 = "s2-03-episodes-and-displacement-ratio.R"   # capped episodes, ratio terciles, recurrence
)
want <- commandArgs(trailingOnly = TRUE)
if (length(want)) steps <- steps[names(steps) %in% want]

source(here::here("code", "R", "paths.R"))
source(here::here("code", "R", "pipeline-config.R"))
locale <- dd_set_utf8()
Sys.setenv(LANG = locale, LC_ALL = locale)
dd_log("locale for this batch: ", locale, " (passed to every step)")
if (nzchar(Sys.getenv("DD_RUN_DIR"))) stop("DD_RUN_DIR is set by this runner; unset it first.", call. = FALSE)
# Execution host: DD_SCRATCH on a network share, the locked R and package versions
# (renv.lock, unless DD_ALLOW_VERSION_MISMATCH=true) and the time-zone self-test (never
# overridable). Checked before anything is written.
host <- dd_check_execution_host()
mism <- host$mism

run_id <- paste0(format(Sys.time(), "%Y%m%d-%H%M%S"), "-", Sys.getpid())
run_dir <- dd_ejoin("runs", run_id)
dir.create(dirname(run_dir), recursive = TRUE, showWarnings = FALSE)
if (!dir.create(run_dir, showWarnings = FALSE)) stop("Run directory exists: ", run_dir, call. = FALSE)
writeLines(c(paste("pid:", Sys.getpid()), paste("started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), paste("steps:", paste(steps, collapse = " "))),
           file.path(run_dir, "RUNNING"))
live <- dd_run_base()                                   # CURRENT run, or event-meta-join/ itself
if (length(want)) {                                     # partial run: start from a verified copy of the live stages
  for (st in dd_run_stages) if (dir.exists(file.path(live, st))) {
    f <- dd_list_files(file.path(live, st)); f <- f[!grepl("\\.(partial|replaced)-", f)]
    for (d in unique(dirname(file.path(run_dir, st, f)))) dir.create(d, recursive = TRUE, showWarnings = FALSE)
    stopifnot(all(file.copy(file.path(live, st, f), file.path(run_dir, st, f))))
    stopifnot(identical(dd_sha256(file.path(live, st, f)), dd_sha256(file.path(run_dir, st, f))))
  }
  dd_log("partial run: copied the live stage folders from ", live, " (SHA-256 verified)")
}
Sys.setenv(DD_RUN_DIR = run_dir)
dd_log("run ", run_id, " writes to ", run_dir)
t_start <- Sys.time()

rscript <- file.path(R.home("bin"), "Rscript")
for (s in steps) {
  t0 <- Sys.time()
  message("\n==== ", s)
  status <- system2(rscript, if (file.exists(s)) s else here::here("code", "data-engineering", s))
  if (status != 0) stop(s, " failed (exit ", status, "); run ", run_id, " stays RUNNING and is not switched to", call. = FALSE)
  message(sprintf("==== %s done in %.1f min", s, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}

# ---- Checks, run record, manifest and switch ---------------------------------
dd_check_no_escapes(c(file.path(run_dir, dd_run_stages), file.path(run_dir, "validation")))
m <- dd_run_manifest(run_dir)
writeLines(paste(m$sha256, m$file, sep = "  "), file.path(run_dir, "sha256sums.txt"))
pk <- c("DBI", "duckdb", "sf", "lutz", "clock", "tzdb", "stringdist", "arrow", "here", "digest", "jsonlite", "countrycode")
pk <- pk[vapply(pk, requireNamespace, logical(1), quietly = TRUE)]
writeLines(c(paste("run:", run_id, "from", format(t_start, "%Y-%m-%d %H:%M:%S"), "to", format(Sys.time(), "%H:%M:%S")),
             paste("steps:", paste(steps, collapse = " ")), paste("started from:", if (length(want)) live else "(empty: full run)"),
             paste("DD_SCRATCH:", Sys.getenv("DD_SCRATCH", "(not set)")), paste("locale:", locale), R.version.string,
             paste("versions:", if (length(mism)) paste("NOT LOCKED:", paste(mism, collapse = "; ")) else "as locked in renv.lock"),
             paste0("time zones: tzdb ", host$tz$tzdb, " (database), clock ", host$tz$clock, "; self-test passed"),
             paste0(pk, " ", vapply(pk, function(p) as.character(packageVersion(p)), character(1))),
             paste("files:", nrow(m))), file.path(run_dir, "run-info.txt"))
unlink(file.path(run_dir, "RUNNING"))
dd_verify_run(run_dir)
if (tolower(Sys.getenv("DD_NO_SWITCH", "false")) == "true") {
  dd_log("DD_NO_SWITCH: CURRENT unchanged; to use this run write ", run_id, " in ", dd_ejoin("CURRENT"))
} else dd_switch_run(run_id)
dd_log("validation tables are in ", file.path(run_dir, "validation"))
