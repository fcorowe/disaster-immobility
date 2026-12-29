# Shared settings for the pipeline that joins IDMC displacement records to Meta's mobility data
# (Stages 0-2). Source after paths.R:
#   source(here::here("code", "R", "paths.R"))
#   source(here::here("code", "R", "pipeline-config.R"))
#
# Every setting is changed here, never inside a script.

suppressPackageStartupMessages({
  library(DBI)
  library(duckdb)
})

# ---- Study window -----------------------------------------------------------
# Event window of the 2023 test extract. Meta's data begin on 2022-12-01.
dd_cfg <- list(
  event_start      = as.Date("2022-12-01"),
  event_end        = as.Date("2023-12-31"),

  # Event-time window in days relative to the (Pacific-aligned) event day.
  pre_days         = 28L,
  post_days        = 42L,

  # Extra days, either side of a window, that a control polygon-day must also be
  # free of events.
  control_margin   = 28L,

  # Controls also exclude every polygon within this distance of any IDMC location
  # (any precision) during that location's window +- margin; 0 switches the rule
  # off. Matches the 100 km footprint used to count earlier and concurrent events.
  control_buffer_km = 100,

  # Distance rings (km) around each event's locations.
  ring_breaks      = c(0, 25, 50, 100, 200),
  # Days before the event day left out of the baseline for forecast hazards
  # (pre-landfall evacuation).
  forecast_hazards = "Storm",
  forecast_exclusion_days = 3L,
  # Main sample: share of baseline days the polygon is reported.
  reporting_threshold = 0.9,
  # Longest run of missing baseline days filled by linear interpolation (only
  # before the event day).
  max_gap_fill_days = 2L,
  # Meta gap days (Meta-wide outages) left out of the reporting-share denominator
  # and kept as missing outcome days. TRUE counts them as non-reporting.
  gap_days_in_reporting = FALSE,

  # Look-back used only for a check of repeat events at polygon level in the test extract.
  # The definition used in the paper follows the export's rec_/conc_ variables: records
  # within 100 km, same vs different hazard, 31-365 days before; concurrent +-30 days.
  repeat_lookback  = 365L,

  # E2: maximum distance (metres) from a point to the nearest Meta polygon.
  e2_max_dist_m    = 5000,

  # List fragments whose parent is not a GADM state are checked against the list's
  # opening fragment instead; farther than this counts as outside.
  fragment_max_km  = 300,

  # GADM release used by Meta (checked on its daily files: 3.6).
  gadm_version     = "3.6",
  gadm_base_url    = "https://geodata.ucdavis.edu/gadm/gadm3.6/Rsf",

  # Reference zone of Meta's `ds` (Meta days run midnight to midnight Pacific).
  meta_tz          = "America/Los_Angeles"
)

# ---- Full IDMC series --------------------------------------------------------
# The IDMC export used in the paper (events.csv.gz, places.csv.gz). It was built in a separate
# project whose code is not included here. Read from
# DD_DATA_ROOT/raw-input-data/covariates/<export folder>.
dd_full <- list(
  export_dir   = "idmc-export",
  event_start  = as.Date("2022-12-01"),
  event_end    = as.Date("2025-12-31"),
  # Main event window ends 30 Nov 2025; December 2025 is a robustness sample.
  main_event_end = as.Date("2025-11-30"),
  # Meta extract for the full series: 1 Dec 2022 - 12 Feb 2026.
  meta_extract = "meta-mdm-extract_2022-12-01_2026-02-12",
  # Main sample: Local records; locations at district level or finer.
  main_precision = c("ADM2", "ADM3", "ADM4", "district_or_admin2", "settlement"),
  # Settlements whose unit is unverified are a sensitivity sample, not main.
  sens_precision = c("settlement_unit_unverified"),
  # Locations whose coordinate is the parent unit's point carry no sub-state location.
  excluded_coord_sources = c("parent_fallback"),
  # Export countries with no Meta data in the full extract.
  meta_not_published = c("AB9", "AFG", "AZE", "CHN", "CUB", "IRN", "IRQ", "MMR", "MNE",
                         "PRK", "RUS", "SDN", "SOM", "SYR", "UKR", "VEN", "XKX", "YEM")
)
dd_idmc_full <- function(...) dd_path("raw-input-data", "covariates", dd_full$export_dir, ...)

# Which event series Stages 1-2 run on: DD_SERIES=full (used in the paper) or test (the 2023
# test extract; the default of the code). The full series keeps its products apart:
# stage1-full/, stage2-full/, stage0/mdm-wide-full/ and checks in .../stage1-full, .../stage2-full.
# DD_WIDE_DIR and DD_PANEL_END override the Meta extract folder and the panel end,
# for technical tests only.
dd_series <- function() {
  s <- tolower(Sys.getenv("DD_SERIES", "test"))
  if (!s %in% c("test", "full")) stop("DD_SERIES must be 'test' or 'full'", call. = FALSE)
  full <- s == "full"
  wide <- Sys.getenv("DD_WIDE_DIR", if (full) "mdm-wide-full" else "mdm-wide")
  end  <- if (full) dd_full$event_end + dd_cfg$post_days + 1L else dd_cfg$panel_end
  if (nzchar(Sys.getenv("DD_PANEL_END"))) end <- as.Date(Sys.getenv("DD_PANEL_END"))
  list(name = s, full = full,
       stage1 = if (full) "stage1-full" else "stage1",
       stage2 = if (full) "stage2-full" else "stage2",
       wide = wide, panel_start = dd_cfg$panel_start, panel_end = end,
       test = nzchar(Sys.getenv("DD_WIDE_DIR")) || nzchar(Sys.getenv("DD_PANEL_END")))
}

# Meta panel needed by the test extract: event window plus the event-time window.
dd_cfg$panel_start <- dd_cfg$event_start
dd_cfg$panel_end   <- dd_cfg$event_end + dd_cfg$post_days + 1L   # +1 for a -1 day offset

# Distance bands: provider label -> short code used in Parquet and the panel.
dd_bands <- c("0" = "b0", "(0, 10)" = "b0_10", "[10, 100)" = "b10_100", "100+" = "b100p")

# ---- Paths for pipeline products (outside Git, under DD_DATA_ROOT) ----------
dd_intermediate <- function(...) dd_path("intermediate-data", ...)
dd_gadm_cache   <- function(...) dd_path("external", "gadm36", ...)
# Run directories. Stage 1-2 outputs of the full series live in a run directory,
# intermediate-data/event-meta-join/runs/<run id>/{stage1-full,stage2-full}. The live run is
# named in event-meta-join/CURRENT; a run being built is named by DD_RUN_DIR (set by
# run-full-series.R for its child scripts). Without either, the folders
# event-meta-join/{stage1-full,stage2-full} are used.
dd_run_stages <- c("stage1-full", "stage2-full")
dd_ejoin <- function(...) dd_intermediate("event-meta-join", ...)
dd_current_run <- function() {
  f <- dd_ejoin("CURRENT")
  if (!file.exists(f)) return(NA_character_)
  id <- trimws(readLines(f, n = 1, warn = FALSE))
  if (!nzchar(id) || !dir.exists(dd_ejoin("runs", id))) stop("CURRENT names a missing run: ", id, call. = FALSE)
  id
}
dd_run_base <- function() {
  rd <- Sys.getenv("DD_RUN_DIR", "")
  if (nzchar(rd)) return(rd)
  id <- dd_current_run()
  if (is.na(id)) dd_ejoin() else dd_ejoin("runs", id)
}
dd_stage_dir    <- function(stage, ...) {
  base <- if (stage %in% dd_run_stages) dd_run_base() else dd_ejoin()
  p <- file.path(base, stage, ...)
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  p
}

# Check tables go to output/validation/ (git-ignored here).
# Under a technical test (DD_TEST_OUTPUT=true) they go to the test data root instead.
# A run being built (DD_RUN_DIR) keeps its validation tables inside its own run
# directory, <run>/validation/<stage>, so concurrent or failed runs never touch the others.
dd_check_dir <- function(stage) {
  p <- if (nzchar(Sys.getenv("DD_RUN_DIR"))) {
    file.path(Sys.getenv("DD_RUN_DIR"), "validation", stage)
  } else if (tolower(Sys.getenv("DD_TEST_OUTPUT", "false")) == "true") {
    file.path(dd_data_root(), "test-checks", stage)
  } else here::here("output", "validation", "event-meta-join", stage)
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
  p
}

# ---- DuckDB connection ------------------------------------------------------
dd_duckdb <- function(dbdir = ":memory:", memory_limit = Sys.getenv("DD_DUCKDB_MEMORY", "8GB")) {
  con <- suppressMessages(dbConnect(duckdb(), dbdir = dbdir))
  invisible(dbExecute(con, sprintf("SET threads = %d", max(1L, parallel::detectCores() - 1L))))
  invisible(dbExecute(con, sprintf("SET memory_limit = '%s'", memory_limit)))
  tmp <- file.path(tempdir(), "duckdb-tmp")
  dir.create(tmp, showWarnings = FALSE)
  invisible(dbExecute(con, sprintf("SET temp_directory = '%s'", tmp)))
  invisible(dbExecute(con, "SET preserve_insertion_order = false"))
  con
}

dd_sql_path <- function(x) gsub("'", "''", normalizePath(x, mustWork = FALSE))

# ---- Reproducibility helpers ------------------------------------------
# (a) UTF-8. Tables written without a UTF-8 locale carry escapes such as "Ogoou<U+00E9>".
#     The locale is set and logged once, at the start of a batch (run-full-series.R calls
#     dd_set_utf8() and passes LANG/LC_ALL to every step); sourcing this file changes nothing.
#     Every batch ends with dd_check_no_escapes() on what it wrote.
dd_set_utf8 <- function() {
  if (isTRUE(l10n_info()$`UTF-8`)) return(Sys.getlocale("LC_CTYPE"))
  for (loc in c("C.UTF-8", "en_US.UTF-8", "en_GB.UTF-8", ".UTF-8")) {
    ok <- suppressWarnings(Sys.setlocale("LC_ALL", loc))
    if (nzchar(ok) && isTRUE(l10n_info()$`UTF-8`)) return(Sys.getlocale("LC_CTYPE"))
  }
  stop("No UTF-8 locale available. Set LANG/LC_ALL to a UTF-8 locale ",
       "(e.g. C.UTF-8 or en_GB.UTF-8) and rerun.", call. = FALSE)
}

# Fails if any written text table under `dirs` contains a "<U+XXXX>" escape.
dd_check_no_escapes <- function(dirs, pattern = "\\.(csv|txt|md|json)$") {
  files <- unlist(lapply(dirs[dir.exists(dirs)], list.files, pattern = pattern, recursive = TRUE, full.names = TRUE))
  bad <- files[vapply(files, function(f) any(grepl("<U\\+[0-9A-Fa-f]{4,6}>", readLines(f, warn = FALSE, encoding = "UTF-8"))), logical(1))]
  if (length(bad)) stop("Escaped characters (<U+...>) in ", length(bad), " written table(s):\n  ",
                        paste(bad, collapse = "\n  "), call. = FALSE)
  dd_log("escape check passed: ", length(files), " text tables")
  invisible(TRUE)
}

# (b) Safe publishing of written outputs. A script writes an output to the path
#     given by dd_parquet_target(dest): a local scratch path when DD_SCRATCH is set (DuckDB
#     cannot hold file locks on a network share), otherwise dest.partial-<pid> beside it
#     (x.partial-<pid>.gpkg for a GeoPackage).
#     dd_parquet_publish(dest) then
#       1. copies the scratch output (if any) to dest.partial-<pid> and checks every file's
#          SHA-256 against the source;
#       2. moves an existing live dest aside to dest.replaced-<time>-<pid> (never deletes it;
#          inside a run directory that is still being built, the old copy is that run's own
#          and is removed only after the new one is verified);
#       3. renames the verified partial copy to dest and records it in the publish manifest.
#     An interrupted write leaves only a .partial-<pid> file or folder; the live output is
#     untouched until the verified rename.
dd_sha256 <- function(f) vapply(f, function(x) digest::digest(file = x, algo = "sha256"), character(1), USE.NAMES = FALSE)

# ---- Time zones ----------------------------------------------------------------------
# Every time-zone offset and every UTC-to-Pacific date goes through clock and tzdb, which carry
# their own time-zone database (tzdb_version(), recorded in run-info.txt) and conversion code.
# Base R's conversions (format(x, tz =), as.POSIXct(x, tz =), as.Date(x, tz =)) are not used for
# these: some builds of R apply each zone's current rule to past dates (America/Vancouver UTC-7,
# Asia/Qostanay UTC+5, America/Asuncion UTC-3), whatever the system tzdata.
# dd_tz_selftest() guards the runner.
dd_tz_version <- function() tzdb::tzdb_version()
.dd_utc_offset <- function(st, zone)               # hours `zone` is ahead of UTC at sys_time st
  as.numeric(clock::as_naive_time(clock::as_zoned_time(st, zone)) - clock::as_naive_time(st)) / 3600
# Offset of each location's zone from UTC at a given date's noon: local noon (s0-04, s1-10) or noon
# UTC (s2t-01), vectorised over zones.
dd_utc_offset_hours <- function(date, zone, at = c("local_noon", "utc_noon")) {
  at <- match.arg(at); date <- as.Date(date); out <- rep(NA_real_, length(date))
  ok <- which(!is.na(date) & !is.na(zone))
  for (z in unique(zone[ok])) {
    i <- ok[zone[ok] == z]
    noon <- clock::add_hours(clock::as_naive_time(clock::as_year_month_day(date[i])), 12)
    st <- if (at == "local_noon") clock::as_sys_time(clock::as_zoned_time(noon, z, nonexistent = "roll-forward", ambiguous = "earliest"))
          else clock::as_sys_time(noon)
    out[i] <- .dd_utc_offset(st, z)
  }
  out
}
# Hours a location's local time is ahead of Meta's Pacific day (dd_cfg$meta_tz), at the same instant.
dd_hours_ahead_of_pacific <- function(date, zone, at = c("local_noon", "utc_noon")) {
  at <- match.arg(at); date <- as.Date(date); out <- rep(NA_real_, length(date))
  ok <- which(!is.na(date) & !is.na(zone))
  for (z in unique(zone[ok])) {
    i <- ok[zone[ok] == z]
    noon <- clock::add_hours(clock::as_naive_time(clock::as_year_month_day(date[i])), 12)
    st <- if (at == "local_noon") clock::as_sys_time(clock::as_zoned_time(noon, z, nonexistent = "roll-forward", ambiguous = "earliest"))
          else clock::as_sys_time(noon)
    out[i] <- .dd_utc_offset(st, z) - .dd_utc_offset(st, dd_cfg$meta_tz)
  }
  out
}
# UTC instants ("YYYY-MM-DD HH:MM:SS", optionally "+00:00") to the Pacific calendar day.
dd_pacific_date <- function(x) {
  out <- rep(as.Date(NA), length(x)); ok <- !is.na(x)
  st <- if (inherits(x, "POSIXct")) clock::as_sys_time(x[ok]) else {        # a POSIXct is an instant whatever its tz attribute
    x <- sub("\\+00:00$", "", as.character(x)); ok <- ok & nzchar(x)
    p <- clock::naive_time_parse(x[ok], format = "%Y-%m-%d %H:%M:%S", precision = "second")
    if (anyNA(p)) stop("dd_pacific_date: not 'YYYY-MM-DD HH:MM:SS[+00:00]': ", paste(head(x[ok][is.na(p)], 3), collapse = ", "), call. = FALSE)
    clock::as_sys_time(p) }
  out[ok] <- as.Date(clock::as_naive_time(clock::as_zoned_time(st, dd_cfg$meta_tz)))
  out
}
# Known offsets, checked before any run: three zones that some R builds get wrong, Los
# Angeles in winter and summer, and zones without daylight saving. Returns the table; ok = all.
dd_tz_selftest <- function() {
  k <- data.frame(zone = c("America/Vancouver", "America/Vancouver", "Asia/Qostanay", "America/Asuncion", "America/Los_Angeles", "America/Los_Angeles",
                           "America/Los_Angeles", "Asia/Kolkata", "Asia/Kathmandu", "Africa/Nairobi", "Asia/Manila", "UTC"),
                  date = as.Date(c("2023-01-17", "2024-01-30", "2023-04-03", "2024-09-11", "2023-01-17", "2023-04-03",
                                   "2024-04-15", "2024-06-01", "2023-01-17", "2025-03-01", "2024-08-01", "2024-01-01")),
                  expected = c(-8, -8, 6, -4, -8, -7, -7, 5.5, 5.75, 3, 8, 0))
  k$got <- dd_utc_offset_hours(k$date, k$zone)
  p <- data.frame(utc = c("2024-01-15 07:59:59", "2024-01-15 08:00:00", "2024-07-15 06:59:59", "2024-07-15 07:00:00"),
                  expected = as.Date(c("2024-01-14", "2024-01-15", "2024-07-14", "2024-07-15")))
  p$got <- dd_pacific_date(p$utc)
  ok <- c(abs(k$got - k$expected) < 1e-9, p$got == p$expected)
  list(ok = all(ok), offsets = k, pacific_dates = p, tzdb = dd_tz_version(), clock = as.character(utils::packageVersion("clock")))
}

# Network shares. On an SMB share DuckDB cannot hold its file locks, and a
# rename can fail where a local rename does not (a handle still open, or the server's
# delayed close). dd_fs_type() reads the filesystem type of a path from `mount` (macOS and
# Linux); dd_on_network_share() is TRUE for SMB, CIFS, NFS, AFP, WebDAV and SSHFS mounts.
# DD_NETWORK_SHARE=true/false overrides the detection (tests, or a mount `mount` cannot see).
dd_network_fs <- c("smbfs", "cifs", "smb2", "smb3", "nfs", "nfs4", "afpfs", "webdav", "fuse.sshfs", "fuse.rclone")
dd_fs_type <- function(path, mounts = NULL) {
  p <- normalizePath(path, mustWork = FALSE)
  m <- if (!is.null(mounts)) mounts else tryCatch(suppressWarnings(system2("mount", stdout = TRUE, stderr = FALSE)), error = function(e) character())
  m <- m[grepl(" on ", m)]
  if (!length(m)) return(NA_character_)
  linux <- grepl(" type ", m)                    # "<src> on <mnt> type <fs> (...)"; macOS: "<src> on <mnt> (<fs>, ...)"
  mnt <- ifelse(linux, sub("^.* on (.*) type .*$", "\\1", m), sub("^.* on (.*) \\(.*$", "\\1", m))
  fs  <- ifelse(linux, sub("^.* type ([^ ]+).*$", "\\1", m), sub("^.* \\(([^,)]+).*$", "\\1", m))
  hit <- which(p == mnt | startsWith(p, paste0(sub("/$", "", mnt), "/")))
  if (!length(hit)) return(NA_character_)
  fs[hit[which.max(nchar(mnt[hit]))]]
}
dd_on_network_share <- function(path = dd_data_root()) {
  o <- tolower(Sys.getenv("DD_NETWORK_SHARE", ""))
  if (o %in% c("true", "false")) return(o == "true")
  isTRUE(dd_fs_type(path) %in% dd_network_fs)
}
# Rename with the operating system's reason. file.rename() only returns FALSE and puts
# the reason in a warning; dd_rename() retries (DD_RENAME_TRIES, default 4; waits of
# DD_RENAME_WAIT x attempt seconds, default 2) and returns TRUE, or FALSE with attributes
# `reason` (the OS message of the last attempt), `fs` (filesystem type) and `holders` (processes
# that have the file open, from lsof when it is available).
dd_rename <- function(from, to) {
  tries <- as.integer(Sys.getenv("DD_RENAME_TRIES", "4")); wait <- as.numeric(Sys.getenv("DD_RENAME_WAIT", "2"))
  last <- "file.rename returned FALSE without a reason"
  for (i in seq_len(tries)) {
    msg <- NULL
    ok <- withCallingHandlers(file.rename(from, to), warning = function(w) { msg <<- conditionMessage(w); invokeRestart("muffleWarning") })
    if (isTRUE(ok)) { if (i > 1) dd_log("rename succeeded at attempt ", i, ": ", basename(to)); return(TRUE) }
    if (!is.null(msg)) last <- msg
    if (i < tries) Sys.sleep(wait * i)
  }
  holders <- if (nzchar(Sys.which("lsof")) && file.exists(from))
    tryCatch(paste(suppressWarnings(system2("lsof", c("-t", "--", shQuote(from)), stdout = TRUE, stderr = FALSE)), collapse = " "), error = function(e) "") else ""
  structure(FALSE, reason = last, fs = dd_fs_type(dirname(to)), holders = holders, tries = tries)
}
dd_rename_error <- function(r, what) paste0(what, ": ", attr(r, "reason"), " [filesystem ", attr(r, "fs"), "; ", attr(r, "tries"), " attempts",
  if (nzchar(attr(r, "holders"))) paste0("; open by pid ", attr(r, "holders")) else "", "]")
# The partial copy beside dest: dest.partial-<pid>, or x.partial-<pid>.gpkg for a GeoPackage so
# GDAL sees the extension it expects.
dd_partial_path <- function(dest) {
  if (grepl("\\.gpkg$", dest, ignore.case = TRUE)) sub("(\\.gpkg)$", paste0(".partial-", Sys.getpid(), "\\1"), dest, ignore.case = TRUE)
  else paste0(dest, ".partial-", Sys.getpid())
}
dd_parquet_target_path <- function(dest) {
  scratch <- Sys.getenv("DD_SCRATCH", "")
  if (!nzchar(scratch)) return(dd_partial_path(dest))
  root <- normalizePath(dd_data_root(), mustWork = FALSE); d <- normalizePath(dest, mustWork = FALSE)
  rel <- if (startsWith(d, root)) substring(d, nchar(root) + 2) else basename(d)
  file.path(scratch, "parquet", Sys.getpid(), rel)
}
dd_parquet_target <- function(dest) {
  tgt <- dd_parquet_target_path(dest)
  unlink(tgt, recursive = TRUE)                      # a partial or scratch copy of this process only
  dir.create(dirname(tgt), recursive = TRUE, showWarnings = FALSE)
  tgt
}
dd_list_files <- function(p) if (dir.exists(p)) sort(list.files(p, recursive = TRUE)) else ""
dd_in_building_run <- function(dest) {
  rd <- Sys.getenv("DD_RUN_DIR", "")
  nzchar(rd) && startsWith(normalizePath(dest, mustWork = FALSE), normalizePath(rd, mustWork = FALSE))
}
dd_parquet_publish <- function(dest) {
  tgt <- dd_parquet_target_path(dest)
  if (!file.exists(tgt)) stop("Nothing written at ", tgt, " for ", dest, call. = FALSE)
  part <- dd_partial_path(dest)
  rel <- dd_list_files(tgt)
  src_f <- if (dir.exists(tgt)) file.path(tgt, rel) else tgt
  h_src <- dd_sha256(src_f)
  if (!identical(tgt, part)) {                       # scratch -> partial copy beside dest
    unlink(part, recursive = TRUE)
    dst_f <- if (dir.exists(tgt)) file.path(part, rel) else part
    for (d in unique(dirname(dst_f))) dir.create(d, recursive = TRUE, showWarnings = FALSE)
    if (!all(file.copy(src_f, dst_f, overwrite = TRUE))) stop("Copy failed for ", dest, call. = FALSE)
    if (!identical(dd_sha256(dst_f), h_src)) { unlink(part, recursive = TRUE); stop("SHA-256 mismatch copying ", dest, call. = FALSE) }
  }
  old <- NULL
  if (file.exists(dest)) {
    old <- paste0(dest, ".replaced-", format(Sys.time(), "%Y%m%d-%H%M%S"), "-", Sys.getpid())
    r <- dd_rename(dest, old)
    if (!isTRUE(r)) stop(dd_rename_error(r, paste0("Could not move the existing ", dest, " aside; nothing changed")), call. = FALSE)
  }
  r <- dd_rename(part, dest)
  if (!isTRUE(r)) {
    back <- if (!is.null(old)) isTRUE(dd_rename(old, dest)) else TRUE
    stop(dd_rename_error(r, paste0("Could not move the verified copy ", basename(part), " into place for ", dest)),
         if (back) "; the previous version is live" else paste0("; the previous version is at ", old), call. = FALSE)
  }
  fin <- if (dir.exists(dest)) file.path(dest, rel) else dest
  if (!identical(dd_sha256(fin), h_src)) stop("SHA-256 mismatch after publishing ", dest, call. = FALSE)
  if (!is.null(old) && dd_in_building_run(dest)) unlink(old, recursive = TRUE)
  if (!identical(tgt, part)) unlink(tgt, recursive = TRUE)
  man <- file.path(if (nzchar(Sys.getenv("DD_RUN_DIR"))) Sys.getenv("DD_RUN_DIR") else dd_intermediate(), "publish-manifest.csv")
  write.table(data.frame(time = format(Sys.time(), "%Y-%m-%d %H:%M:%S"), pid = Sys.getpid(), file = fin, sha256 = h_src,
                         bytes = file.size(fin), replaced = if (is.null(old)) "" else old),
              man, sep = ",", row.names = FALSE, col.names = !file.exists(man), append = file.exists(man))
  dd_log("published ", length(fin), " file(s) to ", dest, " (SHA-256 verified", if (!is.null(old)) "; previous version kept aside" else "", ")")
  invisible(dest)
}

# Attribute index on a GeoPackage layer. s2-00 reads the target layer one country at a
# time (WHERE country = ...) and first scans (country, in_meta); without an index SQLite reads
# the whole layer, geometries included, for every query, which is very slow on a network share.
# GDAL opens GeoPackages read-only from sf, so the index is created through RSQLite on the file
# before it is published.
dd_gpkg_index <- function(gpkg, cols, layer = NULL) {
  con <- DBI::dbConnect(RSQLite::SQLite(), gpkg); on.exit(DBI::dbDisconnect(con))
  if (is.null(layer)) layer <- DBI::dbGetQuery(con, "SELECT table_name FROM gpkg_contents WHERE data_type = 'features'")$table_name[1]
  idx <- paste0("idx_", gsub("[^A-Za-z0-9]", "_", layer), "_", paste(cols, collapse = "_"))
  DBI::dbExecute(con, sprintf('CREATE INDEX IF NOT EXISTS "%s" ON "%s" (%s)', idx, layer, paste0('"', cols, '"', collapse = ", ")))
  DBI::dbExecute(con, sprintf('ANALYZE "%s"', layer))
  invisible(idx)
}
dd_gpkg_has_index <- function(gpkg, cols) {
  con <- DBI::dbConnect(RSQLite::SQLite(), gpkg, flags = RSQLite::SQLITE_RO); on.exit(DBI::dbDisconnect(con))
  any(grepl(paste(cols, collapse = "_"), DBI::dbGetQuery(con, "SELECT name FROM sqlite_master WHERE type = 'index'")$name, fixed = TRUE))
}

# Execution host. The pipeline runs only under the locked R and package versions
# (renv.lock), unless DD_ALLOW_VERSION_MISMATCH=true, which the run record then states.
dd_version_mismatches <- function() {
  lock <- jsonlite::read_json(here::here("renv.lock"))
  want <- vapply(lock$Packages, `[[`, character(1), "Version")
  got <- vapply(names(want), function(p) tryCatch(as.character(packageVersion(p)), error = function(e) NA_character_), character(1))
  bad <- names(want)[is.na(got) | !mapply(function(a, b) !is.na(a) && package_version(a) == package_version(b), got, want)]
  c(if (as.character(getRversion()) != lock$R$Version) sprintf("R %s (locked %s)", getRversion(), lock$R$Version),
    if (length(bad)) sprintf("%s %s (locked %s)", bad, ifelse(is.na(got[bad]), "missing", got[bad]), want[bad]))
}

# Whole-month event dates. Tested on the record's original start and end dates (IDMC export),
# before Pacific-date conversion, for every hazard and country.
#   whole-month (main rule): start on the first day of a month, non-missing end on the last day of that
#      or a later month -> not eligible as a treated stack in Tier 1 or Tier 2b; kept as exposure.
#   long span (sensitivity): span of 28 days or more, inclusive, any start day.
# dd_record_dates(): s2b_event_ID, start_date, end_date (Date) from the export's events.csv.gz.
dd_record_dates <- function() {
  con <- dd_duckdb(); on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  ev <- DBI::dbGetQuery(con, sprintf("SELECT s2b_event_ID, TRY_CAST(start_date AS DATE) AS start_date, TRY_CAST(end_date AS DATE) AS end_date
                                      FROM read_csv('%s', all_varchar = true)", dd_sql_path(dd_idmc_full("events.csv.gz"))))
  ev[!duplicated(ev$s2b_event_ID), ]
}
dd_last_of_month <- function(d) { n <- as.POSIXlt(d); n$mon <- n$mon + 1L; n$mday <- 1L; as.Date(n) - 1L }
dd_whole_month <- function(start, end) {
  ok <- !is.na(start) & !is.na(end) & end >= start
  ok & as.integer(format(start, "%d")) == 1L & !is.na(end) & end == dd_last_of_month(end)
}
dd_long_span <- function(start, end, days = 28L) !is.na(start) & !is.na(end) & as.integer(end - start) + 1L >= days

# Both endpoints of a record on the Pacific calendar. Each endpoint is shifted by the offset at its
# own date: -1 day where the location is more than 12 hours ahead of Meta's Pacific day, else 0.
# Export locations use local noon (as s1-10 for the start); Tier 2b provinces use noon UTC (as
# s2t-01 for the start). A location whose offset crosses 12 hours between start and end therefore
# gets different shifts at the two ends.
dd_pacific_shift <- function(date, zone, at = c("local_noon", "utc_noon")) {
  h <- dd_hours_ahead_of_pacific(date, rep_len(zone, length(date)), match.arg(at)); ifelse(!is.na(h) & h > 12, -1L, 0L)
}
# Export locations with their start and end days: day = the Pacific day of the start for
# locations in the bridge's main sample (bridge e0), the recorded start date otherwise (as s2-01);
# end_day = the record's original end date, shifted by the offset at that date for the same
# bridge locations (bridge tz, local noon), unshifted otherwise. end_day is NA when the record has
# no usable end date (missing, or before the start). wm: the record is whole-month;
# span: its original span in days.
dd_place_days <- function(allp, br, dts) {
  allp$day <- as.Date(allp$date); ix <- match(allp$place_id, br$place_id)
  e0m <- as.Date(br$date[ix]) + br$pacific_shift[ix]
  um <- !is.na(ix) & br$in_main[ix] %in% TRUE & !is.na(e0m); allp$day[um] <- e0m[um]
  m <- match(allp$s2b_event_ID, dts$s2b_event_ID); st <- dts$start_date[m]; en <- dts$end_date[m]
  en[!is.na(en) & !is.na(st) & en < st] <- NA
  allp$end_day <- en
  sh <- dd_pacific_shift(en[um], br$tz[ix[um]], "local_noon"); allp$end_day[um] <- en[um] + sh
  allp$wm <- dd_whole_month(st, en); allp$span <- ifelse(is.na(en) | is.na(st), 0L, as.integer(en - st))
  allp
}

# Placebo inputs in a fixed order. Placebo draws pick controls by position,
# so the controls (and treated rows) are sorted on reading by stack and gadm_id, in C-locale
# (radix) order, whatever order the file was written in. dd_read_controls() reads a controls.parquet
# (stack key stack_id if present, else event_ID); dd_sort_keyed() sorts any data frame on its keys.
dd_sort_keyed <- function(d, keys) {
  if (!nrow(d)) return(d)
  o <- do.call(order, c(unname(lapply(keys, function(k) as.character(d[[k]]))), list(method = "radix")))
  d <- d[o, , drop = FALSE]; rownames(d) <- NULL; d
}
dd_read_controls <- function(path) {
  d <- as.data.frame(arrow::read_parquet(path))
  dd_sort_keyed(d, c(if ("stack_id" %in% names(d)) "stack_id" else "event_ID", "gadm_id"))
}

# All execution-host checks, for the runner. Stops, before anything
# is written, if the data root is on a network share without a local DD_SCRATCH, if the R or
# package versions are not the locked ones (unless DD_ALLOW_VERSION_MISMATCH=true), or if the
# time-zone self-test fails (no override). Returns list(mism = version differences, tz = self-test).
dd_check_execution_host <- function(versions = TRUE) {
  if (dd_on_network_share(dd_data_root())) {
    if (!nzchar(Sys.getenv("DD_SCRATCH")))
      stop("DD_DATA_ROOT (", dd_data_root(), ") is on a network share (", dd_fs_type(dd_data_root()), "). Set DD_SCRATCH to a local folder ",
           "(e.g. DD_SCRATCH=$HOME/dd-scratch): DuckDB cannot hold its file locks on the share. Nothing was written.", call. = FALSE)
    if (dd_on_network_share(Sys.getenv("DD_SCRATCH")) && !identical(tolower(Sys.getenv("DD_NETWORK_SHARE")), "true"))
      stop("DD_SCRATCH (", Sys.getenv("DD_SCRATCH"), ") is itself on a network share; use a local folder.", call. = FALSE)
    dd_log("data root on a network share (", dd_fs_type(dd_data_root()), "); DuckDB writes in DD_SCRATCH=", Sys.getenv("DD_SCRATCH"))
  }
  mism <- if (versions) dd_version_mismatches() else character()
  if (length(mism)) {
    if (tolower(Sys.getenv("DD_ALLOW_VERSION_MISMATCH", "false")) != "true")
      stop("Not the locked versions (renv.lock): ", paste(mism, collapse = "; "),
           ". Use the R 4.5.3 environment of renv.lock (README.md) or set DD_ALLOW_VERSION_MISMATCH=true for a test run.", call. = FALSE)
    dd_log("DD_ALLOW_VERSION_MISMATCH: running with ", length(mism), " version difference(s); recorded in run-info.txt")
  }
  tz <- dd_tz_selftest()
  if (!tz$ok) {
    k <- tz$offsets[abs(tz$offsets$got - tz$offsets$expected) > 1e-9 | is.na(tz$offsets$got), ]
    p <- tz$pacific_dates[is.na(tz$pacific_dates$got) | tz$pacific_dates$got != tz$pacific_dates$expected, ]
    stop("Time-zone self-test failed (tzdb ", tz$tzdb, ", clock ", tz$clock, "); nothing was written:\n  ",
         paste(c(sprintf("%s on %s: UTC%+g, expected UTC%+g", k$zone, k$date, k$got, k$expected),
                 sprintf("UTC %s -> Pacific %s, expected %s", p$utc, p$got, p$expected)), collapse = "\n  "), call. = FALSE)
  }
  dd_log("time-zone self-test passed: ", nrow(tz$offsets), " offsets and ", nrow(tz$pacific_dates), " Pacific dates (tzdb ", tz$tzdb, ", clock ", tz$clock, ")")
  list(mism = mism, tz = tz)
}

# (c) Runs: manifest, verification and a recoverable switch.
dd_run_manifest <- function(run_dir) {
  files <- sort(list.files(run_dir, recursive = TRUE))
  files <- files[grepl("^(stage[12]-full|validation)/", files) & !grepl("\\.(partial|replaced)-", files)]
  m <- data.frame(sha256 = dd_sha256(file.path(run_dir, files)), bytes = file.size(file.path(run_dir, files)), file = files)
  write.csv(m, file.path(run_dir, "MANIFEST.csv"), row.names = FALSE)
  invisible(m)
}
# Re-reads every file of a run against its manifest.
dd_verify_run <- function(run_dir) {
  mf <- file.path(run_dir, "MANIFEST.csv")
  if (!file.exists(mf)) stop("No MANIFEST.csv in ", run_dir, ": the run did not finish", call. = FALSE)
  m <- read.csv(mf, colClasses = "character")
  now <- sort(list.files(run_dir, recursive = TRUE)); now <- now[grepl("^(stage[12]-full|validation)/", now) & !grepl("\\.(partial|replaced)-", now)]
  extra <- setdiff(now, m$file); miss <- setdiff(m$file, now)
  bad <- m$file[m$file %in% now][dd_sha256(file.path(run_dir, m$file[m$file %in% now])) != m$sha256[m$file %in% now]]
  if (length(miss) || length(bad))
    stop(sprintf("Run %s fails its manifest: %d changed, %d missing file(s)", basename(run_dir), length(bad), length(miss)), call. = FALSE)
  # Files added later by analysis scripts (e.g. stage2-full/sample-check-tier2/) are reported, not refused.
  dd_log("run ", basename(run_dir), ": ", nrow(m), " files match MANIFEST.csv",
         if (length(extra)) sprintf("; %d later file(s) not in it", length(extra)) else "")
  invisible(TRUE)
}
# Points CURRENT at a verified run. Atomic (temporary file renamed over CURRENT) and serialised
# by a lock folder; the previous run stays on disk, so a switch is undone with
# dd_switch_run(<previous id>).
dd_with_switch_lock <- function(fn, wait = 60) {
  lock <- dd_ejoin(".switch-lock"); t0 <- Sys.time()
  dir.create(dirname(lock), recursive = TRUE, showWarnings = FALSE)
  while (!dir.create(lock, showWarnings = FALSE)) {
    if (difftime(Sys.time(), t0, units = "secs") > wait) {
      who <- file.path(lock, "owner.txt"); who <- if (file.exists(who)) paste(readLines(who), collapse = "; ") else "unknown"
      stop("Another switch holds ", lock, " (", who, "). If that process is no longer running, check CURRENT and ",
           "runs/switch-history.csv, then remove the lock folder by hand.", call. = FALSE)
    }
    Sys.sleep(0.5)
  }
  writeLines(c(paste("pid:", Sys.getpid()), paste("since:", format(Sys.time()))), file.path(lock, "owner.txt"))
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  fn()
}
dd_log_switch <- function(prev, to) {
  h <- dd_ejoin("runs", "switch-history.csv"); dir.create(dirname(h), recursive = TRUE, showWarnings = FALSE)
  write.table(data.frame(time = format(Sys.time(), "%Y-%m-%d %H:%M:%S"), from = ifelse(is.na(prev), "(no run)", prev), to = to,
                         pid = Sys.getpid()),
              h, sep = ",", row.names = FALSE, col.names = !file.exists(h), append = file.exists(h))
  dd_log("CURRENT: ", ifelse(is.na(prev), "(no run)", prev), " -> ", to)
}
dd_switch_run <- function(run_id, wait = 60) {
  run_dir <- dd_ejoin("runs", run_id)
  if (!dir.exists(run_dir)) stop("No run ", run_id, call. = FALSE)
  if (file.exists(file.path(run_dir, "RUNNING"))) stop("Run ", run_id, " is still marked RUNNING", call. = FALSE)
  dd_verify_run(run_dir)
  dd_with_switch_lock(function() {
    prev <- dd_current_run()
    tmp <- dd_ejoin(paste0("CURRENT.tmp-", Sys.getpid()))
    writeLines(run_id, tmp)
    if (!file.rename(tmp, dd_ejoin("CURRENT"))) { unlink(tmp); stop("Could not update CURRENT; it still names ", prev, call. = FALSE) }
    dd_log_switch(prev, run_id)
    invisible(prev)
  }, wait)
}

dd_log <- function(...) message(format(Sys.time(), "%H:%M:%S"), "  ", ...)

# ---- Country codes ----------------------------------------------------------
# IDMC country names -> ISO3 as used by GADM 3.6 / Meta. Names countrycode does
# not resolve are mapped explicitly; any remaining NA stops the pipeline.
dd_iso3 <- function(x) {
  custom <- c("Kosovo" = "XKO", "Türkiye" = "TUR", "Turkiye" = "TUR", "Micronesia" = "FSM")
  out <- suppressWarnings(countrycode::countrycode(x, "country.name", "iso3c", custom_match = custom))
  if (anyNA(out)) stop("Unmapped country names: ", paste(unique(x[is.na(out)]), collapse = ", "), call. = FALSE)
  out
}
