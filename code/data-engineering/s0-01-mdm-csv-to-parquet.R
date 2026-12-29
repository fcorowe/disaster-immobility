# Stage 0 · Meta Movement Distribution CSV -> Parquet.
#
# One typed Parquet file per raw daily CSV, Hive-partitioned by year and month:
#   intermediate-data/meta-mdm-parquet/year=2023/month=01/mdm_2023-01-05.parquet
# The raw CSVs are only read. The build is resumable: a manifest records every
# converted file with its size, modification time and row counts, and a file is
# rebuilt only if it is new or has changed. Each file is checked
# (rows CSV = rows Parquet; all `ds` equal the date in the file name).
#
# Run from the repository root:
#   Rscript code/data-engineering/s0-01-mdm-csv-to-parquet.R
# Full archive (1,421 files, 17.8 GB): one pass reads each CSV once; memory use is
# bounded by one daily file (~13 MB), so it runs on a laptop.

source(here::here("code", "R", "paths.R"))
source(here::here("code", "R", "pipeline-config.R"))

raw_files <- sort(Sys.glob(dd_raw_mdm("*.csv")))
if (!length(raw_files)) stop("No raw CSVs at ", dd_raw_mdm(), call. = FALSE)
pq_root <- dd_parquet_mdm()
dir.create(pq_root, recursive = TRUE, showWarnings = FALSE)
manifest_path <- file.path(pq_root, "_manifest.csv")

file_date <- as.Date(sub(".*_(\\d{4}-\\d{2}-\\d{2})\\.csv$", "\\1", basename(raw_files)))
if (anyNA(file_date)) stop("Unexpected raw file names: ",
                           paste(head(basename(raw_files)[is.na(file_date)]), collapse = ", "))

info <- file.info(raw_files)
todo <- data.frame(raw_file = basename(raw_files), file_date = file_date,
                   bytes = info$size, mtime = format(info$mtime, "%Y-%m-%d %H:%M:%S"))

manifest <- if (file.exists(manifest_path)) {
  read.csv(manifest_path, colClasses = "character")
} else NULL
if (!is.null(manifest)) {
  key_old <- paste(manifest$raw_file, manifest$bytes, manifest$mtime)
  key_new <- paste(todo$raw_file, todo$bytes, todo$mtime)
  done_ok <- key_new %in% key_old[manifest$check_ok == "TRUE"]
  todo <- todo[!done_ok, ]
}
dd_log(length(raw_files), " raw CSVs; ", nrow(todo), " to convert")

band_case <- paste0("CASE home_to_ping_distance_category ",
                    paste(sprintf("WHEN '%s' THEN '%s'", names(dd_bands), dd_bands), collapse = " "),
                    " ELSE NULL END")

con <- dd_duckdb()
on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)

rows <- vector("list", nrow(todo))
t_start <- Sys.time()
for (i in seq_len(nrow(todo))) {
  f   <- dd_raw_mdm(todo$raw_file[i])
  d   <- todo$file_date[i]
  out_dir <- file.path(pq_root, sprintf("year=%s", format(d, "%Y")), sprintf("month=%s", format(d, "%m")))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out <- file.path(out_dir, sprintf("mdm_%s.parquet", d))

  invisible(dbExecute(con, sprintf("
    CREATE OR REPLACE TEMP TABLE raw AS
    SELECT * FROM read_csv('%s', header = true, all_varchar = true)", dd_sql_path(f))))
  invisible(dbExecute(con, sprintf("
    COPY (
      SELECT
        TRY_CAST(ds AS DATE)                                 AS ds,
        gadm_id,
        gadm_name,
        country,
        TRY_CAST(polygon_level AS TINYINT)                   AS polygon_level,
        %s                                                   AS band,
        TRY_CAST(distance_category_ping_fraction AS DOUBLE)  AS frac
      FROM raw
      ORDER BY country, gadm_id, band
    ) TO '%s' (FORMAT parquet, COMPRESSION zstd)", band_case, dd_sql_path(dd_parquet_target(out)))))
  dd_parquet_publish(out)   # written in DD_SCRATCH when set, then copied with SHA-256

  chk <- dbGetQuery(con, sprintf("
    SELECT
      (SELECT count(*) FROM raw)                                       AS rows_csv,
      count(*)                                                         AS rows_parquet,
      count_if(ds IS DISTINCT FROM DATE '%s')                          AS n_date_mismatch,
      count_if(band IS NULL)                                           AS n_unknown_band,
      count_if(frac IS NULL)                                           AS n_frac_missing,
      count(DISTINCT gadm_id)                                          AS n_areas
    FROM read_parquet('%s')", d, dd_sql_path(out)))

  ok <- chk$rows_csv == chk$rows_parquet && chk$n_date_mismatch == 0 && chk$n_unknown_band == 0
  rows[[i]] <- cbind(todo[i, ], parquet = sub(paste0(pq_root, "/"), "", out, fixed = TRUE),
                     chk, check_ok = ok, built = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
  if (!ok) warning("Check failed for ", todo$raw_file[i], call. = FALSE)
  if (i %% 50 == 0 || i == nrow(todo)) {
    el <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))
    dd_log(sprintf("%d/%d files  (%.1f s/file, ~%.0f min left)", i, nrow(todo), el / i,
                   el / i * (nrow(todo) - i) / 60))
  }
}

new_rows <- do.call(rbind, rows)
if (!is.null(new_rows)) {
  new_rows[] <- lapply(new_rows, as.character)
  if (!is.null(manifest)) manifest <- manifest[!manifest$raw_file %in% new_rows$raw_file, ]
  manifest <- rbind(manifest, new_rows)
  manifest <- manifest[order(manifest$file_date), ]
  write.csv(manifest, manifest_path, row.names = FALSE)
}

# Small summary table.
chk_dir <- dd_check_dir("stage0")
summ <- data.frame(
  raw_files          = length(raw_files),
  converted_ok       = sum(manifest$check_ok == "TRUE"),
  failed             = sum(manifest$check_ok != "TRUE"),
  first_day          = min(manifest$file_date),
  last_day           = max(manifest$file_date),
  rows_csv           = sum(as.numeric(manifest$rows_csv)),
  rows_parquet       = sum(as.numeric(manifest$rows_parquet)),
  raw_gb             = round(sum(as.numeric(manifest$bytes)) / 1e9, 3),
  parquet_gb         = round(sum(file.size(file.path(pq_root, manifest$parquet))) / 1e9, 3),
  built              = format(Sys.time(), "%Y-%m-%d %H:%M")
)
write.csv(summ, file.path(chk_dir, "parquet-build-summary.csv"), row.names = FALSE)
print(summ)
if (summ$failed > 0) stop(summ$failed, " files failed their checks; see ", manifest_path, call. = FALSE)
dd_log("Parquet build complete: ", pq_root)
