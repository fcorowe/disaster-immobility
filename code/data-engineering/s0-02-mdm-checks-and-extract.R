# Stage 0 · Meta checks by band and the wide extract.
#
# Reads the Parquet archive built by s0-01 and writes:
#   1. Checks (output/validation/event-meta-join/stage0/):
#        band-summary.csv        rows, negative shares and quantiles by band
#        area-day-summary.csv    polygon-days, bands per polygon-day, sums off 1
#        polygon-levels.csv      areas by polygon_level and country
#   2. Extract (intermediate-data/event-meta-join/stage0/):
#        mdm-wide/country=XXX/*.parquet  one row per polygon-day with the four
#        bands as columns, for the panel window (dd_cfg$panel_start..panel_end).
#      This is the only Meta input that Stages 1–2 read, so later stages never
#      scan the full archive.
#
# Run: Rscript code/data-engineering/s0-02-mdm-checks-and-extract.R
# Optional: DD_EXTRACT_ALL=true writes the wide table for every day in the archive
# instead of the window of the 2023 test extract. The extract used in the paper covers
# 1 December 2022 to 12 February 2026 and is read from stage0/mdm-wide-full/.

source(here::here("code", "R", "paths.R"))
source(here::here("code", "R", "pipeline-config.R"))

pq_glob <- dd_sql_path(dd_parquet_mdm("year=*", "month=*", "*.parquet"))
chk_dir <- dd_check_dir("stage0")
out_wide <- dd_stage_dir("stage0", "mdm-wide")

con <- dd_duckdb()
on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
invisible(dbExecute(con, sprintf("CREATE VIEW mdm AS SELECT * FROM read_parquet('%s', hive_partitioning = true)", pq_glob)))

# ---- 1. Checks over the whole archive --------------------------------------
band_summary <- dbGetQuery(con, "
  SELECT band,
         count(*)                                      AS n_rows,
         round(avg(CAST(frac < 0 AS INTEGER)), 4)      AS share_negative,
         round(min(frac), 4)                           AS min,
         round(quantile_cont(frac, 0.01), 4)           AS p01,
         round(quantile_cont(frac, 0.50), 4)           AS median,
         round(avg(frac), 4)                           AS mean,
         round(quantile_cont(frac, 0.99), 4)           AS p99,
         round(max(frac), 4)                           AS max
  FROM mdm GROUP BY band ORDER BY band")
write.csv(band_summary, file.path(chk_dir, "band-summary.csv"), row.names = FALSE)

area_day <- dbGetQuery(con, "
  WITH ad AS (
    SELECT ds, gadm_id, count(*) AS n_rows, count(DISTINCT band) AS n_bands, sum(frac) AS s
    FROM mdm GROUP BY ds, gadm_id)
  SELECT count(*)                                       AS polygon_days,
         count(DISTINCT gadm_id)                        AS areas,
         count(DISTINCT ds)                             AS days,
         count_if(n_bands = 4)                          AS with_4_bands,
         count_if(n_rows > n_bands)                     AS with_duplicate_rows,
         round(avg(CAST(abs(s - 1) > 0.05 AS INTEGER)), 4) AS share_sum_off_5pct
  FROM ad")
write.csv(area_day, file.path(chk_dir, "area-day-summary.csv"), row.names = FALSE)

levels <- dbGetQuery(con, "
  SELECT country, polygon_level, count(DISTINCT gadm_id) AS areas
  FROM mdm GROUP BY ALL ORDER BY country, polygon_level")
write.csv(levels, file.path(chk_dir, "polygon-levels.csv"), row.names = FALSE)

print(band_summary); print(area_day)

# ---- 2. Wide extract --------------------------------------------------------
extract_all <- tolower(Sys.getenv("DD_EXTRACT_ALL", "false")) == "true"
date_filter <- if (extract_all) "TRUE" else
  sprintf("ds BETWEEN DATE '%s' AND DATE '%s'", dd_cfg$panel_start, dd_cfg$panel_end)

invisible(dbExecute(con, sprintf("
  COPY (
    SELECT
      country, gadm_id, ds,
      any_value(gadm_name)                        AS gadm_name,
      any_value(polygon_level)                    AS polygon_level,
      max(frac) FILTER (WHERE band = 'b0')        AS b0,
      max(frac) FILTER (WHERE band = 'b0_10')     AS b0_10,
      max(frac) FILTER (WHERE band = 'b10_100')   AS b10_100,
      max(frac) FILTER (WHERE band = 'b100p')     AS b100p,
      count(*)                                    AS n_band_rows
    FROM mdm
    WHERE %s
    GROUP BY country, gadm_id, ds
  ) TO '%s' (FORMAT parquet, COMPRESSION zstd, PARTITION_BY (country), OVERWRITE_OR_IGNORE true)",
  date_filter, dd_sql_path(dd_parquet_target(out_wide)))))
dd_parquet_publish(out_wide)

ext <- dbGetQuery(con, sprintf("
  SELECT count(*) AS polygon_days, count(DISTINCT gadm_id) AS areas,
         count(DISTINCT country) AS countries, min(ds) AS first_day, max(ds) AS last_day,
         count_if(n_band_rows <> 4) AS polygon_days_not_4_rows
  FROM read_parquet('%s/*/*.parquet', hive_partitioning = true)", dd_sql_path(out_wide)))
ext$window <- if (extract_all) "all days" else paste(dd_cfg$panel_start, "to", dd_cfg$panel_end)
write.csv(ext, file.path(chk_dir, "test-extract-summary.csv"), row.names = FALSE)
print(ext)
dd_log("Wide extract written to ", out_wide)
