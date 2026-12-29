# Stage 1 (full series) · Meta polygon target layer for Stage 2.
#
# For every country with an assigned main-sample location,
# the GADM 3.6 polygons at Meta's level, with `in_meta` = the polygon appears in
# the Meta extract during the panel window. The level per country comes from
# s1-11 (full extract when present; otherwise the test extract or level 2).
#
# Reads the Meta extract from stage0/<dd_series()$wide> (default mdm-wide-full,
# the full extract). Writes (outside Git) stage1-full/meta-polygons-gadm36.gpkg and
# output/validation/event-meta-join/stage1-full/target-layer-by-country.csv.
# The layer carries an attribute index on (country, in_meta), which s2-00 requires.
# Run after s1-11: DD_SERIES=full Rscript code/data-engineering/s1-12-full-series-target-layer.R

Sys.setenv(DD_SERIES = "full")
source(here::here("code", "R", "paths.R"))
source(here::here("code", "R", "pipeline-config.R"))
source(here::here("code", "R", "gadm.R"))
S <- dd_series()

wide <- dd_stage_dir("stage0", S$wide)
if (!length(list.files(wide, recursive = TRUE, pattern = "parquet$")))
  stop("No Meta extract in ", wide, ". Put the wide Meta extract there (see docs/data-access.md).", call. = FALSE)
if (S$test) dd_log("TEST RUN: Meta extract ", S$wide, ", panel to ", S$panel_end)
con <- dd_duckdb()
meta_areas <- dbGetQuery(con, sprintf("
  SELECT country, gadm_id, any_value(polygon_level) AS level, count(*) AS meta_days
  FROM read_parquet('%s/*/*.parquet', hive_partitioning = true)
  WHERE ds BETWEEN DATE '%s' AND DATE '%s'
  GROUP BY country, gadm_id", dd_sql_path(wide), S$panel_start, S$panel_end))
dbDisconnect(con, shutdown = TRUE)

b <- read.csv(dd_stage_dir("stage1-full", "bridge.csv"))
countries <- sort(unique(b$ISO3[b$in_main & b$bridge_status == "assigned"]))
lev <- unique(b[!is.na(b$meta_level), c("ISO3", "meta_level")]); names(lev) <- c("country", "level")

layers <- list(); rows <- list()
for (cc in countries) {
  ma <- meta_areas[meta_areas$country == cc, ]
  L <- if (nrow(ma)) unique(ma$level)[1] else lev$level[lev$country == cc]
  g <- dd_gadm36(cc, L)
  if (is.null(g)) { dd_log(cc, ": GADM 3.6 level ", L, " not available"); next }
  g$country <- cc
  g$in_meta <- g$gadm_id %in% ma$gadm_id
  layers[[cc]] <- g
  rows[[cc]] <- data.frame(country = cc, level = L, level_used_in_bridge = lev$level[lev$country == cc],
                           gadm36_polygons = nrow(g), meta_areas = nrow(ma), gadm36_in_meta = sum(g$in_meta),
                           meta_not_in_gadm36 = sum(!ma$gadm_id %in% g$gadm_id))
}
target <- suppressWarnings(st_make_valid(do.call(rbind, layers)))
out <- dd_stage_dir("stage1-full", "meta-polygons-gadm36.gpkg")
tgt <- dd_parquet_target(out)
st_write(target, tgt, driver = "GPKG", quiet = TRUE)
dd_gpkg_index(tgt, c("country", "in_meta"))   # s2-00 reads one country at a time; no full-layer scans on the share
dd_parquet_publish(out)   # verified swap, the previous layer is kept aside
tab <- do.call(rbind, rows)
tab$level_mismatch <- tab$level != tab$level_used_in_bridge
write.csv(tab, file.path(dd_check_dir("stage1-full"), "target-layer-by-country.csv"), row.names = FALSE)
if (any(tab$level_mismatch)) dd_log("Rerun s1-11: Meta level differs from the bridge level in ",
                                    paste(tab$country[tab$level_mismatch], collapse = ", "))
dd_log("Target layer: ", nrow(target), " polygons in ", length(layers), " countries; ",
       sum(tab$meta_areas == 0), " countries with no Meta areas in this extract")
