# Stage 2 · Polygon x day panel, treatment, controls and overlaps.
#
# 1. Treated windows: exact-dated sub-state locations in the main bridge, with
#    the event day moved to Meta's Pacific day (Stage 0 offsets). One window per
#    event and polygon, days dd_cfg$pre_days before to dd_cfg$post_days after.
# 2. Full panel: every Meta polygon in each country with a treated window x every
#    day of the panel period, LEFT-joined to Meta, so missing polygon-days stay
#    visible (Meta suppresses polygons below 10 users).
# 3. Flags per polygon-day: in a treated window, number of overlapping windows,
#    near any recorded event (window +- control margin, any date precision),
#    state-level exposure from state-only locations, within dd_cfg$control_buffer_km
#    of any IDMC location (s2-00), and the resulting control day.
#    `control_day_own_polygon` keeps the rule without the distance buffer for comparison.
# Repeat events: rec_same/rec_diff (records within 100 km, 31-365 days before, from the full
# IDMC history) and conc_same/conc_diff (+-30 days), taken from the export; the count of repeat
# events at polygon level is kept only as a check.
# 4. Event-time stack: one row per event x polygon x relative day (the treated
#    observations), and an overlap register (polygon-days in 2+ windows).
#
# 5. Sample rules: clean same-country controls per event stack,
#    baseline reporting share and the main sample at dd_cfg$reporting_threshold,
#    baseline days without the pre-landfall days of forecast hazards, short-gap
#    filling before the event only (code/R/gap-fill.R), and 0-200 km distance rings.
#
# Writes (outside Git) intermediate-data/event-meta-join/stage2/
#   panel/country=XXX/*.parquet, windows.parquet, treated-events.csv, overlap-register.csv,
#   stack-controls.parquet, main-sample.csv, rings.parquet
# and checks to output/validation/event-meta-join/stage2/ (stage2-full/ for the full series).
# Run: Rscript code/data-engineering/s2-01-panel-and-treatment.R

source(here::here("code", "R", "paths.R"))
source(here::here("code", "R", "pipeline-config.R"))

S <- dd_series()   # DD_SERIES=full: the full IDMC series and the full Meta extract
chk_dir <- dd_check_dir(S$stage2)
s2 <- function(...) dd_stage_dir(S$stage2, ...)
wide_glob <- dd_sql_path(file.path(dd_stage_dir("stage0", S$wide), "*", "*.parquet"))
shift_col <- if (tolower(Sys.getenv("DD_SHIFT", "main")) == "alt") "pacific_shift_alt" else "pacific_shift"
if (S$test) dd_log("TEST RUN: Meta extract ", S$wide, ", panel to ", S$panel_end)

if (!S$full) {
  bridge <- read.csv(dd_stage_dir("stage1", "bridge.csv"))
  tz <- read.csv(file.path(dd_check_dir("stage0"), "timezone-offsets-by-location.csv"))
  bridge <- merge(bridge, tz[, c("fid", "pacific_shift", "pacific_shift_alt", "hours_ahead_of_pacific")],
                  by = "fid", all.x = TRUE)
  bridge$e0 <- as.Date(bridge$date) + bridge[[shift_col]]
  s1 <- read.csv(dd_test_extract("s1-events-covariates_2022-12_2023-12.csv"), encoding = "UTF-8")
  bridge <- merge(bridge, s1[, c("fid", "rec_same_365_100", "rec_diff_365_100", "conc_same_30_100", "conc_diff_30_100")],
                  by = "fid", all.x = TRUE)
} else {
  # Full series: treated rows are the main-sample locations with an assigned polygon
  # (s1-11); every other export location with a point enters only through the
  # distance buffer (any precision and date accuracy, window +- margin around its
  # start date). History counts are the export's, per record (Local only).
  fb <- read.csv(dd_stage_dir("stage1-full", "bridge.csv"))
  fb <- fb[fb$in_main & fb$bridge_status == "assigned", ]
  fb$pacific_shift_alt <- ifelse(fb$pacific_shift == -1L, 0L, -1L)
  if (S$test) fb <- fb[as.Date(fb$date) + dd_cfg$post_days <= S$panel_end, ]   # windows inside the test extract
  ev <- read.csv(dd_stage_dir("stage1-full", "events.csv"))
  fb <- merge(fb, ev[, c("s2b_event_ID", "rec_same_365_100", "rec_diff_365_100", "conc_same_30_100", "conc_diff_30_100")],
              by = "s2b_event_ID", all.x = TRUE)
  main <- data.frame(fid = fb$place_id, event_ID = fb$s2b_event_ID, iso3 = fb$ISO3, hazard = fb$hazard,
                     date = fb$date, e0 = as.Date(fb$date) + fb[[shift_col]], gadm_id = fb$gadm_id,
                     e1_gadm_id = fb$gadm_id, in_bridge_main = TRUE, date_exact = TRUE, precision = "substate",
                     country_mismatch = FALSE, country_in_meta = TRUE,
                     fb[, c("rec_same_365_100", "rec_diff_365_100", "conc_same_30_100", "conc_diff_30_100")])
  allp <- read.csv(dd_stage_dir("stage1-full", "places.csv"))
  allp <- allp[!allp$place_id %in% main$fid & !is.na(allp$lat), ]
  other <- data.frame(fid = allp$place_id, event_ID = allp$s2b_event_ID, iso3 = allp$ISO3, hazard = allp$hazard,
                      date = allp$date, e0 = as.Date(allp$date), gadm_id = NA_character_, e1_gadm_id = NA_character_,
                      in_bridge_main = FALSE, date_exact = FALSE, precision = "other", country_mismatch = FALSE,
                      country_in_meta = FALSE, rec_same_365_100 = NA_real_, rec_diff_365_100 = NA_real_,
                      conc_same_30_100 = NA_real_, conc_diff_30_100 = NA_real_)
  bridge <- rbind(main, other)
  dd_log(nrow(main), " treated locations, ", nrow(other), " other export locations for the buffer")
}
use_buffer <- dd_cfg$control_buffer_km > 0
dist_tab <- read.csv(s2("buffer-exposure.csv"))            # location x polygon, up to the outer ring
buffer <- if (use_buffer) dist_tab[dist_tab$dist_km <= dd_cfg$control_buffer_km, c("fid", "gadm_id")] else
  data.frame(fid = integer(), gadm_id = character())

polys <- sf::st_drop_geometry(sf::st_read(dd_stage_dir(S$stage1, "meta-polygons-gadm36.gpkg"), quiet = TRUE))
polys <- polys[, c("gadm_id", "country", "gid_1", "level", "in_meta")]

# State of every located point (for state-only exposure); level-1 countries use the polygon itself.
bridge$gid_1 <- polys$gid_1[match(bridge$gadm_id, polys$gadm_id)]
pt_gid1 <- polys$gid_1[match(bridge$e1_gadm_id, polys$gadm_id)]
bridge$gid_1 <- ifelse(is.na(bridge$gid_1), pt_gid1, bridge$gid_1)
lvl1 <- polys$level[match(bridge$e1_gadm_id, polys$gadm_id)] %in% 1
bridge$gid_1[lvl1] <- bridge$e1_gadm_id[lvl1]

con <- dd_duckdb()
on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
dbWriteTable(con, "bridge", bridge, overwrite = TRUE)
dbWriteTable(con, "polys", polys, overwrite = TRUE)
dbWriteTable(con, "buffer", buffer, overwrite = TRUE)
dbWriteTable(con, "dist_tab", dist_tab, overwrite = TRUE)
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...)))
g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))
P <- dd_cfg
P$panel_start <- S$panel_start; P$panel_end <- S$panel_end

# ---- Treated windows ----------------------------------------------------------
q("CREATE TABLE treated AS
   SELECT event_ID, gadm_id, iso3 AS country, any_value(hazard) AS hazard,
          min(CAST(e0 AS DATE)) AS e0, min(CAST(date AS DATE)) AS idmc_date,
          count(*) AS n_locations, list(fid ORDER BY fid) AS fids,
          max(rec_same_365_100) AS rec_same_365_100, max(rec_diff_365_100) AS rec_diff_365_100,
          max(conc_same_30_100) AS conc_same_30_100, max(conc_diff_30_100) AS conc_diff_30_100
   FROM bridge WHERE in_bridge_main AND date_exact
   GROUP BY event_ID, gadm_id, iso3")

# All recorded events located at a polygon (any date precision) and state-only events
q("CREATE TABLE hist_poly AS
   SELECT DISTINCT event_ID, gadm_id, CAST(e0 AS DATE) AS e0, date_exact
   FROM bridge WHERE gadm_id IS NOT NULL AND NOT country_mismatch AND precision = 'substate'")
q("CREATE TABLE hist_state AS
   SELECT DISTINCT event_ID, gid_1, CAST(e0 AS DATE) AS e0
   FROM bridge WHERE precision = 'state_only' AND gid_1 IS NOT NULL AND country_in_meta")

# Repeat (compounding) flags, plus a check of repeat events at polygon level
q("CREATE TABLE treated2 AS
   SELECT t.*,
     (SELECT count(*) FROM hist_poly h
       WHERE h.gadm_id = t.gadm_id AND h.event_ID <> t.event_ID
         AND h.e0 < t.e0 AND h.e0 >= t.e0 - %d) AS prior_events_test_polygon,
     t.e0 - %d >= DATE '%s' AS test_lookback_complete
   FROM treated t", P$repeat_lookback, P$repeat_lookback, P$event_start)
q("CREATE OR REPLACE TABLE treated AS
   SELECT *,
          rec_same_365_100 > 0                              AS repeat_same,
          rec_diff_365_100 > 0                              AS repeat_diff,
          rec_same_365_100 + rec_diff_365_100 > 0           AS repeat_event,
          conc_same_30_100 + conc_diff_30_100 > 0           AS concurrent
   FROM treated2")

# ---- Full panel -----------------------------------------------------------------
q("CREATE TABLE days AS
   SELECT CAST(d AS DATE) AS ds FROM generate_series(DATE '%s', DATE '%s', INTERVAL 1 DAY) t(d)",
  P$panel_start, P$panel_end)
q("CREATE TABLE panel_polys AS
   SELECT p.gadm_id, p.country, p.gid_1 FROM polys p
   WHERE p.in_meta AND p.country IN (SELECT DISTINCT country FROM treated)")
q("CREATE TABLE meta AS
   SELECT gadm_id, ds, b0, b0_10, b10_100, b100p, n_band_rows
   FROM read_parquet('%s', hive_partitioning = true)
   WHERE country IN (SELECT DISTINCT country FROM treated)
     AND ds BETWEEN DATE '%s' AND DATE '%s'", wide_glob, P$panel_start, P$panel_end)
# Meta gap days: days with no Meta data in any treated country (Meta-wide outages).
# They are left out of the reporting-share denominator and stay missing
# outcome days (dd_cfg$gap_days_in_reporting = FALSE).
q("CREATE TABLE gap_days AS SELECT d.ds FROM days d WHERE d.ds NOT IN (SELECT DISTINCT ds FROM meta)")
if (isTRUE(P$gap_days_in_reporting)) q("DELETE FROM gap_days")   # count gap days as non-reporting

q("CREATE TABLE win_days AS
   SELECT t.event_ID, t.gadm_id, CAST(t.e0 + CAST(r AS INTEGER) AS DATE) AS ds, CAST(r AS INTEGER) AS rel_day
   FROM treated t, range(-%d, %d) AS s(r)", P$pre_days, P$post_days + 1L)
q("CREATE TABLE near_days AS   -- any recorded polygon event: window +- margin
   SELECT DISTINCT h.gadm_id, CAST(h.e0 + CAST(r AS INTEGER) AS DATE) AS ds
   FROM hist_poly h, range(-%d, %d) AS s(r)",
  P$pre_days + P$control_margin, P$post_days + P$control_margin + 1L)
q("CREATE TABLE state_days AS
   SELECT DISTINCT h.gid_1, CAST(h.e0 + CAST(r AS INTEGER) AS DATE) AS ds
   FROM hist_state h, range(-%d, %d) AS s(r)",
  P$pre_days + P$control_margin, P$post_days + P$control_margin + 1L)

q("CREATE TABLE buffer_days AS   -- polygons within the buffer of any IDMC location: window +- margin
   SELECT DISTINCT bf.gadm_id, CAST(CAST(b.e0 AS DATE) + CAST(r AS INTEGER) AS DATE) AS ds
   FROM buffer bf JOIN bridge b USING (fid), range(-%d, %d) AS s(r)
   WHERE b.e0 IS NOT NULL",
  P$pre_days + P$control_margin, P$post_days + P$control_margin + 1L)

q("CREATE TABLE panel AS
   WITH w AS (
     SELECT gadm_id, ds, count(*) AS n_windows, list(event_ID ORDER BY event_ID) AS window_events
     FROM win_days GROUP BY gadm_id, ds)
   SELECT pp.country, pp.gadm_id, pp.gid_1, d.ds,
          m.b0, m.b0_10, m.b10_100, m.b100p,
          m.gadm_id IS NOT NULL                         AS has_meta,
          coalesce(m.n_band_rows, 0)                     AS n_band_rows,
          coalesce(w.n_windows, 0)                       AS n_windows,
          w.window_events,
          nd.gadm_id IS NOT NULL                         AS near_event,
          sd.gid_1 IS NOT NULL                           AS state_exposed,
          bd.gadm_id IS NOT NULL                         AS buffer_exposed,
          (nd.gadm_id IS NULL AND sd.gid_1 IS NULL)      AS control_day_own_polygon,
          (nd.gadm_id IS NULL AND sd.gid_1 IS NULL AND bd.gadm_id IS NULL) AS control_day,
          pp.gadm_id NOT IN (SELECT gadm_id FROM hist_poly) AS never_located_event
   FROM panel_polys pp
   CROSS JOIN days d
   LEFT JOIN meta m       ON m.gadm_id = pp.gadm_id AND m.ds = d.ds
   LEFT JOIN w            ON w.gadm_id = pp.gadm_id AND w.ds = d.ds
   LEFT JOIN near_days nd ON nd.gadm_id = pp.gadm_id AND nd.ds = d.ds
   LEFT JOIN state_days sd ON sd.gid_1 = pp.gid_1 AND sd.ds = d.ds
   LEFT JOIN buffer_days bd ON bd.gadm_id = pp.gadm_id AND bd.ds = d.ds")

panel_dir <- s2("panel")   # written beside, swapped in after verification
q("COPY panel TO '%s' (FORMAT parquet, COMPRESSION zstd, PARTITION_BY (country))", dd_sql_path(dd_parquet_target(panel_dir)))
dd_parquet_publish(panel_dir)   # via DD_SCRATCH when set

# ---- Event-time stack and overlap register --------------------------------------
q("COPY (
   SELECT w.event_ID, w.gadm_id, t.country, t.hazard, t.e0, w.rel_day, w.ds,
          w.rel_day < 0 AND NOT (t.hazard IN (%s) AND w.rel_day >= -%d) AS baseline_day,
          t.repeat_event, t.repeat_same, t.repeat_diff, t.concurrent,
          t.rec_same_365_100, t.rec_diff_365_100, t.conc_same_30_100, t.conc_diff_30_100,
          p.b0, p.b0_10, p.b10_100, p.b100p, p.has_meta, p.n_windows
   FROM win_days w
   JOIN treated t USING (event_ID, gadm_id)
   LEFT JOIN panel p ON p.gadm_id = w.gadm_id AND p.ds = w.ds
   ORDER BY w.event_ID, w.gadm_id, w.rel_day
 ) TO '%s' (FORMAT parquet, COMPRESSION zstd)",
  paste0("'", P$forecast_hazards, "'", collapse = ", "), P$forecast_exclusion_days, dd_sql_path(dd_parquet_target(s2("windows.parquet"))))
dd_parquet_publish(s2("windows.parquet"))

# Fill short baseline gaps (pre-event only) in the treated windows
source(here::here("code", "R", "gap-fill.R"))
win <- g("SELECT * FROM read_parquet('%s')", dd_sql_path(s2("windows.parquet")))
win <- dd_fill_baseline_gaps(win, max_gap = P$max_gap_fill_days)
dbWriteTable(con, "win_filled", win, overwrite = TRUE)
q("COPY (SELECT * FROM win_filled ORDER BY event_ID, gadm_id, rel_day) TO '%s' (FORMAT parquet, COMPRESSION zstd)",
  dd_sql_path(dd_parquet_target(s2("windows.parquet"))))
dd_parquet_publish(s2("windows.parquet"))
rm(win)

treated_out <- g("SELECT * EXCLUDE (fids), array_to_string(fids, ';') AS fids FROM treated ORDER BY e0, event_ID, gadm_id")
write.csv(treated_out, s2("treated-events.csv"), row.names = FALSE)
# DuckDB cannot write directly to a network share (no file lock),
# so the register is written locally and copied; the bytes are those DuckDB writes.
ovl_tmp <- tempfile(fileext = ".csv")
q("COPY (SELECT country, gadm_id, ds, n_windows, array_to_string(window_events, ';') AS events
         FROM panel WHERE n_windows > 1 ORDER BY country, gadm_id, ds)
   TO '%s' (HEADER)", dd_sql_path(ovl_tmp))
if (!file.copy(ovl_tmp, s2("overlap-register.csv"), overwrite = TRUE))
  stop("Could not copy overlap-register.csv to ", s2("overlap-register.csv"), call. = FALSE)
unlink(ovl_tmp)

# ---- Sample rules --------------------------------------------------------------------------
# (1) Clean same-country controls per event stack: a polygon of the event's country,
#     not treated by the event, that is a control day on every day of the event's
#     window (earliest location -pre to latest +post days). Its baseline reporting
#     share is measured on the same baseline days as the treated polygons.
q("CREATE TABLE ev_span AS
   SELECT event_ID, country, any_value(hazard) AS hazard,
          CAST(min(e0) - %d AS DATE) AS s, CAST(max(e0) + %d AS DATE) AS e,
          CAST(min(e0) AS DATE) AS e0_min,
          CAST(min(e0) - CASE WHEN any_value(hazard) IN (%s) THEN %d ELSE 0 END AS DATE) AS baseline_end
   FROM treated GROUP BY event_ID, country",
  P$pre_days, P$post_days, paste0("'", P$forecast_hazards, "'", collapse = ", "), P$forecast_exclusion_days)
q("CREATE TABLE stack_controls AS
   SELECT v.event_ID, v.country, p.gadm_id,
          count(*) AS window_days,
          count_if(p.ds < v.baseline_end AND p.ds NOT IN (SELECT ds FROM gap_days)) AS baseline_days,
          round(count_if(p.ds < v.baseline_end AND p.has_meta) /
                nullif(count_if(p.ds < v.baseline_end AND p.ds NOT IN (SELECT ds FROM gap_days)), 0), 4)
            AS baseline_reported_share,
          round(count_if(p.has_meta) / count(*), 4) AS window_reported_share,
          count_if(p.ds >= v.e0_min AND NOT p.has_meta) AS post_missing_days,
          count_if(p.ds >= v.e0_min) AS post_days
   FROM ev_span v
   JOIN panel p ON p.country = v.country AND p.ds BETWEEN v.s AND v.e
   WHERE p.gadm_id NOT IN (SELECT gadm_id FROM treated t WHERE t.event_ID = v.event_ID)
   GROUP BY v.event_ID, v.country, p.gadm_id
   HAVING bool_and(p.control_day)")
q("COPY (SELECT * FROM stack_controls ORDER BY event_ID, gadm_id) TO '%s' (FORMAT parquet, COMPRESSION zstd)", dd_sql_path(dd_parquet_target(s2("stack-controls.parquet"))))
dd_parquet_publish(s2("stack-controls.parquet"))

# (2) Baseline reporting share of each treated event-polygon (baseline days only).
q("CREATE TABLE treated_rep AS
   SELECT event_ID, gadm_id, count_if(baseline_day AND ds NOT IN (SELECT ds FROM gap_days)) AS baseline_days,
          round(count_if(baseline_day AND has_meta) /
                nullif(count_if(baseline_day AND ds NOT IN (SELECT ds FROM gap_days)), 0), 4) AS baseline_reported_share
   FROM read_parquet('%s') GROUP BY event_ID, gadm_id", dd_sql_path(s2("windows.parquet")))

# (3) Main sample at the reporting threshold: treated event-polygons that
#     pass it, in events with at least one clean control that passes it.
thr <- P$reporting_threshold
q("CREATE TABLE ctrl_ok AS
   SELECT event_ID, count(*) AS n_controls
   FROM stack_controls WHERE baseline_reported_share >= %f GROUP BY event_ID", thr)
q("CREATE TABLE main_sample AS
   SELECT t.event_ID, t.gadm_id, t.country, t.hazard, t.e0, r.baseline_reported_share,
          coalesce(c.n_controls, 0) AS n_controls,
          r.baseline_reported_share >= %f AS reporting_ok,
          coalesce(c.n_controls, 0) > 0 AS has_controls,
          r.baseline_reported_share >= %f AND coalesce(c.n_controls, 0) > 0 AS in_main
   FROM treated t JOIN treated_rep r USING (event_ID, gadm_id)
   LEFT JOIN ctrl_ok c USING (event_ID)", thr, thr)
write.csv(g("SELECT * FROM main_sample ORDER BY e0, event_ID, gadm_id"), s2("main-sample.csv"), row.names = FALSE)

# (4) Distance rings around each event's locations (same country; robustness design).
brk <- P$ring_breaks
ring_case <- paste0("CASE ", paste(sprintf("WHEN min_dist_km < %s THEN '%s-%s km'", brk[-1], brk[-length(brk)], brk[-1]),
                                   collapse = " "), " END")
q("COPY (
   WITH ed AS (
     SELECT b.event_ID, b.iso3 AS country, d.gadm_id, min(d.dist_km) AS min_dist_km
     FROM dist_tab d JOIN bridge b USING (fid)
     WHERE b.event_ID IN (SELECT event_ID FROM treated)
     GROUP BY b.event_ID, b.iso3, d.gadm_id)
   SELECT ed.*, %s AS ring
   FROM ed JOIN panel_polys pp ON pp.gadm_id = ed.gadm_id AND pp.country = ed.country
   WHERE min_dist_km < %s
 ) TO '%s' (FORMAT parquet, COMPRESSION zstd)", ring_case, max(brk), dd_sql_path(dd_parquet_target(s2("rings.parquet"))))
dd_parquet_publish(s2("rings.parquet"))

# ---- Checks -------------------------------------------------------------------------
wr <- function(x, f) write.csv(x, file.path(chk_dir, f), row.names = FALSE)
# Deterministic row order: DuckDB keeps no row order across UNION ALL branches or
# among ORDER BY ties when it runs in parallel. Every ORDER BY below ends on a unique key, and
# g_union() numbers the branches of a UNION ALL and sorts on that number.
g_union <- function(sql, ...) {
  br <- strsplit(sql, "\\bUNION ALL\\b")[[1]]
  br <- vapply(seq_along(br), function(i) sub("SELECT", sprintf("SELECT %d AS k_,", i), br[i], fixed = TRUE), "")
  g(sprintf("SELECT * EXCLUDE (k_) FROM (%s) ORDER BY k_", paste(br, collapse = " UNION ALL ")), ...)
}

wr(g("SELECT count(*) AS polygon_days, count(DISTINCT gadm_id) AS polygons,
             count(DISTINCT country) AS countries, min(ds) AS first_day, max(ds) AS last_day,
             count(*) - count(DISTINCT (gadm_id, ds)) AS duplicate_polygon_days,
             count_if(has_meta AND n_band_rows <> 4) AS polygon_days_not_4_bands,
             round(avg(CAST(has_meta AS INTEGER)), 4) AS share_with_meta,
             count_if(n_windows > 0) AS treated_polygon_days,
             count_if(n_windows > 1) AS overlapping_polygon_days,
             count_if(control_day) AS control_polygon_days,
             count_if(state_exposed AND NOT near_event) AS state_exposed_only_days,
             count_if(buffer_exposed AND NOT near_event AND NOT state_exposed) AS buffer_exposed_only_days
      FROM panel"), "panel-summary.csv")

wr(g("SELECT CASE WHEN n_windows > 0 THEN 'treated window'
                  WHEN control_day THEN 'control'
                  WHEN near_event THEN 'near event (own polygon, margin)'
                  WHEN state_exposed THEN 'state exposure'
                  ELSE 'within buffer of an event location' END AS group_,
             count(*) AS polygon_days,
             count_if(NOT has_meta) AS missing_meta,
             round(avg(CAST(NOT has_meta AS INTEGER)), 4) AS share_missing
      FROM panel GROUP BY ALL ORDER BY 1"), "missing-days-by-group.csv")

wr(g("WITH c AS (
        SELECT event_ID, gadm_id, count_if(has_meta) AS days_with_meta,
               count_if(has_meta AND rel_day < 0) AS pre_days_with_meta,
               count_if(has_meta AND rel_day >= 0) AS post_days_with_meta
        FROM read_parquet('%s') GROUP BY ALL)
      SELECT %d AS window_days,
             count(*) AS event_polygons,
             count_if(days_with_meta = %d) AS complete_windows,
             count_if(days_with_meta = 0) AS empty_windows,
             count_if(pre_days_with_meta >= %d) AS pre_period_complete,
             round(avg(days_with_meta), 1) AS mean_days_with_meta
      FROM c", dd_sql_path(s2("windows.parquet")),
     P$pre_days + P$post_days + 1L, P$pre_days + P$post_days + 1L, P$pre_days), "window-completeness.csv")

wr(g("SELECT hazard, count(*) AS event_polygons, count(DISTINCT event_ID) AS events,
             count_if(repeat_same) AS repeat_same, count_if(repeat_diff) AS repeat_diff,
             count_if(repeat_event) AS repeat_any, count_if(concurrent) AS concurrent,
             count_if(prior_events_test_polygon > 0) AS test_polygon_repeat,
             count_if(test_lookback_complete) AS test_lookback_complete
      FROM treated GROUP BY ROLLUP (hazard) ORDER BY 2 DESC, 1"), "treated-by-hazard.csv")

# How many control polygon-days the distance buffer removes
wr(g("SELECT coalesce(country, 'ALL') AS country,
             count_if(control_day_own_polygon) AS controls_own_polygon_rule,
             count_if(control_day) AS controls_with_buffer,
             count_if(control_day_own_polygon AND NOT control_day) AS removed_by_buffer,
             round(count_if(control_day_own_polygon AND NOT control_day) /
                   nullif(count_if(control_day_own_polygon), 0), 4) AS share_removed,
             count(DISTINCT gadm_id) FILTER (WHERE control_day_own_polygon) AS control_polygons_own_rule,
             count(DISTINCT gadm_id) FILTER (WHERE control_day) AS control_polygons_with_buffer,
             count_if(control_day AND has_meta) AS controls_with_buffer_and_meta
      FROM panel GROUP BY ROLLUP (country)
      ORDER BY (country IS NOT NULL), removed_by_buffer DESC, 1"), "sample-check-control-buffer-effect.csv")
wr(g("SELECT country, count(*) AS event_polygons, count(DISTINCT event_ID) AS events,
             count_if(repeat_event) AS repeat_event_polygons
      FROM treated GROUP BY country ORDER BY 2 DESC, country"), "treated-by-country.csv")

# Sample kept at each reporting threshold
thr_tab <- do.call(rbind, lapply(c(0.75, 0.8, 0.85, 0.9, 0.95, 1), function(th) g("
  WITH c AS (SELECT event_ID, count(*) AS n FROM stack_controls WHERE baseline_reported_share >= %f GROUP BY event_ID),
       m AS (SELECT t.*, coalesce(c.n, 0) AS n_controls FROM main_sample t LEFT JOIN c USING (event_ID)
             WHERE t.baseline_reported_share >= %f AND coalesce(c.n, 0) > 0)
  SELECT %f AS threshold, count(*) AS event_polygons, count(DISTINCT event_ID) AS events,
         count(DISTINCT country) AS countries, median(n_controls) AS median_controls_per_event
  FROM m", th, th, th)))
wr(thr_tab, "sample-check-reporting-threshold.csv")
wr(g("SELECT CASE WHEN baseline_reported_share >= 1 THEN '100%%'
                  WHEN baseline_reported_share >= 0.9 THEN '90-99%%'
                  WHEN baseline_reported_share >= 0.75 THEN '75-89%%'
                  WHEN baseline_reported_share >= 0.5 THEN '50-74%%'
                  WHEN baseline_reported_share > 0 THEN '1-49%%' ELSE '0%%' END AS baseline_reported,
             count(*) AS treated_event_polygons
      FROM main_sample GROUP BY 1 ORDER BY 1"), "sample-check-treated-reporting-distribution.csv")

# Main sample after all rules, and countries dropped for lack of controls
wr(g_union("SELECT 'treated (main bridge, exact-dated)' AS step, count(*) AS event_polygons,
             count(DISTINCT event_ID) AS events, count(DISTINCT country) AS countries FROM main_sample
      UNION ALL
      SELECT 'reporting threshold met', count_if(reporting_ok), count(DISTINCT event_ID) FILTER (WHERE reporting_ok),
             count(DISTINCT country) FILTER (WHERE reporting_ok) FROM main_sample
      UNION ALL
      SELECT 'main sample (threshold + >= 1 clean control)', count_if(in_main),
             count(DISTINCT event_ID) FILTER (WHERE in_main), count(DISTINCT country) FILTER (WHERE in_main)
      FROM main_sample"), "sample-check-main-sample.csv")
wr(g("SELECT country, count(DISTINCT event_ID) AS events, count(*) AS event_polygons,
             count_if(in_main) AS event_polygons_in_main,
             count(DISTINCT event_ID) FILTER (WHERE NOT has_controls) AS events_without_clean_controls,
             count_if(in_main) = 0 AS country_dropped
      FROM main_sample GROUP BY country ORDER BY country_dropped DESC, events DESC, country"), "sample-check-countries.csv")
wr(g("SELECT ring, count(*) AS event_polygon_pairs, count(DISTINCT event_ID) AS events
      FROM read_parquet('%s') GROUP BY ring ORDER BY ring", dd_sql_path(s2("rings.parquet"))), "sample-check-rings.csv")

# Further checks on the full series ------------------------------------------------------
# (a) Countries left without clean controls, and countries where at least half of
#     the events that pass the reporting threshold have no clean control: how many
#     clean controls a 50 km buffer would give their events (robustness).
dropped <- g("SELECT country FROM main_sample GROUP BY country
              HAVING count_if(in_main) = 0
                  OR count(DISTINCT event_ID) FILTER (WHERE reporting_ok AND NOT has_controls) >=
                     0.5 * count(DISTINCT event_ID) FILTER (WHERE reporting_ok)")$country
if (length(dropped)) {
  dl <- paste0("'", dropped, "'", collapse = ", ")
  q("CREATE TABLE buffer50_days AS
     SELECT DISTINCT d.gadm_id, CAST(CAST(b.e0 AS DATE) + CAST(r AS INTEGER) AS DATE) AS ds
     FROM dist_tab d JOIN bridge b USING (fid) JOIN polys pl ON pl.gadm_id = d.gadm_id,
          range(-%d, %d) AS s(r)
     WHERE b.e0 IS NOT NULL AND d.dist_km <= 50 AND pl.country IN (%s)",
    P$pre_days + P$control_margin, P$post_days + P$control_margin + 1L, dl)
  q("CREATE TABLE stack_controls_50 AS
     SELECT v.event_ID, v.country, p.gadm_id,
            round(count_if(p.ds < v.baseline_end AND p.has_meta) / nullif(count_if(p.ds < v.baseline_end), 0), 4)
              AS baseline_reported_share
     FROM ev_span v
     JOIN panel p ON p.country = v.country AND p.ds BETWEEN v.s AND v.e
     LEFT JOIN buffer50_days b5 ON b5.gadm_id = p.gadm_id AND b5.ds = p.ds
     WHERE v.country IN (%s)
       AND p.gadm_id NOT IN (SELECT gadm_id FROM treated t WHERE t.event_ID = v.event_ID)
     GROUP BY v.event_ID, v.country, p.gadm_id
     HAVING bool_and(NOT p.near_event AND NOT p.state_exposed AND b5.gadm_id IS NULL)", dl)
  wr(g("WITH c50 AS (SELECT event_ID, count(*) AS n FROM stack_controls_50
                      WHERE baseline_reported_share >= %f GROUP BY event_ID)
        SELECT m.country, count(DISTINCT m.event_ID) AS events,
               count(DISTINCT m.event_ID) FILTER (WHERE m.reporting_ok) AS events_reporting_ok,
               count(DISTINCT m.event_ID) FILTER (WHERE m.in_main) AS events_main_100km,
               count(DISTINCT m.event_ID) FILTER (WHERE m.reporting_ok AND coalesce(c50.n, 0) > 0) AS events_with_controls_50km,
               count_if(m.reporting_ok AND coalesce(c50.n, 0) > 0) AS event_polygons_with_controls_50km,
               median(c50.n) FILTER (WHERE m.reporting_ok) AS median_controls_50km
        FROM main_sample m LEFT JOIN c50 USING (event_ID)
        WHERE m.country IN (%s) GROUP BY m.country ORDER BY events DESC, m.country", thr, dl), "sample-check-dropped-countries-50km.csv")
}

# (b) Missing Meta days: treated windows vs clean controls, baseline and post.
wr(g_union("SELECT 'treated event-polygons' AS unit_, count(*) AS n,
             round(avg(1 - baseline_reported_share), 4) AS mean_share_missing_baseline
      FROM treated_rep
      UNION ALL
      SELECT 'clean controls (stack)', count(*), round(avg(1 - baseline_reported_share), 4) FROM stack_controls
      UNION ALL
      SELECT 'treated event-polygons, main sample', count(*), round(avg(1 - baseline_reported_share), 4)
      FROM main_sample WHERE in_main
      UNION ALL
      SELECT 'clean controls passing the threshold', count(*), round(avg(1 - baseline_reported_share), 4)
      FROM stack_controls WHERE baseline_reported_share >= %f", thr), "sample-check-missing-baseline-treated-vs-controls.csv")
wr(g_union("SELECT 'treated (all windows)' AS unit_, count(*) AS window_days,
             round(avg(CAST(NOT has_meta AS INTEGER)) FILTER (WHERE rel_day < 0), 4) AS share_missing_pre,
             round(avg(CAST(NOT has_meta AS INTEGER)) FILTER (WHERE rel_day >= 0), 4) AS share_missing_post
      FROM read_parquet('%s')
      UNION ALL
      SELECT 'clean controls (stack)', sum(window_days),
             round(1 - avg(baseline_reported_share), 4), round(sum(post_missing_days) / sum(post_days), 4)
      FROM stack_controls", dd_sql_path(s2("windows.parquet"))), "sample-check-missing-days-pre-post.csv")

# (c) Meta gap days (out of the reporting share): windows touched, and the
#     main sample under the alternative that counts gap days as non-reporting.
gaps <- g("SELECT ds FROM gap_days ORDER BY ds")$ds
q("CREATE TABLE treated_rep_gap AS
   SELECT event_ID, gadm_id,
          round(count_if(baseline_day AND has_meta) / nullif(count_if(baseline_day), 0), 4) AS share_gap
   FROM read_parquet('%s') GROUP BY event_ID, gadm_id", dd_sql_path(s2("windows.parquet")))
q("CREATE TABLE ctrl_gap AS
   SELECT v.event_ID, s.gadm_id
   FROM stack_controls s JOIN ev_span v USING (event_ID)
   JOIN panel p ON p.gadm_id = s.gadm_id AND p.ds BETWEEN v.s AND v.baseline_end - 1
   GROUP BY v.event_ID, s.gadm_id HAVING count_if(p.has_meta) / count(*) >= %f", thr)
q("CREATE OR REPLACE TABLE ctrl_gap AS SELECT event_ID, count(*) AS n FROM ctrl_gap GROUP BY event_ID")
wr(rbind(
  g("SELECT 'Meta gap days in the panel' AS measure, %d AS value", length(gaps)),
  g("SELECT 'treated event-polygons whose window includes a gap day' AS measure, count(DISTINCT (event_ID, gadm_id)) AS value
     FROM read_parquet('%s') WHERE ds IN (SELECT ds FROM gap_days)", dd_sql_path(s2("windows.parquet"))),
  g("SELECT 'main sample event-polygons (gap days left out of the reporting share)' AS measure, count_if(in_main) AS value FROM main_sample"),
  g("SELECT 'main sample event-polygons if gap days counted as missing' AS measure, count(*) AS value
     FROM treated_rep_gap r JOIN ctrl_gap c USING (event_ID) WHERE r.share_gap >= %f", thr)),
  "sample-check-meta-gap-days.csv")
writeLines(as.character(gaps), file.path(chk_dir, "meta-gap-days.txt"))

writeLines(c(paste("built:", format(Sys.time(), "%Y-%m-%d %H:%M")),
             paste("window:", -P$pre_days, "to", P$post_days, "days; control margin", P$control_margin,
                   "; control buffer", P$control_buffer_km, "km"),
             paste("pacific shift column:", shift_col),
             paste("reporting threshold:", P$reporting_threshold, "; forecast exclusion:", P$forecast_exclusion_days,
                   "days for", paste(P$forecast_hazards, collapse = ", ")),
             paste("panel:", P$panel_start, "to", P$panel_end),
             paste("series:", S$name, if (S$test) paste("(TEST RUN on", S$wide, ")") else "")),
           file.path(chk_dir, "build-info.txt"))
print(read.csv(file.path(chk_dir, "panel-summary.csv")))
print(read.csv(file.path(chk_dir, "missing-days-by-group.csv")))
print(read.csv(file.path(chk_dir, "window-completeness.csv")))
print(head(read.csv(file.path(chk_dir, "sample-check-control-buffer-effect.csv")), 8))
print(read.csv(file.path(chk_dir, "treated-by-hazard.csv")))
print(read.csv(file.path(chk_dir, "sample-check-main-sample.csv")))
print(read.csv(file.path(chk_dir, "sample-check-reporting-threshold.csv")))
print(subset(read.csv(file.path(chk_dir, "sample-check-countries.csv")), country_dropped))
dd_log("Stage 2 written to ", s2())
