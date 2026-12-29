# The cyclone-wind sample (Tier 2a) and the province sample (Tier 2b): treatment, clean controls,
# funnel, overlap with Tier 1 and unit window means. No estimation. Inputs prepared in a separate
# project and not supplied (DD_DATA_ROOT/output-data/tier2-extract/): record-storm links, polygon
# wind exposure, footprints and the provinces of each record (columns in docs/data-access.md).
#
# Tier 2a (cyclones): excluded Storm records linked to a catalogue storm (name, country,
#   -10 to +21 days; tier2a-name-links: date_ok & in_meta). Treated = Meta polygons with >= 1
#   0.1 deg cell centre at >= 17.5 m/s (tier2a-polygon-exposure). Day 0 per polygon = Pacific
#   calendar day of the first active hour (first_active_utc in America/Los_Angeles); dose =
#   maximum wind. Small polygons that intersect a footprint (gpkg) without a cell centre are
#   counted and flagged, not treated.
# Tier 2b (province intent-to-treat): province-level records with day dates (Tier 2a storms
#   removed); treated = every Meta polygon of the record's ADM1 unit (GADM 3.6 gid_1; the
#   country polygon in level-0 countries). Day 0 = start date on the Pacific calendar
#   (offset at the representative point).
# Clean controls (both tiers, and the Tier 1 overlap check): same country, not treated by the
#   stack, and not contaminated during the stack window [min e0 - 28, max e0 + 42] by any of
#   (i)   an IDMC export location within 100 km during its window +- 28 days (the Tier 1 rule);
#   (ii)  a cyclone footprint polygon (any linked storm) from its first active day - 56 to its
#         last active day + 70;
#   (iii) a polygon in the ADM1 unit of a province-level record during its window +- 28 days.
#   Baseline reporting >= 0.9 (gap days out of the denominator) for treated polygons
#   and controls; storms exclude days -3 to -1 from the baseline.
# Tier 2a stacks are onset cohorts (record x onset day of its
#   treated polygons), each with controls clean on its own dates; multi-storm records are labelled
#   compound with onset and peak-wind storm kept apart; controls flagged when they intersect a
#   linked footprint without a cell centre (sensitivity pool).
# Whole-month dates: Tier 2b records whose original start date is the first of a
#   month and whose non-missing end date is the last day of that or a later month (whole-month
#   dates) are not treated stacks. They stay in the exposure register: their provinces
#   contaminate controls during [start - 56, end + 70] (both endpoints on the Pacific calendar),
#   and their export locations, like those of the Tier 1 records excluded by the same rule, during
#   [day - 56, day + span + 70] (rule (i) margins, extended to the end date). Records spanning 28
#   days or more are flagged for the sensitivity. Counterfactual control counts are kept per
#   stack: without this extension (n_controls_pre) and with one-month spans only extended
#   (n_controls_1m), so that the control losses of long spans can be shown apart.
# Both endpoints are put on the Pacific calendar independently, each with the offset at its own date
#   (e1 = end + shift at the end, not e0 + span); the controls and unit changes are written sorted
#   inside the COPY; and a wider register (sensitivity) exposes the locations of every whole-month export
#   record with a mapped location
#   until their end date, with no cap on span, in its own column (c1_wide) and control flag
#   (clean_wide, n_controls_wide, in_main_wide), leaving the main rule unchanged.
# Outputs (outside Git): stage2-full/sample-check-tier2/{records.csv, stacks.csv, treated.csv, controls.parquet,
#   unit-changes.parquet, tier2-polygons.gpkg, exposure-register.csv, contamination-whole-month.csv}.
#   Checks: stage2-full/sample-check-tier2-*.csv
# Run: DD_SERIES=full Rscript code/data-engineering/s2t-01-tier2-stacks.R

suppressPackageStartupMessages({ library(DBI); library(duckdb); library(sf) })
source(here::here("code", "R", "paths.R"))
source(here::here("code", "R", "pipeline-config.R"))
source(here::here("code", "R", "gadm.R"))
# Plain writes if the safe-publish helpers are not loaded.
if (!exists("dd_parquet_target")) dd_parquet_target <- function(x) x
if (!exists("dd_parquet_publish")) dd_parquet_publish <- function(x) invisible(x)
S <- dd_series(); stopifnot(S$full)
P <- dd_cfg
s1 <- function(...) dd_stage_dir("stage1-full", ...)
s2 <- function(...) dd_stage_dir("stage2-full", ...)
out <- function(...) { d <- dd_stage_dir("stage2-full", "sample-check-tier2"); file.path(d, ...) }
dir.create(dd_stage_dir("stage2-full", "sample-check-tier2"), showWarnings = FALSE, recursive = TRUE)
chk <- dd_check_dir("stage2-full")
wr <- function(x, f) write.csv(x, file.path(chk, f), row.names = FALSE)
src <- dd_output_data("tier2-extract")
stopifnot(dir.exists(src))
lo <- P$pre_days + P$control_margin; hi <- P$post_days + P$control_margin
iqr <- function(x) if (length(x)) sprintf("%s-%s", quantile(x, .25, names = FALSE), quantile(x, .75, names = FALSE)) else NA
gid1_of <- function(id) ifelse(grepl("^[A-Z]{3}$", id), id,
                        ifelse(grepl("^[A-Z]{3}\\.[0-9]+_[0-9]+$", id), id,
                               sub("^([A-Z]{3}\\.[0-9]+)\\..*_([0-9]+)$", "\\1_\\2", id)))

con <- dd_duckdb()
on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...)))
g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))
q("CREATE VIEW mdm AS SELECT * FROM read_parquet('%s', hive_partitioning = true)",
  dd_sql_path(file.path(dd_path("intermediate-data", "event-meta-join", "stage0", "mdm-wide-full"), "*", "*.parquet")))
q("CREATE TABLE gap_days AS SELECT d::DATE AS ds FROM range(DATE '2022-12-01', DATE '2026-02-13', INTERVAL 1 DAY) t(d)
   WHERE d::DATE NOT IN (SELECT DISTINCT ds FROM mdm)")
polys <- g("SELECT country, gadm_id, any_value(polygon_level) AS level FROM mdm GROUP BY 1, 2")
polys$gid_1 <- gid1_of(polys$gadm_id)

# ---- Tier 2a ------------------------------------------------------------------------------
nl <- read.csv(file.path(src, "tier2a-name-links.csv"))
a_rec <- unique(nl$s2b_event_ID[nl$date_ok %in% c(TRUE, "True") & nl$in_meta %in% c(TRUE, "True")])
rs <- read.csv(file.path(src, "tier2a-record-storm-links.csv")); rs <- rs[rs$s2b_event_ID %in% a_rec, ]
ex <- read.csv(file.path(src, "tier2a-polygon-exposure.csv"))
ex$first_day <- dd_pacific_date(ex$first_active_utc)   # UTC to the Pacific day through clock/tzdb
ex$last_day  <- dd_pacific_date(ex$last_active_utc)
ta <- merge(rs[, c("s2b_event_ID", "IBTrACS_ID", "ISO3", "storm")], ex, by = c("IBTrACS_ID", "ISO3"))
# Per polygon: onset (first active day of the earliest storm) is day 0; the dose is the peak
# wind, whose storm and first active day are kept separately (compound records).
ta <- do.call(rbind, lapply(split(ta, paste(ta$s2b_event_ID, ta$gadm_id)), function(z) { z <- z[order(z$first_day), ]; pk <- which.max(z$max_wind)
  data.frame(event_ID = z$s2b_event_ID[1], country = z$ISO3[1], gadm_id = z$gadm_id[1], e0 = min(z$first_day),
  max_wind = max(z$max_wind), n_cells = sum(z$n_cells), storms = paste(sort(unique(z$storm)), collapse = "+"),
  storm_ids = paste(sort(unique(z$IBTrACS_ID)), collapse = "+"), n_storms = length(unique(z$IBTrACS_ID)),
  onset_storm = z$storm[1], peak_storm = z$storm[pk], peak_storm_first_day = z$first_day[pk], last_day = max(z$last_day)) }))
ta <- ta[ta$gadm_id %in% polys$gadm_id, ]
ta$tier <- "2a"
a_meta <- unique(nl[nl$s2b_event_ID %in% a_rec, c("s2b_event_ID", "ISO3", "disp")]); a_meta <- a_meta[!duplicated(a_meta$s2b_event_ID), ]

# Cell-centre rule check: Meta polygons intersecting a >= 17.5 m/s footprint of a linked storm
# without any cell centre.
fp <- st_read(file.path(src, "cyclone-wind-footprints.gpkg"), layer = "tc_wind_17_5", quiet = TRUE)
fp <- fp[paste(fp$IBTrACS_ID, fp$ISO3) %in% paste(rs$IBTrACS_ID, rs$ISO3), ]
sf_use_s2(FALSE)
small <- list(); geo <- list()
for (cc in sort(unique(c(rs$ISO3, read.csv(file.path(src, "tier2b-record-provinces.csv"))$ISO3)))) {
  L <- unique(polys$level[polys$country == cc]); if (!length(L)) next
  gx <- dd_gadm36(cc, L[1]); if (is.null(gx)) { dd_log(cc, ": GADM 3.6 level ", L[1], " not available"); next }
  gx <- gx[gx$gadm_id %in% polys$gadm_id, ]
  gx$country <- cc
  geo[[cc]] <- gx
  f <- fp[fp$ISO3 == cc, ]
  if (!nrow(f)) next
  hit <- st_intersects(st_make_valid(f), gx)
  pr <- data.frame(IBTrACS_ID = rep(f$IBTrACS_ID, lengths(hit)), gadm_id = gx$gadm_id[unlist(hit)])
  pr <- pr[!paste(pr$IBTrACS_ID, pr$gadm_id) %in% paste(ex$IBTrACS_ID, ex$gadm_id), ]
  if (nrow(pr)) small[[cc]] <- cbind(country = cc, pr)
}
small <- do.call(rbind, small)
geo <- do.call(rbind, geo)
st_write(geo, dd_parquet_target(out("tier2-polygons.gpkg")), delete_dsn = TRUE, quiet = TRUE)
dd_parquet_publish(out("tier2-polygons.gpkg"))   # via DD_SCRATCH, not written by GDAL on the share
if (is.null(small)) small <- data.frame(country = character(), IBTrACS_ID = character(), gadm_id = character())
small$area_km2 <- round(as.numeric(st_area(st_transform(geo[match(small$gadm_id, geo$gadm_id), ], 6933))) / 1e6, 1)
small <- merge(small, unique(rs[, c("IBTrACS_ID", "storm")]), by = "IBTrACS_ID", all.x = TRUE)
wr(small, "sample-check-tier2-2a-footprint-without-cell-centre.csv")

# ---- Tier 2b ------------------------------------------------------------------------------
rp <- read.csv(file.path(src, "tier2b-record-provinces.csv"))
rp <- rp[!is.na(rp$adm1), ]
rp$source <- "Tier 2 extract"
# Province-only homonyms leave Tier 1 and are stacked here, one row per
# first-level unit named (adm1_units). The classification is read from
# tier1r-homonym-final.csv (see s2-05). Dates, locations and displacement come from the IDMC export.
hdir <- here::here("output", "validation", "event-meta-join", "stage2-full")
hfile <- "tier1r-homonym-final.csv"
hom <- read.csv(file.path(hdir, hfile), na.strings = "")
hom <- hom[hom$class == "province-only", ]
dd_log("Tier 2b: ", nrow(hom), " province-only homonyms from ", hfile)
if (nrow(hom)) {
  ip <- read.csv(dd_idmc_full("places.csv.gz"), colClasses = "character")
  ip <- ip[ip$s2b_event_ID %in% hom$s2b_event_ID, ]
  ip <- ip[!duplicated(ip$s2b_event_ID), ]
  hu <- do.call(rbind, lapply(seq_len(nrow(hom)), function(i) data.frame(s2b_event_ID = hom$s2b_event_ID[i],
          adm1 = strsplit(hom$adm1_units[i], "+", fixed = TRUE)[[1]])))
  hr <- merge(hu, ip[, c("s2b_event_ID", "ISO3", "place_name", "lat", "lon", "hazard", "Event.Name", "start_date", "Displacement")], by = "s2b_event_ID")
  hr$lat <- as.numeric(hr$lat); hr$lon <- as.numeric(hr$lon); hr$Displacement <- as.numeric(hr$Displacement)
  hr$precision_level <- "homonym: province-only"; hr$source <- paste("province-only homonym,", hfile)
  for (cn in setdiff(names(rp), names(hr))) hr[[cn]] <- NA
  rp <- rbind(rp, hr[, names(rp)])
}
rp$date <- as.Date(rp$start_date)
use <- !is.na(rp$lat)
rp$tz <- NA_character_
rp$tz[use] <- suppressWarnings(lutz::tz_lookup_coords(rp$lat[use], rp$lon[use], method = "accurate", warn = FALSE))
rp$hours_ahead <- dd_hours_ahead_of_pacific(rp$date, rp$tz, at = "utc_noon")   # clock/tzdb, at noon UTC
rp$e0 <- rp$date + ifelse(!is.na(rp$hours_ahead) & rp$hours_ahead > 12, -1L, 0L)
# the record's original dates (export), tested before the Pacific conversion. The end
# date is put on the Pacific calendar with the offset at the end date itself;
# e1 = e0 when there is no usable end date.
dts <- dd_record_dates()
rp$start_orig <- dts$start_date[match(rp$s2b_event_ID, dts$s2b_event_ID)]
rp$end_orig <- dts$end_date[match(rp$s2b_event_ID, dts$s2b_event_ID)]
rp$span_days <- ifelse(is.na(rp$end_orig) | is.na(rp$start_orig) | rp$end_orig < rp$start_orig, 0L, as.integer(rp$end_orig - rp$start_orig))
rp$e1 <- rp$e0
ue <- rp$span_days > 0 & !is.na(rp$end_orig)
rp$e1[ue] <- rp$end_orig[ue] + dd_pacific_shift(rp$end_orig[ue], rp$tz[ue], "utc_noon")
rp$whole_month <- dd_whole_month(rp$start_orig, rp$end_orig)
rp$long_span <- dd_long_span(rp$start_orig, rp$end_orig)
pg1 <- polys[, c("country", "gadm_id", "gid_1")]
tb <- merge(unique(rp[, c("s2b_event_ID", "ISO3", "adm1", "e0", "hazard")]), pg1, by.x = c("ISO3", "adm1"), by.y = c("country", "gid_1"))
tb <- rbind(tb, merge(unique(rp[, c("s2b_event_ID", "ISO3", "adm1", "e0", "hazard")]), transform(pg1, adm1 = gadm_id)[, c("country", "gadm_id", "adm1")],
                      by.x = c("ISO3", "adm1"), by.y = c("country", "adm1"))[, names(tb)])
tb <- tb[!duplicated(paste(tb$s2b_event_ID, tb$gadm_id)), ]
tb <- aggregate(e0 ~ s2b_event_ID + ISO3 + gadm_id, tb, min)
names(tb) <- c("event_ID", "country", "gadm_id", "e0")
e1r <- aggregate(e1 ~ s2b_event_ID, rp, max)                       # the record's last Pacific end day
tb$tier <- "2b"
r1 <- rp[!duplicated(rp$s2b_event_ID), ]; m1 <- match(tb$event_ID, r1$s2b_event_ID)
tb$hazard <- r1$hazard[m1]; tb$start_date <- r1$start_orig[m1]; tb$end_date <- r1$end_orig[m1]
tb$span_days <- r1$span_days[m1]; tb$e1 <- e1r$e1[match(tb$event_ID, e1r$s2b_event_ID)]
tb$e1[tb$span_days == 0 | is.na(tb$e1) | tb$e1 < tb$e0] <- tb$e0[tb$span_days == 0 | is.na(tb$e1) | tb$e1 < tb$e0]
tb$whole_month <- r1$whole_month[m1]; tb$long_span <- r1$long_span[m1]
# Exposure register: every province polygon of every Tier 2b record, written before the
# treated stacks are filtered; s2-05 reads its provinces from here.
write.csv(tb[order(tb$event_ID, tb$gadm_id), c("event_ID", "country", "gadm_id", "hazard", "start_date", "end_date", "e0", "e1", "span_days", "whole_month", "long_span")],
          out("exposure-register.csv"), row.names = FALSE)
dd_log("whole-month dates: ", length(unique(tb$event_ID[tb$whole_month])), " of ", length(unique(tb$event_ID)), " Tier 2b records with whole-month dates kept as exposure only (",
       sum(tb$whole_month), " event-polygons)")
b_meta <- rp[!duplicated(rp$s2b_event_ID), c("s2b_event_ID", "ISO3", "hazard", "Displacement", "date", "lat", "lon", "source")]

tr <- rbind(data.frame(ta[, c("event_ID", "country", "gadm_id", "e0", "tier")]), tb[!tb$whole_month, c("event_ID", "country", "gadm_id", "e0", "tier")])
tr$hazard <- ifelse(tr$tier == "2a", "Storm", b_meta$hazard[match(tr$event_ID, b_meta$s2b_event_ID)])
# Onset cohorts: a Tier 2a record is split into one stack per onset day of its treated
# polygons, so that each cohort's controls are compared on the same dates (stack_id =
# record@onset). Tier 2b stacks stay one per record.
tr$stack_id <- ifelse(tr$tier == "2a", paste0(tr$event_ID, "@", format(tr$e0)), tr$event_ID)
dd_log(length(unique(tr$event_ID[tr$tier == "2a"])), " Tier 2a and ", length(unique(tr$event_ID[tr$tier == "2b"])),
       " Tier 2b records with Meta polygons; ", nrow(tr), " event-polygons")

# ---- Contamination intervals ----------------------------------------------------------------
# (i) export locations within 100 km: the Stage 2 table where available, computed here otherwise
allp <- read.csv(s1("places.csv")); br <- read.csv(s1("bridge.csv"))
allp <- dd_place_days(allp, br, dts)        # start day as in s2-01; end day with its own offset
bx <- read.csv(s2("buffer-exposure.csv")); bx <- bx[bx$dist_km <= P$control_buffer_km, c("fid", "gadm_id")]
have <- unique(polys$country[polys$gadm_id %in% bx$gadm_id])
need <- setdiff(unique(tr$country), have)
pts <- allp[!is.na(allp$lat), c("place_id", "lon", "lat")]
ptsf <- st_as_sf(pts, coords = c("lon", "lat"), crs = 4326, remove = FALSE)
sf_use_s2(TRUE)
extra <- do.call(rbind, lapply(intersect(need, unique(geo$country)), function(cc) {
  tg <- st_simplify(geo[geo$country == cc, ], dTolerance = 0.002, preserveTopology = TRUE)
  bb <- st_bbox(tg); pad <- P$control_buffer_km / 111 / max(0.1, cos(max(abs(bb[c("ymin", "ymax")])) * pi / 180))
  near <- pts$lon >= bb[["xmin"]] - pad & pts$lon <= bb[["xmax"]] + pad & pts$lat >= bb[["ymin"]] - pad & pts$lat <= bb[["ymax"]] + pad
  if (!any(near)) return(NULL)
  hit <- st_is_within_distance(ptsf[near, ], tg, dist = P$control_buffer_km * 1000)
  if (!length(unlist(hit))) return(NULL)
  data.frame(fid = pts$place_id[near][rep(seq_along(hit), lengths(hit))], gadm_id = tg$gadm_id[unlist(hit)])
}))
bx <- unique(rbind(bx, extra))
cov <- data.frame(countries_with_tier2_polygons = length(unique(tr$country)), from_stage2_buffer_table = length(intersect(unique(tr$country), have)),
                  computed_here = length(intersect(need, unique(geo$country))), without_gadm_geometry = length(setdiff(need, unique(geo$country))),
                  countries_without_geometry = paste(setdiff(need, unique(geo$country)), collapse = " "))
# the export locations of every record excluded by the whole-month rule (Tier 1 main sample
# and Tier 2b) are exposed until their end date: [day - 56, end day + 70]. c1_pre keeps the
# start-date window (without the extension) and c1_1m extends one-month spans only (<= 31 days),
# for checks of the controls lost. c1_wide extends the locations of every whole-month export record (wider
# register, sensitivity); x marks the main rule's records, xw the wider register's.
ms0 <- read.csv(s2("main-sample.csv")); t1_ids <- unique(ms0$event_ID[ms0$in_main])
wm_ids <- dts$s2b_event_ID[dd_whole_month(dts$start_date, dts$end_date)]
x_ids <- unique(c(tb$event_ID[tb$whole_month], intersect(t1_ids, wm_ids)))
allp$x <- allp$s2b_event_ID %in% x_ids & allp$wm & !is.na(allp$end_day)
allp$xw <- allp$wm & !is.na(allp$end_day)
allp$end_day[is.na(allp$end_day)] <- allp$day[is.na(allp$end_day)]
dbWriteTable(con, "places", allp[!is.na(allp$day), c("place_id", "s2b_event_ID", "day", "end_day", "span", "x", "xw")])
dbWriteTable(con, "bx", setNames(bx, c("place_id", "gadm_id")))
q("CREATE TABLE contam AS
   SELECT b.gadm_id, CAST(p.day - %1$d AS DATE) AS c0, CAST(CASE WHEN p.x THEN p.end_day ELSE p.day END + %2$d AS DATE) AS c1,
          CAST(p.day + %2$d AS DATE) AS c1_pre,
          CAST(CASE WHEN p.x AND p.span + 1 <= 31 THEN p.end_day ELSE p.day END + %2$d AS DATE) AS c1_1m,
          CAST(CASE WHEN p.xw THEN p.end_day ELSE p.day END + %2$d AS DATE) AS c1_wide,
          'place' AS source, p.s2b_event_ID AS src_id, p.x AS wm_span, p.xw AS wm_wide
   FROM places p JOIN bx b USING (place_id)", lo, hi)
# (ii) cyclone footprints (all linked storms)
dbWriteTable(con, "fpc", data.frame(gadm_id = ex$gadm_id, c0 = ex$first_day - lo, c1 = ex$last_day + hi, c1_pre = ex$last_day + hi, c1_1m = ex$last_day + hi,
                                    c1_wide = ex$last_day + hi, source = "cyclone", src_id = ex$IBTrACS_ID, wm_span = FALSE, wm_wide = FALSE))
# (iii) province-level records, from the exposure register; whole-month records until their end date
pe <- ifelse(tb$whole_month, tb$e1, tb$e0); class(pe) <- "Date"                       # end day on the Pacific calendar
p1m <- ifelse(tb$whole_month & tb$span_days + 1L <= 31L, tb$e1, tb$e0); class(p1m) <- "Date"
dbWriteTable(con, "pvc", data.frame(gadm_id = tb$gadm_id, c0 = tb$e0 - lo, c1 = pe + hi, c1_pre = tb$e0 + hi, c1_1m = p1m + hi, c1_wide = pe + hi,
                                    source = "province", src_id = tb$event_ID, wm_span = tb$whole_month, wm_wide = tb$whole_month))
q("INSERT INTO contam SELECT * FROM fpc"); q("INSERT INTO contam SELECT * FROM pvc")
q("COPY (SELECT * FROM contam WHERE wm_span OR wm_wide ORDER BY src_id, source, gadm_id, c0, c1) TO '%s' (HEADER, DELIMITER ',')", dd_sql_path(dd_parquet_target(out("contamination-whole-month.csv"))))
dd_parquet_publish(out("contamination-whole-month.csv"))

# ---- Stacks, treated reporting, clean controls --------------------------------------------
dbWriteTable(con, "trt", tr)
dbWriteTable(con, "polys", polys[, c("country", "gadm_id")])
fh <- paste0("'", P$forecast_hazards, "'", collapse = ", ")
q("CREATE TABLE st AS
   SELECT stack_id, any_value(event_ID) AS event_ID, any_value(tier) AS tier, any_value(country) AS country, any_value(hazard) AS hazard,
          CAST(min(e0) - %d AS DATE) AS s, CAST(max(e0) + %d AS DATE) AS e,
          CAST(min(e0) - CASE WHEN any_value(hazard) IN (%s) THEN %d ELSE 0 END AS DATE) AS baseline_end
   FROM trt GROUP BY stack_id", P$pre_days, P$post_days, fh, P$forecast_exclusion_days)
rep_share <- function(tab, s_col, e_col) sprintf("
  SELECT x.*, round(count_if(m.ds IS NOT NULL) / nullif(count_if(gd.ds IS NULL), 0), 4) AS baseline_reported_share
  FROM %s x
  CROSS JOIN LATERAL (SELECT unnest(range(x.%s, x.%s, INTERVAL 1 DAY))::DATE AS ds) d
  LEFT JOIN gap_days gd ON gd.ds = d.ds
  LEFT JOIN mdm m ON m.gadm_id = x.gadm_id AND m.ds = d.ds
  GROUP BY ALL", tab, s_col, e_col)
q("CREATE TABLE trt_r AS SELECT t.*, CAST(t.e0 - %d AS DATE) AS bs,
     CAST(t.e0 - CASE WHEN t.hazard IN (%s) THEN %d ELSE 0 END AS DATE) AS be FROM trt t", P$pre_days, fh, P$forecast_exclusion_days)
trep <- g(rep_share("trt_r", "bs", "be"))
trep$reporting_ok <- trep$baseline_reported_share >= P$reporting_threshold
for (v in c("", "_pre", "_1m", "_wide"))
  q("CREATE TABLE dirty%1$s AS SELECT DISTINCT st.stack_id, c.gadm_id FROM st JOIN polys p ON p.country = st.country
     JOIN contam c ON c.gadm_id = p.gadm_id AND c.c0 <= st.e AND c.c1%1$s >= st.s", v)
# candidates under the rule without the extension (a superset); reporting is computed once, then the
# whole-month exposures are removed (main), or only those of one-month spans (diagnostic)
q("CREATE TABLE cand AS SELECT st.stack_id, st.event_ID, p.gadm_id, st.s, st.baseline_end FROM st JOIN polys p ON p.country = st.country
   WHERE NOT EXISTS (SELECT 1 FROM dirty_pre d WHERE d.stack_id = st.stack_id AND d.gadm_id = p.gadm_id)
     AND NOT EXISTS (SELECT 1 FROM trt t WHERE t.event_ID = st.event_ID AND t.gadm_id = p.gadm_id)")
ctl <- g(rep_share("cand", "s", "baseline_end"))
ctl <- ctl[ctl$baseline_reported_share >= P$reporting_threshold, c("stack_id", "event_ID", "gadm_id", "baseline_reported_share")]
ctl <- ctl[order(ctl$stack_id, ctl$gadm_id), ]
dk <- function(tab) { d <- g("SELECT stack_id, gadm_id FROM %s", tab); paste(d$stack_id, d$gadm_id) }
ck <- paste(ctl$stack_id, ctl$gadm_id)
n_pre <- table(factor(ctl$stack_id)); in_1m <- !ck %in% dk("dirty_1m")
n_1m <- table(factor(ctl$stack_id[in_1m], levels = names(n_pre)))
ctl <- ctl[!ck %in% dk("dirty"), ]
ctl$clean_wide <- !paste(ctl$stack_id, ctl$gadm_id) %in% dk("dirty_wide")    # wider register, a subset of the main controls
# Sensitivity: polygons that intersect a linked >= 17.5 m/s footprint without a cell
# centre leave the clean pool, padded like (ii) around the storm's active days in the country.
sa <- merge(setNames(aggregate(as.numeric(first_day) ~ IBTrACS_ID + ISO3, ex, min), c("IBTrACS_ID", "ISO3", "f")),
            setNames(aggregate(as.numeric(last_day) ~ IBTrACS_ID + ISO3, ex, max), c("IBTrACS_ID", "ISO3", "l")))
sa$f <- as.Date(sa$f, origin = "1970-01-01"); sa$l <- as.Date(sa$l, origin = "1970-01-01")
xi <- merge(small[, c("IBTrACS_ID", "country", "gadm_id")], sa, by.x = c("IBTrACS_ID", "country"), by.y = c("IBTrACS_ID", "ISO3"))
dbWriteTable(con, "xi", data.frame(gadm_id = xi$gadm_id, c0 = xi$f - lo, c1 = xi$l + hi), overwrite = TRUE)
dbWriteTable(con, "ctl0", ctl, overwrite = TRUE)
hx <- g("SELECT DISTINCT c.stack_id, c.gadm_id FROM ctl0 c JOIN st USING (stack_id) JOIN xi x ON x.gadm_id = c.gadm_id AND x.c0 <= st.e AND x.c1 >= st.s")
ctl$clean_excl_intersection <- !paste(ctl$stack_id, ctl$gadm_id) %in% paste(hx$stack_id, hx$gadm_id)
rownames(ctl) <- NULL
dbWriteTable(con, "ctl", ctl, overwrite = TRUE)
# sorted inside the COPY: dd_duckdb() sets preserve_insertion_order = false
q("COPY (SELECT * FROM ctl ORDER BY stack_id, gadm_id) TO '%s' (FORMAT parquet, COMPRESSION zstd)", dd_sql_path(dd_parquet_target(out("controls.parquet"))))
dd_parquet_publish(out("controls.parquet"))

# ---- Stacks, records, funnel ----------------------------------------------------------------
stk <- g("SELECT stack_id, event_ID, tier, country, hazard, CAST(s + %d AS DATE) AS e0_stack FROM st ORDER BY stack_id", P$pre_days)
stk$n_polygons <- as.vector(table(tr$stack_id)[stk$stack_id])
stk$n_treated_polygons <- as.vector(tapply(trep$reporting_ok, trep$stack_id, sum)[stk$stack_id])
stk$n_controls <- as.vector(table(factor(ctl$stack_id, levels = stk$stack_id)))
stk$n_controls_excl_intersection <- as.vector(table(factor(ctl$stack_id[ctl$clean_excl_intersection], levels = stk$stack_id)))
# Diagnostics: controls without the whole-month extension, and with one-month spans only extended
stk$n_controls_pre <- as.vector(n_pre[stk$stack_id]); stk$n_controls_pre[is.na(stk$n_controls_pre)] <- 0L
stk$n_controls_1m <- as.vector(n_1m[stk$stack_id]); stk$n_controls_1m[is.na(stk$n_controls_1m)] <- 0L
stk$n_controls_wide <- as.vector(table(factor(ctl$stack_id[ctl$clean_wide], levels = stk$stack_id)))
nctl <- tapply(stk$n_controls, stk$event_ID, max)
recs <- unique(tr[, c("event_ID", "tier", "country", "hazard")])
recs$e0 <- as.Date(tapply(tr$e0, tr$event_ID, min)[recs$event_ID], origin = "1970-01-01")
recs$displacement <- ifelse(recs$tier == "2a", a_meta$disp[match(recs$event_ID, a_meta$s2b_event_ID)],
                            b_meta$Displacement[match(recs$event_ID, b_meta$s2b_event_ID)])
recs$source <- ifelse(recs$tier == "2a", "Tier 2 extract (linked storm)", b_meta$source[match(recs$event_ID, b_meta$s2b_event_ID)])
recs$n_polygons <- as.vector(table(tr$event_ID)[recs$event_ID])
recs$n_treated_polygons <- as.vector(tapply(trep$reporting_ok, trep$event_ID, sum)[recs$event_ID])
recs$n_controls <- as.vector(nctl[recs$event_ID]); recs$n_controls[is.na(recs$n_controls)] <- 0L   # largest cohort stack
stk$record_e0 <- recs$e0[match(stk$event_ID, recs$event_ID)]
stk$in_main <- stk$n_treated_polygons > 0 & stk$n_controls > 0 & stk$record_e0 <= as.Date("2025-11-30")
stk$in_main_wide <- stk$n_treated_polygons > 0 & stk$n_controls_wide > 0 & stk$record_e0 <= as.Date("2025-11-30")
recs$n_stacks <- as.vector(table(factor(stk$event_ID, levels = recs$event_ID)))
recs$n_stacks_main <- as.vector(table(factor(stk$event_ID[stk$in_main], levels = recs$event_ID)))
recs$in_main <- recs$n_stacks_main > 0
# sensitivity flag (span of 28 days or more), and the record's controls without the extension
recs$long_span_dates <- recs$tier == "2b" & recs$event_ID %in% tb$event_ID[tb$long_span]
recs$in_main_no_long_spans <- recs$in_main & !recs$long_span_dates
recs$n_controls_pre <- as.vector(tapply(stk$n_controls_pre, stk$event_ID, max)[recs$event_ID])
recs$n_controls_1m <- as.vector(tapply(stk$n_controls_1m, stk$event_ID, max)[recs$event_ID])
recs$in_main_pre <- as.vector(tapply(stk$n_treated_polygons > 0 & stk$n_controls_pre > 0 & stk$record_e0 <= as.Date("2025-11-30"), stk$event_ID, any)[recs$event_ID])
recs$in_main_1m <- as.vector(tapply(stk$n_treated_polygons > 0 & stk$n_controls_1m > 0 & stk$record_e0 <= as.Date("2025-11-30"), stk$event_ID, any)[recs$event_ID])
recs$n_controls_wide <- as.vector(tapply(stk$n_controls_wide, stk$event_ID, max)[recs$event_ID])
recs$in_main_wide <- as.vector(tapply(stk$in_main_wide, stk$event_ID, any)[recs$event_ID])   # wider register
recs$max_wind <- tapply(ta$max_wind, ta$event_ID, max)[recs$event_ID]
recs$storms <- tapply(ta$storms, ta$event_ID, function(v) paste(sort(unique(unlist(strsplit(v, "+", fixed = TRUE)))), collapse = "+"))[recs$event_ID]
# Compound records: more than one linked storm treats the record's polygons. Onset = storm of
# the earliest first active day; peak = storm with the highest polygon wind.
ons <- ta[order(ta$e0), ]; ons <- ons[!duplicated(ons$event_ID), ]
pkk <- ta[order(-ta$max_wind), ]; pkk <- pkk[!duplicated(pkk$event_ID), ]
recs$n_storms <- as.vector(tapply(ta$storm_ids, ta$event_ID, function(v) length(unique(unlist(strsplit(v, "+", fixed = TRUE)))))[recs$event_ID])
recs$compound <- recs$tier == "2a" & recs$n_storms > 1
recs$onset_storm <- ons$onset_storm[match(recs$event_ID, ons$event_ID)]
recs$peak_storm <- pkk$peak_storm[match(recs$event_ID, pkk$event_ID)]
recs$peak_storm_first_day <- pkk$peak_storm_first_day[match(recs$event_ID, pkk$event_ID)]
recs$onset_spread_days <- as.vector(tapply(as.numeric(ta$e0), ta$event_ID, function(v) diff(range(v)))[recs$event_ID])

# Episodes for clustering: Tier 2a = records sharing a storm in a country; Tier 2b = 7 days /
# 100 km between representative points within a country, capped at 30 days.
recs$episode_id <- NA_character_
a <- recs$tier == "2a"
sid <- ta$storm_ids[match(recs$event_ID[a], ta$event_ID)]
recs$episode_id[a] <- paste0("2a-", recs$country[a], "-", sub("\\+.*", "", sid))
bb <- recs[!a & recs$in_main, c("event_ID", "country", "e0")]; bb <- bb[order(bb$e0), ]
bb$lat <- b_meta$lat[match(bb$event_ID, b_meta$s2b_event_ID)]; bb$lon <- b_meta$lon[match(bb$event_ID, b_meta$s2b_event_ID)]
hav <- function(a1, o1, a2, o2) { r <- pi / 180; h <- sin((a2 - a1) * r / 2)^2 + cos(a1 * r) * cos(a2 * r) * sin((o2 - o1) * r / 2)^2; 2 * 6371 * asin(pmin(1, sqrt(h))) }
ep <- setNames(rep(NA_character_, nrow(bb)), bb$event_ID); first <- list()
for (cc in unique(bb$country)) { d <- bb[bb$country == cc, ]
  for (i in seq_len(nrow(d))) { t <- as.numeric(d$e0[i]); cands <- character()
    for (k in which(seq_len(nrow(d)) < i & t - as.numeric(d$e0) <= 7)) { e <- ep[[d$event_ID[k]]]
      if (first[[e]] >= t - 30 && !(e %in% cands) && isTRUE(hav(d$lat[i], d$lon[i], d$lat[k], d$lon[k]) <= 100)) cands <- c(cands, e) }
    if (!length(cands)) { e <- paste0("2b-", d$event_ID[i]); first[[e]] <- t; ep[[d$event_ID[i]]] <- e
    } else { keep <- cands[which.min(unlist(first[cands]))]; for (e in setdiff(cands, keep)) { ep[ep %in% e] <- keep; first[[e]] <- NULL }; ep[[d$event_ID[i]]] <- keep } } }
recs$episode_id[match(names(ep), recs$event_ID)] <- unname(ep)
recs$episode_id[is.na(recs$episode_id)] <- paste0("x-", recs$event_ID[is.na(recs$episode_id)])
write.csv(recs, out("records.csv"), row.names = FALSE)
stk <- cbind(stk, recs[match(stk$event_ID, recs$event_ID), c("episode_id", "compound", "displacement")])
write.csv(stk, out("stacks.csv"), row.names = FALSE)
# Onset cohorts and compound records (Tier 2a)
sa2 <- stk[stk$tier == "2a", ]; ra2 <- recs[recs$tier == "2a", ]
jac <- unlist(lapply(split(sa2$stack_id[sa2$n_treated_polygons > 0], sa2$event_ID[sa2$n_treated_polygons > 0]), function(ids) {
  if (length(ids) < 2) return(NULL); ids <- sort(ids); a <- ctl$gadm_id[ctl$stack_id == ids[1]]
  sapply(ids[-1], function(i) { b <- ctl$gadm_id[ctl$stack_id == i]; if (!length(union(a, b))) NA else length(intersect(a, b)) / length(union(a, b)) }) }))
wr(data.frame(measure = c("Tier 2a records", "  with > 1 onset cohort", "  compound (> 1 linked storm)", "  compound with onset storm != peak-wind storm",
                          "cohort stacks", "cohort stacks in the main sample", "records in the main sample", "  of which single-storm",
                          "treated polygons in main stacks", "onset spread within record, days (median [IQR] among multi-cohort records)",
                          "control overlap of later cohorts with the earliest cohort (Jaccard, median [IQR])",
                          "controls per main stack, median [IQR]", "controls per main stack excluding intersection-only polygons, median [IQR]"),
              value = c(nrow(ra2), sum(ra2$n_stacks > 1), sum(ra2$compound), sum(ra2$compound & ra2$onset_storm != ra2$peak_storm, na.rm = TRUE),
                        nrow(sa2), sum(sa2$in_main), sum(ra2$in_main), sum(ra2$in_main & !ra2$compound),
                        sum(sa2$n_treated_polygons[sa2$in_main]),
                        sprintf("%g [%s]", median(ra2$onset_spread_days[ra2$n_stacks > 1]), iqr(ra2$onset_spread_days[ra2$n_stacks > 1])),
                        sprintf("%.2f [%s]", median(jac, na.rm = TRUE), paste(round(quantile(jac, c(.25, .75), na.rm = TRUE), 2), collapse = "-")),
                        sprintf("%g [%s]", median(sa2$n_controls[sa2$in_main]), iqr(sa2$n_controls[sa2$in_main])),
                        sprintf("%g [%s]", median(sa2$n_controls_excl_intersection[sa2$in_main]), iqr(sa2$n_controls_excl_intersection[sa2$in_main])))),
   "sample-check-tier2-2a-cohorts.csv")
write.csv(merge(tr, trep[, c("event_ID", "gadm_id", "baseline_reported_share", "reporting_ok")], by = c("event_ID", "gadm_id")),
          out("treated.csv"), row.names = FALSE)

fun <- function(z, lab) data.frame(tier = lab,
  step = c("records in the extract", "records with >= 1 Meta polygon treated", "records starting by 30 Nov 2025",
           "records with >= 1 treated polygon reporting >= 0.9", "records with >= 1 clean control (main)"),
  records = c(if (lab == "2a") 146 else 2377, nrow(z), sum(z$e0 <= as.Date("2025-11-30")),
              sum(z$e0 <= as.Date("2025-11-30") & z$n_treated_polygons > 0), sum(z$in_main)),
  displacement = c(NA, sum(z$displacement, na.rm = TRUE), sum(z$displacement[z$e0 <= as.Date("2025-11-30")], na.rm = TRUE),
                   sum(z$displacement[z$e0 <= as.Date("2025-11-30") & z$n_treated_polygons > 0], na.rm = TRUE), sum(z$displacement[z$in_main], na.rm = TRUE)))
fb <- fun(recs[recs$tier == "2b", ], "2b")
xd <- b_meta[b_meta$s2b_event_ID %in% tb$event_ID[tb$whole_month], ]              # exposure only
fb <- rbind(fb[1, ], data.frame(tier = "2b", step = c("records with >= 1 Meta polygon, before the whole-month rule", "  excluded as treated: whole-month dates"),
                                records = c(fb$records[2] + nrow(xd), nrow(xd)), displacement = c(fb$displacement[2] + sum(xd$Displacement, na.rm = TRUE),
                                                                                                  sum(xd$Displacement, na.rm = TRUE))), fb[-1, ])
wr(rbind(fun(recs[recs$tier == "2a", ], "2a"), fb), "sample-check-tier2-funnel.csv")
size <- do.call(rbind, lapply(c("2a", "2b"), function(t) { z <- recs[recs$tier == t & recs$in_main, ]
  data.frame(tier = t, records = nrow(z), event_polygons = sum(z$n_treated_polygons), countries = length(unique(z$country)),
             displacement_m = round(sum(z$displacement, na.rm = TRUE) / 1e6, 2), records_10k = sum(z$displacement >= 1e4, na.rm = TRUE), records_100k = sum(z$displacement >= 1e5, na.rm = TRUE),
             treated_polygons_median = median(z$n_treated_polygons), treated_polygons_iqr = iqr(z$n_treated_polygons),
             controls_median = median(z$n_controls), controls_iqr = iqr(z$n_controls), stacks_1_control = sum(z$n_controls == 1),
             stacks_controls_le_treated = sum(z$n_controls <= z$n_treated_polygons), episodes = length(unique(z$episode_id))) }))
wr(size, "sample-check-tier2-sizing.csv")
bc <- aggregate(cbind(records = 1, displacement = displacement) ~ tier + country, recs[recs$in_main, ], sum)
bc$controls_median <- mapply(function(t, c) median(recs$n_controls[recs$in_main & recs$tier == t & recs$country == c]), bc$tier, bc$country)
wr(bc[order(bc$tier, -bc$displacement), ], "sample-check-tier2-by-country.csv")
wr(aggregate(cbind(records = 1, displacement = displacement) ~ tier + hazard, recs[recs$in_main, ], sum), "sample-check-tier2-by-hazard.csv")
lost <- recs[!recs$in_main & recs$e0 <= as.Date("2025-11-30"), ]
wr(aggregate(cbind(records = 1, displacement = displacement) ~ tier + country, lost[lost$n_treated_polygons > 0 & lost$n_controls == 0, ], sum),
   "sample-check-tier2-no-clean-control-by-country.csv")
# Tier 2a records: treated polygons and their baseline reporting
ra <- recs[recs$tier == "2a", c("event_ID", "country", "storms", "e0", "displacement", "max_wind", "n_polygons", "n_treated_polygons", "n_controls", "in_main",
                                 "n_storms", "compound", "onset_storm", "peak_storm", "peak_storm_first_day", "onset_spread_days", "n_stacks", "n_stacks_main")]
ra$median_baseline_reporting <- as.vector(tapply(trep$baseline_reported_share, trep$event_ID, median)[ra$event_ID])
ra$max_wind <- round(ra$max_wind, 1)
wr(ra[order(-ra$displacement), ], "sample-check-tier2-2a-records.csv")
# Size classes by tier and hazard: all records with Meta polygons vs main samples
recs$size_class <- cut(recs$displacement, c(-Inf, 999, 9999, 99999, Inf), labels = c("< 1k", "1k-9.9k", "10k-99.9k", ">= 100k"))
sc_all <- aggregate(cbind(records = 1, displacement = displacement) ~ tier + hazard + size_class, recs, sum)
sc_main <- aggregate(cbind(records_main = 1, displacement_main = displacement) ~ tier + hazard + size_class, recs[recs$in_main, ], sum)
scl <- merge(sc_all, sc_main, all.x = TRUE); scl[is.na(scl)] <- 0
wr(scl[order(scl$tier, scl$hazard, scl$size_class), ], "sample-check-tier2-size-class.csv")
wr(cov, "sample-check-tier2-buffer-coverage.csv")
wr(data.frame(measure = c("Tier 2a records with exposure rows", "Tier 2a treated event-polygons (cell-centre rule)",
                          "footprint-intersecting polygons without a cell centre (flagged, not treated)",
                          "of which polygons smaller than 100 km2", "Tier 2a records gaining a flagged polygon"),
              value = c(length(unique(ta$event_ID)), nrow(ta), nrow(small), sum(small$area_km2 < 100, na.rm = TRUE),
                        length(unique(rs$s2b_event_ID[paste(rs$IBTrACS_ID, rs$ISO3) %in% paste(small$IBTrACS_ID, small$country)])))),
   "sample-check-tier2-2a-cell-centre-check.csv")

# ---- Overlap with Tier 1 ---------------------------------------------------------------------
ms <- read.csv(s2("main-sample.csv")); t1 <- ms[ms$in_main, c("event_ID", "gadm_id", "e0")]; t1$e0 <- as.Date(t1$e0)
t2m <- merge(tr[tr$event_ID %in% recs$event_ID[recs$in_main], ], trep[trep$reporting_ok, c("event_ID", "gadm_id")])
ov <- merge(t2m, t1, by = "gadm_id", suffixes = c("_t2", "_t1"))
ov <- ov[abs(as.numeric(ov$e0_t2 - ov$e0_t1)) <= P$pre_days + P$post_days, ]
# Tier 1 controls contaminated by cyclone footprints or province records (ii, iii)
t1st <- aggregate(e0 ~ event_ID, t1, min); t1st$s <- t1st$e0 - P$pre_days
t1st$e <- aggregate(e0 ~ event_ID, t1, max)$e0[match(t1st$event_ID, aggregate(e0 ~ event_ID, t1, max)$event_ID)] + P$post_days
dbWriteTable(con, "t1st", t1st, overwrite = TRUE)
q("CREATE TABLE t1c AS SELECT c.event_ID, c.gadm_id FROM read_parquet('%s') c
   WHERE c.baseline_reported_share >= %f AND c.event_ID IN (SELECT event_ID FROM t1st)",
  dd_sql_path(s2("stack-controls.parquet")), P$reporting_threshold)
t1hit <- g("SELECT DISTINCT c.event_ID, c.gadm_id, x.source FROM t1c c JOIN t1st s USING (event_ID)
            JOIN contam x ON x.gadm_id = c.gadm_id AND x.c0 <= s.e AND x.c1 >= s.s WHERE x.source <> 'place'")
n1 <- g("SELECT event_ID, count(*) AS n FROM t1c GROUP BY 1")
lost1 <- aggregate(gadm_id ~ event_ID, unique(t1hit[, c("event_ID", "gadm_id")]), length)
lost1$n <- n1$n[match(lost1$event_ID, n1$event_ID)]
wr(data.frame(measure = c("Tier 2 main event-polygons that are also Tier 1 main treated polygons within 70 days",
                          "Tier 2 main records involved", "Tier 1 main records involved",
                          "Tier 1 main records (stacks)", "Tier 1 clean control rows", "Tier 1 control rows inside a cyclone footprint or Tier 2b province during the stack window",
                          "  of which cyclone", "  of which province", "Tier 1 stacks with >= 1 such control", "Tier 1 stacks left without any control if they are removed",
                          "Tier 1 records left without any control, Peru"),
              value = c(nrow(ov), length(unique(ov$event_ID_t2)), length(unique(ov$event_ID_t1)),
                        nrow(n1), sum(n1$n), nrow(unique(t1hit[, c("event_ID", "gadm_id")])),
                        sum(t1hit$source == "cyclone"), sum(t1hit$source == "province"), nrow(lost1), sum(lost1$gadm_id >= lost1$n),
                        sum(lost1$gadm_id >= lost1$n & ms$country[match(lost1$event_ID, ms$event_ID)] %in% "PER"))),
   "sample-check-tier2-overlap-tier1.csv")

# ---- Unit window means -------------------------------------------------------------------------
# Each stack on its own dates: a Tier 2a cohort's treated polygons and controls share its onset
# day; a Tier 2b stack uses the record's day 0.
dbWriteTable(con, "stk_main", data.frame(stack_id = stk$stack_id, e0 = stk$e0_stack)[stk$in_main, ], overwrite = TRUE)
dbWriteTable(con, "trep_ok", trep[trep$reporting_ok, c("event_ID", "gadm_id")], overwrite = TRUE)
q("CREATE OR REPLACE TABLE units AS
   SELECT t.stack_id, t.event_ID, t.gadm_id, 1 AS treated, s.e0 FROM trt t JOIN trep_ok USING (event_ID, gadm_id) JOIN stk_main s USING (stack_id)
   UNION ALL SELECT c.stack_id, c.event_ID, c.gadm_id, 0, s.e0 FROM ctl c JOIN stk_main s USING (stack_id)")
uw <- g("
  SELECT u.stack_id, u.event_ID, u.gadm_id, u.treated,
         CASE WHEN m.ds - u.e0 <= -8 THEN 'ref' WHEN m.ds - u.e0 <= 6 THEN 'w1' ELSE 'w2' END AS win,
         avg(b0) AS b0, avg(b0_10) AS b0_10, avg(b10_100) AS b10_100, avg(b100p) AS b100p, count(*) AS n_days,
         stddev_samp(b0) AS sd_b0, stddev_samp(b0_10) AS sd_b0_10, stddev_samp(b10_100) AS sd_b10_100, stddev_samp(b100p) AS sd_b100p
  FROM units u JOIN mdm m ON m.gadm_id = u.gadm_id AND m.ds BETWEEN u.e0 - 28 AND u.e0 + 20 AND NOT (m.ds - u.e0 BETWEEN -7 AND -1)
  WHERE u.treated = 0 OR m.ds - u.e0 <= -8
  GROUP BY ALL")
uw <- uw[order(uw$stack_id, uw$gadm_id, uw$win), ]
dbWriteTable(con, "uw", uw, overwrite = TRUE)
q("COPY (SELECT * FROM uw ORDER BY stack_id, gadm_id, win) TO '%s' (FORMAT parquet, COMPRESSION zstd)", dd_sql_path(dd_parquet_target(out("unit-changes.parquet"))))
dd_parquet_publish(out("unit-changes.parquet"))
dd_log("done: ", sum(recs$in_main), " Tier 2 records in the main samples")
