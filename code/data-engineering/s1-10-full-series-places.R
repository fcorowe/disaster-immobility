# Stage 1 (full series) · Locations named in IDMC records, from the IDMC export.
#
#   - locations: `precision_level` of the export;
#   - dates: observed day accuracy, or a day date inferred from the IDMC title
#     (`start_date_accuracy_inferred == "Day"`);
#   - history counts (`rec_`, `conc_`, `lr_density_100`) and event-footprint
#     characteristics (`export_primary_*`) are the export's values.
#
# Main sample, applied in this order; the first failing rule is the
# location's `exclusion_reason`:
#   1. Local record (`Geolocation.Type == "Local"`)
#   2. core hazard (Wave action is a sensitivity hazard)
#   3. eligible outcome (no stock-only or missing flow)
#   4. day date, observed or inferred; start date by 30 Nov 2025 (December
#      2025 is kept as a robustness flag, `in_robust_dec2025`)
#   5. location at district level or finer (dd_full$main_precision)
#   6. unit identity not flagged as uncertain
#   7. coordinate is the location's own point, not its parent's (`parent_fallback`)
#   8. not a geocoder default: a coordinate carrying different location names and
#      different units anywhere in the export; the same location across
#      events is kept.
# Sensitivity flags are kept for: settlements with unverified units, observed-day
# dates only.
#
# Writes (outside Git) intermediate-data/event-meta-join/stage1-full/places.csv
#                      intermediate-data/event-meta-join/stage1-full/events.csv
# and checks           output/validation/event-meta-join/stage1-full/
# Run: Rscript code/data-engineering/s1-10-full-series-places.R

source(here::here("code", "R", "paths.R"))
source(here::here("code", "R", "pipeline-config.R"))
source(here::here("code", "R", "gadm.R"))

con <- dd_duckdb()
rd <- function(f, cols) dbGetQuery(con, sprintf(
  "SELECT %s FROM read_csv('%s', all_varchar = true, header = true)",
  paste0('"', cols, '"', collapse = ", "), dd_sql_path(dd_idmc_full(f))))

p <- rd("places.csv.gz", c(
  "s2b_event_ID", "place_id", "place_order", "ISO3", "Country", "hazard", "in_core",
  "Geolocation.Type", "eligible_outcome", "start_date", "start_date_accuracy_observed",
  "start_date_accuracy_inferred", "place_name", "parent_context", "precision_level",
  "unit_identity_uncertain", "coord_source", "spatial_kind", "spatial_unit_id",
  "approved_representative_lat", "approved_representative_lon", "number_of_places",
  "event_ID", "raw_idmc_location_string", "polygon_id"))
ev_cols <- c("s2b_event_ID", "event_ID", "idmc_event_id", "ISO3", "Country", "hazard",
             "Geolocation.Type", "start_date", "start_date_accuracy_observed",
             "start_date_accuracy_inferred", "Displacement", "number_of_places",
             "eligible_outcome", "in_core", "export_exposure_status", "export_education_uses_2023",
             "rec_same_365_100", "rec_diff_365_100", "conc_same_30_100", "conc_diff_30_100",
             "lr_density_100")
ev_all <- dbGetQuery(con, sprintf("SELECT * FROM read_csv('%s', all_varchar = true, header = true) LIMIT 0",
                                  dd_sql_path(dd_idmc_full("events.csv.gz"))))
mod_cols <- grep("^export_primary_", names(ev_all), value = TRUE)
ev <- rd("events.csv.gz", c(ev_cols, mod_cols))
dbDisconnect(con, shutdown = TRUE)
dd_log(nrow(ev), " records, ", nrow(p), " locations read from the export")

tf <- function(x) toupper(x) %in% c("TRUE", "T", "1")
p$lat <- as.numeric(p$approved_representative_lat)
p$lon <- as.numeric(p$approved_representative_lon)
p$date <- as.Date(p$start_date)
p$day_basis <- ifelse(p$start_date_accuracy_observed %in% "Day", "observed",
                ifelse(p$start_date_accuracy_inferred %in% "Day", "inferred", NA))

# ---- Geocoder defaults (shared coordinates) ------------------------------
# One coordinate that carries different location names and different units is a
# default point, not a location. Names are compared after normalisation; locations
# with the same unit id are the same location even if spelt differently.
p$coord_key <- sprintf("%.5f,%.5f", p$lat, p$lon)
p$name_key  <- dd_norm_name(gsub("\\b(district|region|province|county|city|municipality|regency|kabupaten|kota)\\b",
                                 "", tolower(p$place_name)))
p$unit_key  <- ifelse(is.na(p$spatial_unit_id) | p$spatial_unit_id == "", paste0("name:", p$name_key), p$spatial_unit_id)
sh <- aggregate(cbind(n_names = name_key, n_units = unit_key) ~ coord_key, data = p,
                FUN = function(x) length(unique(x)))
sh$n_places <- as.vector(table(p$coord_key)[sh$coord_key])
p <- merge(p, sh, by = "coord_key", all.x = TRUE)
p$geocoder_default <- p$n_names > 1 & p$n_units > 1
p$shared_same_place <- p$n_places > 1 & !p$geocoder_default

# ---- Main-sample rules ------------------------------------------------------------
rules <- list(
  "not a Local record"            = !(p$Geolocation.Type %in% "Local"),
  "not a core hazard"             = !tf(p$in_core),
  "not an eligible outcome"       = !tf(p$eligible_outcome),
  "no day date"                   = is.na(p$day_basis),
  "after the main window (Dec 2025)" = !is.na(p$date) & p$date > dd_full$main_event_end,
  "location coarser than district" = !(p$precision_level %in% c(dd_full$main_precision, dd_full$sens_precision)),
  "settlement unit unverified"    = p$precision_level %in% dd_full$sens_precision,
  "unit identity uncertain"       = tf(p$unit_identity_uncertain),
  "coordinate is the parent's"    = p$coord_source %in% dd_full$excluded_coord_sources,
  "geocoder default coordinate"   = p$geocoder_default,
  "no coordinate"                 = is.na(p$lat) | is.na(p$lon)
)
p$exclusion_reason <- NA_character_
for (r in names(rules)) p$exclusion_reason[is.na(p$exclusion_reason) & rules[[r]]] <- r
p$in_main <- is.na(p$exclusion_reason)
# December 2025 robustness sample: locations that fail only the window cut-off.
others <- setdiff(names(rules), "after the main window (Dec 2025)")
p$in_robust_dec2025 <- rules[["after the main window (Dec 2025)"]] & !Reduce(`|`, rules[others])
# Sensitivity samples: unverified settlements (otherwise eligible) and observed-day only.
p$in_sens_settlement <- p$exclusion_reason %in% "settlement unit unverified"
p$in_main_observed_day <- p$in_main & p$day_basis %in% "observed"
p$hazard_specific <- p$hazard != "Extreme temperature"   # not in hazard-specific results

# ---- Pacific day per location ------------------------------------------------------
use <- p$in_main | p$in_sens_settlement | p$in_robust_dec2025
p$tz <- NA_character_
p$tz[use] <- suppressWarnings(lutz::tz_lookup_coords(p$lat[use], p$lon[use], method = "accurate", warn = FALSE))
p$hours_ahead_of_pacific <- NA_real_
p$hours_ahead_of_pacific[use] <- dd_hours_ahead_of_pacific(p$date[use], p$tz[use], at = "local_noon")   # clock/tzdb
p$pacific_shift <- ifelse(p$hours_ahead_of_pacific > 12, -1L, 0L)
p$e0 <- p$date + p$pacific_shift              # event day on Meta's Pacific calendar

# ---- Event table: history counts and moderators (export values) ------------------------
num <- c("Displacement", "number_of_places", "rec_same_365_100", "rec_diff_365_100",
         "conc_same_30_100", "conc_diff_30_100", "lr_density_100",
         setdiff(mod_cols, grep("(_year|_series|_basis|_action|_month|_epoch|_hold_2023|_flag)$", mod_cols, value = TRUE)))
for (v in intersect(num, names(ev))) ev[[v]] <- suppressWarnings(as.numeric(ev[[v]]))
# History counts are used for Local records only.
hist <- c("rec_same_365_100", "rec_diff_365_100", "conc_same_30_100", "conc_diff_30_100", "lr_density_100")
ev[!(ev$Geolocation.Type %in% "Local"), hist] <- NA
main_ev <- aggregate(cbind(main_places = in_main, sens_places = in_sens_settlement) ~ s2b_event_ID, data = p, FUN = sum)
ev <- merge(ev, main_ev, by = "s2b_event_ID", all.x = TRUE)
ev$main_places[is.na(ev$main_places)] <- 0
ev$in_main <- ev$main_places > 0
ev$year <- as.integer(substr(ev$start_date, 1, 4))

out_dir <- dd_stage_dir("stage1-full", "places.csv")
keep <- c("s2b_event_ID", "event_ID", "place_id", "place_order", "ISO3", "Country", "hazard",
          "Geolocation.Type", "date", "day_basis", "e0", "pacific_shift", "hours_ahead_of_pacific", "tz",
          "place_name", "parent_context", "precision_level", "coord_source", "spatial_kind",
          "spatial_unit_id", "polygon_id", "lat", "lon", "n_places", "n_names", "n_units", "geocoder_default",
          "shared_same_place", "unit_identity_uncertain", "exclusion_reason", "in_main",
          "in_sens_settlement", "in_main_observed_day", "in_robust_dec2025", "hazard_specific")
write.csv(p[order(p$s2b_event_ID, as.integer(p$place_order)), keep], out_dir, row.names = FALSE)
write.csv(ev, dd_stage_dir("stage1-full", "events.csv"), row.names = FALSE)

# ---- Checks (counts only, no coordinates) ------------------------------------
chk <- dd_check_dir("stage1-full")
steps <- data.frame(rule = names(rules), places_excluded = as.vector(table(factor(p$exclusion_reason, levels = names(rules)))))
steps <- rbind(steps, data.frame(rule = "main sample", places_excluded = NA))
steps$places_remaining <- nrow(p) - cumsum(c(steps$places_excluded[-nrow(steps)], 0))
steps$places_remaining[nrow(steps)] <- sum(p$in_main)
write.csv(steps, file.path(chk, "main-sample-rules.csv"), row.names = FALSE)

# Funnel: records, locations, events and countries left after each rule, overall and by year
# and hazard. A record without a mapped location has no location row; it is counted at the start
# and leaves at rule 0.
ev$year <- as.integer(substr(ev$start_date, 1, 4))
p$year <- as.integer(format(as.Date(p$date), "%Y"))
p$rule_k <- match(p$exclusion_reason, names(rules)); p$rule_k[is.na(p$rule_k)] <- length(rules) + 1L
funnel_for <- function(pp, ee) {
  out <- data.frame(step = 0L, rule = "export (all records)", records = nrow(ee), places = nrow(pp),
                    countries = length(unique(ee$ISO3)))
  out <- rbind(out, data.frame(step = 0L, rule = "records with a mapped location",
                               records = length(unique(pp$s2b_event_ID)), places = nrow(pp),
                               countries = length(unique(pp$ISO3))))
  for (k in seq_along(rules)) {
    left <- pp[pp$rule_k > k, ]
    out <- rbind(out, data.frame(step = k, rule = paste("after:", names(rules)[k]), records = length(unique(left$s2b_event_ID)),
                                 places = nrow(left), countries = length(unique(left$ISO3))))
  }
  out
}
fun <- funnel_for(p, ev); fun$group <- "all"
for (y in sort(unique(ev$year))) { f <- funnel_for(p[p$year == y, ], ev[ev$year == y, ]); f$group <- paste("year", y); fun <- rbind(fun, f) }
for (h in sort(unique(ev$hazard))) { f <- funnel_for(p[p$hazard == h, ], ev[ev$hazard == h, ]); f$group <- paste("hazard", h); fun <- rbind(fun, f) }
names(fun)[names(fun) == "records"] <- "records_events"
write.csv(fun[, c("group", "step", "rule", "records_events", "places", "countries")],
          file.path(chk, "funnel-by-rule.csv"), row.names = FALSE)

# Late-2025 completeness: records per start month (all records; Local; main sample).
ev$month <- substr(ev$start_date, 1, 7)
mon <- do.call(rbind, lapply(split(ev, ev$month), function(d) data.frame(
  month = d$month[1], records = nrow(d), local_records = sum(d$Geolocation.Type %in% "Local"),
  local_day_dated = sum(d$Geolocation.Type %in% "Local" & (d$start_date_accuracy_observed %in% "Day" | d$start_date_accuracy_inferred %in% "Day")),
  main_events = sum(d$in_main))))
write.csv(mon, file.path(chk, "records-by-month.csv"), row.names = FALSE)

# Records with missing history counts (no representative point), Local records, by year,
# country and hazard.
ms <- ev[ev$Geolocation.Type %in% "Local", ]
ms$missing_counts <- ms$export_exposure_status %in% "missing_approved_point"
miss_tab <- aggregate(cbind(local_records = 1, missing_counts = missing_counts) ~ year + ISO3 + hazard, data = ms, FUN = sum)
miss_tab <- miss_tab[miss_tab$missing_counts > 0, ]
miss_tab$share_missing <- round(miss_tab$missing_counts / miss_tab$local_records, 3)
write.csv(miss_tab[order(miss_tab$year, -miss_tab$missing_counts), ], file.path(chk, "missing-history-counts.csv"), row.names = FALSE)
miss_year <- aggregate(cbind(local_records = 1, missing_counts = missing_counts) ~ year, data = ms, FUN = sum)
miss_year$share_missing <- round(miss_year$missing_counts / miss_year$local_records, 3)
write.csv(miss_year, file.path(chk, "missing-history-counts-by-year.csv"), row.names = FALSE)

yr <- function(d) as.integer(substr(as.character(d), 1, 4))
p$year <- yr(p$date)
by_year <- do.call(rbind, lapply(split(p, p$year), function(d) data.frame(
  year = d$year[1], places = nrow(d), main_places = sum(d$in_main),
  main_events = length(unique(d$s2b_event_ID[d$in_main])),
  main_countries = length(unique(d$ISO3[d$in_main])),
  main_inferred_day = sum(d$in_main & d$day_basis %in% "inferred"),
  sens_settlement_places = sum(d$in_sens_settlement))))
write.csv(by_year, file.path(chk, "main-sample-by-year.csv"), row.names = FALSE)

by_haz <- as.data.frame.matrix(table(p$hazard[p$in_main], p$year[p$in_main]))
by_haz <- cbind(hazard = rownames(by_haz), by_haz, total = rowSums(by_haz))
write.csv(by_haz, file.path(chk, "main-places-by-hazard-year.csv"), row.names = FALSE)

by_prec <- as.data.frame(table(precision_level = p$precision_level, in_main = p$in_main))
write.csv(by_prec[by_prec$Freq > 0, ], file.path(chk, "places-by-precision.csv"), row.names = FALSE)

shared <- data.frame(
  measure = c("locations at a coordinate shared with another location row",
              "  of which geocoder defaults (different names and units)",
              "  of which the same location across events",
              "main-sample locations at a shared coordinate (same location, kept)",
              "locations excluded as geocoder defaults (rule 8, after rules 1-7)"),
  places = c(sum(p$n_places > 1), sum(p$geocoder_default), sum(p$shared_same_place),
             sum(p$in_main & p$shared_same_place), sum(p$exclusion_reason %in% "geocoder default coordinate")))
write.csv(shared, file.path(chk, "shared-coordinates-summary.csv"), row.names = FALSE)

by_country <- do.call(rbind, lapply(split(p[p$in_main, ], p$ISO3[p$in_main]), function(d) data.frame(
  iso3 = d$ISO3[1], main_places = nrow(d), main_events = length(unique(d$s2b_event_ID)),
  first_date = min(d$date), last_date = max(d$date))))
write.csv(by_country, file.path(chk, "main-sample-by-country.csv"), row.names = FALSE)

tz_tab <- data.frame(measure = c("main locations", "time zone missing", "Pacific shift -1", "Pacific shift 0"),
                     places = c(sum(p$in_main), sum(p$in_main & is.na(p$tz)),
                                sum(p$in_main & p$pacific_shift %in% -1L), sum(p$in_main & p$pacific_shift %in% 0L)))
write.csv(tz_tab, file.path(chk, "pacific-shift-summary.csv"), row.names = FALSE)

dd_log("Main sample: ", sum(p$in_main), " locations, ", sum(ev$in_main), " events, ",
       length(unique(p$ISO3[p$in_main])), " countries")
