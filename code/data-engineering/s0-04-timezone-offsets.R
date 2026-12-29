# Stage 0 · Time-zone offsets between event locations and Meta's Pacific day.
#
# Meta's `ds` is a calendar day in Pacific Time; IDMC dates are local. For each
# location we look up its IANA time zone from its coordinates and compute, on the
# event date, how many hours local time is ahead of Pacific Time (DST-aware).
#
# Rule: local day D is mapped to the Pacific day that holds
# most of its hours. If local time is more than 12 h ahead, most of local day D
# falls on Pacific day D-1, so `pacific_shift = -1`; otherwise 0. Exactly 12 h is
# a tie, kept at 0 and flagged. `pacific_shift_alt` gives the other day for the
# ±1 robustness check.
#
# Reads the 2023 test extract of IDMC records, which is not supplied; s1-10 applies the same
# rule to the full series.
# Writes output/validation/event-meta-join/stage0/:
#   timezone-offsets-by-location.csv   one row per IDMC location (fid)
#   timezone-offsets-by-country.csv    country summary (zones, offset range, shift)
# Run: Rscript code/data-engineering/s0-04-timezone-offsets.R

source(here::here("code", "R", "paths.R"))
source(here::here("code", "R", "pipeline-config.R"))

ev <- read.csv(dd_test_extract("s1-events-covariates_2022-12_2023-12.csv"), encoding = "UTF-8")
ev$date <- as.Date(ev$date)
ev$iso3 <- dd_iso3(ev$Country)

ev$tz <- suppressWarnings(lutz::tz_lookup_coords(ev$lat, ev$lon, method = "accurate", warn = FALSE))

# offsets through clock/tzdb (dd_hours_ahead_of_pacific), at local noon of the event date
ev$hours_ahead_of_pacific <- dd_hours_ahead_of_pacific(ev$date, ev$tz, at = "local_noon")

ev$pacific_shift     <- ifelse(ev$hours_ahead_of_pacific > 12, -1L, 0L)
ev$tie_12h           <- ev$hours_ahead_of_pacific == 12
ev$pacific_shift_alt <- ifelse(ev$pacific_shift == -1L, 0L, -1L)
ev$share_local_day_on_pacific_prev <- pmin(pmax(ev$hours_ahead_of_pacific, 0), 24) / 24

by_loc <- ev[, c("fid", "event_ID", "Country", "iso3", "lat", "lon", "date", "tz",
                 "hours_ahead_of_pacific", "share_local_day_on_pacific_prev",
                 "pacific_shift", "pacific_shift_alt", "tie_12h")]
chk_dir <- dd_check_dir("stage0")
write.csv(by_loc, file.path(chk_dir, "timezone-offsets-by-location.csv"), row.names = FALSE)

by_country <- do.call(rbind, lapply(split(by_loc, by_loc$iso3), function(d) {
  data.frame(iso3 = d$iso3[1], country = d$Country[1], locations = nrow(d),
             time_zones = length(unique(na.omit(d$tz))),
             zones = paste(sort(unique(na.omit(d$tz))), collapse = "; "),
             min_hours_ahead = min(d$hours_ahead_of_pacific, na.rm = TRUE),
             max_hours_ahead = max(d$hours_ahead_of_pacific, na.rm = TRUE),
             share_shift_minus1 = round(mean(d$pacific_shift == -1L, na.rm = TRUE), 3),
             shift_varies_within_country = length(unique(d$pacific_shift)) > 1,
             ties_12h = sum(d$tie_12h, na.rm = TRUE),
             tz_missing = sum(is.na(d$tz)))
}))
write.csv(by_country, file.path(chk_dir, "timezone-offsets-by-country.csv"), row.names = FALSE)

dd_log(nrow(by_loc), " locations; zone missing for ", sum(is.na(by_loc$tz)),
       "; shift -1 for ", sum(by_loc$pacific_shift == -1L, na.rm = TRUE),
       "; countries where the shift varies: ", sum(by_country$shift_varies_within_country),
       "; 12 h ties: ", sum(by_loc$tie_12h, na.rm = TRUE))
