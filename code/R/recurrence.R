# Recurrence under uncertain neighbour onsets. Tier 1 Local records only. The coded class
# (rec_same_365_100 > 0) counts same-hazard neighbours that started 31-365 days before the focal
# start date. Its neighbour definition is the export's own:
#   - neighbours: core-hazard (in_core) records whose Geolocation.Type is Local, with a
#     representative point and a usable displayed start date; Wave action is not core;
#   - same hazard: export_hazard_stage1;
#   - distance: any representative point of the neighbour within 100 km (inclusive) of any point
#     of the focal record, great circle with Earth radius 6371.0088 km; cross-border allowed;
#   - each distinct s2b_event_ID counted once; the focal record excluded;
#   - dates: displayed start dates (start_date), not Pacific days.
# The export's neighbour pool covers 2008-2025, but this export holds only records starting on
# or after 01-12-2022 (dd_recurrence_export_start). Here, over the lookback L = [t - 365, t - 31]
# (inclusive), a neighbour's onset is the one-day interval [s, s], or [s, e] for a whole-month
# record. Recurrence is
#   possible if any neighbour's interval intersects L, and
#   certain  if any neighbour's interval lies wholly inside L.
# recurrence_uncertain = possible but not certain. A record whose lookback starts before the
# export (t - 365 < 01-12-2022) and has no certain neighbour in the export cannot be classified
# from it (status "needs records before 01-12-2022"); a whole-month span that starts
# before 01-12-2022 and runs into a lookback is also invisible in the export.
dd_recurrence_export_start <- as.Date("2022-12-01")

dd_haversine_km <- function(a1, o1, a2, o2, R = 6371.0088) {
  r <- pi / 180; h <- sin((a2 - a1) * r / 2)^2 + cos(a1 * r) * cos(a2 * r) * sin((o2 - o1) * r / 2)^2
  2 * R * asin(pmin(1, sqrt(h)))
}

# The export's neighbour table: one row per mapped location of a pool record.
#   ev: s2b_event_ID, start_date, end_date (Date), Geolocation.Type, in_core, export_hazard_stage1
#   pl: s2b_event_ID, lat, lon (representative point)
dd_recurrence_pool <- function(ev, pl) {
  ok <- ev$Geolocation.Type %in% "Local" & ev$in_core %in% c(TRUE, "True", "TRUE") & !is.na(ev$start_date) & !is.na(ev$export_hazard_stage1)
  p <- merge(pl[!is.na(pl$lat) & !is.na(pl$lon), c("s2b_event_ID", "lat", "lon")],
             ev[ok, c("s2b_event_ID", "start_date", "end_date", "export_hazard_stage1")], by = "s2b_event_ID")
  p$whole_month <- dd_whole_month(p$start_date, p$end_date)
  p$s <- p$start_date; p$e <- ifelse(p$whole_month, p$end_date, p$start_date); class(p$e) <- "Date"
  p
}

# Same-hazard neighbours within 100 km whose onset interval intersects the lookback of each focal
# record (one row per focal record and distinct neighbour record). foc: s2b_event_ID, t (Date),
# hazard, lat, lon (one row per mapped focal location).
dd_recurrence_pairs <- function(foc, pool, km = 100, lo = 365L, hi = 31L) {
  out <- list()
  for (h in unique(foc$hazard)) {
    f <- foc[foc$hazard == h, ]; q <- pool[pool$export_hazard_stage1 == h, ]
    if (!nrow(f) || !nrow(q)) next
    for (id in unique(f$s2b_event_ID)) {
      fi <- f[f$s2b_event_ID == id, ]; t <- fi$t[1]
      qi <- q[q$s2b_event_ID != id & q$s <= t - hi & q$e >= t - lo, ]          # intersects L
      if (!nrow(qi)) next
      near <- vapply(seq_len(nrow(qi)), function(j) any(dd_haversine_km(fi$lat, fi$lon, qi$lat[j], qi$lon[j]) <= km), logical(1))
      qi <- qi[near, ]
      if (!nrow(qi)) next
      qi <- qi[!duplicated(qi$s2b_event_ID), ]
      out[[length(out) + 1]] <- data.frame(s2b_event_ID = id, t = t, neighbour = qi$s2b_event_ID, s = qi$s, e = qi$e, whole_month = qi$whole_month,
                                           by_start = qi$s >= t - lo & qi$s <= t - hi,                        # the coded count's rule
                                           certain = qi$s >= t - lo & qi$e <= t - hi)
    }
  }
  if (!length(out)) return(data.frame(s2b_event_ID = character(), t = as.Date(character()), neighbour = character(), s = as.Date(character()),
                                      e = as.Date(character()), whole_month = logical(), by_start = logical(), certain = logical()))
  do.call(rbind, out)
}

# Status per focal record: "certain", "possible, not certain" (flagged), "none", or
# "needs records before 01-12-2022". n_by_start reproduces the coded count where the lookback lies
# inside the export.
dd_recurrence_status <- function(ids, t, pairs, export_start = dd_recurrence_export_start) {
  n_by <- tapply(pairs$by_start, pairs$s2b_event_ID, sum); n_c <- tapply(pairs$certain, pairs$s2b_event_ID, sum)
  n_p <- table(pairs$s2b_event_ID)
  z <- function(x) { y <- as.integer(x[ids]); y[is.na(y)] <- 0L; y }
  d <- data.frame(s2b_event_ID = ids, t = t, n_by_start = z(n_by), n_certain = z(n_c), n_possible = z(n_p),
                  lookback_in_export = t - 365L >= export_start)
  d$recurrence_status <- ifelse(d$n_certain > 0, "certain",
                          ifelse(!d$lookback_in_export, "needs records before 01-12-2022",
                          ifelse(d$n_possible > 0, "possible, not certain", "none")))
  d$recurrence_uncertain <- d$recurrence_status == "possible, not certain"
  d
}

# The export's events and mapped locations, as dd_recurrence_pool() and the focal table need them.
dd_recurrence_inputs <- function() {
  con <- dd_duckdb(); on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  ev <- DBI::dbGetQuery(con, sprintf("SELECT s2b_event_ID, TRY_CAST(start_date AS DATE) AS start_date, TRY_CAST(end_date AS DATE) AS end_date,
                                             \"Geolocation.Type\", in_core, export_hazard_stage1, TRY_CAST(rec_same_365_100 AS INTEGER) AS rec_same_365_100
                                      FROM read_csv('%s', all_varchar = true)", dd_sql_path(dd_idmc_full("events.csv.gz"))))
  pl <- DBI::dbGetQuery(con, sprintf("SELECT s2b_event_ID, TRY_CAST(approved_representative_lat AS DOUBLE) AS lat,
                                             TRY_CAST(approved_representative_lon AS DOUBLE) AS lon
                                      FROM read_csv('%s', all_varchar = true)", dd_sql_path(dd_idmc_full("places.csv.gz"))))
  list(ev = ev[!duplicated(ev$s2b_event_ID), ], pl = pl)
}

# Everything for a set of focal records: status per record and the neighbour pairs. Stops if the
# start-date count does not reproduce the coded rec_same_365_100 wherever the lookback lies
# inside the export.
dd_recurrence <- function(ids) {
  X <- dd_recurrence_inputs(); ev <- X$ev
  pool <- dd_recurrence_pool(ev, X$pl)
  m <- match(ids, ev$s2b_event_ID)
  foc <- merge(X$pl[!is.na(X$pl$lat) & !is.na(X$pl$lon), ], data.frame(s2b_event_ID = ids, t = ev$start_date[m], hazard = ev$export_hazard_stage1[m]),
               by = "s2b_event_ID")
  pr <- dd_recurrence_pairs(foc, pool)
  st <- dd_recurrence_status(ids, ev$start_date[m], pr)
  missing_point <- !ids %in% foc$s2b_event_ID
  st$recurrence_status[missing_point] <- "unclassified: no representative focal point"
  st$recurrence_uncertain[missing_point] <- NA
  st$rec_same_365_100 <- ev$rec_same_365_100[m]
  i <- !missing_point & st$lookback_in_export & !is.na(st$rec_same_365_100)
  bad <- sum(st$n_by_start[i] != st$rec_same_365_100[i])
  if (bad) stop("Recurrence: the start-date count differs from rec_same_365_100 for ", bad, " of ", sum(i),
                " records whose lookback lies inside the export; nothing reported.", call. = FALSE)
  list(status = st, pairs = pr[order(pr$s2b_event_ID, pr$neighbour), ])
}
