# The named-location sample (Tier 1).
# No estimation: sample construction, funnel and selection diagnostics only.
#
# 1. Homonyms, that is, locations that share the name of a province: applies the classification in
#    output/validation/event-meta-join/stage2-full/tier1r-homonym-final.csv (made by hand from IDMC
#    wording and parent geography only; no displacement or Meta data). The file holds IDMC record
#    identifiers and is not supplied. One row per area-record pair checked; columns used:
#    s2b_event_ID, current_gadm_id, class, reassign_to, adm1_units, ISO3, hazard, e0. Classes:
#      verified local  -> kept (some with the treated polygon reassigned to the named location);
#      province-only   -> the polygon leaves Tier 1 (the record leaves if it has no other location);
#                         its ADM1 unit(s) join the clean-control exclusion (iii) and are listed
#                         for Tier 2b;
#      unresolved      -> kept and flagged (none remain).
# 2. Clean-control rule: besides rule (i) (no location within 100 km), Tier 1 controls must be free, during the stack
#    window [min e0 - 28, max e0 + 42], of
#      (ii)  a linked cyclone footprint (cell-centre polygons of every linked storm), and
#      (iii) a Tier 2b province (every polygon of the ADM1 unit of a province-level record).
#    Main rule: each exposure padded 56 days before and 70 after. Sensitivity:
#    unpadded, i.e. the exposure days themselves (cyclone first to last active day; the province
#    record's day 0) intersect the stack window.
#    Reassigned polygons add rule (i) exclusions: polygons within 100 km of the new polygon
#    during the location's window +- 28 days.
# 3. Diagnostics (checks): funnel; controls under rule (i) alone and under the full rule on identical retained stacks (counts,
#    baseline reporting and reference-window control means, no treated outcomes); dropped stacks
#    by country, hazard and recurrence with treated weight; concurrent (ii)/(iii) exposure of
#    treated polygons (flagged, not removed).
# 4. Whole-month dates: records whose original start date is the first of a month
#    and whose non-missing end date is the last day of that or a later month leave Tier 1 as
#    treated stacks, after the homonym actions. They
#    stay as exposure: Tier 2b provinces come from sample-check-tier2/exposure-register.csv (written by
#    s2t-01 before its treated stacks are filtered), whole-month ones over [start - 56, end + 70]
#    (unpadded: [start, end]); the export locations of every excluded record (Tier 1 and Tier 2b)
#    exclude polygons within 100 km over [day - 56, day + span + 70] (rule (i) margins, extended
#    to the end date). Concurrency flags keep overlap with such an uncertain span apart from a
#    confirmed same-hazard onset within 7 days. Spans of 28 days or more are flagged for the
#    sensitivity, with the exposure register unchanged. Control counts without this
#    extension (_pre) and with one-month spans only (_1m) are kept for checks of the controls lost.
# 5. Further rules:
#    - wider register (sensitivity): the locations of every export record with a mapped location
#      exposed until their end date, with no cap on span; its own exposure-ID set and control flag
#      (clean_main_wide), so the concurrency flags are unchanged;
#    - a whole-month province-only homonym is an uncertain span, not a
#      confirmed onset, in the concurrency flags;
#    - reassigned polygons built before the whole-month exclusion, so an excluded record keeps them;
#    - recurrence (Tier 1 Local records only): recurrence_status from the export's own
#      neighbour definition over the lookback [t - 365, t - 31]; whole-month neighbours as [start, end];
#      flagged when possible but not certain; records whose lookback starts before the export
#      (01-12-2022) and that have no certain neighbour in it are left unclassified;
#    - the reference-window control means used in one check are read only from the path and SHA-256
#      in reference-means-pin.csv; without that file the check is skipped and the table says so.
# Outputs (outside Git): stage2-full/tier1r/{treated.csv, records.csv, controls.parquet,
#   exposure-register.csv, recurrence-neighbours.csv}.
# Checks: stage2-full/tier1r-*.csv
# Run: DD_SERIES=full Rscript code/data-engineering/s2-05-named-location-sample.R

suppressPackageStartupMessages({ library(DBI); library(duckdb); library(sf) })
source(here::here("code", "R", "paths.R"))
source(here::here("code", "R", "pipeline-config.R"))
source(here::here("code", "R", "recurrence.R"))
S <- dd_series(); stopifnot(S$full)
P <- dd_cfg
s1 <- function(...) dd_stage_dir("stage1-full", ...)
s2 <- function(...) dd_stage_dir("stage2-full", ...)
odir <- dd_stage_dir("stage2-full", "tier1r"); dir.create(odir, showWarnings = FALSE, recursive = TRUE)
chk <- dd_check_dir("stage2-full")
wr <- function(x, f) write.csv(x, file.path(chk, f), row.names = FALSE)
src <- dd_output_data("tier2-extract"); stopifnot(dir.exists(src))
pad <- c(lo = P$pre_days + P$control_margin, hi = P$post_days + P$control_margin)   # 56, 70
qs <- function(x) if (length(x)) sprintf("%g [%g-%g]", median(x), quantile(x, .25, names = FALSE), quantile(x, .75, names = FALSE)) else NA

con <- dd_duckdb()
on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
q <- function(sql, ...) invisible(dbExecute(con, sprintf(sql, ...)))
g <- function(sql, ...) dbGetQuery(con, sprintf(sql, ...))

# ---- Inputs ----------------------------------------------------------------------------------
ms <- read.csv(s2("main-sample.csv")); ms$e0 <- as.Date(ms$e0)
t1 <- ms[ms$in_main, c("event_ID", "gadm_id", "country", "hazard", "e0")]
recs <- read.csv(s2("sample-check", "records.csv")); recs$e0 <- as.Date(recs$e0)
stopifnot(setequal(recs$event_ID, t1$event_ID))
# The homonym classification.
hdir <- here::here("output", "validation", "event-meta-join", "stage2-full")      # inputs made by hand
hfile <- "tier1r-homonym-final.csv"
adj <- read.csv(file.path(hdir, hfile), na.strings = ""); dd_log("homonym classes from ", hfile)
adj$e0 <- as.Date(adj$e0)
stopifnot(nrow(adj) == 70, all(adj$s2b_event_ID %in% t1$event_ID),
          all(paste(adj$s2b_event_ID, adj$current_gadm_id) %in% paste(t1$event_ID, t1$gadm_id)))
gl <- st_read(s1("meta-polygons-gadm36.gpkg"), quiet = TRUE)
gl <- gl[gl$in_meta %in% TRUE, ]
polys <- st_drop_geometry(gl)[, c("country", "gadm_id", "gid_1")]
polys$gid_1[is.na(polys$gid_1)] <- polys$gadm_id[is.na(polys$gid_1)]

# ---- 1. Homonym actions --------------------------------------------------------------------
t1$homonym_class <- adj$class[match(paste(t1$event_ID, t1$gadm_id), paste(adj$s2b_event_ID, adj$current_gadm_id))]
t1$homonym_unresolved <- t1$homonym_class %in% "unresolved"
prov <- adj[adj$class == "province-only", ]
t1r <- t1[!paste(t1$event_ID, t1$gadm_id) %in% paste(prov$s2b_event_ID, prov$current_gadm_id), ]
re <- adj[!is.na(adj$reassign_to), ]
ix <- match(paste(re$s2b_event_ID, re$current_gadm_id), paste(t1r$event_ID, t1r$gadm_id))
t1r$reassigned_from <- NA_character_
t1r$reassigned_from[ix] <- t1r$gadm_id[ix]; t1r$gadm_id[ix] <- re$reassign_to
stopifnot(all(re$reassign_to %in% polys$gadm_id))

# Baseline reporting of the reassigned polygons (gap days out of the denominator)
q("CREATE VIEW mdm AS SELECT * FROM read_parquet('%s', hive_partitioning = true)",
  dd_sql_path(file.path(dd_path("intermediate-data", "event-meta-join", "stage0", "mdm-wide-full"), "*", "*.parquet")))
gaps <- g("SELECT d::DATE AS ds FROM range(DATE '2022-12-01', DATE '2026-02-13', INTERVAL 1 DAY) t(d)
           WHERE d::DATE NOT IN (SELECT DISTINCT ds FROM mdm)")$ds
re_rep <- do.call(rbind, lapply(which(!is.na(t1r$reassigned_from)), function(i) {
  be <- t1r$e0[i] - ifelse(t1r$hazard[i] %in% P$forecast_hazards, P$forecast_exclusion_days, 0L)
  dd <- seq(t1r$e0[i] - P$pre_days, be - 1L, by = 1); dd <- dd[!dd %in% gaps]
  obs <- g("SELECT count(DISTINCT ds) AS n FROM mdm WHERE country = '%s' AND gadm_id = '%s' AND ds IN (%s)",
           t1r$country[i], t1r$gadm_id[i], paste0("DATE '", dd, "'", collapse = ","))$n
  data.frame(event_ID = t1r$event_ID[i], gadm_id = t1r$gadm_id[i], baseline_reported_share = round(obs / length(dd), 4))
}))
bad <- re_rep[re_rep$baseline_reported_share < P$reporting_threshold, ]
t1r <- t1r[!paste(t1r$event_ID, t1r$gadm_id) %in% paste(bad$event_ID, bad$gadm_id), ]

# ---- 1b. Whole-month dates, after the homonym actions ------------------------------------------
dts <- dd_record_dates()
wm_ids <- dts$s2b_event_ID[dd_whole_month(dts$start_date, dts$end_date)]
ls_ids <- dts$s2b_event_ID[dd_long_span(dts$start_date, dts$end_date)]
t1h <- t1r                                        # after the homonym actions, before the whole-month rule
t1x <- t1r[t1r$event_ID %in% wm_ids, ]            # excluded as treated, kept as exposure
t1r <- t1r[!t1r$event_ID %in% wm_ids, ]
t1r$long_span_dates <- t1r$event_ID %in% ls_ids    # sensitivity: spans of 28+ days
dd_log("whole-month dates: ", length(unique(t1x$event_ID)), " Tier 1 records (", nrow(t1x), " event-polygons) leave as treated")

# ---- 2. Exposure intervals (ii), (iii) and the homonym additions --------------------------
ex <- read.csv(file.path(src, "tier2a-polygon-exposure.csv"))
ex$first_day <- dd_pacific_date(ex$first_active_utc)   # UTC to the Pacific day through clock/tzdb
ex$last_day  <- dd_pacific_date(ex$last_active_utc)
t2 <- read.csv(s2("sample-check-tier2", "treated.csv")); t2$e0 <- as.Date(t2$e0)
# Tier 2b provinces from the exposure register: every record, whole-month ones included
t2b <- read.csv(s2("sample-check-tier2", "exposure-register.csv")); t2b$e0 <- as.Date(t2b$e0); t2b$e1 <- as.Date(t2b$e1)
# export locations of the records with whole-month dates (Tier 1 and Tier 2b), within 100 km
allp <- read.csv(s1("places.csv")); br <- read.csv(s1("bridge.csv"))
allp <- dd_place_days(allp, br, dts)     # as s2t-01: start day, and the end day with its own offset
allp$end_day[is.na(allp$end_day)] <- allp$day[is.na(allp$end_day)]
x_ids <- unique(c(t1x$event_ID, t2b$event_ID[t2b$whole_month]))
bx <- read.csv(s2("buffer-exposure.csv")); bx <- bx[bx$dist_km <= P$control_buffer_km, c("fid", "gadm_id")]
xp <- merge(allp[allp$s2b_event_ID %in% x_ids & !is.na(allp$day), c("place_id", "s2b_event_ID", "day", "end_day", "span")], setNames(bx, c("place_id", "gadm_id")))
# Wider register (sensitivity): the locations of every export record with a
# mapped location, until the end date, no cap on span. Its own ID set: it changes only the control
# flag clean_main_wide, not the main rule or the concurrency flags.
x_ids_wide <- unique(c(x_ids, wm_ids))
xpw <- merge(allp[allp$s2b_event_ID %in% x_ids_wide & !is.na(allp$day), c("place_id", "s2b_event_ID", "day", "end_day", "span")], setNames(bx, c("place_id", "gadm_id")))
# a record's last end day over its locations (for the reassigned and homonym polygons below)
rec_end <- tapply(allp$end_day, allp$s2b_event_ID, max)
# province-only homonyms: every polygon of the named ADM1 unit(s), from the record's day 0
hp <- do.call(rbind, lapply(seq_len(nrow(prov)), function(i) {
  u <- strsplit(prov$adm1_units[i], "+", fixed = TRUE)[[1]]
  p <- polys$gadm_id[polys$gid_1 %in% u | polys$gadm_id %in% u]
  data.frame(event_ID = prov$s2b_event_ID[i], gadm_id = p, e0 = prov$e0[i])
}))
# a whole-month province-only homonym is an uncertain span, not a confirmed onset:
# exposed until its end date and flagged as such
hp$whole_month <- hp$event_ID %in% wm_ids
hp$span <- as.integer(dts$end_date - dts$start_date)[match(hp$event_ID, dts$s2b_event_ID)]
hp$e1 <- as.Date(rec_end[hp$event_ID], origin = "1970-01-01"); hp$e1[is.na(hp$e1) | hp$e1 < hp$e0] <- hp$e0[is.na(hp$e1) | hp$e1 < hp$e0]
# reassigned polygons: rule (i) around the polygon actually named (100 km). Built from the
# sample before the whole-month exclusion, so an excluded reassigned record keeps this exposure,
# extended to its end date.
sf_use_s2(TRUE)
rp <- do.call(rbind, lapply(which(!is.na(t1h$reassigned_from)), function(i) {
  cc <- gl[gl$country == t1h$country[i], ]
  hit <- st_is_within_distance(cc[cc$gadm_id == t1h$gadm_id[i], ], cc, dist = P$control_buffer_km * 1000)[[1]]
  data.frame(event_ID = t1h$event_ID[i], gadm_id = cc$gadm_id[hit], e0 = t1h$e0[i])
}))
if (is.null(rp)) rp <- data.frame(event_ID = character(), gadm_id = character(), e0 = as.Date(character()))
rp <- unique(rp)
rp$whole_month <- rp$event_ID %in% wm_ids
rp$span <- as.integer(dts$end_date - dts$start_date)[match(rp$event_ID, dts$s2b_event_ID)]
rp$e1 <- as.Date(rec_end[rp$event_ID], origin = "1970-01-01"); rp$e1[is.na(rp$e1) | rp$e1 < rp$e0] <- rp$e0[is.na(rp$e1) | rp$e1 < rp$e0]
# v = "new", "pre" (start-date windows, without the extension), "1m" (one-month spans
# only extended) or "wide" (the main rule plus the wider register); the last three only for
# the loss diagnostics and the control flags.
# ext(): is the exposure extended to the end day under variant v? endd(): the end day used.
ext <- function(wm, span, v) { wm <- rep_len(wm, length(span)); span[is.na(span)] <- 0L
  switch(v, new = , wide = wm & span > 0L, pre = rep(FALSE, length(span)), `1m` = wm & span > 0L & span + 1L <= 31L) }
endd <- function(e0, e1, wm, span, v) { z <- ifelse(ext(wm, span, v), e1, e0); class(z) <- "Date"; z }
mk <- function(lo, hi, v) rbind(
  data.frame(gadm_id = ex$gadm_id, c0 = ex$first_day - lo, c1 = ex$last_day + hi, source = "cyclone", src_id = ex$IBTrACS_ID),
  data.frame(gadm_id = t2b$gadm_id, c0 = t2b$e0 - lo, c1 = endd(t2b$e0, t2b$e1, t2b$whole_month, t2b$span_days, v) + hi,
             source = ifelse(t2b$whole_month, "province (uncertain span)", "province"), src_id = t2b$event_ID),
  data.frame(gadm_id = hp$gadm_id, c0 = hp$e0 - lo, c1 = endd(hp$e0, hp$e1, hp$whole_month, hp$span, v) + hi,
             source = ifelse(hp$whole_month, "province (homonym, uncertain span)", "province (homonym)"), src_id = hp$event_ID))
build_cx <- function(v) {
  xx <- if (v == "wide") xpw else xp
  sx <- ext(TRUE, xx$span, v); k <- v %in% c("new", "wide") | sx
  pe <- xx$day; pe[sx] <- xx$end_day[sx]                          # each location's end day, if extended
  rbind(cbind(mk(pad[["lo"]], pad[["hi"]], v), rule = "padded"), cbind(mk(0L, 0L, v), rule = "unpadded"),
        data.frame(gadm_id = rp$gadm_id, c0 = rp$e0 - pad[["lo"]], c1 = endd(rp$e0, rp$e1, rp$whole_month, rp$span, v) + pad[["hi"]],
                   source = rep("place (reassigned)", nrow(rp)), src_id = rp$event_ID, rule = rep("both", nrow(rp))),
        # rule (i) margins for points under both rules, extended to the end date
        data.frame(gadm_id = xx$gadm_id[k], c0 = xx$day[k] - pad[["lo"]], c1 = pe[k] + pad[["hi"]],
                   source = rep("place (uncertain span)", sum(k)), src_id = xx$s2b_event_ID[k], rule = rep("both", sum(k))),
        # the span itself, for the concurrency flag only
        data.frame(gadm_id = xp$gadm_id, c0 = xp$day, c1 = xp$end_day, source = rep("place (uncertain span)", nrow(xp)),
                   src_id = xp$s2b_event_ID, rule = rep("span", nrow(xp))))
}
cx <- build_cx("new")
dbWriteTable(con, "cx", cx)
reg_out <- unique(cx); reg_out <- reg_out[order(reg_out$src_id, reg_out$source, reg_out$rule, reg_out$gadm_id), ]
write.csv(reg_out, file.path(odir, "exposure-register.csv"), row.names = FALSE)

# ---- Stacks and controls ---------------------------------------------------------------------
stw <- function(d) { s <- aggregate(e0 ~ event_ID, d, min); e <- aggregate(e0 ~ event_ID, d, max)
  data.frame(event_ID = s$event_ID, s = s$e0 - P$pre_days, e = e$e0[match(s$event_ID, e$event_ID)] + P$post_days) }
st0 <- stw(t1); st <- stw(t1r)
dbWriteTable(con, "st", st); dbWriteTable(con, "trt", t1r[, c("event_ID", "gadm_id")])
q("CREATE TABLE c0 AS SELECT event_ID, gadm_id, baseline_reported_share FROM read_parquet('%s')
   WHERE baseline_reported_share >= %f AND event_ID IN (SELECT event_ID FROM st)",
  dd_sql_path(s2("stack-controls.parquet")), P$reporting_threshold)
hits <- g("SELECT c.event_ID, c.gadm_id, x.source, x.rule FROM c0 c JOIN st s USING (event_ID)
           JOIN cx x ON x.gadm_id = c.gadm_id AND x.c0 <= s.e AND x.c1 >= s.s WHERE x.rule <> 'span' GROUP BY ALL")
# a province-only record's own ADM1 unit is always excluded from its own controls
own <- g("SELECT c.event_ID, c.gadm_id FROM c0 c JOIN cx x ON x.gadm_id = c.gadm_id AND x.src_id = c.event_ID
          WHERE x.source IN ('province (homonym)', 'province (homonym, uncertain span)', 'place (reassigned)') GROUP BY ALL")
ctl <- g("SELECT c.*, EXISTS (SELECT 1 FROM trt t WHERE t.event_ID = c.event_ID AND t.gadm_id = c.gadm_id) AS is_treated FROM c0 c")
ctl <- ctl[order(ctl$event_ID, ctl$gadm_id), ]; rownames(ctl) <- NULL
key <- function(d) paste(d$event_ID, d$gadm_id)
hk <- function(r) key(hits[hits$rule %in% c(r, "both"), ])
ctl$excl_pad <- key(ctl) %in% c(hk("padded"), key(own)) | ctl$is_treated
ctl$excl_unpad <- key(ctl) %in% c(hk("unpadded"), key(own)) | ctl$is_treated
ctl$hit_cyclone <- key(ctl) %in% key(hits[hits$rule == "padded" & hits$source == "cyclone", ])
ctl$hit_province <- key(ctl) %in% key(hits[hits$rule == "padded" & grepl("^province", hits$source), ])
ctl$hit_place_reassigned <- key(ctl) %in% key(hits[hits$source == "place (reassigned)", ])
ctl$clean_main <- !ctl$excl_pad; ctl$clean_unpadded <- !ctl$excl_unpad
# Diagnostics: the main rule without the extension (pre) and with one-month spans only (1m)
cf <- function(v) { dbWriteTable(con, "cxv", build_cx(v), overwrite = TRUE)
  h <- g("SELECT c.event_ID, c.gadm_id FROM c0 c JOIN st s USING (event_ID)
          JOIN cxv x ON x.gadm_id = c.gadm_id AND x.c0 <= s.e AND x.c1 >= s.s WHERE x.rule IN ('padded', 'both') GROUP BY ALL")
  !(key(ctl) %in% c(key(h), key(own)) | ctl$is_treated) }
ctl$clean_main_pre <- cf("pre"); ctl$clean_main_1m <- cf("1m")
ctl$clean_main_wide <- cf("wide") & ctl$clean_main          # wider register; a subset of clean_main
ctl$hit_uncertain_span <- key(ctl) %in% key(hits[hits$rule %in% c("padded", "both") & grepl("uncertain span", hits$source), ])
dbWriteTable(con, "ctl_out", ctl[, c("event_ID", "gadm_id", "baseline_reported_share", "clean_main", "clean_unpadded",
                                     "hit_cyclone", "hit_province", "hit_place_reassigned", "hit_uncertain_span", "clean_main_pre", "clean_main_1m",
                                     "clean_main_wide")])
# sorted inside the COPY: dd_duckdb() sets preserve_insertion_order = false
q("COPY (SELECT * FROM ctl_out ORDER BY event_ID, gadm_id) TO '%s' (FORMAT parquet, COMPRESSION zstd)", dd_sql_path(dd_parquet_target(file.path(odir, "controls.parquet"))))
dd_parquet_publish(file.path(odir, "controls.parquet"))   # via DD_SCRATCH, never written by DuckDB on the share

# ---- Treated-side concurrent exposure (flag only) -------------------------------------------
dbWriteTable(con, "t1w", transform(t1r, s = e0 - P$pre_days, e = e0 + P$post_days)[, c("event_ID", "gadm_id", "s", "e")])
th <- g("SELECT t.event_ID, t.gadm_id, x.source, x.rule, string_agg(DISTINCT x.src_id, '+') AS sources FROM t1w t
         JOIN cx x ON x.gadm_id = t.gadm_id AND x.c0 <= t.e AND x.c1 >= t.s
         WHERE x.src_id <> t.event_ID AND x.source IN ('cyclone', 'province', 'province (homonym)', 'province (uncertain span)',
                                                    'province (homonym, uncertain span)', 'place (uncertain span)')
         GROUP BY ALL")
flag <- function(r, s) key(t1r) %in% key(th[th$rule %in% r & grepl(s, th$source), ])
# province = a confirmed onset (day-dated record or homonym province); uncertain span = an
# excluded whole-month record's span (province unpadded, or its locations within 100 km)
t1r$conc_cyclone <- flag("unpadded", "cyclone"); t1r$conc_province <- flag("unpadded", "^province$|^province \\(homonym\\)$")
t1r$conc_cyclone_padded <- flag("padded", "cyclone"); t1r$conc_province_padded <- flag("padded", "^province$|^province \\(homonym\\)$")
t1r$conc_uncertain_span <- flag(c("unpadded", "span"), "uncertain span")
# sorted and de-duplicated; string_agg's order and the per-source rows made it vary between runs
srcs <- tapply(th$sources[th$rule %in% c("unpadded", "span")], key(th[th$rule %in% c("unpadded", "span"), ]),
               function(z) paste(sort(unique(unlist(strsplit(z, "+", fixed = TRUE)))), collapse = "+"))
t1r$conc_sources <- unname(srcs[key(t1r)])
write.csv(t1r, file.path(odir, "treated.csv"), row.names = FALSE)

# ---- Records -----------------------------------------------------------------------------
nn <- function(v) { x <- tapply(v, ctl$event_ID, sum); y <- x[recs$event_ID]; y[is.na(y)] <- 0; as.integer(y) }
n_rule_i <- g("SELECT event_ID, count(*) AS n FROM read_parquet('%s') WHERE baseline_reported_share >= %f GROUP BY 1",
           dd_sql_path(s2("stack-controls.parquet")), P$reporting_threshold)
recs$n_controls_rule_i <- as.integer(n_rule_i$n[match(recs$event_ID, n_rule_i$event_ID)]); recs$n_controls_rule_i[is.na(recs$n_controls_rule_i)] <- 0L
recs$n_controls_main <- nn(ctl$clean_main); recs$n_controls_unpadded <- nn(ctl$clean_unpadded)
recs$n_treated_polygons_r <- as.integer(table(factor(t1r$event_ID, levels = recs$event_ID)))
recs$whole_month_dates <- recs$event_ID %in% t1x$event_ID
recs$long_span_dates <- recs$event_ID %in% ls_ids
recs$n_controls_main_pre <- nn(ctl$clean_main_pre); recs$n_controls_main_1m <- nn(ctl$clean_main_1m)
recs$n_controls_main_wide <- nn(ctl$clean_main_wide)
recs$homonym <- adj$class[match(recs$event_ID, adj$s2b_event_ID)]
recs$homonym_unresolved <- recs$event_ID %in% t1r$event_ID[t1r$homonym_unresolved]
recs$reassigned <- recs$event_ID %in% t1r$event_ID[!is.na(t1r$reassigned_from)]
recs$in_tier1r <- recs$n_treated_polygons_r > 0 & recs$n_controls_main > 0
recs$in_tier1r_unpadded <- recs$n_treated_polygons_r > 0 & recs$n_controls_unpadded > 0
recs$in_tier1r_no_long_spans <- recs$in_tier1r & !recs$long_span_dates                     # sensitivity
recs$in_tier1r_pre <- recs$n_treated_polygons_r > 0 & recs$n_controls_main_pre > 0   # without the whole-month extension
recs$in_tier1r_1m <- recs$n_treated_polygons_r > 0 & recs$n_controls_main_1m > 0
recs$in_tier1r_wide <- recs$n_treated_polygons_r > 0 & recs$n_controls_main_wide > 0   # wider-register sensitivity
recs$conc_uncertain_span <- recs$event_ID %in% t1r$event_ID[t1r$conc_uncertain_span]
recs$conc_cyclone <- recs$event_ID %in% t1r$event_ID[t1r$conc_cyclone]
recs$conc_province <- recs$event_ID %in% t1r$event_ID[t1r$conc_province]
# Recurrence under uncertain neighbour onsets: Tier 1 records with treated polygons. The
# coded class stays as is; recurrence_uncertain drops records in the recurrence sensitivity.
rc <- dd_recurrence(recs$event_ID[recs$n_treated_polygons_r > 0])
mr <- match(recs$event_ID, rc$status$s2b_event_ID)
recs$recurrence_status <- rc$status$recurrence_status[mr]
recs$recurrence_uncertain <- rc$status$recurrence_uncertain[mr] %in% TRUE
recs$recurrence_lookback_in_export <- rc$status$lookback_in_export[mr]
write.csv(rc$pairs, file.path(odir, "recurrence-neighbours.csv"), row.names = FALSE)
write.csv(recs, file.path(odir, "records.csv"), row.names = FALSE)

# ---- Checks: homonym actions ---------------------------------------------------------------
hm <- data.frame(class = c("verified local", "  of which treated polygon reassigned", "province-only", "unresolved"),
                 records = c(sum(adj$class == "verified local"), nrow(re), nrow(prov), sum(adj$class == "unresolved")))
hm$records_leaving_tier1 <- c(0, 0, sum(!prov$s2b_event_ID %in% t1r$event_ID), 0)
hm$note <- c("", sprintf("baseline reporting of the new polygon: %s", paste(sprintf("%s %.2f", re_rep$gadm_id, re_rep$baseline_reported_share), collapse = "; ")),
             sprintf("%d polygons of %d ADM1 units added to exclusion (iii)", length(unique(hp$gadm_id)), length(unique(unlist(strsplit(prov$adm1_units, "+", fixed = TRUE))))),
             "kept in Tier 1 with a flag")
wr(hm, "tier1r-homonym-actions.csv")
t2b_ids <- unique(t2$event_ID[t2$tier == "2b"])
wr(data.frame(event_ID = prov$s2b_event_ID, country = prov$ISO3, hazard = prov$hazard, e0 = prov$e0, adm1_units = prov$adm1_units,
              n_polygons = as.integer(table(factor(hp$event_ID, levels = prov$s2b_event_ID))),
              already_tier2b = prov$s2b_event_ID %in% t2b_ids,
              leaves_tier1 = !prov$s2b_event_ID %in% t1r$event_ID,
              tier2b_eligible = ifelse(prov$s2b_event_ID %in% wm_ids, "exposure only (whole-month dates)",
                                       "day-dated province-level record (to be stacked in s2t-01 on the Tier 2 branch)")),
   "tier1r-homonym-to-tier2b.csv")

# ---- Checks: funnel ------------------------------------------------------------------------
cps <- function(v) { x <- v[v > 0]; qs(x) }
fun <- function(step, ev, poly_df, nc) data.frame(step = step, records = length(ev),
  event_polygons = sum(poly_df$event_ID %in% ev), countries = length(unique(poly_df$country[poly_df$event_ID %in% ev])),
  control_polygon_stacks = sum(nc[recs$event_ID %in% ev]), controls_per_stack_median_iqr = qs(nc[recs$event_ID %in% ev]),
  stacks_lt5_controls = sum(nc[recs$event_ID %in% ev] < 5))
has_t <- recs$event_ID[recs$n_treated_polygons_r > 0]
has_h <- recs$event_ID[recs$event_ID %in% t1h$event_ID]
fn <- rbind(
  fun("main sample (rule i)", recs$event_ID, t1, recs$n_controls_rule_i),
  fun("after homonym adjudication (rule i)", has_h, t1h, recs$n_controls_rule_i),
  fun("after whole-month dates (rule i)", has_t, t1r, recs$n_controls_rule_i),
  fun("main: + (ii) cyclone and (iii) province, padded 56/70", recs$event_ID[recs$in_tier1r], t1r, recs$n_controls_main),
  fun("sensitivity: + (ii) and (iii), unpadded", recs$event_ID[recs$in_tier1r_unpadded], t1r, recs$n_controls_unpadded),
  fun("main, without unresolved homonyms (none remain)", recs$event_ID[recs$in_tier1r & !recs$homonym_unresolved], t1r, recs$n_controls_main),
  fun("main without spans of 28+ days (sensitivity)", recs$event_ID[recs$in_tier1r_no_long_spans], t1r, recs$n_controls_main),
  fun("wider register: every whole-month export location until its end date (sensitivity)", recs$event_ID[recs$in_tier1r_wide], t1r, recs$n_controls_main_wide),
  fun("main without recurrence possible but not certain (recurrence sensitivity)", recs$event_ID[recs$in_tier1r & !recs$recurrence_uncertain], t1r, recs$n_controls_main))
fn$displacement <- sapply(list(recs$event_ID, has_h, has_t, recs$event_ID[recs$in_tier1r], recs$event_ID[recs$in_tier1r_unpadded],
                               recs$event_ID[recs$in_tier1r & !recs$homonym_unresolved], recs$event_ID[recs$in_tier1r_no_long_spans],
                               recs$event_ID[recs$in_tier1r_wide], recs$event_ID[recs$in_tier1r & !recs$recurrence_uncertain]),
                          function(ev) sum(recs$displacement[recs$event_ID %in% ev], na.rm = TRUE))
wr(fn, "tier1r-funnel.csv")
wr(data.frame(measure = c("control polygon-stacks (rule i, retained stacks)", "excluded by (ii) cyclone, padded", "excluded by (iii) province, padded",
                          "excluded by rule (i) around reassigned polygons", "excluded by an uncertain span, padded", "excluded in total, padded", "excluded in total, unpadded",
                          "stacks with >= 1 control excluded, padded", "stacks with >= 1 control excluded, unpadded"),
              value = c(nrow(ctl), sum(ctl$hit_cyclone), sum(ctl$hit_province), sum(ctl$hit_place_reassigned), sum(ctl$hit_uncertain_span), sum(ctl$excl_pad), sum(ctl$excl_unpad),
                        length(unique(ctl$event_ID[ctl$excl_pad])), length(unique(ctl$event_ID[ctl$excl_unpad])))),
   "tier1r-control-exclusions.csv")

# ---- Checks: controls under rule (i) alone and under the full rule on identical retained stacks --------------------------------
# Identical retained stacks: same treated polygons and >= 1 control under both rules.
same_t <- recs$event_ID[recs$n_treated_polygons_r == recs$n_treated_polygons & !recs$reassigned & recs$in_tier1r & recs$in_tier1r_unpadded]
# The reference-window control means come from a file of unit-level means by window. It is read
# only from the path given in reference-means-pin.csv (columns path, sha256; not supplied) and only
# if its SHA-256 matches and its keys (event_ID, gadm_id of reference-window control rows) are unique.
# Otherwise, or if any compared control row is missing from it, the control means are not
# computed and the table says why; they are never averaged over the rows that happen to match.
pin_f <- file.path(hdir, "reference-means-pin.csv")
ref_state <- "not computed: no reference-means-pin.csv"
if (file.exists(pin_f)) {
  pin <- read.csv(pin_f, colClasses = "character"); stopifnot(nrow(pin) == 1, all(c("path", "sha256") %in% names(pin)))
  ref_f <- dd_ejoin(pin$path)
  ref_state <- if (!file.exists(ref_f)) paste0("not computed: pinned file of reference means missing (", pin$path, ")") else
               if (!identical(dd_sha256(ref_f), pin$sha256)) paste0("not computed: SHA-256 of ", pin$path, " differs from the pin") else "pinned"
}
has_ref <- ref_state == "pinned"
if (has_ref) {
  q("CREATE TABLE ref AS SELECT event_ID, gadm_id, b0, b0_10, b10_100, b100p FROM read_parquet('%s') WHERE treated = 0 AND win = 'ref'", dd_sql_path(ref_f))
  dup <- g("SELECT count(*) AS n FROM (SELECT event_ID, gadm_id FROM ref GROUP BY ALL HAVING count(*) > 1)")$n
  if (dup > 0) { has_ref <- FALSE; ref_state <- sprintf("not computed: %d duplicated keys in the file of reference means", dup); q("DELETE FROM ref") }
  dd_log("reference means: ", pin$path, " (", ref_state, ")")
} else {
  q("CREATE TABLE ref AS SELECT event_ID, gadm_id, NULL::DOUBLE AS b0, NULL::DOUBLE AS b0_10, NULL::DOUBLE AS b10_100, NULL::DOUBLE AS b100p
     FROM read_parquet('%s') LIMIT 0", dd_sql_path(s2("stack-controls.parquet")))
  dd_log("reference means: ", ref_state)
}
dbWriteTable(con, "cc", ctl[ctl$event_ID %in% same_t, c("event_ID", "gadm_id", "baseline_reported_share", "clean_main", "clean_unpadded")])
cmp <- g("SELECT c.event_ID, c.gadm_id, r.b0, r.b0_10, r.b10_100, r.b100p, r.event_ID IS NOT NULL AS in_ref, c.baseline_reported_share,
                 c.clean_main, c.clean_unpadded
          FROM cc c LEFT JOIN ref r USING (event_ID, gadm_id) ORDER BY c.event_ID, c.gadm_id")
cov_ref <- c(matched = sum(cmp$in_ref), rows = nrow(cmp))
if (has_ref && cov_ref[["matched"]] < cov_ref[["rows"]]) { has_ref <- FALSE
  ref_state <- sprintf("not computed: incomplete comparison, %d of %d compared control rows are in the file of reference means", cov_ref[["matched"]], cov_ref[["rows"]]) }
if (has_ref) ref_state <- sprintf("complete: %d of %d compared control rows in the file of reference means", cov_ref[["matched"]], cov_ref[["rows"]])
w <- recs$n_treated_polygons[match(same_t, recs$event_ID)]; names(w) <- same_t
side <- function(sel) { d <- cmp[sel, ]
  m <- sapply(c("b0", "b0_10", "b10_100", "b100p", "baseline_reported_share"), function(v) tapply(d[[v]], d$event_ID, mean, na.rm = TRUE)[same_t])
  m }
mo <- side(rep(TRUE, nrow(cmp))); mn <- side(cmp$clean_main); mu <- side(cmp$clean_unpadded)
wm <- function(m) colSums(m * w, na.rm = TRUE) / sum(w)
nc_o <- recs$n_controls_rule_i[match(same_t, recs$event_ID)]; nc_n <- recs$n_controls_main[match(same_t, recs$event_ID)]
nc_u <- recs$n_controls_unpadded[match(same_t, recs$event_ID)]
oc <- data.frame(quantity = c("stacks compared", "stacks whose control set changed (main)", "controls per stack, median [IQR]",
                              "share of controls removed, weighted mean", sprintf("reference-window control mean, %s (pp)", c("0 km", "<10 km", "10-100 km", "100+ km")),
                              "control baseline reporting share", sprintf("|full rule - rule (i)| control mean per stack, weighted mean, %s (pp)", c("0 km", "<10 km", "10-100 km", "100+ km"))),
                 rule_i = c(length(same_t), NA, qs(nc_o), NA, round(100 * wm(mo)[1:4], 3), round(wm(mo)[5], 4), rep(NA, 4)),
                 main_padded = c(length(same_t), sum(nc_n < nc_o), qs(nc_n), round(sum(w * (1 - nc_n / nc_o)) / sum(w), 4),
                                 round(100 * wm(mn)[1:4], 3), round(wm(mn)[5], 4), round(100 * colSums(abs(mn - mo)[, 1:4] * w, na.rm = TRUE) / sum(w), 4)),
                 unpadded = c(length(same_t), sum(nc_u < nc_o), qs(nc_u), round(sum(w * (1 - nc_u / nc_o)) / sum(w), 4),
                              round(100 * wm(mu)[1:4], 3), round(wm(mu)[5], 4), round(100 * colSums(abs(mu - mo)[, 1:4] * w, na.rm = TRUE) / sum(w), 4)))
cm <- grepl("control mean", oc$quantity)
if (!has_ref) oc[cm, c("rule_i", "main_padded", "unpadded")] <- NA
oc$note <- ifelse(cm, ref_state, "")
oc <- rbind(oc, data.frame(quantity = "reference means: compared control rows found / compared", rule_i = sprintf("%d / %d", cov_ref[["matched"]], cov_ref[["rows"]]),
                           main_padded = NA, unpadded = NA, note = ref_state))
wr(oc, "tier1r-controls-rule-i-vs-full.csv")
cby <- aggregate(cbind(rule_i = nc_o, main = nc_n, unpadded = nc_u) ~ country, data.frame(country = recs$country[match(same_t, recs$event_ID)], nc_o, nc_n, nc_u), sum)
cby$share_removed_main <- round(1 - cby$main / cby$rule_i, 4); cby$share_removed_unpadded <- round(1 - cby$unpadded / cby$rule_i, 4)
wr(cby[order(-cby$rule_i), ], "tier1r-controls-rule-i-vs-full-by-country.csv")

# ---- Checks: recurrence status ---------------------------------------------------------------
rs_tab <- function(z, lab) { a <- table(factor(z$recurrence_status, levels = c("certain", "possible, not certain", "none", "needs records before 01-12-2022")),
                                        factor(ifelse(z$recurrence == 1, "coded recurrent", "coded first"), levels = c("coded recurrent", "coded first")))
  data.frame(sample = lab, recurrence_status = rownames(a), coded_recurrent = as.integer(a[, 1]), coded_first = as.integer(a[, 2])) }
wr(rbind(rs_tab(recs[recs$n_treated_polygons_r > 0, ], "records with treated polygons"), rs_tab(recs[recs$in_tier1r, ], "main sample")),
   "tier1r-recurrence-status.csv")

# ---- Checks: dropped stacks --------------------------------------------------------------------
recs$status <- ifelse(recs$whole_month_dates, "dropped: whole-month dates",
                ifelse(recs$n_treated_polygons_r == 0, "dropped: homonym province-only",
                ifelse(recs$n_controls_main == 0, "dropped: no clean control (main)", "retained")))
recs$weight <- recs$n_treated_polygons
tw <- sum(recs$weight)
dropsum <- function(by) {
  d <- with(recs, data.frame(grp = recs[[by]], records = 1, treated_weight = weight,
                             dropped_homonym = status == "dropped: homonym province-only",
                             dropped_whole_month = status == "dropped: whole-month dates",
                             dropped_no_control = status == "dropped: no clean control (main)",
                             dropped_no_control_unpadded = n_treated_polygons_r > 0 & n_controls_unpadded == 0,
                             weight_dropped = weight * (status != "retained")))
  a <- aggregate(. ~ grp, d, sum)
  names(a)[1] <- by
  a$share_of_total_weight_dropped <- round(a$weight_dropped / tw, 5)
  a$share_of_group_weight_dropped <- round(a$weight_dropped / a$treated_weight, 4)
  a[order(-a$weight_dropped, -a$records), ]
}
recs$recurrence_lbl <- ifelse(recs$recurrence == 1, "recurrent (same hazard, 365 d, 100 km)", "first")
wr(dropsum("country"), "tier1r-dropped-by-country.csv")
wr(dropsum("hazard"), "tier1r-dropped-by-hazard.csv")
wr(dropsum("recurrence_lbl"), "tier1r-dropped-by-recurrence.csv")
dr <- recs[recs$status != "retained" | (recs$n_treated_polygons_r > 0 & recs$n_controls_unpadded == 0),
           c("event_ID", "country", "hazard", "e0", "recurrence", "n_treated_polygons", "n_treated_polygons_r", "n_controls_rule_i",
             "n_controls_main", "n_controls_unpadded", "status")]
wr(dr[order(dr$country, dr$e0), ], "tier1r-dropped-stacks.csv")

# ---- Checks: treated-side concurrent exposure --------------------------------------------------
tc <- data.frame(measure = c("treated event-polygons (named-location sample)", "in a linked cyclone footprint during days -28 to +42 (unpadded)",
                             "in a Tier 2b province (or homonym province) during days -28 to +42 (unpadded)", "either (unpadded)",
                             "cyclone, padded 56/70", "province, padded 56/70", "records with any unpadded concurrent exposure",
                             "  of which retained in the main sample"),
                 value = c(nrow(t1r), sum(t1r$conc_cyclone), sum(t1r$conc_province), sum(t1r$conc_cyclone | t1r$conc_province),
                           sum(t1r$conc_cyclone_padded), sum(t1r$conc_province_padded),
                           sum(recs$conc_cyclone | recs$conc_province), sum((recs$conc_cyclone | recs$conc_province) & recs$in_tier1r)))
# Province hits by timing and hazard: a Tier 2b record of the same hazard within 7 days is
# probably the same event recorded at province level as well (double reporting), not a
# separate shock.
pv <- th[th$rule == "unpadded" & grepl("^province$|^province \\(homonym\\)$", th$source), c("event_ID", "gadm_id")]
pv <- merge(merge(pv, t1r[, c("event_ID", "gadm_id", "e0", "hazard")]),
            setNames(unique(rbind(data.frame(t2b[!t2b$whole_month, c("gadm_id", "event_ID", "e0", "hazard")]),   # confirmed onsets only
                                  data.frame(gadm_id = hp$gadm_id, event_ID = hp$event_ID, e0 = hp$e0,
                                             hazard = prov$hazard[match(hp$event_ID, prov$s2b_event_ID)])[!hp$whole_month, ])),
                     c("gadm_id", "src", "e0_src", "hazard_src")), by = "gadm_id")
pv <- pv[pv$src != pv$event_ID & pv$e0_src >= pv$e0 - P$pre_days & pv$e0_src <= pv$e0 + P$post_days, ]
pv$same_event_like <- pv$hazard == pv$hazard_src & abs(as.numeric(pv$e0_src - pv$e0)) <= 7
pk <- tapply(pv$same_event_like, key(pv), any); po <- tapply(!pv$same_event_like, key(pv), any)
t1r$conc_province_same_hazard_7d <- key(t1r) %in% names(pk)[pk]
t1r$conc_province_other <- key(t1r) %in% names(po)[po]
tc <- rbind(tc, data.frame(measure = c("  province: same-hazard record within 7 days (likely the same event at province level)",
                                       "  province: other hazard or timing (separate shock)",
                                       "overlapping an uncertain span (whole-month record: province, or location within 100 km), days -28 to +42",
                                       "  of which with no confirmed concurrent exposure"),
                           value = c(sum(t1r$conc_province_same_hazard_7d), sum(t1r$conc_province_other),
                                     sum(t1r$conc_uncertain_span), sum(t1r$conc_uncertain_span & !t1r$conc_cyclone & !t1r$conc_province))))
write.csv(t1r, file.path(odir, "treated.csv"), row.names = FALSE)
wr(tc, "tier1r-treated-concurrent.csv")
tcc <- aggregate(cbind(event_polygons = 1, cyclone = conc_cyclone, province = conc_province) ~ country + hazard, t1r, sum)
wr(tcc[tcc$cyclone + tcc$province > 0, ][order(-(tcc$cyclone + tcc$province)[tcc$cyclone + tcc$province > 0]), ], "tier1r-treated-concurrent-by-country.csv")
dd_log("Named-location sample: ", sum(recs$in_tier1r), " records main, ", sum(recs$in_tier1r_unpadded), " unpadded")
