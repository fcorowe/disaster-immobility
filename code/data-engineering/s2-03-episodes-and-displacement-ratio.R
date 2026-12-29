# Stage 2 · Capped episodes and the record table.
#
# 1. Episodes for clustering standard errors: main-sample records linked within
#    7 days and 100 km (single linkage, location to location, within country, across hazards),
#    capped at 30 days from the episode's first record: a record more than 30 days after
#    an episode's first record cannot join it and starts a new episode.
# 2. Displacement / polygon population (WorldPop, year of the event, area covariates), summed
#    over the record's polygons; terciles computed in the main sample. Zero or missing
#    population is flagged, not dropped. Descriptive only: it selects nothing.
#    Also: recurrence (any same-hazard record within 100 km in the 31-365 days before,
#    rec_same_365_100 > 0) and the number of treated polygons per stack (for the corrective
#    stacked-DiD weights).
#
# Inputs (outside Git): stage1-full/{bridge,events}.csv; stage2-full/{treated-events,
#   main-sample}.csv; area-covariates/area-year.parquet.
# Outputs (outside Git): stage2-full/sample-check/records.csv (record table = stack file, with
#   episode_id).
# Checks: output/validation/event-meta-join/stage2-full/records-check-*.csv
#
# Run: DD_SERIES=full Rscript code/data-engineering/s2-03-episodes-and-displacement-ratio.R

source(here::here("code", "R", "paths.R"))
source(here::here("code", "R", "pipeline-config.R"))
S <- dd_series()
stopifnot(S$full)
P <- dd_cfg
s1 <- function(...) dd_stage_dir("stage1-full", ...)
s2 <- function(...) dd_stage_dir("stage2-full", ...)
out <- function(...) dd_stage_dir("stage2-full", "sample-check", ...)
chk <- dd_check_dir("stage2-full")
wr <- function(x, f) write.csv(x, file.path(chk, f), row.names = FALSE)
area_dir <- dd_path("raw-input-data", "covariates", "area-covariates")
ep_days <- 7L; ep_km <- 100; ep_cap <- 30L

# ---- Inputs ------------------------------------------------------------------------------
tr <- read.csv(s2("treated-events.csv")); tr$e0 <- as.Date(tr$e0)
ms <- read.csv(s2("main-sample.csv"));    ms$e0 <- as.Date(ms$e0)
br <- read.csv(s1("bridge.csv"))
ev <- read.csv(s1("events.csv"))
main_ids <- unique(ms$event_ID[ms$in_main])
dd_log(length(main_ids), " main-sample records (100 km rule)")

# ---- 1. Episodes (7 days / 100 km, capped at 30 days) ---------------------------------------
rec <- aggregate(e0 ~ event_ID + country, data = ms[ms$in_main, ], FUN = min)
rec <- rec[order(rec$e0, rec$event_ID), ]
pl <- br[br$in_main & br$bridge_status == "assigned" & br$s2b_event_ID %in% rec$event_ID, c("s2b_event_ID", "lat", "lon")]
pl <- split(pl[, c("lat", "lon")], pl$s2b_event_ID)
hav <- function(a, b) {
  la1 <- rep(a$lat, each = nrow(b)) * pi / 180; lo1 <- rep(a$lon, each = nrow(b)) * pi / 180
  la2 <- rep(b$lat, nrow(a)) * pi / 180;        lo2 <- rep(b$lon, nrow(a)) * pi / 180
  h <- sin((la2 - la1) / 2)^2 + cos(la1) * cos(la2) * sin((lo2 - lo1) / 2)^2
  min(2 * 6371 * asin(pmin(1, sqrt(h))))
}
ep <- setNames(rep(NA_character_, nrow(rec)), rec$event_ID)
first <- list()   # episode -> first e0 (numeric)
for (cty in unique(rec$country)) {
  d <- rec[rec$country == cty, ]
  for (i in seq_len(nrow(d))) {
    id <- d$event_ID[i]; t <- as.numeric(d$e0[i])
    j <- which(seq_len(nrow(d)) < i & t - as.numeric(d$e0) <= ep_days)
    cands <- character()
    for (k in j) {
      e <- ep[[d$event_ID[k]]]
      if (first[[e]] >= t - ep_cap && !(e %in% cands) && hav(pl[[id]], pl[[d$event_ID[k]]]) <= ep_km) cands <- c(cands, e)
    }
    if (!length(cands)) {
      e <- paste0("EP-", id); first[[e]] <- t; ep[[id]] <- e
    } else {
      keep <- cands[which.min(unlist(first[cands]))]
      for (e in setdiff(cands, keep)) { ep[ep %in% e] <- keep; first[[e]] <- NULL }
      ep[[id]] <- keep
    }
  }
}
rec$episode_id <- unname(ep[rec$event_ID])
rec$episode_first_e0 <- as.Date(unlist(first[rec$episode_id]), origin = "1970-01-01")
es <- do.call(rbind, lapply(split(rec, rec$episode_id), function(x)
  data.frame(episode_id = x$episode_id[1], country = x$country[1], records = nrow(x),
             first_e0 = min(x$e0), last_e0 = max(x$e0), span_days = as.numeric(max(x$e0) - min(x$e0)))))
stopifnot(max(es$span_days) <= ep_cap)
wr(data.frame(measure = c("main-sample records", "episodes", "singleton episodes", "records in multi-record episodes",
                          "mean records per episode", "max records per episode", "median span (days, multi-record)",
                          "max span (days)"),
              value = c(nrow(rec), nrow(es), sum(es$records == 1), sum(es$records[es$records > 1]),
                        round(mean(es$records), 2), max(es$records), median(es$span_days[es$records > 1]),
                        max(es$span_days))), "records-check-episodes-summary.csv")
wr(as.data.frame(table(records_per_episode = cut(es$records, c(0, 1, 2, 5, 10, 20, 50, Inf),
                                                 labels = c("1", "2", "3-5", "6-10", "11-20", "21-50", ">50")))),
   "records-check-episodes-size-distribution.csv")
wr(as.data.frame(table(span_days = cut(es$span_days, c(-1, 0, 7, 14, 21, 30),
                                       labels = c("0", "1-7", "8-14", "15-21", "22-30")))),
   "records-check-episodes-span-distribution.csv")
top <- es[order(-es$records), ][1:15, ]
wr(top, "records-check-episodes-largest.csv")
ecty <- aggregate(cbind(episodes = 1, records = records) ~ country, es, sum)
ecty$max_records <- as.vector(tapply(es$records, es$country, max)[ecty$country])
ecty$max_span_days <- as.vector(tapply(es$span_days, es$country, max)[ecty$country])
wr(ecty[order(-ecty$records), ], "records-check-episodes-by-country.csv")

# ---- 2. Displacement / polygon population; recurrence; weights ------------------------------
pop <- arrow::read_parquet(file.path(area_dir, "area-year.parquet"))[, c("gadm_id", "year", "population")]
ev$year <- as.integer(substr(ev$start_date, 1, 4))
rp <- unique(tr[, c("event_ID", "gadm_id")])
rp$year <- ev$year[match(rp$event_ID, ev$s2b_event_ID)]
rp <- merge(rp, pop, by = c("gadm_id", "year"), all.x = TRUE)
popsum <- tapply(rp$population, rp$event_ID, function(x) if (all(is.na(x))) NA else sum(x, na.rm = TRUE))
popmiss <- tapply(is.na(rp$population), rp$event_ID, any)
m_ok <- ms[ms$in_main & ms$reporting_ok, ]
R <- data.frame(event_ID = rec$event_ID, country = rec$country, e0 = rec$e0)
ix <- match(R$event_ID, ev$s2b_event_ID)
R$idmc_event_id <- ev$idmc_event_id[ix]
R$hazard <- ev$hazard[ix]
R$year <- ev$year[ix]
R$displacement <- ev$Displacement[ix]
R$population <- as.vector(popsum[R$event_ID])
R$population_partly_missing <- as.vector(popmiss[R$event_ID])
R$ratio <- ifelse(!is.na(R$population) & R$population > 0, R$displacement / R$population, NA)
R$ratio_flag <- ifelse(is.na(R$population), "population missing",
                ifelse(R$population <= 0, "population zero",
                ifelse(R$population_partly_missing, "population missing for some polygons",
                ifelse(R$displacement > R$population, "displacement above polygon population", ""))))
br_t <- quantile(R$ratio, c(1/3, 2/3), na.rm = TRUE, names = FALSE)
R$ratio_tercile <- as.integer(cut(R$ratio, c(-Inf, br_t, Inf), labels = 1:3))
R$rec_same_365_100 <- ev$rec_same_365_100[ix]
R$recurrence <- as.integer(R$rec_same_365_100 > 0)
R$n_treated_polygons <- as.vector(table(m_ok$event_ID)[R$event_ID])
R$n_controls_100km <- as.vector(tapply(ms$n_controls, ms$event_ID, max)[R$event_ID])
R$episode_id <- rec$episode_id
R$episode_first_e0 <- rec$episode_first_e0
write.csv(R, out("records.csv"), row.names = FALSE)

wr(data.frame(measure = c("main-sample records", "ratio available", "population missing", "population zero",
                          "population missing for some polygons (sum of the others used)",
                          "displacement above polygon population (ratio > 1; kept)", "ratio > 0.1",
                          "tercile cut 1 (ratio)", "tercile cut 2 (ratio)"),
              value = c(nrow(R), sum(!is.na(R$ratio)), sum(R$ratio_flag == "population missing"),
                        sum(R$ratio_flag == "population zero"),
                        sum(R$ratio_flag == "population missing for some polygons"),
                        sum(R$ratio > 1, na.rm = TRUE), sum(R$ratio > 0.1, na.rm = TRUE),
                        signif(br_t[1], 3), signif(br_t[2], 3))), "records-check-ratio-terciles-summary.csv")
tt <- do.call(rbind, lapply(split(R[!is.na(R$ratio_tercile), ], R$ratio_tercile[!is.na(R$ratio_tercile)]), function(x)
  data.frame(ratio_tercile = x$ratio_tercile[1], records = nrow(x), countries = length(unique(x$country)),
             ratio_min = signif(min(x$ratio), 3), ratio_median = signif(median(x$ratio), 3), ratio_max = signif(max(x$ratio), 3),
             displacement_median = median(x$displacement), share_peru = round(mean(x$country == "PER"), 3),
             recurrence_share = round(mean(x$recurrence, na.rm = TRUE), 3),
             controls_median = median(x$n_controls_100km))))
wr(tt, "records-check-ratio-terciles.csv")
th <- as.data.frame.matrix(table(R$hazard, addNA(factor(R$ratio_tercile))))
wr(cbind(hazard = rownames(th), th), "records-check-ratio-terciles-by-hazard.csv")
wr(data.frame(measure = c("main-sample records", "recurrence = 1 (rec_same_365_100 > 0)", "recurrence = 0",
                          "recurrence missing", "recurrence = 1, Peru", "recurrence = 1, outside Peru",
                          "episodes containing recurrence = 1 records", "episodes containing recurrence = 0 records"),
              value = c(nrow(R), sum(R$recurrence == 1, na.rm = TRUE), sum(R$recurrence == 0, na.rm = TRUE),
                        sum(is.na(R$recurrence)), sum(R$recurrence == 1 & R$country == "PER", na.rm = TRUE),
                        sum(R$recurrence == 1 & R$country != "PER", na.rm = TRUE),
                        length(unique(R$episode_id[R$recurrence %in% 1])), length(unique(R$episode_id[R$recurrence %in% 0])))),
   "records-check-recurrence.csv")
dd_log("done")
