# Placebo validation of the cyclone-wind sample (Tier 2a) and the province sample (Tier 2b), each tier
# separately. Placebo data only. Engine: a8-placebo-engine.R.
#
# Stacks: s2t-01's main stacks (Tier 2a onset cohorts; Tier 2b records, including the
# province-only homonyms). Equation (1) with the half rule; paired draws; joint country
# WCR over 0 km, 10-100 km and 100+ km (9,999 replications, p = (1 + #{W* >= W}) / 10,000);
# the calibration criterion of a8; each tier's Holm family over the two windows. A tier that fails is
# reported descriptively only.
# Also: power for 0.025-0.5 pp shifts; the share of treated weight unable to host a placebo;
# the pre-trend test; size under the real treated reporting masks; Tier 2a leave-Philippines-out
# and leave-USA-out (separately); cross-border storm dependence in Tier 2a (countries linked by a
# shared storm are resampled together: WCR with one sign per linked group, against one sign per
# country; Rademacher signs, all 2^G vectors when G <= 12, beside 9,999 random
# draws and Webb's six-point weights).
# Outputs: stage2-full/sample-check-tier2/placebo-tier2-validation.rds (outside Git); checks
#   output/validation/event-meta-join/stage2-full/placebo-t2-*.csv
# Run: DD_SERIES=full Rscript code/data-analysis/a9-placebo-tier2-validation.R            (Tier 2a)
#      DD_PLACEBO_TIERS=2b DD_SERIES=full Rscript code/data-analysis/a9-placebo-tier2-validation.R (Tier 2b)
#   (DD_PLACEBO_DRAWS, DD_PLACEBO_BOOT; DD_PLACEBO_REUSE=true reuses saved draws.)

source(here::here("code", "R", "paths.R"))
source(here::here("code", "R", "pipeline-config.R"))
source(here::here("code", "data-analysis", "a8-placebo-engine.R"))
S <- dd_series(); stopifnot(S$full)
chk <- dd_check_dir("stage2-full")
wr <- function(x, f) write.csv(x, file.path(chk, f), row.names = FALSE)
D <- as.integer(Sys.getenv("DD_PLACEBO_DRAWS", "1000")); B <- as.integer(Sys.getenv("DD_PLACEBO_BOOT", "9999"))
SEED <- 50070L                                     # fixed in code
rds <- file.path(dd_stage_dir("stage2-full", "sample-check-tier2"), "placebo-tier2-validation.rds")
wilson <- function(x, n) { p <- x / n; z <- 1.96; c0 <- (p + z^2 / (2 * n)) / (1 + z^2 / n); h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  c(p, c0 - h, c0 + h) }
fmt <- function(w) sprintf("%.3f [%.3f-%.3f]", w[1], max(0, w[2]), w[3])
passes <- function(w) w[2] <= 0.05 & w[3] >= 0.05 & w[3] < 0.075
holm <- function(p1, p2) { lo <- pmin(p1, p2); hi <- pmax(p1, p2); r_lo <- lo <= .025; r_hi <- r_lo & hi <= .05
  list(any = r_lo, t1 = ifelse(p1 <= p2, r_lo, r_hi), t2 = ifelse(p2 < p1, r_lo, r_hi)) }

setup_t2 <- function(tier) {
  s2 <- function(...) dd_stage_dir("stage2-full", ...)
  st <- read.csv(s2("sample-check-tier2", "stacks.csv")); st <- st[st$in_main & st$tier == tier, ]
  tr <- read.csv(s2("sample-check-tier2", "treated.csv")); tr <- tr[tr$reporting_ok & tr$stack_id %in% st$stack_id, ]
  tr$e0 <- as.Date(tr$e0)
  # controls and treated rows in a fixed order: draws pick by position
  tr <- dd_sort_keyed(tr, c("stack_id", "gadm_id"))
  ctl <- dd_read_controls(s2("sample-check-tier2", "controls.parquet")); ctl <- ctl[ctl$stack_id %in% st$stack_id, ]
  con <- dd_duckdb(); on.exit(dbDisconnect(con, shutdown = TRUE))
  gaps <- dbGetQuery(con, sprintf("SELECT ds FROM read_parquet('%s') GROUP BY ds HAVING count_if(has_meta) = 0",
                                  dd_sql_path(file.path(s2("panel"), "*", "*.parquet"))))$ds
  recs <- data.frame(event_ID = st$stack_id, record = st$event_ID, country = st$country, episode_id = st$episode_id,
                     e0 = as.Date(st$e0_stack), hazard = st$hazard, recurrence = NA, compound = st$compound)
  recs$k <- as.integer(table(factor(tr$stack_id, levels = recs$event_ID)))
  recs$n <- as.integer(table(factor(ctl$stack_id, levels = recs$event_ID)))
  recs$storm <- recs$hazard %in% dd_cfg$forecast_hazards
  list(recs = recs[order(recs$country, recs$episode_id, recs$event_ID), ], tr = data.frame(event_ID = tr$stack_id, gadm_id = tr$gadm_id, e0 = tr$e0),
       ctl = split(ctl$gadm_id, ctl$stack_id), gaps = as.Date(gaps))
}
# Tiers to validate (DD_PLACEBO_TIERS, default "2a"). Tier 2b needs the homonym classification,
# because the province-only homonyms are among its records.
tiers <- strsplit(Sys.getenv("DD_PLACEBO_TIERS", "2a"), ",")[[1]]; stopifnot(all(tiers %in% c("2a", "2b")))
t_start <- Sys.time(); timing <- list()
tick <- function(phase) { timing[[length(timing) + 1]] <<- data.frame(phase = phase, minutes = round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1)); dd_log(phase) }
set_a <- setup_t2("2a"); set_b <- setup_t2("2b")
rds <- sub(".rds$", paste0("-", paste(tiers, collapse = "-"), ".rds"), rds)
if (file.exists(rds) && tolower(Sys.getenv("DD_PLACEBO_REUSE", "false")) == "true") {
  z <- readRDS(rds); ra <- z$ra; rb <- z$rb; stopifnot(z$D == D)
} else {
  ra <- if ("2a" %in% tiers) placebo_run_par(set_a, D, SEED, c("own", "tr")) else NULL
  rb <- if ("2b" %in% tiers) placebo_run_par(set_b, D, SEED + 1L, c("own", "tr")) else NULL
  saveRDS(list(ra = ra, rb = rb, D = D, seed = SEED), rds)
}
tick("draws")

# Tier 2a countries linked by a shared storm (IBTrACS ID in the episode id "2a-<ISO3>-<storm>")
storms <- unique(data.frame(country = set_a$recs$country, storm = sub("^2a-[A-Z]{3}-", "", set_a$recs$episode_id)))
grp <- setNames(seq_along(unique(storms$country)), unique(storms$country))
repeat { ch <- FALSE
  for (s in unique(storms$storm)) { cs <- storms$country[storms$storm == s]; m <- min(grp[cs]); if (any(grp[cs] != m)) { grp[grp %in% grp[cs]] <- m; ch <- TRUE } }
  if (!ch) break }
linked <- split(names(grp), grp); linked <- linked[lengths(linked) > 1]

deltas <- c(0.00025, 0.0005, 0.001, 0.0025, 0.005)
rows <- list(); add <- function(...) rows[[length(rows) + 1]] <<- data.frame(...)
for (tier in tiers) {
  rr <- if (tier == "2a") ra else rb
  for (d in seq_len(D)) {
    x <- placebo_mat(rr, "own|all", d); V <- placebo_signs(SEED + (tier == "2b") * 500000L + d, B, nrow(x))
    for (w in PLACEBO$wins) add(tier = tier, draw = d, setting = "main", window = w, band = "none", delta = 0, p = placebo_test(x, w, V)[["p_wcr"]])
    for (w in c("w1", "w2")) for (bd in c("b0", "b100p")) for (dl in deltas)
      add(tier = tier, draw = d, setting = "main", window = w, band = bd, delta = dl,
          p = placebo_test(x, w, V, shift = c(if (bd == "b0") dl else 0, 0, if (bd == "b100p") dl else 0))[["p_wcr"]])
    xt <- placebo_mat(rr, "tr|all", d)
    for (w in c("w1", "w2")) add(tier = tier, draw = d, setting = "treated masks", window = w, band = "none", delta = 0,
                                 p = placebo_test(xt, w, V[, match(rownames(xt), rownames(x)), drop = FALSE])[["p_wcr"]])
    if (tier == "2a") {
      for (cc in intersect(c("PHL", "USA"), rownames(x))) for (w in c("w1", "w2")) {
        add(tier = tier, draw = d, setting = paste("without", cc), window = w, band = "none", delta = 0, p = placebo_test(x, w, V, drop = cc)[["p_wcr"]])
        add(tier = tier, draw = d, setting = paste("without", cc), window = w, band = "b0", delta = 0.001,
            p = placebo_test(x, w, V, shift = c(0.001, 0, 0), drop = cc)[["p_wcr"]]) }
      # storm-linked groups resampled together
      gid <- ifelse(rownames(x) %in% unlist(linked), sapply(rownames(x), function(cc) { i <- which(vapply(linked, function(l) cc %in% l, logical(1))); if (length(i)) paste0("L", i) else cc }), rownames(x))
      # Main version: Rademacher signs, all 2^G vectors when G <= 12 (exact p-value). For
      # comparison: 9,999 random Rademacher draws and Webb's six-point weights.
      xg <- rowsum(x, gid); Ve <- placebo_signs_small(SEED + 900000L + d, B, nrow(xg))
      Vg <- placebo_signs(SEED + 900000L + d, B, nrow(xg)); Vw <- placebo_signs(SEED + 1900000L + d, B, nrow(xg), "webb")
      for (w in c("w1", "w2")) {
        add(tier = tier, draw = d, setting = "storm-linked countries resampled together", window = w, band = "none", delta = 0, p = placebo_test(xg, w, Ve)[["p_wcr"]])
        add(tier = tier, draw = d, setting = "storm-linked, 9,999 random Rademacher draws", window = w, band = "none", delta = 0, p = placebo_test(xg, w, Vg)[["p_wcr"]])
        add(tier = tier, draw = d, setting = "storm-linked, Webb weights", window = w, band = "none", delta = 0, p = placebo_test(xg, w, Vw)[["p_wcr"]])
        # power for a 0.1 pp shift into 0 km, as for the leave-outs
        add(tier = tier, draw = d, setting = "storm-linked countries resampled together", window = w, band = "b0", delta = 0.001,
            p = placebo_test(xg, w, Ve, shift = c(0.001, 0, 0))[["p_wcr"]])
        add(tier = tier, draw = d, setting = "storm-linked, 9,999 random Rademacher draws", window = w, band = "b0", delta = 0.001,
            p = placebo_test(xg, w, Vg, shift = c(0.001, 0, 0))[["p_wcr"]]) }
      add(tier = tier, draw = d, setting = "storm-linked clusters in this draw", window = "w1", band = "none", delta = -1, p = nrow(xg))
    }
  }
  dd_log("Tier ", tier, " tests done")
}
pr <- do.call(rbind, rows)
tick("WCR tests")

wl <- c(pre = "pre-trend", w1 = "days 0-6", w2 = "days 7-20")
pv <- function(t, st, w, bd = "none", dl = 0) { z <- pr[pr$tier == t & pr$setting == st & pr$window == w & pr$band == bd & pr$delta == dl, ]; z[order(z$draw), "p"] }
sz <- do.call(rbind, lapply(split(pr[pr$delta == 0, ], list(pr$tier[pr$delta == 0], pr$setting[pr$delta == 0], pr$window[pr$delta == 0]), drop = TRUE), function(z) {
  w <- wilson(sum(z$p <= .05), nrow(z)); data.frame(tier = z$tier[1], setting = z$setting[1], test = wl[z$window[1]], draws = nrow(z), size_wcr = fmt(w), passes_size_criterion = passes(w)) }))
wr(sz[order(sz$tier, sz$setting != "main", sz$setting, sz$test), ], "placebo-t2-size.csv")
fw <- do.call(rbind, lapply(tiers, function(t) do.call(rbind, lapply(unique(pr$setting[pr$tier == t & pr$window == "w1" & pr$delta == 0]), function(st) {
  h <- holm(pv(t, st, "w1"), pv(t, st, "w2")); w <- wilson(sum(h$any), length(h$any))
  data.frame(tier = t, setting = st, draws = length(h$any), holm_familywise_wcr = fmt(w), passes_size_criterion = passes(w)) }))))
wr(fw, "placebo-t2-familywise.csv")
pw <- do.call(rbind, lapply(tiers, function(t) do.call(rbind, lapply(c("b0", "b100p"), function(bd) do.call(rbind, lapply(deltas, function(dl) {
  s1 <- pv(t, "main", "w1", bd, dl); s2 <- pv(t, "main", "w2", bd, dl); n1 <- pv(t, "main", "w1"); n2 <- pv(t, "main", "w2")
  data.frame(tier = t, shift_into = c(b0 = "0 km", b100p = "100+ km")[bd], shift_pp = 100 * dl, test1_holm = mean(holm(s1, n2)$t1),
             test2_holm = mean(holm(n1, s2)$t2)) }))))))
if ("2a" %in% tiers) pw <- rbind(pw, do.call(rbind, lapply(c("without PHL", "without USA", "storm-linked countries resampled together",
                                                             "storm-linked, 9,999 random Rademacher draws"), function(st) {
  s1 <- pv("2a", st, "w1", "b0", 0.001); s2 <- pv("2a", st, "w2", "b0", 0.001); n1 <- pv("2a", st, "w1"); n2 <- pv("2a", st, "w2")
  data.frame(tier = paste("2a", st), shift_into = "0 km", shift_pp = 0.1, test1_holm = mean(holm(s1, n2)$t1), test2_holm = mean(holm(n1, s2)$t2)) })))
wr(pw, "placebo-t2-power.csv")
hs <- function(r, t) { h <- r$hosting; data.frame(tier = t, stacks = nrow(h), stacks_hosting = sum(h$hosts), treated_occurrences = sum(h$k),
  share_of_treated_weight_not_hosting = round(sum(h$k[!h$hosts]) / sum(h$k), 4), countries = length(unique(h$country)),
  countries_hosting = length(unique(h$country[h$hosts]))) }
wr(rbind(if (!is.null(ra)) hs(ra, "2a"), if (!is.null(rb)) hs(rb, "2b")), "placebo-t2-hosting.csv")
wr(data.frame(linked_group = seq_along(linked), countries = vapply(linked, paste, character(1), collapse = " + ")), "placebo-t2-storm-linked-countries.csv")
if ("2a" %in% tiers) { sp <- data.frame(window = c("w1", "w2"), spearman_p_country_vs_linked = sapply(c("w1", "w2"), function(w)
  round(cor(pv("2a", "main", w), pv("2a", "storm-linked countries resampled together", w), method = "spearman"), 3)),
  spearman_p_linked_enumerated_vs_random = sapply(c("w1", "w2"), function(w)
  round(cor(pv("2a", "storm-linked countries resampled together", w), pv("2a", "storm-linked, 9,999 random Rademacher draws", w), method = "spearman"), 3)),
  max_abs_p_enumerated_minus_random = sapply(c("w1", "w2"), function(w)
  round(max(abs(pv("2a", "storm-linked countries resampled together", w) - pv("2a", "storm-linked, 9,999 random Rademacher draws", w))), 4)),
  storm_linked_clusters_per_draw = paste(range(pr$p[pr$setting == "storm-linked clusters in this draw"]), collapse = "-"))
wr(sp, "placebo-t2-storm-linked-agreement.csv") }
saveRDS(pr, sub(".rds$", "-tests.rds", rds))
wr(cbind(do.call(rbind, timing), tiers = paste(tiers, collapse = "+"), draws = D, replications = B), "placebo-t2-run-times.csv")
dd_log("done")
