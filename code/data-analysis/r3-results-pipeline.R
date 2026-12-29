# Results pipeline. Computes the results of the paper and writes the tables:
#   the changes in mobility in the first week and in weeks 2-3, and the test of the week before;
#   earlier events of the same hazard type; the cyclone-wind sample (Tier 2a) and the province
#   sample (Tier 2b); the reporting outcome; robustness checks; compositional log-ratios; Lee and
#   worst-case bounds; daily curves; and exploratory results with Benjamini-Hochberg q-values.
#
# Outcomes (DD_OUTCOMES):
#   synthetic (default)  simulated panel with planted effects (r2); writes the recovery checks.
#                        Needs no restricted data and no DD_DATA_ROOT. Its output is not a result
#   placebo              Tier 1, 2a and 2b stacks with clean controls relabelled as treated; the
#                        affected polygons' outcomes are never read
#   real                 the results of the paper; needs the restricted data and the pipeline's products
# Outputs: output/validation/results-pipeline/<mode>/ (tables, figures, run receipt); real mode
#   writes to output/results/. Pass results are cached in DD_SCRATCH/results-cache/ (synthetic mode:
#   output/validation/results-pipeline/synthetic/cache/ when DD_SCRATCH is not set);
#   DD_RP_REUSE=true reuses them.
# Run: DD_OUTCOMES=synthetic Rscript code/data-analysis/r3-results-pipeline.R   (or run-synthetic.R)
#      DD_OUTCOMES=real DD_SERIES=full Rscript code/data-analysis/r3-results-pipeline.R
#   DD_RP_BOOT: WCR replications, default 9999; DD_RP_LEE_BOOT: bounds bootstrap, default 999;
#   DD_T2A_PLACEBO_CRITERION / DD_T2B_PLACEBO_CRITERION: whether the placebo criterion was met by Tier 2a and Tier 2b (a9):
#   met, not_met or pending (defaults met / not_met). Results of a sample that did not meet the
#   criterion are indicative only.

source(here::here("code", "R", "paths.R"))
source(here::here("code", "R", "results-guard.R"))
MODE <- dd_outcome_mode()
if (MODE == "real") dd_check_real_run()                               # before any data are touched
source(here::here("code", "R", "pipeline-config.R"))
source(here::here("code", "data-analysis", "r1-results-engine.R"))
source(here::here("code", "data-analysis", "r2-results-synthetic.R"))

source(here::here("code/R/results-scratch.R"))
source(here::here("code/data-analysis/results-sensitivity-setups.R"))
if (MODE == "synthetic") {                                           # no restricted or private file is read
  s_root <- Sys.getenv("DD_SCRATCH", here::here("output", "validation", "results-pipeline", "synthetic", "cache"))
  scratch <- list(run = NA_character_, scratch = file.path(s_root, "synthetic")); scratch_hash <- "synthetic"
} else {
  scratch <- dd_results_context()
  scratch_hash <- dd_verify_results_bundle(scratch$scratch)
}

B <- as.integer(Sys.getenv("DD_RP_BOOT", "9999")); B_LEE <- as.integer(Sys.getenv("DD_RP_LEE_BOOT", "999"))
SEED <- 54000L                                                   # fixed in code
CRITERION <- c("2a" = Sys.getenv("DD_T2A_PLACEBO_CRITERION", "met"), "2b" = Sys.getenv("DD_T2B_PLACEBO_CRITERION", "not_met"))
plot_mode <- if (MODE == "real") "Recorded outcomes." else paste(toupper(MODE), "OUTCOMES - not results.")
OUT <- if (MODE == "real") here::here("output", "results") else here::here("output", "validation", "results-pipeline", MODE)
dir.create(file.path(OUT, "tables"), recursive = TRUE, showWarnings = FALSE); dir.create(file.path(OUT, "figures"), showWarnings = FALSE)
wr <- function(x, f) {
  x <- copy(as.data.table(x))
  if ("tier" %in% names(x) && any(x$tier %in% "Tier 2b") && CRITERION[["2b"]] == "not_met")
    x[tier == "Tier 2b", inference_note := "did not meet the placebo criterion in weeks 2-3; indicative only"]
  fwrite(x, file.path(OUT, "tables", f))
}
t_start <- Sys.time(); timing <- list()
tick <- function(phase) { timing[[length(timing) + 1]] <<- data.table(phase = phase, minutes = round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1)); message(format(Sys.time(), "%H:%M:%S "), phase) }

# ---- Setups --------------------------------------------------------------------------------------
idmc_cols <- function(recs) {
  e <- fread(file.path(scratch$run,"stage1-full/events.csv"), select=c("s2b_event_ID","start_date_accuracy_observed"))
  te <- read.csv(dd_stage_dir("stage2-full", "treated-events.csv"))[, c("event_ID", "rec_diff_365_100", "conc_same_30_100", "conc_diff_30_100")]
  te <- te[!duplicated(te$event_ID), ]
  recs$start_date_accuracy <- e$start_date_accuracy_observed[match(recs$event_ID, e$s2b_event_ID)]
  cbind(recs, te[match(recs$event_ID, te$event_ID), -1])
}
setup_t1 <- function(controls = "clean_main", threshold = 0.9) {
  s2 <- function(...) dd_stage_dir("stage2-full", ...)
  recs <- read.csv(s2("tier1r", "records.csv")); recs$e0 <- as.Date(recs$e0)
  recs <- recs[recs[[switch(controls, clean_main="in_tier1r", clean_unpadded="in_tier1r_unpadded", clean_main_wide="in_tier1r_wide")]], ]
  tr <- read.csv(s2("tier1r", "treated.csv")); tr <- tr[tr$event_ID %in% recs$event_ID, ]
  ms <- read.csv(s2("main-sample.csv")); tr$baseline_reported_share <- ms$baseline_reported_share[match(paste(tr$event_ID, tr$gadm_id), paste(ms$event_ID, ms$gadm_id))]
  # controls and treated rows in a fixed order: placebo draws pick by position
  tr <- dd_sort_keyed(tr, c("event_ID", "gadm_id"))
  ctl <- dd_read_controls(s2("tier1r", "controls.parquet")); ctl <- ctl[ctl[[controls]] & ctl$event_ID %in% recs$event_ID, ]
  if (threshold > 0.9) { tr <- tr[tr$baseline_reported_share %in% NA | tr$baseline_reported_share >= threshold, ]; ctl <- ctl[ctl$baseline_reported_share >= threshold, ] }
  recs$storm <- recs$hazard %in% dd_cfg$forecast_hazards; recs$tier <- "1"
  recs <- idmc_cols(recs)
  tr$pop_polygon <- NA_real_
  tr <- tr[, c("event_ID", "gadm_id", "homonym_unresolved", "conc_province_same_hazard_7d", "baseline_reported_share", "pop_polygon")]
  names(tr)[names(tr) == "homonym_unresolved"] <- "homonym_unresolved_polygon"
  ctl <- split(ctl$gadm_id, ctl$event_ID)
  recs <- recs[recs$event_ID %in% tr$event_ID & recs$event_ID %in% names(ctl), ]
  s <- list(recs = recs, tr = tr[tr$event_ID %in% recs$event_ID, ], ctl = ctl[recs$event_ID]); attr(s, "outcomes") <- "real"; s
}
setup_t2 <- function(tier, exclude_intersection = FALSE, wide = FALSE) {
  s2 <- function(...) dd_stage_dir("stage2-full", ...)
  st <- read.csv(s2("sample-check-tier2", "stacks.csv")); st <- st[st[[if (wide) "in_main_wide" else "in_main"]] & st$tier == tier, ]
  record_flags <- read.csv(s2("sample-check-tier2", "records.csv"))
  st$long_span_dates <- record_flags$long_span_dates[match(st$event_ID, record_flags$event_ID)]
  tr <- read.csv(s2("sample-check-tier2", "treated.csv")); tr <- tr[tr$reporting_ok & tr$stack_id %in% st$stack_id, ]
  # controls and treated rows in a fixed order: placebo draws pick by position
  tr <- dd_sort_keyed(tr, c("stack_id", "gadm_id"))
  ctl <- dd_read_controls(s2("sample-check-tier2", "controls.parquet")); ctl <- ctl[ctl$stack_id %in% st$stack_id, ]
  if (wide) ctl <- ctl[ctl$clean_wide, ]
  if (exclude_intersection) ctl <- ctl[ctl$clean_excl_intersection, ]
  recs <- data.frame(event_ID = st$stack_id, record = st$event_ID, long_span_dates = st$long_span_dates, country = st$country, episode_id = st$episode_id, e0 = as.Date(st$e0_stack),
                     hazard = st$hazard, recurrence = NA_integer_, compound = st$compound, population = NA_real_, tier = tier, homonym_unresolved = FALSE)
  recs$storm <- recs$hazard %in% dd_cfg$forecast_hazards
  tr <- data.frame(event_ID = tr$stack_id, gadm_id = tr$gadm_id, baseline_reported_share = tr$baseline_reported_share, pop_polygon = NA_real_)
  ctl <- split(ctl$gadm_id, ctl$stack_id); recs <- recs[recs$event_ID %in% names(ctl) & recs$event_ID %in% tr$event_ID, ]
  s <- list(recs = recs, tr = tr[tr$event_ID %in% recs$event_ID, ], ctl = ctl[recs$event_ID]); attr(s, "outcomes") <- "real"; s
}

# Cache identities include analysis code and numerical settings. Reuse cannot mix earlier fixtures or outcomes.
todo <- strsplit(Sys.getenv("DD_RP_TIERS", "t1,t2a,t2b"), ",")[[1]]
stopifnot(length(todo)>0L, all(todo %in% c("t1","t2a","t2b")), !anyDuplicated(todo))
cache_key <- digest::digest(list(dd_sha256(file.path(here::here(),c("code/R/results-scratch.R","code/data-analysis/r1-results-engine.R",
  "code/data-analysis/r2-results-synthetic.R","code/data-analysis/r3-results-pipeline.R",
  "code/data-analysis/results-sensitivity-setups.R"))),B,B_LEE,SEED,CRITERION),algo="sha256")
cache <- file.path(dirname(scratch$scratch), "results-cache", scratch_hash, cache_key, paste0("passes-", MODE, "-", paste(todo,collapse="-"), ".rds"))
dir.create(dirname(cache), showWarnings = FALSE, recursive = TRUE)
if (file.exists(cache) && tolower(Sys.getenv("DD_RP_REUSE", "false")) == "true") {
  z <- readRDS(cache); PS <- z$PS; WORLD <- z$WORLD; DEL <- z$DEL; stopifnot(z$mode == MODE)
} else if (MODE == "synthetic") {
  # Tier 1: the default world; Tier 2a: a storm world; Tier 2b: a world of large stacks
  WORLD <- list(t1 = rp_synth_world(SEED + 100L))
  w2a <- rp_synth_world(SEED + 200L, G = 20); w2a$setup$recs$hazard <- "Storm"; w2a$setup$recs$storm <- TRUE; w2a$setup$recs$compound <- runif(nrow(w2a$setup$recs)) < 0.2
  w2b <- rp_synth_world(SEED + 300L, G = 20); w2b$setup$recs$compound <- FALSE
  WORLD$t2a <- w2a; WORLD$t2b <- w2b
  for (t in names(WORLD)) { WORLD[[t]]$setup$recs$tier <- c(t1 = "1", t2a = "2a", t2b = "2b")[[t]]
    WORLD[[t]]$setup$recs <- cbind(WORLD[[t]]$setup$recs, rec_diff_365_100 = rpois(nrow(WORLD[[t]]$setup$recs), 1), conc_same_30_100 = rpois(nrow(WORLD[[t]]$setup$recs), 1), conc_diff_30_100 = rpois(nrow(WORLD[[t]]$setup$recs), .5)) }
  PS <- list()
  PS$t1 <- rp_pass(list(main = list(setup = WORLD$t1$setup, extra = -365L), off_m1 = list(setup = WORLD$t1$setup, offset = -1L),
                        off_p1 = list(setup = WORLD$t1$setup, offset = 1L)), rp_synth_loader(WORLD$t1))
  PS$t2a <- rp_pass(list(main = list(setup = WORLD$t2a$setup)), rp_synth_loader(WORLD$t2a))
  PS$t2b <- rp_pass(list(main = list(setup = WORLD$t2b$setup)), rp_synth_loader(WORLD$t2b))
  for (t in names(WORLD)) {
    variants <- rp_synthetic_variants(WORLD[[t]],t)
    rec <- variants$main$recs
    for (flag in c("long_span_dates","recurrence_uncertain"))
      PS[[t]]$main$occ[, (flag) := rec[[flag]][match(stack,rec$event_ID)]]
    variants$main <- NULL
    PS[[t]] <- c(PS[[t]],rp_pass(lapply(variants,function(z) list(setup=z)),rp_synth_loader(WORLD[[t]])))
  }
  # Exercise the December extension in a separate simulated panel with complete follow-up.
  decworld <- rp_synth_world(SEED+400L,dates=seq(as.Date("2023-01-01"),as.Date("2026-02-12"),by=1),
                             last_event=as.Date("2025-12-31"))
  PS$t1$december <- rp_pass(list(december=list(setup=decworld$setup)),rp_synth_loader(decworld))$december
  rm(decworld)
  # the country deletions map onto the synthetic countries with the most occurrences
  big <- function(t) names(sort(table(PS[[t]]$main$occ$country), decreasing = TRUE))
  DEL <- list(t1 = setNames(big("t1")[1:5], c("BRA", "IDN", "PER", "IND", "PHL")), t2a = setNames(big("t2a")[1:2], c("PHL", "USA")))
  saveRDS(list(PS = PS, WORLD = WORLD, DEL = DEL, mode = MODE), cache)
} else {
  S <- dd_series(); stopifnot(S$full)
  plc <- function(s, k) if (MODE == "placebo") rp_placebo(s, SEED + k) else s
  t1 <- plc(setup_t1(), 1L); t1u <- plc(setup_t1("clean_unpadded"), 2L); t1t <- plc(setup_t1(threshold = 1), 3L)
  t2a <- plc(setup_t2("2a"), 4L); t2ai <- plc(setup_t2("2a", TRUE), 5L); t2b <- plc(setup_t2("2b"), 6L)
  tick("setups")
  pass <- function(variants) rp_pass_par(variants, if (MODE == "placebo") rp_placebo_loader(variants) else rp_loader_meta())
  # Preserve the original main pass ordering and keep the robustness passes independent.
  PS <- list()
  if ("t1" %in% todo) {
    PS$t1 <- pass(list(main=list(setup=t1,extra=-365L),unpadded=list(setup=t1u),thr100=list(setup=t1t),
                            off_m1=list(setup=t1,offset=-1L),off_p1=list(setup=t1,offset=1L)))
  builds <- lapply(setNames(c("threshold75","buffer50","december"),c("threshold75","buffer50","december")),
    function(n) list(setup=plc(rp_scratch_setup(file.path(scratch$scratch,paste0(n,".rds"))),1L)))
  builds$wide <- list(setup=plc(setup_t1("clean_main_wide"),1L))
  PS$t1 <- c(PS$t1,pass(builds))
  }
  if ("t2a" %in% todo) PS$t2a <- pass(list(main=list(setup=t2a),no_intersection=list(setup=t2ai)))
  if ("t2b" %in% todo) {
  PS$t2b <- pass(list(main=list(setup=t2b)))
  PS$t2b$wide <- pass(list(wide=list(setup=plc(setup_t2("2b",wide=TRUE),6L))))$wide
  }
  WORLD <- NULL; DEL <- list(t1 = c(BRA = "BRA", IDN = "IDN", PER = "PER", IND = "IND", PHL = "PHL"), t2a = c(PHL = "PHL", USA = "USA"))
  saveRDS(list(PS = PS, WORLD = WORLD, DEL = DEL, mode = MODE, placebo_dropped = list(t1 = t1$placebo_dropped, t2a = t2a$placebo_dropped, t2b = t2b$placebo_dropped)), cache)
}
tick("passes")

# ---- Area characteristics --------------------------------------------------------------------------
# Placebo and real occurrences get the area characteristics: event-level values by record and
# area-level values by polygon and day 0 (the area covariates, as s3-01 attaches them), so placebo
# polygons carry their own area covariates. The characteristics and their roles come from
# s3-moderator-spec.csv (role = moderator; flags and drought robustness variables are not tested as
# moderators). The synthetic panel keeps its planted m_dep.
SPEC <- fread(here::here("data", "validation", "s3-moderator-spec.csv"))
attach_cov <- function(occ) {
  if (MODE == "synthetic" || is.null(occ)) return(occ)
  if (!exists("COV", inherits = TRUE)) {
    cd <- dd_path("raw-input-data", "covariates", "area-covariates")
    # s3-01 copies these event-level columns from the IDMC export; the Stage 1 table retains them.
    ev <- fread(file.path(scratch$run, "stage1-full/events.csv"), na.strings=c("", "NA"))
    setnames(ev, "s2b_event_ID", "record")
    ev <- unique(ev[, c("record", grep("^export_primary_", names(ev), value = TRUE)), with = FALSE], by = "record")
    st <- as.data.table(arrow::read_parquet(file.path(cd, "area-static.parquet")))[, .(gadm_id, area_grdi = grdi, area_healthcare_within60 = healthcare_share_within60,
                                                                                       area_urban_share = urban_share, area_rural_share = rural_share)]
    yr <- as.data.table(arrow::read_parquet(file.path(cd, "area-year.parquet")))[, .(gadm_id, year, area_population = population, area_young_share = young_share,
                                                                                    area_old_share = old_share, area_education_index = education_index)]
    mo <- as.data.table(arrow::read_parquet(file.path(cd, "area-month-spei.parquet")))[, .(gadm_id, drought_month = month, area_spei_centroid_fallback = spei_centroid_fallback,
      area_drought_share_spei06 = spei06_area_share_le_minus1, area_spei06_mean_capped3 = pmin(pmax(spei06_mean, -3), 3),
      area_spei06_normality_failed_gt50 = spei06_normality_failed_share_of_valid_spei > 0.5)]
    COV <<- list(ev = ev, st = st, yr = yr, mo = mo)
  }
  o <- copy(occ); o <- o[, !duplicated(names(o)), with = FALSE]; o[, `:=`(.row = .I, record_ = if ("record" %in% names(o)) record else stack,
                           year = as.integer(format(as.Date(e0), "%Y")), drought_month = format(as.Date(e0) - as.integer(format(as.Date(e0), "%d")), "%Y-%m"))]
  o <- merge(o, COV$ev, by.x = "record_", by.y = "record", all.x = TRUE, sort = FALSE)
  o <- merge(o, COV$st, by = "gadm_id", all.x = TRUE, sort = FALSE)
  o <- merge(o, COV$yr, by = c("gadm_id", "year"), all.x = TRUE, sort = FALSE)
  o <- merge(o, COV$mo, by = c("gadm_id", "drought_month"), all.x = TRUE, sort = FALSE)
  setorder(o, .row); o[, c(".row", "record_") := NULL]; o[, occ := .I]; o
}
for (t in names(PS)) for (v in names(PS[[t]])) PS[[t]][[v]]$occ <- attach_cov(PS[[t]][[v]]$occ)
if (MODE != "synthetic") tick("covariates attached")

# ---- Helpers -----------------------------------------------------------------------------------
V <- rp_signs(SEED, B, 400)                                     # one sign matrix, columns = clusters
main_keep <- function(A) !(A$occ$homonym_unresolved %in% TRUE)  # keeps every record: no unresolved homonyms remain
fmt_test <- function(r, ...) if (is.null(r)) NULL else cbind(data.table(...), r$joint)
band_rows <- function(r, ...) if (is.null(r)) NULL else cbind(data.table(...), r$bands)
test_all <- function(A, D, w, keep = NULL, weight = NULL, ci = TRUE, bands_ci = RP$bands, X = NULL, j = 1) {
  F <- rp_frame(A, D, w, RP$tested, weight, keep); if (nrow(F$Y) < 5) return(NULL)
  Xf <- if (is.null(X)) NULL else X[D[[w]]$valid & (if (is.null(keep)) TRUE else keep), , drop = FALSE]
  r <- rp_test(F, V, Xf, j, ci = FALSE, twoway = !all(is.na(F$o$episode_id))); if (is.null(r)) return(NULL)
  F4 <- rp_frame(A, D, w, RP$bands, weight, keep)
  per <- rbindlist(lapply(RP$bands, function(b) {
    Xb <- if (is.null(Xf)) matrix(1, nrow(F4$Y), 1) else Xf; cl <- F4$o$country; Vg <- V[, seq_len(length(unique(cl))), drop = FALSE]
    rb <- rp_wcr(F4$Y[, b, drop = FALSE], Xb, j, cl, F4$w, Vg)
    cib <- if (ci && b %in% bands_ci) rp_wcr_ci(F4$Y[, b], Xb, j, cl, F4$w, Vg) else c(lo = NA_real_, hi = NA_real_)
    data.table(band = b, est = unname(rb$est), se = unname(rb$se), lo = cib[["lo"]], hi = cib[["hi"]], p_band_wcr = rb$p_wcr) }))
  r$bands <- per; r
}
hazX <- function(o, extra = NULL) {                                # intercept, extra columns, hazard dummies
  hz <- factor(o$hazard); H <- if (nlevels(hz) > 1) model.matrix(~ hz)[, -1, drop = FALSE] else NULL
  cbind(1, extra, H)
}

# ---- Per-tier analysis ----------------------------------------------------------------------------
step <- function(tier, what) message(format(Sys.time(), "%H:%M:%S "), tier, ": ", what, " (", round(sum(gc(verbose = FALSE)[, 2])), " Mb)")
analyse <- function(tier) {
  P <- PS[[tier]]; A <- P$main; keep0 <- main_keep(A); res <- list()
  A <- rp_subset(A, keep0); D <- rp_window(A)
  tl <- c(t1 = "Tier 1", t2a = "Tier 2a", t2b = "Tier 2b")[[tier]]
  # 1. window tests: pre-trend, tests 1-2, days 21-42
  tests <- lapply(RP$wins, function(w) test_all(A, D, w)); names(tests) <- RP$wins
  res$joint <- rbindlist(lapply(RP$wins, function(w) fmt_test(tests[[w]], tier = tl, window = w)))
  res$bands <- rbindlist(lapply(RP$wins, function(w) band_rows(tests[[w]], tier = tl, window = w)))
  if (tier == "t2a") {                       # storm-linked countries resampled together; Rademacher, all 2^G sign vectors when G <= 12
    A$occ[, storm_group := rp_storm_groups(A$occ)]
    for (w in RP$wins) { F <- rp_frame(A, D, w); if (!nrow(F$Y)) next
      r <- rp_wcr(F$Y, matrix(1, nrow(F$Y)), 1, F$o$storm_group, F$w, rp_signs_small(SEED + 1L, B, uniqueN(F$o$storm_group)))
      res$joint[window == w, `:=`(p_wcr_storm_linked = r$p_wcr, G_storm_linked = r$G)] }
  }
  step(tier, "window tests")
  # 2. eligibility, two steps
  res$elig <- rbindlist(lapply(c("pre", "w1", "w2", "w3"), function(w) {
    x <- data.table(country = A$occ$country, recurrence = A$occ$recurrence, valid = D[[w]]$valid, full_missing = D[[w]]$full_missing)
    rbind(x[, .(tier = tl, window = w, by = "all", level = "all", occurrences = .N, valid = sum(valid), full_missing = sum(full_missing))],
          x[, .(tier = tl, window = w, by = "recurrence", occurrences = .N, valid = sum(valid), full_missing = sum(full_missing)), by = .(level = as.character(recurrence))],
          x[, .(tier = tl, window = w, by = "country", occurrences = .N, valid = sum(valid), full_missing = sum(full_missing)), by = .(level = country)], use.names = TRUE)
  }))
  res$baseline <- data.table(tier = tl, stacks = uniqueN(A$occ$stack), occurrences = nrow(A$occ), countries = uniqueN(A$occ$country),
                             excluded_unresolved = sum(!keep0), placebo_or_synthetic = MODE != "real")
  # 3. reporting outcome
  Rp <- rp_reporting(A)
  res$reporting <- rbindlist(lapply(c("w1", "w2"), function(w) {
    F <- list(o = A$occ, Y = Rp[[w]]$d, w = rep(1, nrow(A$occ))); cl <- F$o$country; Vg <- V[, seq_len(uniqueN(cl))]
    r <- rp_wcr(F$Y, matrix(1, nrow(F$Y)), 1, cl, F$w, Vg); ci <- rp_wcr_ci(F$Y[, 1], matrix(1, nrow(F$Y)), 1, cl, F$w, Vg)
    data.table(tier = tl, outcome = "polygon reported on this day", window = w, est = unname(r$est), lo = ci[["lo"]], hi = ci[["hi"]], p_wcr = r$p_wcr, n = r$n, G = r$G) }))
  step(tier, "reporting")
  # 4. compositional log-ratios of stack-pooled means; floor at 1x, 10x and 0.1x. Two versions:
  # one reference period, and the reference in window-length blocks (reported in the paper).
  res$alr <- rbindlist(lapply(list(c(FALSE, 1), c(FALSE, 10), c(FALSE, 0.1), c(TRUE, 1), c(TRUE, 10), c(TRUE, 0.1)), function(sp) { fac <- sp[2]; L <- rp_alr_pooled(A, D, fac, blocks = as.logical(sp[1]))
    rbindlist(lapply(c("w1", "w2"), function(w) { F <- L[[w]]
      r <- rp_test(F, V, ci = fac == 1, twoway = FALSE)
      cbind(data.table(tier = tl, method = if (sp[1] == 1) "stack-pooled, reference in window-length blocks" else "stack-pooled means, one reference period",
                       floor_factor = fac, window = w, stacks = nrow(F$Y), n_floored = L$n_floored), r$joint,
            bands = paste(sprintf("%s %.4f [%.4f, %.4f]", r$bands$band, r$bands$est, r$bands$lo, r$bands$hi), collapse = "; ")) })) }))
  step(tier, "log-ratios")
  # 5. bounds
  res$lee <- rbindlist(lapply(c("w1", "w2"), function(w) cbind(tier = tl, rp_lee(A, D, w, B_LEE, SEED + 11L))))
  res$worst <- rbindlist(lapply(c("w1", "w2"), function(w) cbind(tier = tl, rp_worstcase(D, w))))
  step(tier, "bounds")
  # 6. daily curves (fixest) with B overlaid
  dl <- lapply(RP$bands, function(b) rp_daily(A, b))
  res$daily <- cbind(tier = tl, rbindlist(lapply(dl, `[[`, "daily"))); res$daily_check <- cbind(tier = tl, rbindlist(lapply(dl, `[[`, "windows")))
  if (tier == "t2a") res$collapse_check <- merge(dl[[1]]$daily[, .(band, rel, polygon_level = est)], rp_daily(A, "b0", TRUE)$daily[, .(band, rel, stack_collapsed = est)], by = c("band", "rel"))
  step(tier, "daily curves")
  # 7. robustness
  rob <- list(); addr <- function(spec, group, A2, D2, w, keep = NULL, weight = NULL) {
    r <- test_all(A2, D2, w, keep, weight); if (is.null(r)) return(invisible())
    rob[[length(rob) + 1]] <<- cbind(data.table(tier = tl, group = group, spec = spec, window = w), r$joint,
                                     dcast(r$bands, . ~ band, value.var = c("est", "lo", "hi"))[, -1]) }
  pend <- function(spec, group, why) rob[[length(rob) + 1]] <<- data.table(tier = tl, group = group, spec = spec, window = c("w1", "w2"), status = why)
  for (w in c("w1", "w2")) {
    addr("main", "main", A, D, w)
    addr(">= 5 clean controls", "controls and sample", A, D, w, A$occ$n_ctl >= 5)
    for (cc in names(DEL[[tier]])) addr(paste0("without ", cc, if (MODE == "synthetic") paste0(" (synthetic ", DEL[[tier]][[cc]], ")") else ""), "country deletions", A, D, w, A$occ$country != DEL[[tier]][[cc]])
    for (rl in c("any", "three_quarter")) addr(paste("missing-day rule:", rl), "estimation and inference", A, rp_window(A, rl), w)
    addr("unweighted stacks (each stack weighs one)", "estimation and inference", A, D, w, weight = 1 / ave(rep(1, nrow(A$occ)), A$occ$stack, FUN = sum))
    pw <- if ("area_population" %in% names(A$occ)) A$occ$area_population else A$occ$pop_polygon   # polygon population, every tier
    if (!all(is.na(pw))) addr("population-weighted stacks (polygon population, event year)", "estimation and inference", A, D, w, !is.na(pw), weight = ifelse(is.na(pw), 0, pw)) else pend("population-weighted stacks", "estimation and inference", "no polygon population")
    addr("pre-period-only comparison", "timing and baseline", A, rp_window(A, contrast = "pre_only"), w)
    addr("controls-only comparison", "timing and baseline", A, rp_window(A, contrast = "ctrl_only"), w)
  }
  if (tier == "t1") {
    for (w in c("w1", "w2")) {
      addr("excluding same-hazard province-concurrent occurrences", "controls and sample", A, D, w, !(A$occ$conc_province_same_hazard_7d %in% TRUE))
      addr("observed-day dates only", "timing and baseline", A, D, w, A$occ$start_date_accuracy %in% "Day")
      Dy <- rp_window(A, contrast = "year"); addr("Dec 2023+ events, same dates a year earlier as baseline", "timing and baseline", A, Dy, w, A$occ$e0 >= as.Date("2023-12-01"))
      for (v in c("off_m1", "off_p1")) { Av <- rp_subset(P[[v]], main_keep(P[[v]])); addr(paste("Pacific day", ifelse(v == "off_m1", "-1", "+1")), "timing and baseline", Av, rp_window(Av), w) }
      if (!is.null(P$unpadded)) {
        Au <- rp_subset(P$unpadded, main_keep(P$unpadded)); Du <- rp_window(Au); common <- intersect(Au$occ$stack, A$occ$stack)
        addr("unpadded control rule, common stacks", "controls and sample", Au, Du, w, Au$occ$stack %in% common)
        addr("unpadded control rule, all unpadded-eligible stacks", "controls and sample", Au, Du, w)
      } else pend("unpadded control rule", "controls and sample", "not simulated")
      if (!is.null(P$thr100)) { At <- rp_subset(P$thr100, main_keep(P$thr100)); addr("reporting threshold 1.0", "controls and sample", At, rp_window(At), w) }
      else pend("reporting threshold 1.0", "controls and sample", "not simulated")
    }
    labels <- c(threshold75="reporting threshold 0.75",buffer50="50 km buffer",
                december="December 2025 included (106 of 107 candidates assessable)")
    if (MODE=="synthetic") labels["december"] <- "December 2025 included (synthetic)"
    for (key in names(labels)) {
      v <- labels[[key]]
      for (w in c("w1","w2"))
        addr(v,if (key=="december") "timing and baseline" else "controls and sample",P[[key]],rp_window(P[[key]]),w)
    }
  }
  if (tier %in% c("t1","t2b")) for (w in c("w1","w2")) {
    addr("stricter exclusion of month-long dates", "controls and sample", A,D,w, !(A$occ$long_span_dates %in% TRUE))
    if (!is.null(P$wide)) {
      Aw <- P$wide; Dw <- rp_window(Aw); both <- intersect(A$occ$stack, Aw$occ$stack)
      addr("main register, common stacks","controls and sample",A,D,w,A$occ$stack %in% both)
      addr("wider register, common stacks","controls and sample",Aw,Dw,w,Aw$occ$stack %in% both)
      addr("wider register, own eligible stacks","controls and sample",Aw,Dw,w)
    }
  }
  if (tier=="t1") for (w in c("w1","w2"))
    addr("excluding uncertain recurrence","controls and sample",A,D,w,!(A$occ$recurrence_uncertain %in% TRUE))
  if (tier == "t2a") for (w in c("w1", "w2")) {
    addr("single-storm records only", "country deletions and storms", A, D, w, !(A$occ$compound %in% TRUE))
    if (!is.null(P$no_intersection)) { Ai <- rp_subset(P$no_intersection, main_keep(P$no_intersection)); addr("footprint-intersection-only polygons removed from the clean pool", "country deletions and storms", Ai, rp_window(Ai), w) }
    else pend("footprint-intersection-only polygons removed from the clean pool", "country deletions and storms", "not simulated")
  }
  res$rob <- rbindlist(rob, fill = TRUE)
  # 7b. area characteristics. Tier 1: every moderator in the spec; Tier 2: area level
  # primary, event level secondary. Each per SD, with hazard; drought models also carry the
  # centroid-fallback flag. Then the three drought checks.
  modv <- if (MODE == "synthetic") data.table(variable = "m_dep", set = "synthetic (planted)") else
    SPEC[role == "moderator" & variable %in% names(A$occ), .(variable, set = if (tier == "t1") "Tier 1" else
      ifelse(startsWith(variable, "area_"), "primary (area level)", "secondary (event level)"))]
  modreg <- function(mv, w, keep = rep(TRUE, nrow(A$occ)), ctrl = NULL) {
    ok <- D[[w]]$valid & !is.na(A$occ[[mv]]) & keep
    if (!is.null(ctrl)) ok <- ok & !is.na(A$occ[[ctrl]])
    if (sum(ok) < 20 || uniqueN(A$occ$country[ok]) < 3) return(NULL)
    o <- A$occ[ok]; z <- cbind(mod = as.numeric(scale(as.numeric(o[[mv]]))))
    if (!is.null(ctrl)) z <- cbind(z, flag = as.numeric(o[[ctrl]]))
    X <- hazX(o, z); X <- X[, qr(X)$pivot[seq_len(qr(X)$rank)], drop = FALSE]; j <- which(colnames(X) == "mod"); if (!length(j)) return(NULL)
    rbindlist(lapply(RP$bands, function(b) { r <- rp_wcr(D[[w]]$d[ok, b, drop = FALSE], X, j, o$country, rep(1, sum(ok)), V[, seq_len(uniqueN(o$country)), drop = FALSE])
      data.table(band = b, est = unname(r$est), p = r$p_wcr, n = sum(ok), G = r$G) }))
  }
  fb <- if ("area_spei_centroid_fallback" %in% names(A$occ)) "area_spei_centroid_fallback" else NULL
  res$mod <- rbindlist(lapply(seq_len(nrow(modv)), function(i) rbindlist(lapply(c("w1", "w2"), function(w) {
    mv <- modv$variable[i]; x <- modreg(mv, w, ctrl = if (grepl("drought|spei", mv)) fb else NULL)
    if (is.null(x)) NULL else cbind(data.table(tier = tl, item = paste("moderator:", mv, "(per SD)"), moderator_set = modv$set[i], window = w), x) }))), fill = TRUE)
  if (all(c("area_drought_share_spei06", "area_spei06_mean_capped3", "area_spei06_normality_failed_gt50", "area_spei_centroid_fallback") %in% names(A$occ))) {
    chk <- list(list("main: share of the polygon with SPEI-6 <= -1 (fallback flag in the model)", "area_drought_share_spei06", TRUE, fb),
                list("SPEI-6 area mean capped at +-3 (fallback flag in the model)", "area_spei06_mean_capped3", TRUE, fb),
                list("without area-months where > 50% of the valid area fails normality", "area_drought_share_spei06", !(A$occ$area_spei06_normality_failed_gt50 %in% TRUE), fb),
                list("without centroid-fallback areas", "area_drought_share_spei06", !(A$occ$area_spei_centroid_fallback %in% TRUE), NULL))
    res$drought <- rbindlist(lapply(chk, function(k) rbindlist(lapply(c("w1", "w2"), function(w) { x <- modreg(k[[2]], w, k[[3]], k[[4]])
      if (is.null(x)) NULL else cbind(data.table(tier = tl, check = k[[1]], variable = k[[2]], window = w), x) }))))
  }
  step(tier, "moderators")
  step(tier, "robustness")
  # 8. exploratory (BH within the tier's exploratory family, later pooled)
  ex <- list(); adde <- function(item, w, r, band = "joint") ex[[length(ex) + 1]] <<- data.table(tier = tl, item = item, window = w, band = band,
                                                                                               est = if (band == "joint" || is.null(r$est)) NA_real_ else r$est, p = if (is.null(r$p)) NA_real_ else r$p)
  for (w in RP$wins) for (b in RP$bands) { x <- res$bands[window == w & band == b]; if (nrow(x)) adde("individual band effect", w, list(est = x$est, p = x$p_band_wcr), b) }
  adde("days 21-42 (joint)", "w3", list(p = res$joint[window == "w3"]$p_wcr))
  for (hz in unique(A$occ$hazard)) for (w in c("w1", "w2")) { r <- test_all(A, D, w, A$occ$hazard == hz, ci = FALSE); if (!is.null(r)) adde(paste("hazard:", hz), w, list(p = r$joint$p_wcr)) }
  dd <- res$daily[rel >= -7]; for (i in seq_len(nrow(dd))) adde("daily coefficient", paste0("day ", dd$rel[i]), list(est = dd$est[i], p = dd$p[i]), dd$band[i])
  if (!is.null(res$mod) && nrow(res$mod)) ex[[length(ex) + 1]] <- res$mod[, .(tier, item = paste0(item, " [", moderator_set, "]"), window, band, est, p)]
  res$ex <- ex
  res$A <- A; res$D <- D
  res
}

# ---- Tier 1 compounding ----------------------------------------------------------------------------
compounding <- function(R1) {
  A <- R1$A; D <- R1$D; out <- list(); ex <- list()
  reg <- function(name, w, keep = rep(TRUE, nrow(A$occ)), extra_cols = NULL, terc = FALSE, fe = NULL, bands = RP$tested, ci = TRUE) {
    ok <- D[[w]]$valid & keep & !is.na(A$occ$recurrence); o <- A$occ[ok]
    X <- hazX(o, cbind(rec = o$recurrence, extra_cols[ok, , drop = FALSE], if (terc) model.matrix(~ factor(o$ratio_tercile))[, -1, drop = FALSE]))
    Y <- D[[w]]$d[ok, bands, drop = FALSE]; wt <- rep(1, sum(ok))
    if (!is.null(fe)) { f <- o[[fe]]; X <- rp_demean(X[, -1, drop = FALSE], f, wt); Y <- rp_demean(Y, f, wt); X <- X[, colSums(abs(X)) > 1e-12, drop = FALSE] }
    j <- which(colnames(X) == "rec"); if (!length(j)) j <- if (is.null(fe)) 2 else 1
    X <- X[, qr(X)$pivot[seq_len(qr(X)$rank)], drop = FALSE]; j <- which(colnames(X) == "rec")
    cl <- o$country; Vg <- V[, seq_len(uniqueN(cl))]
    joint <- rp_wcr(Y, X, j, cl, wt, Vg)
    per <- rbindlist(lapply(bands, function(b) { r <- rp_wcr(Y[, b, drop = FALSE], X, j, cl, wt, Vg)
      ci_ <- if (ci) rp_wcr_ci(Y[, b], X, j, cl, wt, Vg) else c(lo = NA, hi = NA)
      data.table(model = name, window = w, band = b, est = unname(r$est), se = unname(r$se), lo = ci_[["lo"]], hi = ci_[["hi"]], p_wcr = r$p_wcr, n = r$n, G = r$G) }))
    list(joint = data.table(model = name, window = w, W = joint$W, p_wcr = joint$p_wcr, p_chi2 = joint$p_chi2, n = joint$n, G = joint$G), bands = per)
  }
  m <- reg("recurrence x window, with hazard", "w1")
  R <- m$bands[band %in% c("b0", "b100p")][, test := c(b0 = "R1", b100p = "R2")[band]]
  R[, p_holm := rp_holm(p_wcr)]
  out$R12 <- R; out$joint_rec <- m$joint
  out$w2 <- reg("recurrence x window, with hazard", "w2")$bands
  chk <- list()
  for (cc in c("BRA", "IDN", "PER")) { code <- if (MODE == "synthetic") DEL$t1[[cc]] else cc; chk[[cc]] <- reg(paste0("without ", cc), "w1", A$occ$country != code, bands = c("b0", "b100p"))$bands }
  chk$c5 <- reg(">= 5 clean controls", "w1", A$occ$n_ctl >= 5, bands = c("b0", "b100p"))$bands
  sw <- A$occ[, .(has = uniqueN(recurrence)), by = gadm_id][has > 1]$gadm_id
  chk$sw <- if (length(sw) > 5) reg(sprintf("within-polygon switchers (%d polygons)", length(sw)), "w1", A$occ$gadm_id %in% sw, fe = "gadm_id", bands = c("b0", "b100p"))$bands
  out$checks <- rbindlist(chk, fill = TRUE)
  t3 <- reg("ratio-tercile adjusted (exploratory)", "w1", !is.na(A$occ$ratio_tercile), terc = TRUE, ci = FALSE)
  out$tercile <- t3$bands
  # exploratory: concurrence and different-hazard recurrence, each with hazard
  expl <- list()
  for (v in c("rec_diff_365_100", "conc_same_30_100", "conc_diff_30_100")) if (v %in% names(A$occ)) {
    x <- cbind(as.numeric(A$occ[[v]] > 0)); colnames(x) <- v
    ok <- D$w1$valid & !is.na(x[, 1]); o <- A$occ[ok]; X <- hazX(o, x[ok, , drop = FALSE]); X <- X[, qr(X)$pivot[seq_len(qr(X)$rank)], drop = FALSE]
    j <- which(colnames(X) == v); if (!length(j)) next
    r <- rp_wcr(D$w1$d[ok, RP$tested, drop = FALSE], X, j, o$country, rep(1, sum(ok)), V[, seq_len(uniqueN(o$country))])
    expl[[v]] <- data.table(tier = "Tier 1", item = paste0(v, " > 0 (joint)"), window = "w1", band = "joint", est = NA_real_, p = r$p_wcr)
  }
  expl$joint_rec <- data.table(tier = "Tier 1", item = "joint recurrence test", window = "w1", band = "joint", est = NA_real_, p = m$joint$p_wcr)
  expl$terc <- data.table(tier = "Tier 1", item = "tercile-adjusted recurrence interaction", window = "w1", band = t3$bands$band, est = t3$bands$est, p = t3$bands$p_wcr)
  out$ex <- expl
  out
}

# Each tier is analysed in turn and cached (Tier 2b has about 67,000 placebo occurrences, so the
# tiers are not run side by side). DD_RP_TIERS runs a subset; the tables and figures are written
# once all three tiers are cached.
acache <- function(t) file.path(dirname(cache), paste0("analysis-", MODE, "-", t, ".rds"))
for (t in todo) {
  if (file.exists(acache(t)) && tolower(Sys.getenv("DD_RP_REUSE", "false")) == "true") next
  r <- analyse(t); if (t == "t1") r$cmp <- compounding(r)
  if (MODE != "synthetic") r$A <- r$D <- NULL                     # arrays are needed only for the synthetic recovery
  saveRDS(r, acache(t)); rm(r); gc(verbose = FALSE); tick(paste("analysis", t))
}
if (!all(file.exists(acache(c("t1", "t2a", "t2b"))))) { message("Tiers still to analyse: ", paste(c("t1", "t2a", "t2b")[!file.exists(acache(c("t1", "t2a", "t2b")))], collapse = ", ")); quit(save = "no") }
RES <- lapply(c(t1 = "t1", t2a = "t2a", t2b = "t2b"), function(t) readRDS(acache(t))); CMP <- RES$t1$cmp
tick("analysis")

# ---- Tables -----------------------------------------------------------------------------------------
criterion_text <- c(met = "met the placebo criterion", not_met = "did not meet the placebo criterion in weeks 2-3; indicative only", pending = "placebo criterion not yet assessed; indicative only")
criterion_note <- function(t) switch(t, "Tier 1" = "primary", "Tier 2a" = paste0("cyclone-wind sample; ", criterion_text[[CRITERION[["2a"]]]]),
                                     "Tier 2b" = paste0("province sample; ", criterion_text[[CRITERION[["2b"]]]]))
J <- rbindlist(lapply(RES, `[[`, "joint"), fill = TRUE); Bd <- rbindlist(lapply(RES, `[[`, "bands"), fill = TRUE)
J[window %in% c("w1", "w2"), p_holm := rp_holm(p_wcr), by = tier]
J[, family := ifelse(window %in% c("w1", "w2"), sapply(tier, criterion_note), ifelse(window == "pre", "pre-trend", "exploratory"))]
J[, test := fcase(tier == "Tier 1" & window == "w1", "Test 1", tier == "Tier 1" & window == "w2", "Test 2", default = "")]
J[, window_label := RP$win_label[window]]
tab1 <- merge(J[tier == "Tier 1"], dcast(Bd[tier == "Tier 1"], tier + window ~ band, value.var = c("est", "lo", "hi")), by = c("tier", "window"))
wr(tab1[order(match(window, RP$wins))], "table1-primary-tests.csv")
tab2 <- rbind(
  CMP$R12[, .(family = "(a) compounding", test, model, window, band, est, lo, hi, p = p_wcr, p_holm, n, G)],
  CMP$joint_rec[, .(family = "(a) compounding, beside the family", test = "joint recurrence test (3 bands)", model, window, band = "joint", est = NA, lo = NA, hi = NA, p = p_wcr, p_holm = NA, n, G)],
  J[tier != "Tier 1" & window %in% c("w1", "w2"), .(family = family, test = paste(tier, "joint shift"), model = "Equation (1), country WCR", window, band = "joint", est = NA, lo = NA, hi = NA, p = p_wcr, p_holm, n, G,
      p_storm_linked = if ("p_wcr_storm_linked" %in% names(J)) p_wcr_storm_linked else NA_real_, G_storm_linked = if ("G_storm_linked" %in% names(J)) G_storm_linked else NA_integer_)],
  rbindlist(lapply(RES, `[[`, "reporting"))[, .(family = "secondary outcome", test = paste(tier, outcome), model = "Equation (1) on reporting", window, band = "reported", est, lo, hi, p = p_wcr, p_holm = NA, n, G)],
  fill = TRUE)
if (CRITERION[["2b"]] == "not_met") {
  tab2[grepl("^Tier 2b",test), inference_note := "did not meet the placebo criterion in weeks 2-3; indicative only"]
  tab2[grepl("^Tier 2b joint",test), c("p","p_holm") := NA_real_]
}
wr(tab2, "table2-secondary.csv")
wr(Bd[, .(tier, window, window_label = RP$win_label[window], band, band_label = RP$band_label[band], est, se, lo, hi, p_band_wcr)], "table2b-band-effects.csv")
wr(CMP$checks, "table2c-compounding-checks.csv"); wr(CMP$w2, "table2d-compounding-days7-20.csv")
wr(rbindlist(lapply(RES, `[[`, "rob"), fill = TRUE), "table3-robustness.csv")
wr(rbind(rbindlist(lapply(RES, `[[`, "lee"))[, type := "Lee"], rbindlist(lapply(RES, `[[`, "worst"))[, type := "worst case"], fill = TRUE), "table4-bounds.csv")
wr(rbindlist(lapply(RES, `[[`, "alr")), "table5-compositional.csv")
EX <- rbind(rbindlist(lapply(RES, function(r) rbindlist(r$ex, fill = TRUE)), fill = TRUE), rbindlist(CMP$ex), fill = TRUE)
wr(rbindlist(lapply(RES, `[[`, "mod"), fill = TRUE), "table6b-moderators.csv")
if (MODE != "synthetic") wr(rbindlist(lapply(RES, `[[`, "drought"), fill = TRUE), "table3b-drought-checks.csv")
EX[, q_bh := rp_bh(p)]
wr(EX, "table6-exploratory-bh.csv")
wr(rbindlist(lapply(RES, `[[`, "elig")), "table7-window-eligibility.csv"); wr(rbindlist(lapply(RES, `[[`, "baseline")), "table7b-baseline-eligibility.csv")
wr(rbindlist(lapply(RES, `[[`, "daily")), "daily-curves.csv"); wr(rbindlist(lapply(RES, `[[`, "daily_check")), "daily-window-check.csv")
wr(RES$t2a$collapse_check[, difference := stack_collapsed - polygon_level], "daily-tier2a-collapse-check.csv")
tick("tables")

# ---- Figures (theme_dd) -------------------------------------------------------------------------------
fig_ok <- tryCatch({ source(here::here("code", "figures", "theme-dd.R")); TRUE }, error = function(e) { message("figures skipped: ", conditionMessage(e)); FALSE })
if (fig_ok) {
  bl <- setNames(dd_band_labels, RP$bands); win_span <- data.table(window = c("pre", "w1", "w2", "w3"), x0 = c(-7, 0, 7, 21), x1 = c(-1, 6, 20, 42))
  for (t in names(RES)) {
    dl <- RES[[t]]$daily; tl <- unique(dl$tier)
    dl <- rbind(dl, data.table(tier = tl, band = RP$bands, rel = -8, est = 0, se = 0, p = NA), fill = TRUE)
    wb <- merge(Bd[tier == tl], win_span, by = "window"); wb[is.na(lo), `:=`(lo = est - 1.96 * se, hi = est + 1.96 * se)]
    p <- ggplot(dl, aes(rel, est * 100)) +
      geom_hline(yintercept = 0, colour = fr_soft, linewidth = 0.2) + geom_vline(xintercept = -0.5, colour = fr_soft, linewidth = 0.2, linetype = 2) +
      geom_rect(data = wb, aes(xmin = x0 - 0.5, xmax = x1 + 0.5, ymin = lo * 100, ymax = hi * 100), inherit.aes = FALSE, fill = "#08519C", alpha = 0.12) +
      geom_segment(data = wb, aes(x = x0 - 0.5, xend = x1 + 0.5, y = est * 100, yend = est * 100), inherit.aes = FALSE, colour = "#08519C", linewidth = 0.5) +
      geom_linerange(aes(ymin = (est - 1.96 * se) * 100, ymax = (est + 1.96 * se) * 100), colour = fr_mid, linewidth = 0.2) +
      geom_point(size = 0.35, colour = fr_ink) +
      facet_wrap(~ factor(band, RP$bands, bl[RP$bands]), nrow = 1, scales = "free_y") +
      labs(x = "Days since event (reference: days -28 to -8)", y = "Change in share (pp)",
           title = paste0(tl, ": daily curves (fixest) and Equation (1) window effects"),
           caption = paste0(plot_mode, " Points: daily coefficients, 95% CI (country clusters). Bands: Equation (1), WCR bootstrap-t 95% CI.")) +
      ggthemes::geom_rangeframe(colour = fr_ink) + theme_dd() + theme(plot.background = element_rect(fill = "white", colour = NA))
    p <- p + labs(caption=paste(p$labels$caption, if(t=="t2b" && CRITERION[["2b"]]=="not_met") "Tier 2b intervals nominal." else ""))
    ggsave_dd(p, paste0("fig-daily-", t), width = "double", height_mm = 60, dir = file.path(OUT, "figures"))
  }
  rb <- rbindlist(lapply(RES, `[[`, "rob"), fill = TRUE)
  if ("status" %in% names(rb)) rb <- rb[is.na(status)]
  rl <- melt(rb, id.vars = c("tier", "group", "spec", "window"), measure.vars = grep("^(est|lo|hi)_", names(rb), value = TRUE))
  rl[, `:=`(stat = sub("_.*", "", variable), band = sub("^[a-z]+_", "", variable))]
  rl <- dcast(rl, tier + group + spec + window + band ~ stat, value.var = "value")[band %in% RP$tested]
  rl[, spec_f := factor(spec, rev(unique(rb$spec)))]
  p <- ggplot(rl, aes(est * 100, spec_f, colour = window)) + geom_vline(xintercept = 0, colour = fr_soft, linewidth = 0.2) +
    geom_linerange(aes(xmin = lo * 100, xmax = hi * 100), position = position_dodge(0.6), linewidth = 0.3) + geom_point(position = position_dodge(0.6), size = 0.5) +
    facet_grid(tier ~ factor(band, RP$bands, bl[RP$bands]), scales = "free", space = "free_y") +
    scale_colour_manual(values = c(w1 = "#08519C", w2 = "#9ECAE1"), labels = RP$win_label[c("w1", "w2")], name = NULL) +
    labs(x = "Change in share (pp), WCR bootstrap-t 95% CI", y = NULL, title = "Robustness", caption = plot_mode) + theme_dd() + theme(plot.background = element_rect(fill = "white", colour = NA))
  p <- p + labs(caption=paste(p$labels$caption,"Tier 2b intervals nominal."))
  ggsave_dd(p, "fig-robustness", width = "double", height_mm = 230, dir = file.path(OUT, "figures"))
  tick("figures")
}

# ---- Synthetic recovery ---------------------------------------------------------------------------------
if (MODE == "synthetic") {
  rec <- list()
  for (t in names(RES)) {
    A <- RES[[t]]$A; D <- RES[[t]]$D; tru <- WORLD[[t]]$truth
    for (w in RP$wins) {
      m <- tru[window == w][match(paste(A$occ$stack, A$occ$gadm_id), paste(stack, gadm_id))]
      ok <- D[[w]]$valid; truth <- colMeans(as.matrix(m[ok, RP$bands, with = FALSE]))
      x <- Bd[tier == unique(RES[[t]]$joint$tier) & window == w]
      rec[[length(rec) + 1]] <- data.table(tier = x$tier, quantity = "window effect (Equation (1))", window = w, band = x$band, truth = truth[x$band], est = x$est, lo = x$lo, hi = x$hi)
    }
  }
  A <- RES$t1$A; D <- RES$t1$D; e <- WORLD$t1$effects
  rec[[length(rec) + 1]] <- CMP$R12[, .(tier = "Tier 1", quantity = paste(test, "recurrence x days 0-6"), window, band, truth = e$rec[match(band, RP$bands)], est, lo, hi)]
  rec[[length(rec) + 1]] <- RES$t1$mod[window == "w1", .(tier, quantity = item, window, band, truth = e$mod[match(band, RP$bands)] * sd(A$occ$m_dep[D$w1$valid]), est, lo = NA, hi = NA)]
  dtru <- rbindlist(lapply(RP$bands, function(b) data.table(band = b, rel = RP$rel, truth = c(rep(0, 28), rep(e$base["w1", b == RP$bands] + mean(A$occ$recurrence[D$w1$valid]) * e$rec[b == RP$bands], 7), rep(e$base["w2", b == RP$bands], 14), rep(0, 22)))))
  dc <- merge(RES$t1$daily, dtru, by = c("band", "rel"))
  rec[[length(rec) + 1]] <- dc[, .(tier = "Tier 1", quantity = "daily curve (fixest), days -7 to 42", window = "daily", band, truth = mean(truth), est = mean(est),
                                   lo = mean(abs(est - truth) <= 1.96 * se), hi = NA), by = band][, .(tier, quantity, window, band, truth, est, lo, hi)]
  REC <- rbindlist(rec, fill = TRUE)
  REC[, covered := ifelse(is.na(lo) | quantity %like% "daily", NA, lo <= truth & truth <= hi)]
  REC[quantity %like% "daily", note := "est, truth: means over days; lo = share of days with |est - truth| <= 1.96 se"]
  wr(REC, "recovery.csv")
  # A null world (no planted effects): the primary tests should not reject
  W0 <- rp_synth_world(SEED + 100L, effects = rp_synth_effects(0))
  A0 <- rp_pass(list(main = list(setup = W0$setup)), rp_synth_loader(W0))$main; D0 <- rp_window(A0)
  null <- rbindlist(lapply(RP$wins, function(w) { r <- rp_test(rp_frame(A0, D0, w), V, ci = FALSE, twoway = FALSE); cbind(window = w, r$joint) }))
  wr(null, "recovery-null-world.csv")
  # fixest on the stack-collapsed controls against the polygon-level regression (Tier 1 synthetic)
  sub10 <- sort(unique(RES$t1$A$occ$country))[1:10]; A <- rp_subset(RES$t1$A, RES$t1$A$occ$country %in% sub10); o <- A$occ; rel <- RP$rel; ld <- rp_synth_loader(WORLD$t1)
  full <- rbindlist(lapply(unique(o$country), function(cc) { Pc <- ld(cc); rbindlist(lapply(unique(o[country == cc]$stack), function(s) {
    oo <- o[stack == s]; ctl <- WORLD$t1$setup$ctl[[s]]; dts <- oo$e0[1] + rel
    y <- rp_rows(Pc, c(oo$gadm_id, ctl), dts)$b0
    data.table(stack = s, unit = rep(c(paste0("T", oo$occ), paste0(s, ":", ctl)), times = length(rel)), country = cc, rel = rep(rel, each = nrow(y)),
               y = as.vector(y), treated = rep(c(rep(1, nrow(oo)), rep(0, length(ctl))), times = length(rel)),
               w = rep(c(rep(1, nrow(oo)), rep(nrow(oo) / length(ctl), length(ctl))), times = length(rel))) })) }))[!is.na(y)]
  full[, et := ifelse(rel <= -8, -99L, rel)]
  f <- fixest::feols(y ~ i(et, treated, ref = -99) | unit + rel^stack, full, weights = ~w, cluster = ~country, notes = FALSE, warn = FALSE)
  cmp <- merge(rp_daily(A, "b0")$daily[, .(rel, collapsed = est)], data.table(rel = as.integer(sub(".*::(-?[0-9]+):treated", "\\1", names(coef(f)))), polygon_level = coef(f)), by = "rel")
  wr(cmp[, .(rel, collapsed, polygon_level, difference = collapsed - polygon_level)], "recovery-fixest-collapse-check.csv")
  tick("recovery")
}

# ---- Receipt -------------------------------------------------------------------------------------------
wr(data.table(item = c("mode", "wcr_replications", "lee_bootstrap", "seed"), value = c(MODE, B, B_LEE, SEED)), "run-receipt.csv")
tick("done"); wr(rbindlist(timing), "run-times.csv")
