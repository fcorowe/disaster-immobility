# Placebo validation of the two main tests (and the pre-trend test) on the named-location sample (Tier 1).
# Placebo data only; no real effect is estimated. Engine: a8-placebo-engine.R.
#
# Sample: s2-05's Tier 1 sample (padded control rule; no unresolved homonyms remain).
# Equation (1) with the half rule. Paired draws: in each draw, k clean
# controls per stack are relabelled as treated and both windows (and the pre-trend window) are
# tested on the same draw. Main inference: joint country WCR over 0 km, 10-100 km and 100+ km
# (Rademacher, one sign per country shared across the bands, 9,999 replications, signs seeded
# by draw), p = (1 + #{W* >= W}) / (9,999 + 1). Calibration criterion: the draw-level 95%
# interval of the null rejection rate includes 0.05 and lies below 0.075.
# Reported:
#   size and Holm-over-two familywise error with draw-level intervals (WCR; analytic chi2 and F
#     as references);
#   power for shifts of 0.025, 0.05, 0.1, 0.25 and 0.5 pp into the 0 km and the 100+ km bands
#     (taken from the < 10 km band; added on every eligible placebo date, so each valid
#     occurrence's contrast moves by exactly the shift);
#   the share of treated weight in stacks that cannot host a placebo (clean controls <= k);
#   diagnostics: size under the real treated polygons' reporting masks, and with Brazil,
#     Indonesia and Peru each deleted;
#   the pre-trend test (days -7 to -1, storms -7 to -4, against the reference period): size;
#   WCR test-inversion 95% intervals: coverage of the true value (0) on the first DD_PLACEBO_CI_DRAWS
#     draws, with DD_PLACEBO_CI_BOOT replications (a planted shift moves the interval by exactly the
#     shift, so coverage at 0 is coverage at any planted value);
#   paired-date window eligibility of the real treated occurrences (reporting masks only) by
#     window, country and recurrence;
#   the unpadded control rule against the padded rule, on the common stacks and on all eligible
#     stacks of each rule.
# Outputs: stage2-full/tier1r/placebo-final-validation.rds (outside Git); checks
#   output/validation/event-meta-join/stage2-full/placebo-val-*.csv
# Run: DD_SERIES=full Rscript code/data-analysis/a8-placebo-final-validation.R
#   (DD_PLACEBO_DRAWS, DD_PLACEBO_BOOT, DD_PLACEBO_CI_DRAWS, DD_PLACEBO_CI_BOOT; DD_PLACEBO_REUSE=true reuses
#   the saved draws; DD_PLACEBO_COUNTRIES restricts to listed countries for a test run.)

source(here::here("code", "R", "paths.R"))
source(here::here("code", "R", "pipeline-config.R"))
source(here::here("code", "data-analysis", "a8-placebo-engine.R"))
S <- dd_series(); stopifnot(S$full)
chk <- dd_check_dir("stage2-full")
wr <- function(x, f) write.csv(x, file.path(chk, f), row.names = FALSE)
D <- as.integer(Sys.getenv("DD_PLACEBO_DRAWS", "1000"))
B <- as.integer(Sys.getenv("DD_PLACEBO_BOOT", "9999"))
Dci <- as.integer(Sys.getenv("DD_PLACEBO_CI_DRAWS", as.character(D))); Bci <- as.integer(Sys.getenv("DD_PLACEBO_CI_BOOT", "999"))
SEED <- 50020L                                     # fixed in code
rds <- file.path(dd_stage_dir("stage2-full", "tier1r"), "placebo-final-validation.rds")
wilson <- function(x, n) { p <- x / n; z <- 1.96; c0 <- (p + z^2 / (2 * n)) / (1 + z^2 / n); h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  c(rate = p, lo = c0 - h, hi = c0 + h) }
fmt <- function(w) sprintf("%.3f [%.3f-%.3f]", w[1], max(0, w[2]), w[3])
passes <- function(w) w[2] <= 0.05 & w[3] >= 0.05 & w[3] < 0.075

pad <- placebo_setup("clean_main"); unp <- placebo_setup("clean_unpadded")
tc <- Sys.getenv("DD_PLACEBO_COUNTRIES", "")
if (nzchar(tc)) { cs <- strsplit(tc, ",")[[1]]; pad$recs <- pad$recs[pad$recs$country %in% cs, ]; unp$recs <- unp$recs[unp$recs$country %in% cs, ]
  rds <- sub(".rds$", "-test.rds", rds) }
common <- intersect(pad$recs$event_ID[pad$recs$n > pad$recs$k], unp$recs$event_ID[unp$recs$n > unp$recs$k])

t_start <- Sys.time(); timing <- list()
tick <- function(phase) { timing[[length(timing) + 1]] <<- data.frame(phase = phase, minutes = round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1)); dd_log(phase) }
if (file.exists(rds) && tolower(Sys.getenv("DD_PLACEBO_REUSE", "false")) == "true") {
  z <- readRDS(rds); rp <- z$rp; ru <- z$ru; stopifnot(z$D == D, z$seed == SEED)
} else {
  dd_log("padded rule: ", nrow(pad$recs), " records; ", D, " draws")
  rp <- placebo_run_par(pad, D, SEED, c("own", "tr"), list(all = NULL, common = common))
  dd_log("unpadded rule: ", nrow(unp$recs), " records")
  ru <- placebo_run_par(unp, D, SEED + 1L, "own", list(all = NULL, common = common))
  saveRDS(list(rp = rp, ru = ru, D = D, seed = SEED, common = common), rds)
}
tick("draws (padded and unpadded rules)")

# ---- tests per draw -------------------------------------------------------------------------
deltas <- c(0.00025, 0.0005, 0.001, 0.0025, 0.005)
rows <- list()
add <- function(...) rows[[length(rows) + 1]] <<- data.frame(...)
for (d in seq_len(D)) {
  x <- placebo_mat(rp, "own|all", d); V <- placebo_signs(SEED + d, B, nrow(x))
  for (w in PLACEBO$wins) { t0 <- placebo_test(x, w, V)
    add(draw = d, setting = "main", window = w, shift_band = "none", delta = 0, p_wcr = t0[["p_wcr"]], p_chi2 = t0[["p_chi2"]], p_F = t0[["p_F"]],
        se_b0 = NA, n = t0[["n"]]) }
  for (w in c("w1", "w2")) for (bd in c("b0", "b100p")) for (dl in deltas) {
    t1 <- placebo_test(x, w, V, shift = c(if (bd == "b0") dl else 0, 0, if (bd == "b100p") dl else 0))
    add(draw = d, setting = "main", window = w, shift_band = bd, delta = dl, p_wcr = t1[["p_wcr"]], p_chi2 = t1[["p_chi2"]], p_F = t1[["p_F"]], se_b0 = NA, n = t1[["n"]]) }
  xt <- placebo_mat(rp, "tr|all", d)
  for (w in c("w1", "w2")) { t2 <- placebo_test(xt, w, V[, match(rownames(xt), rownames(x))])
    add(draw = d, setting = "treated masks", window = w, shift_band = "none", delta = 0, p_wcr = t2[["p_wcr"]], p_chi2 = t2[["p_chi2"]], p_F = t2[["p_F"]], se_b0 = NA, n = t2[["n"]]) }
  for (cc in intersect(c("BRA", "IDN", "PER"), rownames(x))) for (w in c("w1", "w2")) { t3 <- placebo_test(x, w, V, drop = cc)
    add(draw = d, setting = paste("without", cc), window = w, shift_band = "none", delta = 0, p_wcr = t3[["p_wcr"]], p_chi2 = t3[["p_chi2"]], p_F = t3[["p_F"]], se_b0 = NA, n = t3[["n"]]) }
  for (rule in c("padded", "unpadded")) for (sb in c("all", "common")) {
    rr <- if (rule == "padded") rp else ru; xr <- placebo_mat(rr, paste0("own|", sb), d)
    Vr <- if (identical(rownames(xr), rownames(x))) V else placebo_signs(SEED + 100000L + d, B, nrow(xr))   # same signs as the main test when the countries match
    for (w in c("w1", "w2")) { t4 <- placebo_test(xr, w, Vr)
      h <- xr[, paste0("h.", w)]; g <- xr[, paste(w, "b0", sep = ".")]; G <- nrow(xr); b0 <- sum(g) / sum(h)
      add(draw = d, setting = paste0("rule ", rule, ", ", sb, " stacks"), window = w, shift_band = "none", delta = 0, p_wcr = t4[["p_wcr"]],
          p_chi2 = t4[["p_chi2"]], p_F = t4[["p_F"]], se_b0 = sqrt(G / (G - 1) * sum((g - h * b0)^2)) / sum(h), n = t4[["n"]]) } }
  if (d %% 100 == 0) dd_log("tests: draw ", d)
}
pr <- do.call(rbind, rows)
tick("WCR tests, power, diagnostics")

# ---- size and familywise error -----------------------------------------------------------------
win_lbl <- c(pre = "pre-trend: days -7 to -1 (storms -7 to -4)", w1 = "test 1: days 0-6", w2 = "test 2: days 7-20")
sz <- do.call(rbind, lapply(split(pr[pr$delta == 0, ], list(pr$setting[pr$delta == 0], pr$window[pr$delta == 0]), drop = TRUE), function(z) {
  w <- wilson(sum(z$p_wcr <= 0.05), nrow(z))
  data.frame(setting = z$setting[1], test = win_lbl[z$window[1]], draws = nrow(z), size_wcr = fmt(w), passes_size_criterion = passes(w),
             size_chi2 = fmt(wilson(sum(z$p_chi2 <= 0.05), nrow(z))), size_F = fmt(wilson(sum(z$p_F <= 0.05), nrow(z))),
             valid_occurrences_mean = round(mean(z$n))) }))
sz <- sz[order(sz$setting != "main", sz$setting, sz$test), ]
wr(sz, "placebo-val-size.csv")
holm <- function(p1, p2) { lo <- pmin(p1, p2); hi <- pmax(p1, p2); r_lo <- lo <= .025; r_hi <- r_lo & hi <= .05
  list(any = r_lo, t1 = ifelse(p1 <= p2, r_lo, r_hi), t2 = ifelse(p2 < p1, r_lo, r_hi)) }
pv <- function(st, w, bd = "none", dl = 0) { z <- pr[pr$setting == st & pr$window == w & pr$shift_band == bd & pr$delta == dl, ]; z <- z[order(z$draw), ]; z }
fw <- do.call(rbind, lapply(unique(pr$setting[pr$window == "w1" & pr$delta == 0]), function(st) {
  a <- pv(st, "w1"); b <- pv(st, "w2"); h <- holm(a$p_wcr, b$p_wcr); w <- wilson(sum(h$any), nrow(a))
  data.frame(setting = st, draws = nrow(a), holm_familywise_wcr = fmt(w), passes_size_criterion = passes(w),
             holm_familywise_chi2 = fmt(wilson(sum(holm(a$p_chi2, b$p_chi2)$any), nrow(a)))) }))
wr(fw, "placebo-val-familywise.csv")

# ---- power (Holm over two; WCR) ----------------------------------------------------------------
pw <- do.call(rbind, lapply(c("b0", "b100p"), function(bd) do.call(rbind, lapply(deltas, function(dl) {
  s1 <- pv("main", "w1", bd, dl); s2 <- pv("main", "w2", bd, dl); n1 <- pv("main", "w1"); n2 <- pv("main", "w2")
  data.frame(shift_into = c(b0 = "0 km", b100p = "100+ km")[bd], shift_pp = 100 * dl,
             test1_unadjusted = mean(s1$p_wcr <= .05), test1_holm = mean(holm(s1$p_wcr, n2$p_wcr)$t1),
             test2_unadjusted = mean(s2$p_wcr <= .05), test2_holm = mean(holm(n1$p_wcr, s2$p_wcr)$t2),
             both_windows_any_holm = mean(holm(s1$p_wcr, s2$p_wcr)$any)) }))))
wr(pw, "placebo-val-power.csv")

# ---- hosting, unpadded comparison --------------------------------------------------------------
hs <- function(r, lbl) { h <- r$hosting; data.frame(rule = lbl, stacks = nrow(h), stacks_hosting = sum(h$hosts),
  treated_occurrences = sum(h$k), share_of_treated_weight_not_hosting = round(sum(h$k[!h$hosts]) / sum(h$k), 4),
  countries = length(unique(h$country)), countries_hosting = length(unique(h$country[h$hosts]))) }
wr(rbind(hs(rp, "padded (main)"), hs(ru, "unpadded")), "placebo-val-hosting.csv")
cmp <- do.call(rbind, lapply(grep("^rule ", unique(pr$setting), value = TRUE), function(st) do.call(rbind, lapply(c("w1", "w2"), function(w) {
  z <- pv(st, w); data.frame(setting = st, test = win_lbl[w], draws = nrow(z), size_wcr = fmt(wilson(sum(z$p_wcr <= .05), nrow(z))),
    mean_country_se_b0_pp = round(100 * mean(z$se_b0), 4), valid_occurrences_mean = round(mean(z$n))) }))))
wr(cmp, "placebo-val-unpadded-vs-padded.csv")

# ---- WCR test-inversion intervals: coverage on placebo data --------------------------------------
ci <- list()
for (d in seq_len(min(Dci, D))) {
  x <- placebo_mat(rp, "own|all", d); V <- placebo_signs(SEED + 200000L + d, Bci, nrow(x))
  for (w in c("w1", "w2")) for (bd in PLACEBO$bands) {
    h <- x[, paste0("h.", w)]; g <- x[, paste(w, bd, sep = ".")]
    r0 <- placebo_wcr_ci(g, h, V)
    ci[[length(ci) + 1]] <- data.frame(draw = d, window = w, band = bd, truth_pp = 0, est = r0[["est"]], lo = r0[["lo"]], hi = r0[["hi"]], se = r0[["se"]])
  }
}
ci <- do.call(rbind, ci)
tick("interval coverage")
cov <- do.call(rbind, lapply(split(ci, list(ci$window, ci$band, ci$truth_pp), drop = TRUE), function(z) {
  t <- z$truth_pp[1] / 100; w <- wilson(sum(z$lo <= t & z$hi >= t), nrow(z))
  data.frame(window = win_lbl[z$window[1]], band = z$band[1], planted_shift_pp = z$truth_pp[1], draws = nrow(z), replications = Bci,
             coverage_95 = fmt(w), mean_width_pp = round(100 * mean(z$hi - z$lo), 4),
             mean_width_over_2x1.96se = round(mean((z$hi - z$lo) / (2 * 1.96 * z$se)), 3)) }))
wr(cov[order(cov$window, cov$band, cov$planted_shift_pp), ], "placebo-val-interval-coverage.csv")

# ---- paired-date window eligibility of the real treated occurrences ------------------------------
el <- rp$eligibility
el$rec <- ifelse(el$recurrence == 1, "recurrent", "first")
tab <- function(by) do.call(rbind, lapply(split(el, el[[by]]), function(z) data.frame(group = z[[by]][1], occurrences = nrow(z),
  w1_valid = sum(z$w1), w1_share = round(mean(z$w1), 4), w1_fully_missing = sum(z$nw1 == 0),
  w2_valid = sum(z$w2), w2_share = round(mean(z$w2), 4), w2_fully_missing = sum(z$nw2 == 0),
  pre_valid = sum(z$pre), pre_share = round(mean(z$pre), 4))))
tot <- tab("rec"); tot <- rbind(data.frame(group = "all", occurrences = nrow(el), w1_valid = sum(el$w1), w1_share = round(mean(el$w1), 4),
  w1_fully_missing = sum(el$nw1 == 0), w2_valid = sum(el$w2), w2_share = round(mean(el$w2), 4), w2_fully_missing = sum(el$nw2 == 0),
  pre_valid = sum(el$pre), pre_share = round(mean(el$pre), 4)), tot)
wr(cbind(by = c("all", rep("recurrence", nrow(tot) - 1)), tot), "placebo-val-eligibility.csv")
ec <- tab("country"); ec <- ec[order(ec$w1_share, -ec$occurrences), ]
wr(ec, "placebo-val-eligibility-by-country.csv")
saveRDS(list(pr = pr, ci = ci), sub(".rds$", "-tests.rds", rds))
tick("tables")
wr(cbind(do.call(rbind, timing), draws = D, replications = B, ci_draws = min(Dci, D), ci_replications = Bci,
         reused_draws = tolower(Sys.getenv("DD_PLACEBO_REUSE", "false")) == "true", cores = 2), "placebo-val-run-times.csv")
dd_log("done")
