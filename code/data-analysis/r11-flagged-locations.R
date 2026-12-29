# Robustness: records with a flagged location left out. The bridge audit (s1-11) flags 44 of 7,001
# locations: a polygon with the location's name lies more than 10 km from the assigned area, or the
# assigned area is outside the parent unit named in the record. Added after the main results were seen.
#   Sample: named-location sample (Tier 1), no unresolved homonyms remain (main_keep), as in r3 and r10.
#   Counts: which flagged records and area-record pairs are in that sample, by country and flag group.
#   Estimates, days 0-6 (w1) and 7-20 (w2):
#     main                       must reproduce table1-primary-tests.csv, otherwise the script stops
#     without flagged records    every record with a flagged location left out
#     without flagged Brazil     only the records with a flagged location in Brazil left out
#   Joint test over the three tested shares (0 km, 10-100 km, 100+ km), wild cluster restricted bootstrap by
#   country, 9,999 draws, same seed and sign matrix as r3; Holm across the two windows within each sample.
# It is a separate script, not a block in r3, because r3's checksum identifies the cached stack passes.
# test_all is r3's, copied below unchanged.
# Inputs: the pass cache written by r3 (as r10) and the list of flagged locations written by s1-11,
#   output/validation/event-meta-join/stage1-full/bridge-flags-for-review.csv (not supplied: IDMC records).
# Outputs: output/results/tables/ (real) or output/validation/results-pipeline/<mode>/tables/:
#   table11-flagged-locations.csv, and table11b-flagged-locations-list.csv (IDMC record identifiers and
#   names: not supplied). In real mode the script stops if either exists.
# Run (placebo): DD_OUTCOMES=placebo DD_R10_CACHE=<passes-placebo-t1-t2a-t2b.rds> Rscript code/data-analysis/r11-flagged-locations.R
# Run (real):    DD_OUTCOMES=real DD_T2B_PLACEBO_CRITERION=not_met Rscript code/data-analysis/r11-flagged-locations.R

t_start <- Sys.time()
source(here::here("code", "R", "paths.R"))
source(here::here("code", "R", "results-guard.R"))
MODE <- dd_outcome_mode()
if (MODE == "real") dd_check_real_run()                               # before any data are touched
suppressPackageStartupMessages(library(data.table))
source(here::here("code", "R", "pipeline-config.R"))
source(here::here("code", "data-analysis", "r1-results-engine.R"))
source(here::here("code/R/results-scratch.R"))
OUT <- if (MODE == "real") here::here("output", "results", "tables") else here::here("output", "validation", "results-pipeline", MODE, "tables")
F11 <- file.path(OUT, "table11-flagged-locations.csv"); F11B <- file.path(OUT, "table11b-flagged-locations-list.csv")
if (MODE == "real" && any(file.exists(c(F11, F11B)))) stop("Refusing to overwrite the real tables 11 and 11b.")
scratch <- dd_results_context(); scratch_hash <- dd_verify_results_bundle(scratch$scratch)

# Same settings and cache identity as r3
B <- as.integer(Sys.getenv("DD_RP_BOOT", "9999")); B_LEE <- as.integer(Sys.getenv("DD_RP_LEE_BOOT", "999")); SEED <- 54000L
CRITERION <- c("2a" = Sys.getenv("DD_T2A_PLACEBO_CRITERION", "met"), "2b" = Sys.getenv("DD_T2B_PLACEBO_CRITERION", "not_met"))
if (MODE == "real" && (B != 9999L || CRITERION[["2a"]] != "met" || CRITERION[["2b"]] != "not_met"))
  stop("Table 11 requires the real run with 9,999 draws, the placebo criterion met by Tier 2a and not met by Tier 2b.")
cache_key <- digest::digest(list(dd_sha256(file.path(here::here(), c("code/R/results-scratch.R", "code/data-analysis/r1-results-engine.R",
  "code/data-analysis/r2-results-synthetic.R", "code/data-analysis/r3-results-pipeline.R",
  "code/data-analysis/results-sensitivity-setups.R"))), B, B_LEE, SEED, CRITERION), algo = "sha256")
cache <- file.path(dirname(scratch$scratch), "results-cache", scratch_hash, cache_key, paste0("passes-", MODE, "-t1-t2a-t2b.rds"))
if (MODE != "real" && nzchar(Sys.getenv("DD_R10_CACHE"))) cache <- Sys.getenv("DD_R10_CACHE")   # never in real mode
if (!file.exists(cache)) stop("No r3 pass cache for this mode and code: ", cache, ". Run r3-results-pipeline.R first.")
z <- readRDS(cache); stopifnot(z$mode == MODE); P <- z$PS$t1$main; rm(z); invisible(gc(verbose = FALSE))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
NOTE <- "robustness; added after the main results were seen; flagged locations left out"
wr <- function(x, f) { x <- copy(as.data.table(x)); x[, note := NOTE]; fwrite(x, f) }

# ---- r3 helper, unchanged -------------------------------------------------------------------------
V <- rp_signs(SEED, B, 400)
main_keep <- function(A) !(A$occ$homonym_unresolved %in% TRUE)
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

# ---- Sample and flagged locations -------------------------------------------------------------------
excluded_homonym <- unique(P$occ$stack[!main_keep(P)])
A <- rp_subset(P, main_keep(P)); rm(P); D <- rp_window(A); o <- A$occ
fl <- fread(here::here("output", "validation", "event-meta-join", "stage1-full", "bridge-flags-for-review.csv"), na.strings = c("", "NA"))
stopifnot(nrow(fl) == 44L, !anyDuplicated(fl$place_id))
fl[, flag_group := fcase(ISO3 == "PAK", "Pakistan, former tribal districts", ISO3 %in% c("AGO", "SSD"), "Angola and South Sudan, boundary or spelling",
                         ISO3 == "BRA", "Brazil, municipality with a similar name", default = "Other ambiguous names")]
fl[, `:=`(record_in_sample = s2b_event_ID %in% o$stack, pair_in_sample = paste(s2b_event_ID, gadm_id) %in% paste(o$stack, o$gadm_id))]
hm <- fread(here::here("output", "validation", "event-meta-join", "stage2-full", "tier1r-homonym-final.csv"), na.strings = c("", "NA"))
rec <- fread(file.path(scratch$run, "stage2-full", "tier1r", "records.csv"))
fl[, `:=`(homonym_class = hm$class[match(s2b_event_ID, hm$s2b_event_ID)], in_tier1r = rec$in_tier1r[match(s2b_event_ID, rec$event_ID)])]
flagged <- o$stack %in% fl$s2b_event_ID; flagged_bra <- o$stack %in% fl$s2b_event_ID[fl$ISO3 == "BRA"]
fl[, `:=`(pairs_of_record = sapply(s2b_event_ID, function(e) sum(o$stack == e)),
          valid_w1 = s2b_event_ID %in% o$stack[D$w1$valid], valid_w2 = s2b_event_ID %in% o$stack[D$w2$valid])]
message("Sample: ", nrow(o), " pairs, ", uniqueN(o$stack), " records, ", uniqueN(o$country), " countries; flagged records in it: ",
        uniqueN(o$stack[flagged]), " (", sum(flagged), " pairs)")
if (MODE == "real") stopifnot(nrow(o) == 3336L, uniqueN(o$stack) == 3201L, uniqueN(o$country) == 83L)
cnt <- function(by) fl[, .(locations_flagged = .N, locations_in_sample = sum(pair_in_sample), records_flagged = uniqueN(s2b_event_ID),
                           records_in_sample = uniqueN(s2b_event_ID[record_in_sample]), flagged_pairs_in_sample = uniqueN(paste(s2b_event_ID, gadm_id)[pair_in_sample]),
                           pairs_left_out = sum(o$stack %in% s2b_event_ID)), by = by]
print(cnt("flag_group")); print(cnt(c("flag_group", "ISO3"))); print(fl[pair_in_sample == FALSE, .(place_name, s2b_event_ID, record_in_sample, in_tier1r, homonym_class)])

# ---- Estimates ----------------------------------------------------------------------------------------
S <- list("main" = rep(TRUE, nrow(o)), "without flagged records" = !flagged, "without flagged Brazil records" = !flagged_bra)
T11 <- rbindlist(lapply(names(S), function(s) {
  r <- lapply(c(w1 = "w1", w2 = "w2"), function(w) test_all(A, D, w, S[[s]])); h <- rp_holm(sapply(r, function(x) x$joint$p_wcr))
  rbindlist(lapply(c("w1", "w2"), function(w) { k <- D[[w]]$valid & S[[s]]
    cbind(data.table(sample = s, window = w), r[[w]]$bands, data.table(joint_W = r[[w]]$joint$W, joint_p_wcr = r[[w]]$joint$p_wcr, joint_p_holm = h[[w]],
      pairs = r[[w]]$joint$n, records = uniqueN(o$stack[k]), countries = r[[w]]$joint$G, sample_pairs = sum(S[[s]]), sample_records = uniqueN(o$stack[S[[s]]]),
      sample_countries = uniqueN(o$country[S[[s]]]))) })) }))
if (MODE == "real") {                                                  # the main rows must equal the reported ones
  t1 <- fread(here::here("output", "results", "tables", "table1-primary-tests.csv"))[tier == "Tier 1" & window %in% c("w1", "w2")]
  for (w_ in c("w1", "w2")) { m <- T11[sample == "main" & window == w_]; q <- t1[window == w_]; b <- m$band
    new <- c(m$est, m$lo, m$hi, m$joint_W[1], m$joint_p_wcr[1], m$joint_p_holm[1], m$pairs[1], m$countries[1])
    old <- c(unlist(q[, paste0("est_", b), with = FALSE]), unlist(q[, paste0("lo_", b), with = FALSE]), unlist(q[, paste0("hi_", b), with = FALSE]), q$W, q$p_wcr, q$p_holm, q$n, q$G)
    if (max(abs(new - old)) > 1e-9) stop("The main estimates are not reproduced in ", w_, ": nothing written.") }
  message("Main estimates reproduced (largest difference below 1e-9)")
}
wr(T11, F11); wr(fl, F11B)
print(T11[, .(sample, window, band, est = round(est * 100, 4), lo = round(lo * 100, 4), hi = round(hi * 100, 4), joint_p_wcr, joint_p_holm, pairs, records, countries)])
message("done: ", OUT, " (", round(as.numeric(difftime(Sys.time(), t_start, units = "secs"))), " s)")
