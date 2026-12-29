# Mobility change by recorded displacement relative to population. Exploratory: added after the main
# results were seen; outside every adjusted test family; descriptive, not causal.
#   Sample: named-location sample (Tier 1), no unresolved homonyms remain (main_keep), as in r3 and r6.
#   Groups: ratio_tercile = IDMC displacement / event-year WorldPop population of the record's affected
#     areas, cut at the terciles of the records in s2-03-episodes-and-displacement-ratio.R (cut points not recomputed here).
#   (1) By group: four band effects with WCR 95% intervals and the joint test over the three tested shares
#       (0 km, 10-100 km, 100+ km), days 0-6 (w1) and 7-20 (w2). No covariates.
#   (2) Trend (headline): one model per window, group score (0, 1, 2) plus hazard terms; the score is the
#       tested coefficient (change per step up in group). Same bands, intervals and joint test.
#   (3) Composition of each group. Displacement, ratio and control areas: medians over records. Country
#       shares and earlier same-type exposure (recurrence): shares of area-record pairs.
#   Extended Data Fig. 9 is drawn from the first table by code/figures/ed-fig9-displacement-ratio.R.
# Inputs: the pass cache written by r3-results-pipeline.R for the same mode, code and settings
#   (DD_SCRATCH/results-cache/<manifest>/<code key>/passes-<mode>-t1-t2a-t2b.rds). test_all and hazX are
#   r6's, copied below unchanged.
# Outputs: output/results/tables/ (real) or output/validation/results-pipeline/<mode>/tables/:
#   table10-displacement-ratio.csv, table10b-displacement-ratio-groups.csv.
#   In real mode the script stops if either table already exists.
# Run (placebo; DD_R10_CACHE names a placebo pass saved under another setting of DD_T2B_PLACEBO_CRITERION):
#   DD_OUTCOMES=placebo DD_R10_CACHE=<passes-placebo-t1-t2a-t2b.rds> Rscript code/data-analysis/r10-displacement-ratio.R
# Run (real):
#   DD_OUTCOMES=real DD_T2B_PLACEBO_CRITERION=not_met Rscript code/data-analysis/r10-displacement-ratio.R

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
F10 <- file.path(OUT, "table10-displacement-ratio.csv"); F10B <- file.path(OUT, "table10b-displacement-ratio-groups.csv")
if (MODE == "real" && any(file.exists(c(F10, F10B)))) stop("Refusing to overwrite the real tables 10 and 10b.")
scratch <- dd_results_context(); scratch_hash <- dd_verify_results_bundle(scratch$scratch)

# Same settings and cache identity as r3 (r3 is not modified, so its key is unchanged)
B <- as.integer(Sys.getenv("DD_RP_BOOT", "9999")); B_LEE <- as.integer(Sys.getenv("DD_RP_LEE_BOOT", "999")); SEED <- 54000L
CRITERION <- c("2a" = Sys.getenv("DD_T2A_PLACEBO_CRITERION", "met"), "2b" = Sys.getenv("DD_T2B_PLACEBO_CRITERION", "not_met"))
if (MODE == "real" && (B != 9999L || CRITERION[["2a"]] != "met" || CRITERION[["2b"]] != "not_met"))
  stop("Table 10 requires the real run with 9,999 draws, the placebo criterion met by Tier 2a and not met by Tier 2b.")
cache_key <- digest::digest(list(dd_sha256(file.path(here::here(), c("code/R/results-scratch.R", "code/data-analysis/r1-results-engine.R",
  "code/data-analysis/r2-results-synthetic.R", "code/data-analysis/r3-results-pipeline.R",
  "code/data-analysis/results-sensitivity-setups.R"))), B, B_LEE, SEED, CRITERION), algo = "sha256")
cache <- file.path(dirname(scratch$scratch), "results-cache", scratch_hash, cache_key, paste0("passes-", MODE, "-t1-t2a-t2b.rds"))
if (MODE != "real" && nzchar(Sys.getenv("DD_R10_CACHE"))) cache <- Sys.getenv("DD_R10_CACHE")   # never in real mode
if (!file.exists(cache)) stop("No r3 pass cache for this mode and code: ", cache, ". Run r3-results-pipeline.R first.")
z <- readRDS(cache); stopifnot(z$mode == MODE); P <- z$PS$t1; rm(z); invisible(gc(verbose = FALSE))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
NOTE <- "exploratory; added after the main results were seen; outside the adjusted test families; descriptive, not causal"
wr <- function(x, f) { x <- copy(as.data.table(x)); x[, note := NOTE]; fwrite(x, f) }

# ---- r6 helpers, unchanged ------------------------------------------------------------------------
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
hazX <- function(o, extra = NULL) {
  hz <- factor(o$hazard); H <- if (nlevels(hz) > 1) model.matrix(~ hz)[, -1, drop = FALSE] else NULL
  cbind(1, extra, H)
}

# ---- Sample and groups ------------------------------------------------------------------------------
A <- rp_subset(P$main, main_keep(P$main)); rm(P); D <- rp_window(A); o <- A$occ
stopifnot(all(c("ratio_tercile", "ratio", "displacement", "recurrence", "n_ctl") %in% names(o)))
miss <- is.na(o$ratio_tercile)
message("Area-record pairs: ", nrow(o), "; records: ", uniqueN(o$stack), "; pairs without a group: ", sum(miss))
if (sum(miss)) print(o[miss, .(stack, gadm_id, country, ratio_flag)])
stopifnot(o[, uniqueN(ratio_tercile), by = stack][, all(V1 == 1)], setequal(unique(o$ratio_tercile[!miss]), 1:3))
rg <- o[!miss, .(lo = min(ratio), hi = max(ratio)), by = ratio_tercile][order(ratio_tercile)]
stopifnot(all(rg$hi[1:2] < rg$lo[2:3]))                                 # groups are ordered and do not overlap
GRP <- c("lowest", "middle", "highest")

# ---- (1) by group -----------------------------------------------------------------------------------
res <- list()
row10 <- function(r, analysis, group, w, keep) cbind(
  data.table(analysis = analysis, group = group, window = w), r$bands,
  data.table(joint_p_wcr = r$joint$p_wcr, n = r$joint$n, G = r$joint$G, records = uniqueN(o$stack[D[[w]]$valid & keep]), pairs_without_group = sum(miss)))
for (g in 1:3) for (w in c("w1", "w2")) {
  keep <- o$ratio_tercile %in% g; r <- test_all(A, D, w, keep); stopifnot(!is.null(r))
  res[[length(res) + 1]] <- row10(r, "by group", GRP[g], w, keep)
  message(format(Sys.time(), "%H:%M:%S "), GRP[g], " ", w, " done")
}

# ---- (2) trend --------------------------------------------------------------------------------------
score <- cbind(score = as.numeric(o$ratio_tercile) - 1); X <- hazX(o, score); jx <- which(colnames(X) == "score")
for (w in c("w1", "w2")) {
  Xw <- X[D[[w]]$valid & !miss, , drop = FALSE]
  if (qr(Xw)$rank < ncol(Xw)) stop("Trend design is rank deficient in ", w, ".")
  r <- test_all(A, D, w, !miss, X = X, j = jx); stopifnot(!is.null(r))
  res[[length(res) + 1]] <- row10(r, "trend per step up in group, with hazard terms", "all", w, !miss)
  message(format(Sys.time(), "%H:%M:%S "), "trend ", w, " done")
}
T10 <- rbindlist(res); wr(T10, F10)

# ---- (3) composition ----------------------------------------------------------------------------------
comp <- function(x, group) { r <- unique(x, by = "stack")
  data.table(group = group, records = nrow(r), pairs = nrow(x), countries = uniqueN(x$country),
             ratio_min = min(r$ratio), ratio_median = median(r$ratio), ratio_max = max(r$ratio), displacement_median = median(r$displacement),
             share_pairs_PER = mean(x$country == "PER"), share_pairs_BRA = mean(x$country == "BRA"), share_pairs_IDN = mean(x$country == "IDN"),
             share_pairs_recurrence = mean(x$recurrence, na.rm = TRUE), pairs_recurrence_missing = sum(is.na(x$recurrence)),
             control_areas_median = as.numeric(median(r$n_ctl))) }
T10B <- rbindlist(lapply(1:3, function(g) comp(o[ratio_tercile %in% g], GRP[g]))); wr(T10B, F10B)

message("done: ", OUT, " (", round(as.numeric(difftime(Sys.time(), t_start, units = "secs"))), " s)")
