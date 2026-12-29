# Hazard types, and other kinds of earlier and concurrent exposure. Exploratory: produced after the
# main results were seen. It adds no tests to any adjusted family and does not change the
# Benjamini-Hochberg table.
#   (A) Hazard by hazard, named-location sample (Tier 1): band effects with WCR 95% intervals for
#       days 0-6 and 7-20, and daily fixest curves, for each hazard with >= 50 records.
#   (B) Earlier different-hazard exposure and concurrent same- and different-hazard events: band
#       interactions with WCR 95% intervals, days 0-6 and 7-20, each with hazard terms (as r3).
# Inputs: the pass cache written by r3-results-pipeline.R for the same mode, code and settings
#   (DD_SCRATCH/results-cache/<manifest>/<code key>/passes-<mode>-t1-t2a-t2b.rds). Estimation code is
#   r3's, copied below unchanged (test_all, hazX, the compounding regression).
# Outputs: output/results/tables/ (real) or output/validation/results-pipeline/<mode>/tables/:
#   table8-hazard-bands.csv, table8b-hazard-daily.csv, table9-other-exposure.csv.
# Run: DD_OUTCOMES=real DD_T2B_PLACEBO_CRITERION=not_met Rscript code/data-analysis/r6-exploratory-extras.R

source(here::here("code", "R", "paths.R"))
source(here::here("code", "R", "results-guard.R"))
MODE <- dd_outcome_mode()
if (MODE == "real") dd_check_real_run()                               # before any data are touched
suppressPackageStartupMessages(library(data.table))
source(here::here("code", "R", "pipeline-config.R"))
source(here::here("code", "data-analysis", "r1-results-engine.R"))
source(here::here("code/R/results-scratch.R"))
scratch <- dd_results_context(); scratch_hash <- dd_verify_results_bundle(scratch$scratch)

# Same settings and cache identity as r3 (r3 is not modified, so its key is unchanged)
B <- as.integer(Sys.getenv("DD_RP_BOOT", "9999")); B_LEE <- as.integer(Sys.getenv("DD_RP_LEE_BOOT", "999")); SEED <- 54000L
CRITERION <- c("2a" = Sys.getenv("DD_T2A_PLACEBO_CRITERION", "met"), "2b" = Sys.getenv("DD_T2B_PLACEBO_CRITERION", "not_met"))
cache_key <- digest::digest(list(dd_sha256(file.path(here::here(), c("code/R/results-scratch.R", "code/data-analysis/r1-results-engine.R",
  "code/data-analysis/r2-results-synthetic.R", "code/data-analysis/r3-results-pipeline.R",
  "code/data-analysis/results-sensitivity-setups.R"))), B, B_LEE, SEED, CRITERION), algo = "sha256")
cache <- file.path(dirname(scratch$scratch), "results-cache", scratch_hash, cache_key, paste0("passes-", MODE, "-t1-t2a-t2b.rds"))
if (MODE != "real" && nzchar(Sys.getenv("DD_R6_CACHE"))) cache <- Sys.getenv("DD_R6_CACHE")   # testing only; never in real mode
if (!file.exists(cache)) stop("No r3 pass cache for this mode and code: ", cache, ". Run r3-results-pipeline.R first.")
z <- readRDS(cache); stopifnot(z$mode == MODE); P <- z$PS$t1; rm(z); invisible(gc(verbose = FALSE))
OUT <- if (MODE == "real") here::here("output", "results", "tables") else here::here("output", "validation", "results-pipeline", MODE, "tables")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
NOTE <- "exploratory; produced after the main results were seen; not part of the BH table"
wr <- function(x, f) { x <- copy(as.data.table(x)); x[, note := NOTE]; fwrite(x, file.path(OUT, f)) }

# ---- r3 helpers, unchanged ------------------------------------------------------------------------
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

A <- rp_subset(P$main, main_keep(P$main)); D <- rp_window(A)
stopifnot(all(c("hazard", "rec_diff_365_100", "conc_same_30_100", "conc_diff_30_100") %in% names(A$occ)))

# ---- (A) hazard by hazard ---------------------------------------------------------------------------
nrec <- A$occ[, .(records = uniqueN(stack)), by = hazard]
hz_list <- nrec[records >= 50, hazard]
message("Hazards with >= 50 records: ", paste(hz_list, collapse = ", "))
hb <- list(); hd <- list()
for (hz in hz_list) {
  keep <- A$occ$hazard == hz
  for (w in c("w1", "w2")) {
    r <- test_all(A, D, w, keep)
    if (!is.null(r)) hb[[length(hb) + 1]] <- cbind(data.table(hazard = hz, window = w, records = nrec[hazard == hz, records],
                                                              joint_p_wcr = r$joint$p_wcr, n = r$joint$n, G = r$joint$G), r$bands)
  }
  Ah <- rp_subset(A, keep)
  hd[[hz]] <- cbind(hazard = hz, rbindlist(lapply(RP$bands, function(b) rp_daily(Ah, b)$daily)))
  message(format(Sys.time(), "%H:%M:%S "), hz, " done")
}
wr(rbindlist(hb, fill = TRUE), "table8-hazard-bands.csv")
wr(rbindlist(hd, fill = TRUE), "table8b-hazard-daily.csv")

# ---- (B) other kinds of earlier and concurrent exposure ---------------------------------------------
lab <- c(rec_diff_365_100 = "different hazard within 100 km, 31-365 days before",
         conc_same_30_100 = "same hazard within 100 km, within 30 days",
         conc_diff_30_100 = "different hazard within 100 km, within 30 days")
ob <- list()
for (v in names(lab)) for (w in c("w1", "w2")) {
  x <- cbind(as.numeric(A$occ[[v]] > 0)); colnames(x) <- v
  ok <- D[[w]]$valid & !is.na(x[, 1]); o <- A$occ[ok]; X <- hazX(o, x[ok, , drop = FALSE]); X <- X[, qr(X)$pivot[seq_len(qr(X)$rank)], drop = FALSE]
  j <- which(colnames(X) == v); if (!length(j)) next
  Y <- D[[w]]$d[ok, RP$bands, drop = FALSE]; cl <- o$country; wt <- rep(1, sum(ok)); Vg <- V[, seq_len(uniqueN(cl))]
  jt <- rp_wcr(Y[, RP$tested, drop = FALSE], X, j, cl, wt, Vg)
  ob[[length(ob) + 1]] <- rbindlist(lapply(RP$bands, function(b) { r <- rp_wcr(Y[, b, drop = FALSE], X, j, cl, wt, Vg); ci <- rp_wcr_ci(Y[, b], X, j, cl, wt, Vg)
    data.table(exposure = v, label = lab[[v]], window = w, band = b, est = unname(r$est), se = unname(r$se), lo = ci[["lo"]], hi = ci[["hi"]], p_wcr = r$p_wcr,
               joint_p_wcr = jt$p_wcr, exposed_share = mean(x[ok, 1]), n = r$n, G = r$G) }))
  message(format(Sys.time(), "%H:%M:%S "), v, " ", w, " done")
}
wr(rbindlist(ob), "table9-other-exposure.csv")
message("done: ", OUT)
