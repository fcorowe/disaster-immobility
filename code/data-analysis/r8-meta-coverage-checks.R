# Exploratory check of Meta's coverage. The first-week change is estimated again in the 22 countries of
# the named-location sample where Duan et al. (2026), doi:10.1038/s42949-026-00351-y, Supplementary
# Fig. 2, report a correlation above 0.80 across all areas.
# Input not supplied: data/input/duan-countries.csv, one column `iso3` with the 22 ISO3 country codes
# read from that figure. The script also reads the tables written by r3 (output/results/tables).
# Run: DD_OUTCOMES=real Rscript code/data-analysis/r8-meta-coverage-checks.R

country_file <- here::here("data", "input", "duan-countries.csv")
if (!file.exists(country_file)) {
  message("Coverage check skipped. Missing ", country_file)
  quit(save = "no", status = 0)
}
out <- here::here("output", "results", "tables", "table9-coverage-checks.csv")
if (file.exists(out)) stop("Refusing to overwrite ", out)

source(here::here("code", "R", "paths.R"))
source(here::here("code", "R", "results-guard.R"))
MODE <- dd_outcome_mode()
if (MODE != "real") stop("The coverage check requires DD_OUTCOMES=real.")
dd_check_real_run()
suppressPackageStartupMessages(library(data.table))

# Check that the list is the 22-country set used in the paper, whatever its row order or line endings.
countries <- fread(country_file, colClasses = "character")
stopifnot(identical(names(countries), "iso3"), nrow(countries) == 22L,
          !anyDuplicated(countries$iso3), all(grepl("^[A-Z]{3}$", countries$iso3)))
codes <- sort(countries$iso3, method = "radix")
if (digest::digest(paste(codes, collapse = ","), algo = "sha256", serialize = FALSE) !=
    "e4884ed530b3192d95d95bfc5de152087473ddda72e03f5c88817a03cb87dee7")
  stop("Country list differs from the 22 countries used in the paper.")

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
stopifnot(B == 9999L, B_LEE == 999L, CRITERION[["2a"]] == "met", CRITERION[["2b"]] == "not_met")
if (!file.exists(cache)) stop("Missing saved r3 passes: ", cache)
z <- readRDS(cache)
stopifnot(identical(z$mode, MODE))
P <- z$PS$t1
rm(z)
invisible(gc(verbose = FALSE))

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

A <- rp_subset(P$main, main_keep(P$main))
D <- rp_window(A)

# Table 2b contains band estimates and intervals. Table 1 supplies n, G and the joint test.
reference <- function(name) {
  x <- fread(here::here("output", "results", "tables", name))
  x <- x[tier == "Tier 1" & window == "w1"]
  stopifnot(nrow(x) > 0L)
  x
}
ref <- reference("table2b-band-effects.csv")
primary <- reference("table1-primary-tests.csv")
full <- test_all(A, D, "w1")
stopifnot(nrow(primary) == 1L, nrow(ref) == 4L, !anyDuplicated(ref$band),
          setequal(ref$band, RP$bands), !is.null(full),
          full$joint$n == primary$n, full$joint$G == primary$G,
          abs(full$joint$p_wcr - primary$p_wcr) < 1e-10)
ref <- ref[match(full$bands$band, ref$band)]
delta <- max(abs(full$bands$est - ref$est))
stopifnot(delta <= 1e-10, max(abs(full$bands$lo - ref$lo)) <= 1e-10,
          max(abs(full$bands$hi - ref$hi)) <= 1e-10)
message("Full sample: max estimate difference ", delta, ", n=", primary$n,
        ", G=", primary$G, ", joint P=", full$joint$p_wcr)

# Filter pairs only. Preserve the cached control means and r3 eligibility rule.
keep <- A$occ$country %in% codes
used <- A$occ[keep & D$w1$valid]
fit <- test_all(A, D, "w1", keep = keep)
stopifnot(!is.null(fit), setequal(used$country, codes), !anyNA(used$stack),
          !anyDuplicated(used, by = c("stack", "gadm_id")),
          fit$joint$n == nrow(used), fit$joint$G == length(codes),
          is.finite(fit$joint$p_wcr), between(fit$joint$p_wcr, 0, 1))
message("Eligible pairs: ", nrow(used), " of ", sum(keep),
        ". Records: ", uniqueN(used$stack), " of ", uniqueN(A$occ$stack[keep]))
note_text <- paste("added after the main results were seen; outside the false discovery rate family;",
                   "intervals not adjusted for multiple testing.")
result <- fit$bands[, .(check = 2L, group = "Duan et al. (2026), all areas r > 0.80",
                        band, est, lo, hi, p_joint = fit$joint$p_wcr, n_pairs = fit$joint$n,
                        n_records = uniqueN(used$stack), G = fit$joint$G,
                        note = note_text)]
stopifnot(nrow(result) == 4L, setequal(result$band, RP$bands),
          all(is.finite(result$lo) & is.finite(result$hi)),
          all(result$lo < result$est & result$est < result$hi))
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
fwrite(result, out)
message("Wrote ", out)
