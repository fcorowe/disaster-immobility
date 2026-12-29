# 95% intervals for the area-characteristic coefficients that r3 estimates. Exploratory: produced
# after the main results were seen.
# Run: DD_OUTCOMES=real Rscript code/data-analysis/r7-characteristic-intervals.R

source(here::here("code", "R", "paths.R"))
source(here::here("code", "R", "results-guard.R"))
MODE <- dd_outcome_mode()
if (MODE == "real") dd_check_real_run()                               # before any data are touched
if (MODE != "real") stop("Table 6c requires DD_OUTCOMES=real.")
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
if (B != 9999L || CRITERION[["2a"]] != "met" || CRITERION[["2b"]] != "not_met")
  stop("Table 6c requires the real run with 9,999 draws, the placebo criterion met by Tier 2a and not met by Tier 2b.")
if (!file.exists(cache)) stop("Missing saved r3 passes: ", cache)
out <- here::here("output", "results", "tables", "table6c-characteristic-intervals.csv")
if (file.exists(out)) stop("Refusing to overwrite ", out)
z <- readRDS(cache)
stopifnot(identical(z$mode, MODE))
passes <- list(t1 = z$PS$t1$main, t2a = z$PS$t2a$main)
rm(z)
invisible(gc(verbose = FALSE))

# Covariates and model helpers copied from r3.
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

V <- rp_signs(SEED, B, 400)                                     # one sign matrix, columns = clusters
main_keep <- function(A) !(A$occ$homonym_unresolved %in% TRUE)  # keeps every record: no unresolved homonyms remain
hazX <- function(o, extra = NULL) {                                # intercept, extra columns, hazard dummies
  hz <- factor(o$hazard); H <- if (nlevels(hz) > 1) model.matrix(~ hz)[, -1, drop = FALSE] else NULL
  cbind(1, extra, H)
}

# Keep modreg unchanged. Its local rp_wcr records the extra columns by band
# using the very same arguments, then returns the original fit to modreg.
fit_wcr <- rp_wcr
characteristic_intervals <- function(tier) {
  A <- passes[[tier]]
  A$occ <- attach_cov(A$occ)
  A <- rp_subset(A, main_keep(A))
  D <- rp_window(A)
  tl <- c(t1 = "Tier 1", t2a = "Tier 2a")[[tier]]
  modv <- SPEC[role == "moderator" & variable %in% names(A$occ), .(variable, set = if (tier == "t1") "Tier 1" else
      ifelse(startsWith(variable, "area_"), "primary (area level)", "secondary (event level)"))]
  stopifnot(setequal(modv$variable, SPEC[role == "moderator", variable]),
            "area_spei_centroid_fallback" %in% names(A$occ))

  rp_wcr <- function(Y, X, j, cl, w, V) {
    fit <- fit_wcr(Y, X, j, cl, w, V)
    ci <- rp_wcr_ci(Y[, 1], X, j, cl, w, V)
    extra[[colnames(Y)[1]]] <- data.table(se = unname(fit$se), lo = ci[["lo"]], hi = ci[["hi"]])
    fit
  }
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

  rows <- list()
  for (i in seq_len(nrow(modv))) for (w in c("w1", "w2")) {
    extra <- new.env(parent = emptyenv())
    mv <- modv$variable[i]
    x <- modreg(mv, w, ctrl = if (grepl("drought|spei", mv)) fb else NULL)
    stopifnot(identical(x$band, RP$bands), setequal(ls(extra), x$band))
    rows[[length(rows) + 1L]] <- cbind(
      data.table(tier = tl, item = paste("moderator:", mv, "(per SD)"),
                 moderator_set = modv$set[i], window = w),
      x, rbindlist(mget(x$band, envir = extra, inherits = FALSE)))
  }
  message(tl, " complete")
  rbindlist(rows)
}

result <- rbindlist(lapply(names(passes), characteristic_intervals))
result[, note := "exploratory; intervals not adjusted for multiple testing"]
setcolorder(result, c("tier", "item", "moderator_set", "window", "band", "est", "se", "lo", "hi",
                      "p", "n", "G", "note"))
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
fwrite(result, out)
message("Wrote ", nrow(result), " rows to ", out)
