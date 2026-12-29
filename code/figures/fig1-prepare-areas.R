# How the three tables behind Fig. 1 were derived. Not run by run-figures.R: it needs the restricted
# data and the pass cache written by r3-results-pipeline.R in real mode. No mobility outcome is read.
# Outputs: output/results/tables/ table0-sample.csv (events, area-record pairs, areas and countries by
#   sample and hazard), fig1-areas.csv (gadm_id and sample only) and fig1-countries.csv (country and
#   GADM level of the boundaries drawn). Copies are in data/results/.
# Run: DD_SCRATCH=<local folder> Rscript code/figures/fig1-prepare-areas.R

source(here::here("code", "R", "paths.R"))
suppressPackageStartupMessages({ library(data.table); library(sf) })
source(here::here("code", "R", "pipeline-config.R"))
source(here::here("code", "R", "results-scratch.R"))
scratch <- dd_results_context(); scratch_hash <- dd_verify_results_bundle(scratch$scratch)
run <- scratch$run
out <- here::here("output", "results", "tables"); dir.create(out, recursive = TRUE, showWarnings = FALSE)

# ---- exposure metadata from the real pass cache (same settings and cache identity as r3 and r6) ----------------
B <- as.integer(Sys.getenv("DD_RP_BOOT", "9999")); B_LEE <- as.integer(Sys.getenv("DD_RP_LEE_BOOT", "999")); SEED <- 54000L
CRITERION <- c("2a" = Sys.getenv("DD_T2A_PLACEBO_CRITERION", "met"), "2b" = Sys.getenv("DD_T2B_PLACEBO_CRITERION", "not_met"))
cache_key <- digest::digest(list(dd_sha256(file.path(here::here(), c("code/R/results-scratch.R", "code/data-analysis/r1-results-engine.R",
  "code/data-analysis/r2-results-synthetic.R", "code/data-analysis/r3-results-pipeline.R",
  "code/data-analysis/results-sensitivity-setups.R"))), B, B_LEE, SEED, CRITERION), algo = "sha256")
cache <- file.path(dirname(scratch$scratch), "results-cache", scratch_hash, cache_key, "passes-real-t1-t2a-t2b.rds")
if (!file.exists(cache)) stop("No real r3 pass cache: ", cache)
z <- readRDS(cache); stopifnot(z$mode == "real")
o1 <- z$PS$t1$main$occ[!(homonym_unresolved %in% TRUE), .(def = "t1", record = stack, gadm_id, country, hazard)]
o2a <- z$PS$t2a$main$occ[, .(def = "t2a", record, gadm_id, country, hazard)]
o2b <- z$PS$t2b$main$occ[, .(def = "t2b", record, gadm_id, country, hazard)]
rm(z); invisible(gc(verbose = FALSE))
occ <- rbind(o1, o2a, o2b, fill = TRUE)

# ---- sample summary --------------------------------------------------------------------------------
ev <- fread(file.path(run, "stage1-full", "events.csv"),
            select = c("hazard", "start_date_accuracy_observed", "start_date_accuracy_inferred", "Geolocation.Type"))
ev[, accuracy := fcoalesce(start_date_accuracy_observed, start_date_accuracy_inferred, "not stated")]
s_all <- occ[, .(records = uniqueN(record), occurrences = .N, areas = uniqueN(gadm_id), countries = uniqueN(country)), by = def]
s_hz <- occ[, .(records = uniqueN(record), occurrences = .N, areas = uniqueN(gadm_id), countries = uniqueN(country)), by = .(def, hazard)]
s_idmc <- ev[, .(def = "idmc_all", records = .N), by = hazard]
s_acc <- rbind(ev[, .(def = "idmc_date_accuracy", records = .N), by = .(hazard, accuracy)],
               ev[, .(def = "idmc_date_accuracy", hazard = "all", records = .N), by = accuracy],
               ev[, .(def = "idmc_geolocation", records = .N), by = .(hazard, accuracy = Geolocation.Type)])
tab0 <- rbind(cbind(s_all, hazard = "all"), s_hz, s_idmc, data.table(def = "idmc_all", hazard = "all", records = nrow(ev)), s_acc, fill = TRUE)
tab0[, note := "t1 = named-location sample (areas of the locations named in records; the main sample); t2a = cyclone-wind sample (areas under cyclone-force winds); t2b = province sample (whole provinces named in records); idmc_all = all IDMC records in the export; idmc_date_accuracy and idmc_geolocation: records by start-date precision (observed, else inferred) and by location type"]
fwrite(tab0, file.path(out, "table0-sample.csv"))
print(tab0[hazard == "all"])

# ---- affected areas in each sample, and the countries and GADM levels drawn ------------------------
a <- unique(occ[, .(gadm_id, sample = def)]); setorder(a, sample, gadm_id)
fwrite(a, file.path(out, "fig1-areas.csv"))
g <- as.data.table(st_drop_geometry(st_read(file.path(run, "stage1-full", "meta-polygons-gadm36.gpkg"), quiet = TRUE)))
fwrite(unique(g[order(country), .(country, gadm_level = level)]), file.path(out, "fig1-countries.csv"))
