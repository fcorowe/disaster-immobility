# Stage 3 covariates. Covariates only: no Meta outcome is read.
#
# 1. Polygon covariates: the area-level covariates (prepared in a separate project; 39,653 GADM 3.6
#    Meta polygons) attached to every Meta polygon: static (deprivation, healthcare, settlement
#    type), annual 2022-2025 (population, age, education with its 2025 hold) and the SPEI flags.
# 2. Occurrence covariates: for every treated occurrence of Tier 1 (s2-05), Tier 2a and Tier 2b
#    (s2t-01), the area characteristics of the paper, kept apart by level:
#      event level  (record; 100 km footprint; `export_primary_*`): deprivation (rdi), healthcare
#                   access BEYOND 60 minutes (hc_share60, %), education index with the hold flag,
#                   age (% under 15, % 65+), settlement type (% urban, % rural);
#      area level   (Meta polygon; `area_*`): drought = share of the polygon with SPEI-6 <= -1 in
#                   the calendar month before day 0; healthcare WITHIN 60
#                   minutes (share); GRDI; urban, rural shares; young, old shares; education
#                   index; population (event year);
#      robustness   SPEI-6 area mean capped at +-3; SPEI-3 and SPEI-12 shares;
#      flags        SPEI centroid-cell fallback (flagged in all models, excluded in a
#                   robustness run); normality failed on more than half the valid SPEI area;
#                   education held at 2023 (2025 events); event-level education hold.
#    The two healthcare measures point in opposite directions and are never combined
#    without reversing one; they keep their native names and scales here.
#    SPEI scale: SPEI-6, in the month before the event.
#    Year: the calendar year of day 0 (Pacific day); the export has no 2026 rows and no event
#    is after November 2025.
# 3. Coverage and missingness by tier and country; footprint-versus-area agreement (Spearman)
#    for the pairs measured at both levels; the moderator specification.
# Outputs (outside Git): stage3-full/{polygon-covariates.parquet, occurrence-covariates.parquet}
# Checks: output/validation/event-meta-join/stage3-full/*.csv
# Run: DD_SERIES=full Rscript code/data-engineering/s3-01-covariates.R

suppressPackageStartupMessages({ library(data.table) })
source(here::here("code", "R", "paths.R"))
source(here::here("code", "R", "pipeline-config.R"))
S <- dd_series(); stopifnot(S$full)
s2 <- function(...) dd_stage_dir("stage2-full", ...)
odir <- dd_stage_dir("stage3-full"); dir.create(odir, showWarnings = FALSE, recursive = TRUE)
chk <- dd_check_dir("stage3-full")
wr <- function(x, f) fwrite(x, file.path(chk, f))
cov_dir <- dd_path("raw-input-data", "covariates", "area-covariates")
stopifnot(dir.exists(cov_dir))

# ---- 1. Polygon covariates ---------------------------------------------------------------------
st <- as.data.table(arrow::read_parquet(file.path(cov_dir, "area-static.parquet")))
yr <- as.data.table(arrow::read_parquet(file.path(cov_dir, "area-year.parquet")))
mo <- as.data.table(arrow::read_parquet(file.path(cov_dir, "area-month-spei.parquet")))
stopifnot(nrow(st) == 39653, nrow(yr) == 158612, nrow(mo) == 1546467, !anyDuplicated(st$gadm_id))
poly <- st[, .(gadm_id, country, area_grdi = grdi, area_healthcare_within60 = healthcare_share_within60,
               area_healthcare_log1p_minutes = healthcare_log1p_minutes, area_urban_share = urban_share,
               area_rural_share = rural_share, area_suburban_share = suburban_share, area_water_share = water_share)]
fb <- unique(mo[, .(gadm_id, area_spei_centroid_fallback = spei_centroid_fallback)])
stopifnot(!anyDuplicated(fb$gadm_id))
poly <- merge(poly, fb, by = "gadm_id", all.x = TRUE)
yw <- dcast(yr, gadm_id ~ year, value.var = c("population", "young_share", "old_share", "education_index"))
poly <- merge(poly, yw, by = "gadm_id", all.x = TRUE)
arrow::write_parquet(poly, dd_parquet_target(file.path(odir, "polygon-covariates.parquet")))
dd_parquet_publish(file.path(odir, "polygon-covariates.parquet"))   # via DD_SCRATCH
dd_log("polygon covariates: ", nrow(poly))

# ---- 2. Occurrence covariates --------------------------------------------------------------------
t1r <- fread(s2("tier1r", "records.csv")); t1 <- fread(s2("tier1r", "treated.csv"))
t1 <- t1[event_ID %in% t1r[in_tier1r == TRUE]$event_ID]
occ1 <- t1[, .(tier = "1", stack = event_ID, record = event_ID, gadm_id, country, hazard, e0 = as.IDate(e0),
               homonym_unresolved = homonym_unresolved %in% TRUE)]
gs <- fread(s2("sample-check-tier2", "stacks.csv"))[in_main == TRUE]
gt <- fread(s2("sample-check-tier2", "treated.csv"))[reporting_ok == TRUE & stack_id %in% gs$stack_id]
occ2 <- gt[, .(tier = tier, stack = stack_id, record = event_ID, gadm_id, country, hazard, e0 = as.IDate(e0), homonym_unresolved = FALSE)]
occ <- rbind(occ1, occ2)
occ[, `:=`(year = year(e0), drought_month = format(as.Date(e0) - as.integer(format(as.Date(e0), "%d")), "%Y-%m"))]
# event level (record)
ev <- as.data.table(read.csv(dd_idmc_full("events.csv.gz")))
keep_ev <- c("export_primary_rdi", "export_primary_hc_share60", "export_primary_hc_logmin", "export_primary_edu_index", "export_primary_education_hold_2023",
             "export_primary_per_young", "export_primary_per_old", "export_primary_urban", "export_primary_rural", "export_primary_spei06",
             "export_primary_drought_month", "export_primary_covariate_year")
ev <- ev[, c("s2b_event_ID", keep_ev), with = FALSE]
ev[, export_primary_education_hold_2023 := tolower(as.character(export_primary_education_hold_2023)) == "true"]
occ <- merge(occ, ev, by.x = "record", by.y = "s2b_event_ID", all.x = TRUE, sort = FALSE)
# area level: static and flags
occ <- merge(occ, poly[, .(gadm_id, area_grdi, area_healthcare_within60, area_urban_share, area_rural_share, area_spei_centroid_fallback)],
             by = "gadm_id", all.x = TRUE, sort = FALSE)
# annual, event year
ya <- yr[, .(gadm_id, year, area_population = population, area_young_share = young_share, area_old_share = old_share,
             area_education_index = education_index, area_education_hold_2023 = education_hold_2023 %in% TRUE)]
occ <- merge(occ, ya, by = c("gadm_id", "year"), all.x = TRUE, sort = FALSE)
# monthly SPEI, calendar month before day 0
ma <- mo[, .(gadm_id, drought_month = month,
             area_drought_share_spei06 = spei06_area_share_le_minus1,
             area_spei06_mean_capped3 = pmin(pmax(spei06_mean, -3), 3),
             area_drought_share_spei03 = spei03_area_share_le_minus1, area_drought_share_spei12 = spei12_area_share_le_minus1,
             area_spei06_normality_failed_gt50 = spei06_normality_failed_share_of_valid_spei > 0.5,
             spei06_mean_raw = spei06_mean)]
occ <- merge(occ, ma, by = c("gadm_id", "drought_month"), all.x = TRUE, sort = FALSE)
stopifnot(nrow(occ) == nrow(occ1) + nrow(occ2))
setcolorder(occ, c("tier", "stack", "record", "gadm_id", "country", "hazard", "e0", "year", "drought_month", "homonym_unresolved"))
setorder(occ, tier, country, stack, gadm_id)
arrow::write_parquet(occ[, !"spei06_mean_raw"], dd_parquet_target(file.path(odir, "occurrence-covariates.parquet")))
dd_parquet_publish(file.path(odir, "occurrence-covariates.parquet"))   # via DD_SCRATCH
dd_log("occurrence covariates: ", nrow(occ), " (", paste(names(table(occ$tier)), table(occ$tier), collapse = ", "), ")")

# ---- 3. Checks --------------------------------------------------------------------------------------
spec <- data.table(
  variable = c("export_primary_rdi", "export_primary_hc_share60", "export_primary_edu_index", "export_primary_per_young", "export_primary_per_old",
               "export_primary_urban", "export_primary_rural",
               "area_drought_share_spei06", "area_healthcare_within60", "area_grdi", "area_urban_share", "area_rural_share",
               "area_young_share", "area_old_share", "area_education_index", "area_population",
               "area_spei06_mean_capped3", "area_drought_share_spei03", "area_drought_share_spei12",
               "area_spei_centroid_fallback", "area_spei06_normality_failed_gt50", "area_education_hold_2023", "export_primary_education_hold_2023"),
  level = c(rep("event (100 km footprint)", 7), rep("area (Meta polygon)", 12), rep("area (Meta polygon)", 3), "event (100 km footprint)"),
  role = c(rep("moderator", 16), rep("drought robustness", 3), rep("flag", 4)),
  meaning = c("GRDI relative deprivation, population-weighted (0-100)", "population share BEYOND 60 min of healthcare (%)",
              "GDL education index, year before the event", "% under 15", "% 65 or over", "% urban (GHS-SMOD)", "% rural (GHS-SMOD)",
              "share of the polygon with SPEI-6 <= -1, month before day 0", "population share WITHIN 60 min of healthcare (0-1); reverse of hc_share60",
              "GRDI area mean (0-100)", "urban share (0-1)", "rural share (0-1)", "share under 15 (0-1)", "share 65 or over (0-1)",
              "GDL education index (2025 held at 2023)", "population (event year; weights)",
              "SPEI-6 area mean capped at +-3", "share with SPEI-3 <= -1", "share with SPEI-12 <= -1",
              "drought from the centroid cell (share 0 or 1 by construction): flagged in all models; excluded in a robustness run",
              "more than half the valid SPEI-6 area fails the normality test: excluded in a robustness run",
              "education held at 2023 (2025 events)", "event-level education held at 2023"))
wr(spec, "s3-moderator-spec.csv")

num <- spec$variable
miss <- rbindlist(lapply(num, function(v) occ[, .(occurrences = .N, missing = sum(is.na(get(v))), share_missing = round(mean(is.na(get(v))), 4)),
                                         by = .(tier, country)][, variable := v]))
setcolorder(miss, c("tier", "variable", "country"))
wr(miss[order(tier, variable, country)], "s3-missing-by-tier-country.csv")
wr(miss[, .(countries = .N, occurrences = sum(occurrences), missing = sum(missing), share_missing = round(sum(missing) / sum(occurrences), 4),
            countries_all_missing = sum(missing == occurrences)), by = .(tier, variable)][order(tier, variable)], "s3-missing-by-tier.csv")
flags <- occ[, .(occurrences = .N, centroid_fallback = sum(area_spei_centroid_fallback %in% TRUE), normality_failed_gt50 = sum(area_spei06_normality_failed_gt50 %in% TRUE),
                 education_hold_area = sum(area_education_hold_2023), education_hold_event = sum(export_primary_education_hold_2023 %in% TRUE),
                 spei06_mean_beyond_3 = sum(abs(spei06_mean_raw) > 3, na.rm = TRUE), unresolved_homonym = sum(homonym_unresolved)), by = tier]
wr(flags, "s3-flags-by-tier.csv")
q <- function(x) { x <- as.numeric(x); x <- x[!is.na(x)]; if (!length(x)) return(list(n = 0L, mean = NA_real_, sd = NA_real_, p10 = NA_real_, p50 = NA_real_, p90 = NA_real_))
  list(n = length(x), mean = mean(x), sd = sd(x), p10 = quantile(x, .1, names = FALSE), p50 = median(x), p90 = quantile(x, .9, names = FALSE)) }
wr(rbindlist(lapply(num, function(v) occ[, c(list(variable = v), q(get(v))), by = tier]))[order(tier, variable)], "s3-distributions-by-tier.csv")
# footprint versus area: same concept at two supports (expected positive association; hc reversed)
pairs <- list(c("export_primary_rdi", "area_grdi", 1), c("export_primary_hc_share60", "area_healthcare_within60", -1),
              c("export_primary_edu_index", "area_education_index", 1), c("export_primary_per_young", "area_young_share", 1),
              c("export_primary_per_old", "area_old_share", 1), c("export_primary_urban", "area_urban_share", 1),
              c("export_primary_spei06", "area_spei06_mean_capped3", 1))
wr(rbindlist(lapply(pairs, function(p) occ[, {ok <- !is.na(get(p[1])) & !is.na(get(p[2]))
  .(event_variable = p[1], area_variable = p[2], expected_sign = as.integer(p[3]), n = sum(ok),
    spearman = round(suppressWarnings(cor(get(p[1])[ok], get(p[2])[ok], method = "spearman")), 3))}, by = tier]))[order(tier)], "s3-footprint-vs-area.csv")
# drought month: event-level month (export) against the area month used here (Tier 1)
dm <- occ[tier == "1", .(occurrences = .N, same_month = sum(export_primary_drought_month == drought_month, na.rm = TRUE))]
wr(dm, "s3-drought-month-agreement-tier1.csv")
# coverage of the polygons: every treated polygon in the export
wr(occ[, .(occurrences = .N, polygons = uniqueN(gadm_id), polygons_in_export = uniqueN(gadm_id[gadm_id %in% poly$gadm_id]),
           records_with_event_covariates = uniqueN(record[!is.na(export_primary_rdi)]), records = uniqueN(record)), by = tier], "s3-coverage-by-tier.csv")
dd_log("done")
