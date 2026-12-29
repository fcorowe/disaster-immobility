# Stage 1 (full series) · Spatial bridge from export locations to Meta polygons.
#
# Two steps: E1 point in polygon, E2 nearest polygon within dd_cfg$e2_max_dist_m. Targets are
# GADM 3.6 polygons at the level Meta uses in each country. Two audits flag, and do not exclude:
#   - name audit (district-level locations): does the assigned polygon carry the
#     location's name, or does a polygon of that name lie elsewhere?
#   - parent audit: is the assigned polygon inside the export's parent unit?
#
# Meta level per country: taken from the full Meta extract (stage0/mdm-wide-full); without it,
# from the 2023 test extract and, for other countries, level 2 marked provisional.
# `in_meta` is added in Stage 2 from the full extract. An optional crosswalk of state names
# (data/input/manual-checks/state-name-crosswalk.csv, not supplied) is used where it exists.
#
# Writes (outside Git) intermediate-data/event-meta-join/stage1-full/bridge.csv
# and checks           output/validation/event-meta-join/stage1-full/bridge-*.csv
# Run after s1-10: Rscript code/data-engineering/s1-11-full-series-bridge.R

source(here::here("code", "R", "paths.R"))
source(here::here("code", "R", "pipeline-config.R"))
source(here::here("code", "R", "gadm.R"))
sf_use_s2(TRUE)

p <- read.csv(dd_stage_dir("stage1-full", "places.csv"), encoding = "UTF-8")
p <- p[p$in_main | p$in_sens_settlement | p$in_robust_dec2025, ]
p$covered <- !(p$ISO3 %in% dd_full$meta_not_published)
dd_log(nrow(p), " locations (main + settlement sensitivity); ", sum(!p$covered), " in countries Meta does not publish")

# ---- Meta level per country ------------------------------------------------------------
full_wide <- dd_stage_dir("stage0", "mdm-wide-full")
lev_src <- if (dir.exists(full_wide) && length(list.files(full_wide, recursive = TRUE, pattern = "parquet$"))) {
  con <- dd_duckdb()
  x <- dbGetQuery(con, sprintf("SELECT country, any_value(polygon_level) AS level FROM read_parquet('%s/*/*.parquet', hive_partitioning = true) GROUP BY country",
                               dd_sql_path(full_wide)))
  dbDisconnect(con, shutdown = TRUE); x$level_source <- "full extract"; x
} else {
  x <- read.csv(here::here("output", "validation", "event-meta-join", "stage1", "target-layer-by-country.csv"))
  x <- x[!is.na(x$level), c("country", "level")]; x$level_source <- "test extract"; x
}
countries <- sort(unique(p$ISO3[p$covered]))
lev <- data.frame(country = countries)
lev <- merge(lev, lev_src, by = "country", all.x = TRUE)
lev$level_source[is.na(lev$level)] <- "provisional (level 2)"
lev$level[is.na(lev$level)] <- 2L

# ---- Name and parent helpers -------------------------------------------------------------
strip_words <- function(x) gsub("\\b(district|region|province|county|township|state|division|department|municipality|city|governorate|prefecture|regency|kabupaten|kota|municipio|distrito|provincia|departamento)\\b",
                                "", tolower(x))
nn <- function(x) dd_norm_name(strip_words(x))
xw_path <- here::here("data", "input", "manual-checks", "state-name-crosswalk.csv")
xw <- if (file.exists(xw_path)) read.csv(xw_path, encoding = "UTF-8") else data.frame(iso3 = character(), idmc_state = character(), gadm36_name_1 = character())
xw$gadm36_name_1 <- gsub(";", ",", xw$gadm36_name_1)
norm_state <- function(x) dd_norm_name(gsub("\\b(region|development|province|state|division|department|governorate|county)\\b", "", tolower(x)))
match_state <- function(s, cc, nm) {   # s: data.frame(gid_1, name_1) for one country
  if (!nrow(s) || is.na(nm) || !nzchar(nm)) return(NA_character_)
  x <- xw$gadm36_name_1[xw$iso3 == cc & tolower(xw$idmc_state) == tolower(nm)]
  if (length(x) && any(s$name_1 == x[1])) return(s$gid_1[s$name_1 == x[1]][1])
  q <- norm_state(nm); sn <- norm_state(s$name_1)
  hit <- which(sn == q)
  if (!length(hit)) { d <- stringdist::stringdist(q, sn, method = "jw", p = 0.1)
                      d[abs(nchar(sn) - nchar(q)) > 3] <- Inf
                      if (min(d) <= 0.08) hit <- which.min(d) }
  if (length(hit) == 1) s$gid_1[hit] else NA_character_
}

# ---- Bridge, one country at a time ---------------------------------------------------------
res <- lapply(countries, function(cc) {
  L <- lev$level[lev$country == cc]
  g <- dd_gadm36(cc, L)
  if (is.null(g) && L == 2) { g <- dd_gadm36(cc, 1); L <- 1 }
  d <- p[p$ISO3 == cc, ]
  if (is.null(g)) dd_log(cc, ": GADM 3.6 file unavailable (download failed?); its locations are marked 'no GADM file'")
  if (is.null(g)) return(data.frame(place_id = d$place_id, gadm_id = NA, metodo = "no GADM file", e2_dist_m = NA,
                                    meta_level = NA, gadm_name = NA, gid_1 = NA, name_1 = NA,
                                    name_check = NA, name_other_dist_km = NA, parent_check = NA))
  g <- suppressWarnings(st_make_valid(g))
  pts <- st_as_sf(d, coords = c("lon", "lat"), crs = 4326)
  hit <- st_intersects(pts, g)
  e1 <- vapply(hit, function(h) if (length(h)) h[1] else NA_integer_, integer(1))
  e2_dist <- rep(NA_real_, nrow(d))
  miss <- which(is.na(e1))
  if (length(miss)) {
    nr <- st_nearest_feature(pts[miss, ], g)
    dm <- as.numeric(st_distance(pts[miss, ], g[nr, ], by_element = TRUE))
    ok <- dm <= dd_cfg$e2_max_dist_m
    e1[miss[ok]] <- nr[ok]; e2_dist[miss] <- round(dm)
  }
  metodo <- ifelse(!is.na(e1) & is.na(e2_dist), "E1", ifelse(!is.na(e1), "E2", NA))
  gi <- st_drop_geometry(g)
  gi$gid_1  <- if (L == 1) gi$gadm_id else gi$gid_1
  gi$name_1 <- if (L == 1) gi$gadm_name else gi$name_1
  out <- data.frame(place_id = d$place_id, gadm_id = gi$gadm_id[e1], metodo = metodo, e2_dist_m = e2_dist,
                    meta_level = L, gadm_name = gi$gadm_name[e1], gid_1 = gi$gid_1[e1], name_1 = gi$name_1[e1])

  # Name audit: district-level locations only (finer locations are named after units
  # below Meta's level, so their names are not expected to match).
  out$name_check <- NA_character_; out$name_other_dist_km <- NA_real_
  dl <- which(d$precision_level %in% c("ADM2", "district_or_admin2") & !is.na(e1) & L == 2)
  if (length(dl)) {
    gn <- nn(gi$gadm_name)
    for (k in dl) {
      q <- nn(d$place_name[k])
      if (!nzchar(q)) next
      jw <- stringdist::stringdist(q, gn[e1[k]], method = "jw", p = 0.1)
      if (q == gn[e1[k]]) { out$name_check[k] <- "same name"; next }
      if (jw <= 0.08) { out$name_check[k] <- "near-same name"; next }
      other <- which(gn == q)
      if (!length(other)) { out$name_check[k] <- "no polygon of that name"; next }
      dk <- min(as.numeric(st_distance(pts[k, ], g[other, ]))) / 1000
      out$name_other_dist_km[k] <- round(dk, 1)
      out$name_check[k] <- if (dk <= 10) "named polygon within 10 km" else "named polygon farther than 10 km"
    }
  }
  # Parent audit.
  s <- unique(gi[!is.na(gi$gid_1), c("gid_1", "name_1")])
  pg <- vapply(d$parent_context, function(x) match_state(s, cc, x), character(1))
  out$parent_check <- ifelse(is.na(d$parent_context) | d$parent_context == "", "no parent given",
                       ifelse(is.na(pg), "parent not a GADM state",
                       ifelse(is.na(out$gid_1), NA, ifelse(out$gid_1 == pg, "inside", "outside"))))
  rm(g, pts); gc(verbose = FALSE)
  out
})
b <- do.call(rbind, res)
b <- merge(p, b, by = "place_id", all.x = TRUE)
b$level_source <- lev$level_source[match(b$ISO3, lev$country)]
b$bridge_status <- ifelse(!b$covered, "country not published by Meta",
                   ifelse(b$metodo %in% "no GADM file", "GADM file unavailable: rerun",
                   ifelse(is.na(b$gadm_id), "no polygon within 5 km", "assigned")))
write.csv(b, dd_stage_dir("stage1-full", "bridge.csv"), row.names = FALSE)

# ---- Checks (counts only) ----------------------------------------------------------------
chk <- dd_check_dir("stage1-full")
tab <- function(x, f) write.csv(x, file.path(chk, f), row.names = FALSE)
m <- b[b$in_main, ]
tab(data.frame(
  measure = c("main locations", "in countries Meta does not publish", "assigned by E1", "assigned by E2 (within 5 km)",
              "no polygon within 5 km", "main locations assigned", "main events with an assigned location",
              "main countries with an assigned location", "distinct polygons treated"),
  value = c(nrow(m), sum(!m$covered), sum(m$metodo %in% "E1"), sum(m$metodo %in% "E2"),
            sum(m$bridge_status == "no polygon within 5 km"), sum(m$bridge_status == "assigned"),
            length(unique(m$s2b_event_ID[m$bridge_status == "assigned"])),
            length(unique(m$ISO3[m$bridge_status == "assigned"])),
            length(unique(m$gadm_id[m$bridge_status == "assigned"])))), "bridge-overall.csv")
tab(as.data.frame(table(name_check = m$name_check, useNA = "ifany")), "bridge-name-audit.csv")
tab(as.data.frame(table(parent_check = m$parent_check, useNA = "ifany")), "bridge-parent-audit.csv")
lev$level_used <- b$meta_level[match(lev$country, b$ISO3)]   # level 1 where GADM 3.6 has no level 2
tab(lev, "bridge-meta-level-by-country.csv")
# Agreement with the export's own polygon. Most export
# polygons are geoBoundaries units ("GB:..."), whose geometries are not in the
# export, so agreement is measured (a) by identifier where the export polygon is a
# GADM unit, compared at the coarser of the two levels, and (b) for geoBoundaries
# units by the name audit above.
pid <- m$polygon_id
gadm_coded <- grepl("^GADM", pid) & !is.na(m$gadm_id)
trunc_gid <- function(g, lev) vapply(seq_along(g), function(i) {
  parts <- strsplit(sub("_[0-9]+$", "", g[i]), ".", fixed = TRUE)[[1]]
  paste(parts[seq_len(min(length(parts), lev[i] + 1))], collapse = ".")
}, character(1))
exp_gid <- sub("^.*:", "", pid[gadm_coded])
exp_lev <- lengths(strsplit(sub("_[0-9]+$", "", exp_gid), ".", fixed = TRUE)) - 1
cmp_lev <- pmin(exp_lev, m$meta_level[gadm_coded])
agree <- trunc_gid(exp_gid, cmp_lev) == trunc_gid(m$gadm_id[gadm_coded], cmp_lev)
gb <- grepl("^GB:", pid)
tab(data.frame(
  measure = c("main locations with an export polygon", "  GADM-coded export polygon", "    same unit at the coarser level",
              "  geoBoundaries export polygon (no geometry in the export)",
              "    district-level, same or near-same name as the assigned GADM 3.6 polygon",
              "    district-level, polygon of that name elsewhere", "    district-level, no GADM 3.6 polygon of that name",
              "main locations without an export polygon"),
  places = c(sum(!is.na(pid)), sum(gadm_coded), sum(agree), sum(gb),
             sum(gb & m$name_check %in% c("same name", "near-same name")),
             sum(gb & grepl("^named polygon", m$name_check)), sum(gb & m$name_check %in% "no polygon of that name"),
             sum(is.na(pid)))), "bridge-export-polygon-agreement.csv")
# Locations to check by hand: district names whose polygon lies elsewhere, and
# points outside their stated parent (no coordinates are written).
rev <- m[m$name_check %in% "named polygon farther than 10 km" | m$parent_check %in% "outside",
         c("place_id", "s2b_event_ID", "ISO3", "date", "hazard", "place_name", "parent_context",
           "precision_level", "coord_source", "gadm_id", "gadm_name", "name_1", "name_check",
           "name_other_dist_km", "parent_check")]
tab(rev[order(rev$ISO3, rev$place_id), ], "bridge-flags-for-review.csv")
dd_log("Bridge: ", sum(m$bridge_status == "assigned"), " of ", nrow(m), " main locations assigned; ",
       nrow(rev), " flagged for review")
