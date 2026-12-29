# GADM helpers. Source after paths.R and pipeline-config.R.
#
# Meta's `gadm_id` follows GADM 3.6; each country uses one
# level (`polygon_level` 0, 1 or 2). Files are downloaded once from the GADM
# server into DD_DATA_ROOT/external/gadm36/ (or gadm41/) and reused.

suppressPackageStartupMessages(library(sf))

dd_download <- function(url, dest) {
  if (file.exists(dest) && file.size(dest) > 0) return(dest)
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(dest, ".part")
  ok <- tryCatch(utils::download.file(url, tmp, mode = "wb", quiet = TRUE) == 0,
                 error = function(e) FALSE, warning = function(w) FALSE)
  if (!ok || !file.exists(tmp) || file.size(tmp) == 0) {
    unlink(tmp)
    return(NA_character_)
  }
  file.rename(tmp, dest)
  dest
}

# GADM 3.6 polygons for one country and level, harmonised to:
#   gadm_id, gadm_name, gid_0, gid_1, name_1, level, geometry (EPSG:4326)
dd_gadm36 <- function(iso3, level) {
  f <- sprintf("gadm36_%s_%d_sf.rds", iso3, level)
  path <- dd_download(file.path(dd_cfg$gadm_base_url, f), dd_gadm_cache(f))
  if (is.na(path)) return(NULL)
  x <- readRDS(path)
  x <- suppressMessages(suppressWarnings(st_set_crs(st_set_crs(x, NA), 4326)))   # files carry an old-style CRS object
  id_col   <- if (level == 0) "GID_0" else paste0("GID_", level)
  name_col <- if (level == 0) "NAME_0" else paste0("NAME_", level)
  out <- data.frame(
    gadm_id   = x[[id_col]],
    gadm_name = x[[name_col]],
    gid_0     = x[["GID_0"]],
    gid_1     = if (level >= 1) x[["GID_1"]] else NA_character_,
    name_1    = if (level >= 1) x[["NAME_1"]] else NA_character_,
    level     = level
  )
  st_sf(out, geometry = st_geometry(x))
}

# GADM 4.1 identifiers only (for the version check). Needs terra.
dd_gadm41_ids <- function(iso3, level) {
  f <- sprintf("gadm41_%s_%d_pk.rds", iso3, level)
  url <- sprintf("https://geodata.ucdavis.edu/gadm/gadm4.1/pck/%s", f)
  path <- dd_download(url, dd_path("external", "gadm41", f))
  if (is.na(path)) return(NULL)
  v <- as.data.frame(terra::unwrap(readRDS(path)))
  id_col   <- if (level == 0) "GID_0" else paste0("GID_", level)
  name_col <- if (level == 0) "COUNTRY" else paste0("NAME_", level)
  data.frame(gadm_id = v[[id_col]], gadm_name = v[[name_col]])
}

# Text normalisation for name comparisons (accents, case, spacing, punctuation).
dd_norm_name <- function(x) {
  x <- stringi::stri_trans_general(x, "Latin-ASCII")
  x <- tolower(x)
  gsub("[^a-z0-9]", "", x)
}
