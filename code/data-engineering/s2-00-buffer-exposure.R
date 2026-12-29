# Stage 2 · 100 km exposure of Meta polygons to every IDMC location.
#
# For every IDMC location with coordinates in a country Meta covers (any
# precision, any date precision), lists the Meta polygons within
# dd_cfg$control_buffer_km of the point (distance to the polygon's nearest edge;
# 0 if the point is inside). s2-01 removes these polygons from the controls during
# the location's window +- margin, consistent with the 100 km footprint of the history counts.
# Neighbouring countries are included (a buffer can cross a border).
#
# Distances are kept up to max(control_buffer_km, ring_breaks) so the same table
# serves the 100 km control rule and the 0-200 km distance rings.
# Writes intermediate-data/event-meta-join/stage2/buffer-exposure.csv (fid, gadm_id, dist_km);
# with DD_SERIES=full, stage2-full/buffer-exposure.csv (fid = the export's place_id).
# Run after s1-12: Rscript code/data-engineering/s2-00-buffer-exposure.R

source(here::here("code", "R", "paths.R"))
source(here::here("code", "R", "pipeline-config.R"))
source(here::here("code", "R", "gadm.R"))
sf_use_s2(TRUE)
S <- dd_series()   # DD_SERIES=full: every export location with a point (any precision, any date accuracy)

km <- max(dd_cfg$control_buffer_km, max(dd_cfg$ring_breaks))   # one pass serves controls and rings
simplify_m <- 200   # vertex tolerance for distances only; negligible against a 100 km threshold
gpkg <- dd_stage_dir(S$stage1, "meta-polygons-gadm36.gpkg")
layer <- st_layers(gpkg)$name[1]
# without the (country, in_meta) index every per-country query scans the whole layer,
# geometries included, which is very slow on a network share.
if (!dd_gpkg_has_index(gpkg, c("country", "in_meta")))
  stop(gpkg, " has no (country, in_meta) index: rerun s1-12.", call. = FALSE)
attrs <- st_read(gpkg, query = sprintf('SELECT country, in_meta FROM "%s"', layer), quiet = TRUE)
countries <- sort(unique(attrs$country[as.logical(attrs$in_meta)]))
b <- if (S$full) {
  x <- read.csv(dd_stage_dir(S$stage1, "places.csv")); x$fid <- x$place_id; x
} else read.csv(dd_stage_dir(S$stage1, "bridge.csv"))
b <- b[!is.na(b$lat) & !is.na(b$lon), c("fid", "lon", "lat")]
pts <- st_as_sf(b, coords = c("lon", "lat"), crs = 4326, remove = FALSE)

# One country of polygons at a time, read from the GeoPackage on demand; only
# points within the country's bounding box widened by the buffer are tested.
deg_lat <- km / 111
out <- lapply(countries, function(cc) {
  tg <- st_read(gpkg, query = sprintf("SELECT gadm_id, country, in_meta, geom FROM \"%s\" WHERE country = '%s'", layer, cc),
                quiet = TRUE)
  tg <- tg[as.logical(tg$in_meta), ]
  bb <- st_bbox(tg)
  lon_pad <- km / (111 * max(0.1, cos(max(abs(bb[["ymin"]]), abs(bb[["ymax"]])) * pi / 180)))
  near <- b$lon >= bb[["xmin"]] - lon_pad & b$lon <= bb[["xmax"]] + lon_pad &
          b$lat >= bb[["ymin"]] - deg_lat & b$lat <= bb[["ymax"]] + deg_lat
  if (!any(near)) return(NULL)
  tg <- st_simplify(tg, dTolerance = simplify_m, preserveTopology = TRUE)
  p <- pts[near, ]
  hit <- st_is_within_distance(p, tg, dist = km * 1000)
  pairs <- data.frame(i = rep(seq_along(hit), lengths(hit)), j = unlist(hit))
  if (!nrow(pairs)) return(NULL)
  d <- as.numeric(st_distance(p[pairs$i, ], tg[pairs$j, ], by_element = TRUE)) / 1000
  res <- data.frame(fid = p$fid[pairs$i], gadm_id = tg$gadm_id[pairs$j], dist_km = round(d, 2))
  rm(tg, p, hit); gc(verbose = FALSE)
  res
})
exp_tab <- do.call(rbind, out)
write.csv(exp_tab, dd_stage_dir(S$stage2, "buffer-exposure.csv"), row.names = FALSE)
dd_log(nrow(exp_tab), " location-polygon pairs within ", km, " km; ",
       length(unique(exp_tab$fid)), " locations; ", length(unique(exp_tab$gadm_id)), " polygons")
