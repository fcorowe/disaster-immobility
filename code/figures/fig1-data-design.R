# Fig. 1 of the paper (data and design), drawn from aggregated tables.
# (a) World map of the affected areas in each sample. (b) Schematic of the areas compared;
# (c) the periods compared and the four distances from home.
# Inputs:
#   data/results/table0-sample.csv     events and countries in each sample (legend of panel a)
#   data/results/fig1-areas.csv        GADM 3.6 identifiers of the affected areas in each sample
#   data/results/fig1-countries.csv    countries drawn, and the GADM level of the areas in each
#   data/basemap/natural-earth/        world country borders (Natural Earth, public domain)
#   GADM 3.6 boundaries                not supplied: GADM's licence does not allow redistribution.
#     Download gadm36_<ISO3>_<level>_sf.rds for the countries and levels in fig1-countries.csv from
#     https://gadm.org/download_country_v3.html into one folder and set DD_GADM_DIR to that folder.
#     Without DD_GADM_DIR, panel a is skipped and panels b and c are drawn.
# fig1-prepare-areas.R shows how the two fig1 tables and table0-sample.csv were derived.
# Outputs: output/figures/fig1-data-design.{pdf,png}. The simplified boundaries are kept in
#   output/cache/ (git-ignored), because preparing them takes a few minutes.
# Run: Rscript code/figures/fig1-data-design.R

suppressPackageStartupMessages({ library(data.table); library(grid) })
source(here::here("code", "figures", "theme-dd.R"))
tab <- function(f) fread(here::here("data", "results", f))
s_all <- tab("table0-sample.csv")[hazard == "all" & def %in% c("t1", "t2a", "t2b"), .(def, records, countries)]
areas <- tab("fig1-areas.csv")[, .(gadm_id, def = sample)]
lev <- tab("fig1-countries.csv")

# ---- Is GADM available? ----------------------------------------------------------------------------
gadm_dir <- Sys.getenv("DD_GADM_DIR", "")
gadm_f <- file.path(gadm_dir, sprintf("gadm36_%s_%d_sf.rds", lev$country, lev$gadm_level))
missing_f <- if (nzchar(gadm_dir)) gadm_f[!file.exists(gadm_f)] else gadm_f
map_ok <- !length(missing_f)
if (!map_ok) message("Fig. 1, panel a (map) skipped: ",
  if (!nzchar(gadm_dir)) "DD_GADM_DIR is not set" else paste0(length(missing_f), " of ", length(gadm_f), " GADM files are missing in ", gadm_dir, " (first: ", basename(missing_f[1]), ")"),
  ". The map needs GADM 3.6 boundaries, which GADM's licence does not allow us to supply; docs/data-access.md says how to get them. Panels b and c are drawn.")

if (map_ok) {
suppressPackageStartupMessages(library(sf))
# ---- area polygons and country outlines from GADM ---------------------------------------------------
cc <- here::here("output", "cache", "fig1-country-outlines.rds")
if (!file.exists(cc)) {
  message(format(Sys.time(), "%H:%M:%S "), "building country outlines (a few minutes, once)")
  read_gadm <- function(f, country, level) {
    x <- readRDS(f)
    x <- suppressMessages(suppressWarnings(st_set_crs(st_set_crs(x, NA), 4326)))   # files carry an old-style CRS object
    st_sf(gadm_id = x[[paste0("GID_", level)]], country = country, geom = st_geometry(x))
  }
  w <- do.call(rbind, Map(read_gadm, gadm_f, lev$country, lev$gadm_level))
  sf_use_s2(TRUE); w <- st_cast(suppressWarnings(st_make_valid(w)), "MULTIPOLYGON", warn = FALSE)
  sf_use_s2(FALSE)
  w <- st_make_valid(st_simplify(w, dTolerance = 0.02, preserveTopology = TRUE))
  ctry <- do.call(rbind, lapply(split(w, w$country), function(d) st_sf(country = d$country[1], geom = suppressMessages(suppressWarnings(st_union(st_buffer(d$geom, 0)))))))
  ctry <- st_make_valid(st_simplify(ctry, dTolerance = 0.05, preserveTopology = TRUE))
  dir.create(dirname(cc), recursive = TRUE, showWarnings = FALSE); saveRDS(list(ctry = ctry, poly = w), cc)
}
cw <- readRDS(cc); ctry <- cw$ctry; poly <- cw$poly
sf_use_s2(FALSE)
robin <- "+proj=robin +lon_0=0 +datum=WGS84"
# Split shapes that straddle the dateline (Fiji) into their two halves; st_wrap_dateline fails on Fiji and draws a band across the map.
split_dl <- function(x) {
  old <- sf_use_s2(FALSE); on.exit(sf_use_s2(old))
  x <- st_cast(st_make_valid(x), "MULTIPOLYGON", warn = FALSE)
  wide <- vapply(st_geometry(x), function(g) { b <- st_bbox(g); (b[["xmax"]] - b[["xmin"]]) > 180 }, logical(1))
  if (!any(wide)) return(x)
  crs <- st_crs(x)
  st_geometry(x)[wide] <- st_sfc(lapply(st_geometry(x)[wide], function(g) {
    g <- st_sfc(g, crs = crs); g <- suppressMessages(suppressWarnings(st_buffer(st_make_valid(st_shift_longitude(g)), 0)))
    w <- suppressMessages(st_intersection(g, st_as_sfc(st_bbox(c(xmin = 0, ymin = -90, xmax = 180, ymax = 90), crs = crs))))
    e <- suppressMessages(st_intersection(g, st_as_sfc(st_bbox(c(xmin = 180, ymin = -90, xmax = 360, ymax = 90), crs = crs))))
    e <- st_set_crs(st_geometry(e) + c(-360, 0), crs)
    parts <- c(st_collection_extract(w, "POLYGON"), st_collection_extract(e, "POLYGON"))
    st_combine(parts)[[1]]
  }), crs = crs)
  x
}
# World country borders: Natural Earth 1:50m admin 0, v5.1.1 (data/basemap/README.md)
world <- st_read(here::here("data", "basemap", "natural-earth", "ne_50m_admin_0_countries.shp"), quiet = TRUE)
world <- st_make_valid(world[world$ADMIN != "Antarctica", ])
world_r <- st_transform(split_dl(world), robin)
ctry_r <- st_transform(split_dl(ctry), robin)
aff <- merge(poly, unique(areas), by = "gadm_id")
aff_r <- st_transform(split_dl(aff), robin)
pts <- suppressWarnings(st_point_on_surface(aff_r[aff_r$def == "t1", ]))

# The province sample is reported in Extended Data; it is mapped underneath, in a pale tone.
def_lab <- c(t1 = "Named-location sample", t2a = "Cyclone-wind sample", t2b = "Province sample, Extended Data")
def_col <- c(t1 = "#0072B2", t2a = "#D55E00", t2b = "#CDB8DC")
n_lab <- s_all[match(names(def_lab), def), sprintf("%s (%s events, %s countries)", def_lab[def], formatC(records, big.mark = ",", format = "d"), countries)]
names(n_lab) <- names(def_lab)

pa <- ggplot() +
  geom_sf(data = world_r, fill = "grey94", colour = NA) +
  geom_sf(data = ctry_r, fill = "grey86", colour = NA) +
  geom_sf(data = aff_r[aff_r$def == "t2b", ], aes(fill = def), colour = NA) +
  geom_sf(data = aff_r[aff_r$def == "t2a", ], aes(fill = def), colour = NA, alpha = 0.85) +
  geom_sf(data = aff_r[aff_r$def == "t1", ], aes(fill = def), colour = NA) +
  geom_sf(data = pts, aes(colour = def), size = 0.25, stroke = 0, show.legend = FALSE) +
  geom_sf(data = world_r, fill = NA, colour = "grey45", linewidth = 0.1) +
  scale_fill_manual(values = def_col, labels = n_lab, breaks = names(def_lab), name = NULL) +
  scale_colour_manual(values = def_col, guide = "none") +
  coord_sf(crs = robin, expand = FALSE, datum = NA) +
  labs(title = "a  Affected areas in each sample, December 2022 to November 2025") +
  theme_dd() + theme(legend.position = "bottom", legend.direction = "vertical", legend.key.size = unit(0.7, "lines"), legend.text = element_text(size = 7),
                     axis.ticks = element_blank(), axis.text = element_blank(),
                     plot.background = element_rect(fill = "white", colour = NA))
}

# ---- (b) schematic -------------------------------------------------------------------------------
# Left: which areas are compared (four labelled colours). Right: when, in neutral greys so that the
# colours of the two parts cannot be read as linked; the four distances are text, not coloured bars.
hexes <- CJ(i = 0:6, j = 0:4)[, `:=`(x = i + 0.5 * (j %% 2), y = j * 0.87)]
hexes[, role := "other"]; hexes[i == 3 & j == 2, role := "affected"]
hexes[sqrt((x - 3)^2 + (y - 1.74)^2) <= 2.05 & role != "affected", role := "ring"]
hexes[role == "other" & (i %in% c(0, 1, 5, 6)) & (i + j) %% 2 == 0 & sqrt((x - 3)^2 + (y - 1.74)^2) > 2.3, role := "control"]
role_lab <- c(affected = "Affected area", control = "Control areas", ring = "Not used: within 100 km of the event",
              other = "Not used: another event nearby,\nor too few days of data")
role_col <- c(affected = "#0072B2", control = "#56B4E9", ring = "grey70", other = "grey90")
hx <- function(x, y, r = 0.5) data.table(px = x + r * cos(pi / 6 + (0:5) * pi / 3), py = y + r * sin(pi / 6 + (0:5) * pi / 3))
hp <- hexes[, hx(x, y), by = .(i, j, role)]
circ <- data.table(t = seq(0, 2 * pi, length.out = 200))[, .(x = 3 + 2.33 * cos(t), y = 1.74 + 2.33 * sin(t))]
pb1 <- ggplot() +
  geom_polygon(data = hp, aes(px, py, group = interaction(i, j), fill = role), colour = "white", linewidth = 0.3) +
  geom_path(data = circ, aes(x, y), linetype = 2, colour = fr_ink, linewidth = 0.4) +
  scale_fill_manual(values = role_col, breaks = names(role_lab), labels = role_lab, name = NULL) +
  coord_equal(clip = "off") + theme_void(base_family = fr_sans, base_size = 7) +
  theme(legend.position = "bottom", legend.direction = "vertical", legend.text = element_text(size = 6.5, colour = fr_ink, lineheight = 0.95),
        legend.key.size = unit(0.7, "lines"), legend.key.spacing.y = unit(0.6, "mm"), plot.margin = margin(2, 4, 2, 4))

win <- data.table(lab = c("Reference\nperiod", "Week\nbefore", "First\nweek", "Weeks\n2–3", "Weeks\n4–6"),
                  x0 = c(-28, -7, 0, 7, 21), x1 = c(-8, -1, 6, 20, 42) + 1, col = c("grey55", "grey88", "grey25", "grey70", "grey80"))
bx <- data.table(lab = c("At home", "Under\n10 km", "10–100\nkm", "100 km\nor more"), x = c(-19.1, -1.4, 16.4, 34.1))
pb2 <- ggplot() +
  geom_rect(data = win, aes(xmin = x0, xmax = x1, ymin = 4.6, ymax = 5.6, fill = col), colour = "white", linewidth = 0.5) +
  geom_text(data = win, aes(x = (x0 + x1) / 2, y = 5.85, label = lab), size = 7 / .pt, lineheight = 0.9, colour = fr_ink, vjust = 0) +
  geom_segment(aes(x = 0, xend = 0, y = 4.5, yend = 7.3), linetype = 2, colour = fr_ink, linewidth = 0.4) +
  annotate("text", x = 0, y = 7.5, label = "Event", size = 7 / .pt, colour = fr_ink, vjust = 0) +
  geom_text(data = data.table(x = c(-28, -7, 0, 7, 21, 42)), aes(x = x, y = 4.35, label = sub("-", "−", x)), size = 6.5 / .pt, colour = fr_mid, vjust = 1) +
  annotate("text", x = 7.5, y = 3.55, label = "Days since the event", size = 7 / .pt, colour = fr_ink, vjust = 1) +
  scale_fill_identity() + coord_cartesian(xlim = c(-30, 45), ylim = c(3.1, 8), clip = "off") +
  theme_void(base_family = fr_sans, base_size = 7) + theme(plot.margin = margin(2, 4, 2, 6))

# The four distances from home as concentric rings (roughly log-spaced).
# "At home" is Meta's 0 km category. At 180 mm wide the bands are too narrow to hold their labels,
# so each band is labelled to the right, with a horizontal leader line from inside the band.
ring_col <- "#A0283A"
rr <- 5 * 1:4   # log scale: equal steps for about 1, 10, 100 and 1,000 km (home disc, then each band's outer edge)
ring <- function(r) data.table(t = seq(0, 2 * pi, length.out = 240))[, .(x = r * cos(t), y = r * sin(t), r = r)]
rings <- rbindlist(lapply(rr, ring))
rlab <- data.table(lab = c("At home (0 km)", "Under 10 km", "10–100 km", "100 km or more"),
                   m = c(0, (rr[1:3] + rr[2:4]) / 2), y = c(-3, 3.5, 9.5, 15), x1 = rr[4] + 5)
rlab[, x0 := sqrt(pmax(m^2 - y^2, 0))]   # point on each band's midline at the label's height (centre for home)
pb3 <- ggplot() +
  geom_polygon(data = ring(rr[1]), aes(x, y), fill = "#E0A3A9", colour = ring_col, linewidth = 0.4) +
  geom_path(data = rings[r %in% rr[2:3]], aes(x, y, group = r), colour = ring_col, linewidth = 0.4) +
  geom_path(data = rings[r == rr[4]], aes(x, y), colour = ring_col, linewidth = 0.4, linetype = 2) +
  geom_segment(data = rlab, aes(x = x0, y = y, xend = x1 - 0.8, yend = y), colour = fr_mid, linewidth = 0.25) +
  geom_point(data = rlab, aes(x0, y), size = 0.6, colour = fr_ink) +
  geom_text(data = rlab, aes(x1, y, label = lab), hjust = 0, size = 6.5 / .pt, colour = fr_ink) +
  annotate("text", x = rr[4] + 32, y = 0, hjust = 0, size = 7 / .pt, lineheight = 1.05, colour = fr_ink,
           label = "Measured every day in each area:\nthe share of people at each\ndistance from home") +
  coord_equal(xlim = c(-20, 100), ylim = c(-20.5, 20.5), clip = "off", expand = FALSE) +
  theme_void(base_family = fr_sans, base_size = 7) + theme(plot.margin = margin(2, 4, 2, 6))

draw <- function() {
  grid.newpage(); grid.rect(gp = gpar(fill = "white", col = NA))
  lay <- grid.layout(3, 2, heights = unit(c(0.56, 0.05, 0.39), "null"), widths = unit(c(0.36, 0.64), "null"))
  pushViewport(viewport(layout = lay))
  if (map_ok) print(pa, vp = viewport(layout.pos.row = 1, layout.pos.col = 1:2)) else
    grid.text("a  Map not drawn: it needs GADM 3.6 boundaries (see docs/data-access.md)", x = unit(2, "mm"), just = "left",
              gp = gpar(fontfamily = fr_sans, fontsize = 8.4, col = fr_ink), vp = viewport(layout.pos.row = 1, layout.pos.col = 1:2))
  hd <- function(t, col) grid.text(t, x = unit(2, "mm"), y = unit(0.5, "npc"), just = "left",
            gp = gpar(fontfamily = fr_sans, fontsize = 8.4, col = fr_ink), vp = viewport(layout.pos.row = 2, layout.pos.col = col))
  hd("b  Which areas are compared", 1); hd("c  When and what we compare", 2)
  print(pb1, vp = viewport(layout.pos.row = 3, layout.pos.col = 1))
  pushViewport(viewport(layout.pos.row = 3, layout.pos.col = 2,
                        layout = grid.layout(2, 1, heights = unit(c(0.48, 0.52), "null"))))
  print(pb2, vp = viewport(layout.pos.row = 1)); print(pb3, vp = viewport(layout.pos.row = 2))
  popViewport()
  popViewport()
}
out <- here::here("output", "figures"); dir.create(out, showWarnings = FALSE, recursive = TRUE)
w_mm <- 180; h_mm <- 170
grDevices::cairo_pdf(file.path(out, "fig1-data-design.pdf"), width = w_mm / 25.4, height = h_mm / 25.4); draw(); invisible(dev.off())
ragg::agg_png(file.path(out, "fig1-data-design.png"), width = w_mm, height = h_mm, units = "mm", res = 400); draw(); invisible(dev.off())
dd_check_pdf_fonts(file.path(out, "fig1-data-design.pdf"))
message("done: ", out)
