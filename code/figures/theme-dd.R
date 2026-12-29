# Figure style shared by every figure of the paper: a minimal theme based on ggthemes::theme_tufte(),
# IBM Plex Sans, text of 5-7 pt at final printed size, and widths of
# 89 mm (single) or 180 mm (double column).
#
# Fonts: the published figures use IBM Plex Sans and IBM Plex Sans Condensed (SIL Open Font License,
# https://github.com/IBM/plex). Where they are not installed the figures are drawn with the
# system's default sans-serif font, with a warning: the content is the same, the text looks different.
#
# Usage:
#   source(here::here("code", "figures", "theme-dd.R"))
#   p + ggthemes::geom_rangeframe(colour = fr_ink) + theme_dd()
#   ggsave_dd(p, "fig1-event-study", width = "double", height_mm = 80)

library(ggplot2)
library(ggthemes)

# ---- Typography ----
fr_sans      <- "IBM Plex Sans"            # statistical plots (regular width)
fr_sans_cond <- "IBM Plex Sans Condensed"  # dense map labels only
fr_mono      <- "IBM Plex Mono"            # numeric annotations

fr_ink  <- "grey15"   # titles, axis titles, salient annotations
fr_mid  <- "grey35"   # legends, subtitles
fr_soft <- "grey50"   # tick labels, captions

# A local TeX installation may already supply Plex without system-wide registration.
if (!all(c(fr_sans,fr_sans_cond,fr_mono) %in% systemfonts::system_fonts()$family) && nzchar(Sys.which("kpsewhich"))) {
  plex <- system2("kpsewhich","IBMPlexSans-Regular.otf",stdout=TRUE)
  if (length(plex) && file.exists(plex[1]))
    systemfonts::add_fonts(list.files(dirname(plex[1]),pattern="^IBMPlex.*[.]otf$",full.names=TRUE))
}
.missing <- setdiff(c(fr_sans, fr_sans_cond), systemfonts::system_fonts()$family)
dd_fonts_ok <- !length(.missing) || !length(setdiff(c(fr_sans, fr_sans_cond), systemfonts::registry_fonts()$family))
if (!dd_fonts_ok) {
  warning("Fonts not installed: ", paste(.missing, collapse = ", "),
          ". Figures are drawn with the default sans-serif font.", call. = FALSE)
  fr_sans <- fr_sans_cond <- "sans"; fr_mono <- "mono"
}

theme_fr_tufte <- function(base_size = 10, base_family = fr_sans, ticks = TRUE) {
  ggthemes::theme_tufte(base_size = base_size, base_family = base_family, ticks = ticks) +
    theme(
      plot.title    = element_text(size = rel(1.20), face = "plain",
                                   colour = fr_ink, margin = margin(b = 4)),
      plot.subtitle = element_text(size = rel(1.00), colour = fr_mid, margin = margin(b = 6)),
      axis.title    = element_text(size = rel(0.95), colour = fr_ink),
      axis.title.x  = element_text(margin = margin(t = 4)),
      axis.title.y  = element_text(margin = margin(r = 4)),
      axis.text     = element_text(size = rel(0.80), colour = fr_soft),
      legend.title  = element_text(size = rel(0.85), colour = fr_ink),
      legend.text   = element_text(size = rel(0.80), colour = fr_mid),
      legend.key.size = unit(0.9, "lines"),
      plot.caption  = element_text(size = rel(0.70), colour = fr_soft, hjust = 1,
                                   margin = margin(t = 8)),
      plot.title.position = "plot", plot.caption.position = "plot"
    )
}

update_geom_defaults("text",  list(family = fr_sans, colour = fr_ink))
update_geom_defaults("label", list(family = fr_sans, colour = fr_ink))

# Project wrapper: journal size plus facet strips
theme_dd <- function(base_size = 7, ...) {
  theme_fr_tufte(base_size = base_size, ...) +
    theme(strip.text = element_text(family = fr_sans, colour = fr_ink,
                                    size = rel(0.85), hjust = 0),
          legend.position = "top", legend.justification = "left")
}

# ---- Colour (data stay full colour; all palettes colour-blind safe) ----
# Hazards: Okabe-Ito
dd_hazard_cols <- c(
  "Flood"               = "#0072B2",
  "Storm"               = "#CC79A7",
  "Landslide"           = "#E69F00",
  "Wildfire"            = "#D55E00",
  "Extreme temperature" = "#009E73"
)

# Distance bands, ordered from staying put to long distance (Meta categories)
dd_band_levels <- c("0", "(0, 10)", "[10, 100)", "100+")
dd_band_labels <- c("0 km", "< 10 km", "10-100 km", "100+ km")
dd_band_cols   <- setNames(c("#9ECAE1", "#6BAED6", "#3182BD", "#08519C"), dd_band_levels)

# Effects relative to baseline: below zero blue, above zero red
dd_diverging <- c(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B")

scale_colour_hazard <- function(...) scale_colour_manual(values = dd_hazard_cols, ...)
scale_fill_hazard   <- function(...) scale_fill_manual(values = dd_hazard_cols, ...)
scale_colour_band   <- function(...) scale_colour_manual(values = dd_band_cols, breaks = dd_band_levels, labels = dd_band_labels, ...)
scale_fill_band     <- function(...) scale_fill_manual(values = dd_band_cols, breaks = dd_band_levels, labels = dd_band_labels, ...)
scale_fill_effect   <- function(...) scale_fill_gradient2(low = dd_diverging[["low"]], mid = dd_diverging[["mid"]],
                                                          high = dd_diverging[["high"]], midpoint = 0, ...)

# ---- Export at final size (systemfonts + ragg) ----
dd_width_mm <- c(single = 89, double = 180)

ggsave_dd <- function(plot, name, width = c("single", "double"), height_mm = 60,
                      dir = here::here("output", "figures")) {
  width <- match.arg(width)
  w <- dd_width_mm[[width]]
  ggsave(file.path(dir, paste0(name, ".pdf")), plot, width = w, height = height_mm,
         units = "mm", device = grDevices::cairo_pdf)
  ggsave(file.path(dir, paste0(name, ".png")), plot, width = w, height = height_mm,
         units = "mm", dpi = 600, device = ragg::agg_png)
  dd_check_pdf_fonts(file.path(dir, paste0(name, ".pdf")))
}

# cairo_pdf finds fonts through fontconfig, not systemfonts, and silently falls
# back to another font when Plex is not installed at OS level. Stop if any embedded
# font is not IBM Plex (pdftools, else pdffonts, else the raw /BaseFont entries).
# Skipped when the figures are drawn with the fallback font.
dd_check_pdf_fonts <- function(path) {
  if (!dd_fonts_ok) return(invisible(path))
  f <- if (requireNamespace("pdftools", quietly = TRUE)) pdftools::pdf_fonts(path)$name
       else if (nzchar(Sys.which("pdffonts"))) sub("\\s.*", "", utils::tail(system2("pdffonts", shQuote(path), stdout = TRUE), -2))
       else sub(".*/", "", regmatches(x <- suppressWarnings(readLines(path, warn = FALSE, skipNul = TRUE)), regexpr("/BaseFont */[^ /<>]+", x, useBytes = TRUE)))
  bad <- unique(grep("IBMPlex", f, value = TRUE, invert = TRUE))
  if (length(bad)) stop(basename(path), " embeds non-Plex fonts: ", paste(bad, collapse = ", "),
                        ". Install IBM Plex as a system font and restart R.", call. = FALSE)
  invisible(path)
}
