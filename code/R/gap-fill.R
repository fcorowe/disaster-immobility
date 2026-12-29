# Short-gap filling for baseline days only.
#
# Within each event x polygon series, runs of at most `max_gap` consecutive missing
# baseline days that have an observed day on both sides are filled by linear
# interpolation of each band; longer runs, runs at the start of the window and
# every day from the event day on stay missing. The four shares are then rescaled
# to sum to the sum of the interpolated values (no renormalisation to 1, because
# Meta's published shares do not sum exactly to 1). Filled rows are flagged.
#
#   x: data.frame with group columns, `rel_day`, `baseline_day`, `has_meta` and
#      band columns b0, b0_10, b10_100, b100p (one row per day)
#   returns x with b0_f ... b100p_f and `gap_filled`

dd_fill_baseline_gaps <- function(x, groups = c("event_ID", "gadm_id"), max_gap = 2L,
                                  bands = c("b0", "b0_10", "b10_100", "b100p")) {
  x <- x[order(interaction(x[groups], drop = TRUE), x$rel_day), ]
  for (b in bands) x[[paste0(b, "_f")]] <- x[[b]]
  x$gap_filled <- FALSE
  idx <- split(seq_len(nrow(x)), interaction(x[groups], drop = TRUE))
  for (ii in idx) {
    base <- ii[x$baseline_day[ii]]
    if (length(base) < 3) next
    miss <- !(x$has_meta[base] %in% TRUE)   # days before the panel start count as missing
    if (!any(miss)) next
    r <- rle(miss)
    ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1
    for (k in which(r$values & r$lengths <= max_gap)) {
      a <- starts[k] - 1; z <- ends[k] + 1
      if (a < 1 || z > length(base)) next              # needs observed days on both sides
      rows <- base[starts[k]:ends[k]]
      for (b in bands) {
        y0 <- x[[b]][base[a]]; y1 <- x[[b]][base[z]]
        x[[paste0(b, "_f")]][rows] <- y0 + (y1 - y0) * seq_along(rows) / (length(rows) + 1)
      }
      x$gap_filled[rows] <- TRUE
    }
  }
  x
}
