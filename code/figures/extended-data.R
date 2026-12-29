# Extended Data Figs 1, 2, 4, 6, 7 and 8 (Figs 3 and 5 are drawn in paper-figures.R, Fig. 9 in
# ed-fig9-displacement-ratio.R). Reads only the tables in data/results and data/validation.
# Nothing is estimated here. Writes output/figures/ed-fig<N>-*.{pdf,png}.
#   ED1 sample flow from IDMC records to the analysed sample
#   ED2 whole provinces named in records (indicative only)
#   ED4 reporting outcome and selection bounds
#   ED6 reliability of the tests in placebo data (size and power)
#   ED7 compositional (log-ratio) check
#   ED8 drought checks
# Run: Rscript code/figures/extended-data.R

suppressPackageStartupMessages(library(data.table))
source(here::here("code", "figures", "theme-dd.R"))
tab <- function(f) fread(here::here("data", "results", f))
val <- function(f) fread(here::here("data", "validation", f))
out <- here::here("output", "figures"); dir.create(out, showWarnings = FALSE, recursive = TRUE)
stopifnot(tab("run-receipt.csv")[item == "mode", value] == "real")
bl <- c(b0 = "At home", b0_10 = "Under 10 km", b10_100 = "10\u2013100 km", b100p = "100 km or more")
# Plain labels as in the main text; notes go in the legends, not on the figures.
def_lab <- c("Tier 1" = "Named-location sample", "Tier 2a" = "Cyclone-wind sample", "Tier 2b" = "Province sample")
def_col <- c("Tier 1" = "#0072B2", "Tier 2a" = "#D55E00", "Tier 2b" = "#8C6BB1")   # as in Figs 1-3
win_lab <- c(pre = "Week before", w1 = "First week", w2 = "Weeks 2\u20133", w3 = "Weeks 4\u20136")
bg <- theme(plot.background = element_rect(fill = "white", colour = NA))
parse_ci <- function(x) { m <- regmatches(x, regexec("([0-9.]+) \\[([0-9.]+)-([0-9.]+)\\]", x)); t(vapply(m, function(v) as.numeric(v[2:4]), numeric(3))) }

# ---- ED6: placebo reliability ---------------------------------------------------------------------
s1 <- val("placebo-val-size.csv")[setting == "main"][, .(def = "Tier 1", test, size_wcr)]
s2 <- val("placebo-t2-size.csv")[setting == "main"][, .(def = paste("Tier", tier), test, size_wcr)]
f1 <- val("placebo-val-familywise.csv")[setting == "main", .(def = "Tier 1", test = "Holm family (both windows)", size_wcr = holm_familywise_wcr)]
f2 <- val("placebo-t2-familywise.csv")[setting == "main", .(def = paste("Tier", tier), test = "Holm family (both windows)", size_wcr = holm_familywise_wcr)]
sz <- rbind(s1, s2, f1, f2)
sz[, c("rate", "lo", "hi") := as.data.table(parse_ci(size_wcr))]
sz[, test := fcase(test %like% "pre", "Week before", test %like% "0-6", "First week", test %like% "7-20", "Weeks 2\u20133", default = "Both windows, Holm-adjusted")]
sz[, test := factor(test, rev(c("Week before", "First week", "Weeks 2\u20133", "Both windows, Holm-adjusted")))]
pa <- ggplot(sz, aes(rate, test, colour = def)) +
  annotate("rect", xmin = -Inf, xmax = 0.075, ymin = -Inf, ymax = Inf, fill = "grey95") +
  geom_vline(xintercept = 0.05, linetype = 2, colour = "grey40", linewidth = 0.3) + geom_vline(xintercept = 0.075, colour = "grey60", linewidth = 0.3) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.2, orientation = "y", position = position_dodge(0.6), linewidth = 0.35) +
  geom_point(size = 1.2, position = position_dodge(0.6)) +
  scale_colour_manual(values = def_col, labels = def_lab, name = NULL) +
  labs(x = "Share of placebo draws with a significant result (false alarms)", y = NULL, title = "a  False alarms when there is no effect") +
  ggthemes::geom_rangeframe(colour = fr_ink) + theme_dd() + bg
pw <- rbind(val("placebo-val-power.csv")[, .(def = "Tier 1", shift_into, shift_pp, `Days 0-6` = test1_holm, `Days 7-20` = test2_holm)],
            val("placebo-t2-power.csv")[tier %in% c("2a", "2b"), .(def = paste("Tier", tier), shift_into, shift_pp, `Days 0-6` = test1_holm, `Days 7-20` = test2_holm)])
pw <- melt(pw, id.vars = c("def", "shift_into", "shift_pp"), variable.name = "window", value.name = "power")
pb <- ggplot(pw[window == "Days 0-6"], aes(shift_pp, power, colour = def)) +
  geom_hline(yintercept = 0.8, linetype = 2, colour = "grey60", linewidth = 0.3) + geom_line(linewidth = 0.4) + geom_point(size = 0.9) +
  facet_wrap(~ factor(c("0 km" = "Change planted into the share at home", "100+ km" = "Change planted into the share 100 km or more")[shift_into],
                        c("Change planted into the share at home", "Change planted into the share 100 km or more"))) + scale_x_log10(breaks = c(0.025, 0.05, 0.1, 0.25, 0.5)) +
  scale_colour_manual(values = def_col, labels = def_lab, name = NULL) +
  labs(x = "Planted change (percentage points, log scale)", y = "Power, first week\n(Holm-adjusted)", title = "b  Power to detect a planted change") +
  ggthemes::geom_rangeframe(colour = fr_ink) + theme_dd() + theme(legend.position = "none") + bg
draw2 <- function() { grid::grid.newpage(); lay <- grid::grid.layout(2, 1, heights = grid::unit(c(0.5, 0.5), "null"))
  grid::pushViewport(grid::viewport(layout = lay)); print(pa, vp = grid::viewport(layout.pos.row = 1)); print(pb, vp = grid::viewport(layout.pos.row = 2)) }
sv <- function(name, f, h) {
  grDevices::cairo_pdf(file.path(out, paste0(name, ".pdf")), width = 183 / 25.4, height = h / 25.4); f(); invisible(dev.off())
  ragg::agg_png(file.path(out, paste0(name, ".png")), width = 183, height = h, units = "mm", res = 400); f(); invisible(dev.off())
  dd_check_pdf_fonts(file.path(out, paste0(name, ".pdf"))) }
sv("ed-fig6-placebo", draw2, 150)

# ---- ED4: reporting outcome and bounds ---------------------------------------------------------------
sec <- tab("table2-secondary.csv")[family == "secondary outcome"]
sec[, def := sub(" polygon.*", "", test)]
p3a <- ggplot(sec, aes(est * 100, factor(win_lab[window], rev(win_lab)), colour = def)) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_errorbar(aes(xmin = lo * 100, xmax = hi * 100), width = 0.2, orientation = "y", position = position_dodge(0.6), linewidth = 0.35) +
  geom_point(size = 1.2, position = position_dodge(0.6)) + scale_colour_manual(values = def_col, labels = def_lab, name = NULL) +
  labs(x = "Change in the share of days an area is reported (percentage points)", y = NULL, title = "a  Areas missing from the data after events") +
  ggthemes::geom_rangeframe(colour = fr_ink) + theme_dd() + bg
bd <- tab("table4-bounds.csv")[tier == "Tier 1" & window %in% c("w1", "w2")]
pe <- tab("table2b-band-effects.csv")[tier == "Tier 1" & window %in% c("w1", "w2"), .(window, band, est, lo, hi)]
b3 <- rbind(pe[, .(window, band, kind = "Estimate (95% CI)", x = est, lo, hi)],
            bd[type == "Lee", .(window, band, kind = "Lee bounds (95% CI)", x = (lower + upper) / 2, lo = ci_lo, hi = ci_hi)],
            bd[type == "worst case", .(window, band, kind = "Worst-case bounds", x = NA_real_, lo = lower, hi = upper)])
b3[, kind := factor(kind, rev(c("Estimate (95% CI)", "Lee bounds (95% CI)", "Worst-case bounds")))]
p3b <- ggplot(b3, aes(y = kind)) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_errorbar(aes(xmin = lo * 100, xmax = hi * 100), width = 0.25, orientation = "y", linewidth = 0.35, colour = "#08519C") +
  geom_point(aes(x = x * 100), size = 1.1, colour = "#08519C", na.rm = TRUE) +
  facet_grid(factor(win_lab[window], win_lab) ~ factor(bl[band], bl), scales = "free_x") +
  labs(x = "Change in share (percentage points)", y = NULL, title = "b  Named-location sample: estimates and bounds allowing for missing areas") +
  theme_dd() + theme(panel.spacing = grid::unit(3, "mm"), panel.border = element_rect(fill = NA, colour = "grey85", linewidth = 0.2)) + bg
sv("ed-fig4-reporting-bounds", function() { grid::grid.newpage(); grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 1, heights = grid::unit(c(0.4, 0.6), "null"))))
  print(p3a, vp = grid::viewport(layout.pos.row = 1)); print(p3b, vp = grid::viewport(layout.pos.row = 2)) }, 150)

# ---- ED7: compositional check (blocks method, base floor) --------------------------------------------
cp <- tab("table5-compositional.csv")[floor_factor == 1 & method %like% "blocks"]
alr <- cp[, { m <- regmatches(bands, gregexpr("alr_[0-9a-z_]+ -?[0-9.]+ \\[-?[0-9.]+, -?[0-9.]+\\]", bands))[[1]]
  rbindlist(lapply(m, function(s) { v <- regmatches(s, regexec("(alr_[0-9a-z_]+) (-?[0-9.]+) \\[(-?[0-9.]+), (-?[0-9.]+)\\]", s))[[1]]
    data.table(ratio = v[2], est = as.numeric(v[3]), lo = as.numeric(v[4]), hi = as.numeric(v[5])) })) }, by = .(tier, window, p_wcr)]
alr[, ratio := factor(c(alr_0_10 = "Under 10 km relative to home", alr_10_100 = "10\u2013100 km relative to home", alr_100p = "100 km or more relative to home")[ratio],
                      c("Under 10 km relative to home", "10\u2013100 km relative to home", "100 km or more relative to home"))]
# Holm adjustment over the two windows
pa4 <- unique(alr[, .(tier, window, p_wcr)])[, p_holm := p.adjust(p_wcr, "holm"), by = tier]
alr <- merge(alr, pa4[, .(tier, window, p_holm)], by = c("tier", "window"))
fp <- function(x) fifelse(x < 0.01, "< 0.01", sprintf("= %.2f", x))
alr[, wl := sprintf("P %s (%s before adjustment)", fp(p_holm), sub("^= ", "", fp(p_wcr)))]
p4 <- ggplot(alr, aes(est, ratio, colour = tier)) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.2, orientation = "y", linewidth = 0.35) + geom_point(size = 1.2) +
  facet_grid(factor(sub(" (", "\n(", sub(" under ", "\nunder ", def_lab[tier]), fixed = TRUE), unique(sub(" (", "\n(", sub(" under ", "\nunder ", def_lab), fixed = TRUE))) ~ factor(win_lab[window], win_lab), scales = "free_x") +
  geom_text(data = unique(alr[, .(tier, window, wl)]), aes(x = -Inf, y = Inf, label = wl), hjust = -0.05, vjust = 1.3, size = 1.8, colour = fr_mid, inherit.aes = FALSE) +
  scale_colour_manual(values = def_col, guide = "none") +
  labs(x = "Change in the log-ratio of mean shares (negative: fewer people at that distance relative to home)", y = NULL) +
  theme_dd() + theme(panel.border = element_rect(fill = NA, colour = "grey85", linewidth = 0.2)) + bg
ggsave_dd(p4, "ed-fig7-compositional", width = "double", height_mm = 110, dir = out)

# ---- ED2: whole provinces named in records --------------------------------------------------------
be <- tab("table2b-band-effects.csv")[tier == "Tier 2b"]
p5 <- ggplot(be, aes(est * 100, factor(bl[band], rev(bl)))) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_errorbar(aes(xmin = lo * 100, xmax = hi * 100), width = 0.2, orientation = "y", linewidth = 0.35, colour = "grey40") + geom_point(size = 1.2, colour = "grey25") +
  facet_wrap(~ factor(win_lab[window], win_lab), nrow = 1) +
  labs(x = "Change in share (percentage points)", y = NULL) +
  scale_x_continuous(breaks = c(-0.1, 0, 0.1, 0.2)) +
  theme_dd() + theme(panel.border = element_rect(fill = NA, colour = "grey85", linewidth = 0.2), axis.line = element_blank()) + bg
ggsave_dd(p5, "ed-fig2-provinces", width = "double", height_mm = 60, dir = out)

# ---- ED8: drought checks ---------------------------------------------------------------------------
dr <- tab("table3b-drought-checks.csv")
ck6 <- c("Share of the area in drought", "Mean drought index, capped at \u00b13", "Excluding area-months failing the normality test", "Excluding areas measured at their centre only")
dr[, chk := fcase(check %like% "^main", ck6[1], check %like% "capped", ck6[2], check %like% "normality", ck6[3], check %like% "centroid", ck6[4])]
dr[, chk := factor(chk, rev(ck6))]
p6 <- ggplot(dr, aes(est * 100, chk, colour = tier, shape = p < 0.05)) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_point(size = 1.3, position = position_dodge(0.6)) +
  facet_grid(factor(win_lab[window], win_lab) ~ factor(bl[band], bl), scales = "free_x") +
  scale_colour_manual(values = def_col, labels = def_lab, name = NULL) + scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16), labels = c("P \u2265 0.05", "P < 0.05 (unadjusted)"), name = NULL) +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 3), labels = function(x) formatC(x, format = "fg", digits = 2), guide = guide_axis(check.overlap = TRUE)) +
  guides(colour = guide_legend(order = 1), shape = guide_legend(order = 2)) +   # fixed legend order: samples first
  labs(x = "Difference in the change in share per unit of the drought measure (percentage points)", y = NULL) +
  theme_dd() + theme(panel.border = element_rect(fill = NA, colour = "grey85", linewidth = 0.2), panel.spacing.x = grid::unit(5, "mm")) + bg
ggsave_dd(p6, "ed-fig8-drought", width = "double", height_mm = 90, dir = out)

# ---- ED1: sample flow -------------------------------------------------------------------------------
f1 <- val("funnel-by-rule.csv")[group == "all"]
f2 <- val("sample-check-main-sample.csv"); f3 <- val("tier1r-funnel.csv")
fl <- rbind(
  data.table(step = "IDMC records in our export, Dec 2022 to Dec 2025", records = f1[step == 0 & rule %like% "export", records_events]),
  data.table(step = "Local records of weather-related hazards", records = f1[step == 3, records_events]),
  data.table(step = "Start date precise to the day, within the study window", records = f1[step == 5, records_events]),
  data.table(step = "Location at district level or finer, verified", records = f1[step == 11, records_events]),
  data.table(step = "Location linked to a Meta area", records = f2[step %like% "^treated", events]),
  data.table(step = "Area reported on at least 90% of reference days", records = f2[step %like% "reporting", events]),
  data.table(step = "At least one control area with no event within 100 km", records = f3[step %like% "^main sample \\(rule i\\)", records]),
  data.table(step = "After checking locations that share a province\u2019s name", records = f3[step %like% "homonym adjudication", records]),
  data.table(step = "Whole-month dates excluded", records = f3[step %like% "whole-month dates", records]),
  data.table(step = "Control areas also outside cyclone winds and named provinces (analysed)", records = f3[step %like% "^main: \\+", records]))
fl[, step := factor(step, rev(step))]
p7 <- ggplot(fl, aes(records, step)) + geom_col(fill = "#9ECAE1", width = 0.7) +
  geom_text(aes(label = format(records, big.mark = ",")), hjust = -0.1, size = 2, colour = fr_ink) +
  scale_x_continuous(labels = scales::label_comma(), expand = expansion(mult = c(0, 0.12))) +
  labs(x = "IDMC records", y = NULL) +
  theme_dd() + bg
ggsave_dd(p7, "ed-fig1-sample-flow", width = "double", height_mm = 75, dir = out)
message("done: ", out)
