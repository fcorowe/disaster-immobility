# Figures 2 to 6 of the paper and Extended Data Figs 3 and 5, drawn from the tables in data/results.
# Nothing is estimated here. Fig. 2 main result, Fig. 3 hazard types, Fig. 4 cyclone winds,
# Fig. 5 compounding, Fig. 6 area characteristics. Writes output/figures/<name>.{pdf,png}.
# Run: Rscript code/figures/paper-figures.R   (or run-figures.R for every figure)

suppressPackageStartupMessages(library(data.table))
source(here::here("code", "figures", "theme-dd.R"))
tab <- function(f) fread(here::here("data", "results", f))
out <- here::here("output", "figures"); dir.create(out, showWarnings = FALSE, recursive = TRUE)
stopifnot(tab("run-receipt.csv")[item == "mode", value] == "real")   # the tables of the paper, not simulated ones
bl <- c(b0 = "At home", b0_10 = "Under 10 km", b10_100 = "10\u2013100 km", b100p = "100 km or more")
# Tier 1 = named-location sample, Tier 2a = cyclone-wind sample (docs/data-dictionary.md).
tier_cols <- c("Tier 1" = "#0072B2", "Tier 2a" = "#D55E00")
tier_lab <- c("Tier 1" = "Named-location sample", "Tier 2a" = "Cyclone-wind sample")
ylab_share <- "Change in population share\n(percentage points)"
theme_paper <- function() theme_dd() + theme(
  axis.text = element_text(size = 6.5, colour = fr_mid), axis.title = element_text(size = 7), strip.text = element_text(size = 7),
  legend.text = element_text(size = 7), panel.spacing.x = unit(4, "mm"), plot.background = element_rect(fill = "white", colour = NA))

# ---- Fig. 4: daily changes in the two samples, at home and 10-100 km ----
dc <- tab("daily-curves.csv")[tier %in% names(tier_cols) & band %in% c("b0", "b10_100") & rel >= -7 & rel <= 42]
dc[, `:=`(lo = est - 1.96 * se, hi = est + 1.96 * se)]
p3 <- ggplot(dc, aes(rel, est * 100, colour = tier, fill = tier)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) + geom_vline(xintercept = -0.5, linetype = 2, colour = "grey60", linewidth = 0.3) +
  geom_ribbon(aes(ymin = lo * 100, ymax = hi * 100), colour = NA, alpha = 0.2) + geom_line(linewidth = 0.5) +
  facet_wrap(~ factor(bl[band], bl), nrow = 1) +
  scale_colour_manual(values = tier_cols, labels = tier_lab, name = NULL) + scale_fill_manual(values = tier_cols, labels = tier_lab, name = NULL) +
  scale_x_continuous(breaks = c(-7, 0, 7, 14, 21, 28, 35, 42), labels = c("-7", "0\nevent", "7", "14", "21", "28", "35", "42")) +
  labs(x = "Days since the event (day 0 = day of the hazard event)", y = ylab_share) +
  ggthemes::geom_rangeframe(colour = fr_ink) + theme_paper() + theme(legend.position = "top")
ggsave_dd(p3, "fig4-intensity", width = "double", height_mm = 70, dir = out)

# ---- Fig. 5: compounding. Four kinds of earlier or concurrent exposure, first week ----
same <- tab("table2-secondary.csv")[family %like% "^\\(a\\) compounding$", .(band, est, lo, hi, p)]
same[, `:=`(timing = "Earlier (31-365 days before)", type = "Same hazard type")]
oth <- tab("table9-other-exposure.csv")[window == "w1" & band %in% c("b0", "b100p"), .(exposure, band, est, lo, hi, p = p_wcr)]
oth[, timing := fifelse(exposure %like% "^rec", "Earlier (31-365 days before)", "Concurrent (within 30 days)")]
oth[, type := fifelse(exposure %like% "same", "Same hazard type", "Different hazard type")]
c4 <- rbind(same, oth[, !"exposure"], use.names = TRUE)
c4[, timing := c("Earlier (31-365 days before)" = "Earlier event", "Concurrent (within 30 days)" = "Concurrent event")[timing]]
cases <- c("Earlier event,\nsame type", "Earlier event,\ndifferent type", "Concurrent event,\nsame type", "Concurrent event,\ndifferent type")
c4[, case := factor(paste0(timing, ",\n", c("Same hazard type" = "same type", "Different hazard type" = "different type")[type]), rev(cases))]
stopifnot(nrow(c4) == 8, !anyNA(c4$case))
p4 <- ggplot(c4, aes(est * 100, case)) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_errorbar(aes(xmin = lo * 100, xmax = hi * 100), width = 0, orientation = "y", linewidth = 0.5, colour = "#0072B2") +
  geom_point(size = 1.5, colour = "#0072B2") +
  facet_wrap(~ factor(bl[band], bl), nrow = 1, scales = "free_x") +
  labs(x = "Difference in the first-week change in population share between events\nwith and without another event within 100 km (percentage points)", y = NULL) + theme_paper()
ggsave_dd(p4, "fig5-compounding", width = "double", height_mm = 65, dir = out)

# ---- Fig. 3: hazard by hazard, first week ----
hz <- tab("table8-hazard-bands.csv")[window == "w1" & band %in% names(bl)]
hz[, hazard := factor(c(Flood = "Floods", Storm = "Storms", Wildfire = "Wildfires", `Mass movement` = "Landslides")[hazard], levels = rev(c("Floods", "Storms", "Wildfires", "Landslides")))]
hz[, lab := paste0(hazard, " (", records, ")")]
hz[, lab := factor(paste0(hazard, " (", formatC(records, big.mark = ",", format = "d"), ")"))]
hz[, lab := reorder(lab, as.integer(hazard))]
p3b <- ggplot(hz, aes(est * 100, lab)) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_errorbar(aes(xmin = lo * 100, xmax = hi * 100), width = 0, orientation = "y", linewidth = 0.5, colour = "#0072B2") + geom_point(size = 1.5, colour = "#0072B2") +
  facet_wrap(~ factor(bl[band], bl), nrow = 1, scales = "free_x") +
  labs(x = "First-week change in population share (percentage points)", y = NULL) + theme_paper()
ggsave_dd(p3b, "fig3-hazards", width = "double", height_mm = 48, dir = out)

# ---- Fig. 6: area characteristics (exploratory). Intervals from r7, shading from the BH table ----
# Named-location sample in the main figure; cyclone-wind sample (wider intervals, own scale) in Extended Data.
m <- tab("table6c-characteristic-intervals.csv")[window == "w1" & moderator_set %in% c("Tier 1", "primary (area level)")]
bh <- tab("table6-exploratory-bh.csv")[item %like% "^moderator", .(tier, item, window, band, q_bh)]
m[, item_key := paste0(item, " [", moderator_set, "]")]
m <- merge(m, bh, by.x = c("tier", "item_key", "window", "band"), by.y = c("tier", "item", "window", "band"), all.x = TRUE)
stopifnot(nrow(m) == 100, !anyNA(m$q_bh), !anyNA(m$lo), !anyNA(m$hi))   # 16 + 9 characteristics, four distances
m[, var := sub(" \\(per SD\\)", "", sub("moderator: ", "", item))]
lab5 <- c(export_primary_rdi = "Relative deprivation", export_primary_edu_index = "Education index",
          export_primary_per_young = "Share aged under 15", export_primary_per_old = "Share aged 65 and over",
          export_primary_urban = "Urban share", export_primary_rural = "Rural share", export_primary_hc_share60 = "Share over 60 min from healthcare",
          area_grdi = "Relative deprivation", area_education_index = "Education index", area_young_share = "Share aged under 15",
          area_old_share = "Share aged 65 and over", area_urban_share = "Urban share", area_rural_share = "Rural share",
          area_healthcare_within60 = "Share within 60 min of healthcare", area_drought_share_spei06 = "Share in drought, previous month", area_population = "Population")
m[, name := factor(lab5[var], rev(unique(lab5)))]; stopifnot(!anyNA(m$name))
grp5 <- c("Measured within 100 km\nof the event", "Measured in the\naffected area", "Cyclone-wind sample")
m[, grp := factor(grp5[fifelse(tier == "Tier 2a", 3L, fifelse(var %like% "^export_", 1L, 2L))], grp5)]
sig5 <- c("q < 0.10 after allowing for the number of tests", "q ≥ 0.10")
m[, sig := factor(fifelse(q_bh < 0.1, sig5[1], sig5[2]), sig5)]
draw5 <- function(d) ggplot(d, aes(est * 100, name)) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_errorbar(aes(xmin = lo * 100, xmax = hi * 100, colour = sig), width = 0, orientation = "y", linewidth = 0.4) +
  geom_point(aes(colour = sig, fill = sig), shape = 21, size = 1.4, stroke = 0.4) +
  scale_colour_manual(values = setNames(c("#0072B2", "grey45"), sig5), name = NULL, drop = FALSE) +
  scale_fill_manual(values = setNames(c("#0072B2", "white"), sig5), name = NULL, drop = FALSE) +
  facet_grid(grp ~ factor(c(b0 = "At home", b0_10 = "Under 10 km", b10_100 = "10–100 km", b100p = "100 km or more")[band],
                          c("At home", "Under 10 km", "10–100 km", "100 km or more")), scales = "free", space = "free_y") +
  scale_x_continuous(n.breaks = 4) +
  labs(x = "Difference in the first-week change in population share (percentage points)\nwhere the characteristic is one standard deviation higher", y = NULL) +
  theme_dd() + theme(legend.position = "top", axis.text = element_text(size = 6.5, colour = fr_mid), axis.title.x = element_text(size = 7),
                     strip.text = element_text(size = 7), strip.text.y = element_text(size = 6.5, angle = 270, hjust = 0.5, lineheight = 1),
                     legend.text = element_text(size = 6.5), panel.spacing.x = unit(4, "mm"), panel.spacing.y = unit(3, "mm"),
                     plot.background = element_rect(fill = "white", colour = NA))
ggsave_dd(draw5(m[tier == "Tier 1"]), "fig6-characteristics", width = "double", height_mm = 95, dir = out)
stopifnot(m[tier == "Tier 2a", min(q_bh)] >= 0.1)
ggsave_dd(draw5(m[tier == "Tier 2a"]) + theme(strip.text.y = element_blank(), legend.position = "none"),   # no estimate has q < 0.10
          "ed-fig5-characteristics-cyclone", width = "double", height_mm = 65, dir = out)

# ---- Extended Data Fig. 3: robustness of the primary days 0-6 shift (Tier 1) ----
r <- tab("table3-robustness.csv")[tier == "Tier 1" & window == "w1" & spec != "wider register, own eligible stacks"]
# The two wider-register rows are identical by construction and count as one analysis; the controls-only comparison is one of the 27 alternatives.
stopifnot(nrow(r) == 28)
r <- melt(r, id.vars = c("spec", "p_wcr", "n"), measure.vars = patterns(est = "^est_", lo = "^lo_", hi = "^hi_"), variable.name = "k")
r[, band := c("b0", "b0_10", "b100p", "b10_100")[as.integer(k)]]
r <- r[band %in% c("b0", "b10_100")]
# Plain labels, grouped by the kind of check, matching the Methods list
lab6 <- c("main" = "Main analysis",
  "unpadded control rule, common stacks" = "Unpadded comparison rule, shared comparison sets",
  "unpadded control rule, all unpadded-eligible stacks" = "Unpadded comparison rule, all its comparison sets",
  ">= 5 clean controls" = "At least five control areas",
  "stricter exclusion of month-long dates" = "Stricter exclusion of month-long dates",
  "wider register, common stacks" = "Wider set of recorded events",
  "main register, common stacks" = "Main records, sets shared with the wider set",
  "reporting threshold 0.75" = "Area reported on at least 75% of days",
  "reporting threshold 1.0" = "Area reported on every day",
  "50 km buffer" = "Event-free zone of 50 km",
  "excluding same-hazard province-concurrent occurrences" = "Without same-hazard events in the province",
  "excluding uncertain recurrence" = "Without 13 records of uncertain earlier exposure",
  "December 2025 included (106 of 107 candidates assessable)" = "Including December 2025",
  "without BRA" = "Without Brazil", "without IDN" = "Without Indonesia", "without PER" = "Without Peru",
  "without IND" = "Without India", "without PHL" = "Without the Philippines",
  "missing-day rule: any" = "Window kept with at least one observed day",
  "missing-day rule: three_quarter" = "Window kept with three quarters of days observed",
  "unweighted stacks (each stack weighs one)" = "Equal weight for each comparison set",
  "population-weighted stacks (polygon population, event year)" = "Comparison sets weighted by population",
  "Pacific day -1" = "Event dated one day earlier", "Pacific day +1" = "Event dated one day later",
  "observed-day dates only" = "Only dates observed in both groups",
  "Dec 2023+ events, same dates a year earlier as baseline" = "Reference period 365 days earlier",
  "pre-period-only comparison" = "Affected areas with their own past only",
  "controls-only comparison" = "Control areas after the event only")
stopifnot(all(r$spec %in% names(lab6)))
r[, spec := factor(lab6[spec], levels = rev(unname(lab6)))]
# Truncate the one very wide interval (control areas after the event only) and mark it with arrows
xr <- r[spec != lab6[["controls-only comparison"]], range(c(lo, hi)) * 100] + c(-0.05, 0.05)
r[, `:=`(lo_c = pmax(lo * 100, xr[1]), hi_c = pmin(hi * 100, xr[2]))]
p6 <- ggplot(r, aes(est * 100, spec, colour = spec == "Main analysis")) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_errorbar(aes(xmin = lo_c, xmax = hi_c), width = 0, orientation = "y", linewidth = 0.35) +
  geom_segment(data = r[hi * 100 > xr[2]], aes(x = hi_c - 0.01, xend = hi_c, yend = spec), arrow = arrow(length = unit(1.2, "mm")), linewidth = 0.35) +
  geom_segment(data = r[lo * 100 < xr[1]], aes(x = lo_c + 0.01, xend = lo_c, yend = spec), arrow = arrow(length = unit(1.2, "mm")), linewidth = 0.35) +
  geom_point(data = r[est * 100 >= xr[1] & est * 100 <= xr[2]], size = 0.9) +
  scale_colour_manual(values = c(`TRUE` = "#08519C", `FALSE` = fr_ink), guide = "none") +
  facet_wrap(~ factor(bl[band], bl), nrow = 1) + coord_cartesian(xlim = xr) +
  labs(x = "First-week change in share (percentage points), 95% confidence interval", y = NULL) +
  theme_dd() + theme(plot.background = element_rect(fill = "white", colour = NA))
ggsave_dd(p6, "ed-fig3-robustness", width = "double", height_mm = 110, dir = out)
# ---- Fig. 2: the main result. Daily changes and window averages, named-location sample ----
d2 <- tab("daily-curves.csv")[tier == "Tier 1" & rel >= -7 & rel <= 42]
d2[, `:=`(lo = est - 1.96 * se, hi = est + 1.96 * se)]
wl <- data.table(window = c("pre", "w1", "w2", "w3"), x0 = c(-7, 0, 7, 21), x1 = c(-1, 6, 20, 42))
w2 <- merge(tab("table2b-band-effects.csv")[tier == "Tier 1"], wl, by = "window")
p2 <- ggplot(d2, aes(rel, est * 100)) +
  geom_rect(data = w2, aes(xmin = x0 - 0.5, xmax = x1 + 0.5, ymin = lo * 100, ymax = hi * 100), inherit.aes = FALSE, fill = "#C6DBEF", alpha = 0.6) +
  geom_segment(data = w2, aes(x = x0 - 0.5, xend = x1 + 0.5, y = est * 100, yend = est * 100), inherit.aes = FALSE, colour = "#0072B2", linewidth = 0.7) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) + geom_vline(xintercept = -0.5, linetype = 2, colour = "grey60", linewidth = 0.3) +
  geom_linerange(aes(ymin = lo * 100, ymax = hi * 100), colour = "grey45", linewidth = 0.3) + geom_point(size = 0.7, colour = fr_ink) +
  facet_wrap(~ factor(bl[band], bl), nrow = 2, scales = "free_y", axes = "all_x") + scale_x_continuous(breaks = c(-7, 0, 7, 14, 21, 28, 35, 42), labels = c("-7", "0\nevent", "7", "14", "21", "28", "35", "42")) +
  labs(x = "Days since the event (day 0 = day of the hazard event)", y = ylab_share) +
  ggthemes::geom_rangeframe(colour = fr_ink) + theme_paper()
ggsave_dd(p2, "fig2-main", width = "double", height_mm = 105, dir = out)
message("Paper figures written to ", out)
