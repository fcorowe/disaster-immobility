# Extended Data Fig. 9: first-week change by recorded displacement relative to population. Drawn from
# data/results/table10-displacement-ratio.csv (written by r10-displacement-ratio.R). Nothing is estimated here.
# Run: Rscript code/figures/ed-fig9-displacement-ratio.R

suppressPackageStartupMessages(library(data.table))
source(here::here("code", "figures", "theme-dd.R"))
tab <- function(f) fread(here::here("data", "results", f))
out <- here::here("output", "figures"); dir.create(out, showWarnings = FALSE, recursive = TRUE)

pd <- tab("table10-displacement-ratio.csv")[analysis == "by group" & window == "w1" & band %in% c("b0", "b10_100")]
pd[, `:=`(gl = factor(c(lowest = "Lowest", middle = "Middle", highest = "Highest")[group], c("Lowest", "Middle", "Highest")),
          bl = factor(c(b0 = "At home", b10_100 = "10\u2013100 km")[band], c("At home", "10\u2013100 km")))]
p <- ggplot(pd, aes(gl, est * 100)) + geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_errorbar(aes(ymin = lo * 100, ymax = hi * 100), width = 0.08, linewidth = 0.35, colour = "#0072B2") +
  geom_point(size = 1.4, colour = "#0072B2") + facet_wrap(~ bl, nrow = 1) +
  labs(x = "Recorded displacement relative to population (group of records)", y = "Change in share (percentage points)") +
  theme_dd() + theme(panel.border = element_rect(fill = NA, colour = "grey85", linewidth = 0.2), axis.line = element_blank(),
                     plot.background = element_rect(fill = "white", colour = NA))
ggsave_dd(p, "ed-fig9-displacement-ratio", width = "double", height_mm = 65, dir = out)
message("done: ", out)
