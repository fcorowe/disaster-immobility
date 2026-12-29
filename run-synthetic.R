# Runs the estimation code on simulated data with known (planted) effects and checks that the code
# recovers them. No restricted data are needed. The output is NOT a result of the paper.
# Run from the repository folder:
#   Rscript run-synthetic.R          # fast: 999 bootstrap replications, 99 for the bounds
#   Rscript run-synthetic.R full     # the settings of the paper: 9,999 and 999 replications
# Output: output/validation/results-pipeline/synthetic/ (tables and figures).

full <- "full" %in% commandArgs(trailingOnly = TRUE)
Sys.setenv(DD_OUTCOMES = "synthetic", DD_RP_BOOT = if (full) "9999" else "999", DD_RP_LEE_BOOT = if (full) "999" else "99")
t0 <- Sys.time()
status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(here::here("code", "data-analysis", "r3-results-pipeline.R")))
if (status != 0) stop("The simulated run failed (exit ", status, ")", call. = FALSE)

# ---- Checks: does the code recover the planted effects? ---------------------------------------------
# The two daily regressions are not expected to be equal: control areas miss different days, so their
# daily mean weighs them slightly differently. The limit of 1e-4 is 0.01 percentage points; the effect
# planted in the first week is about 0.13 points at home.
tab <- function(f) utils::read.csv(here::here("output", "validation", "results-pipeline", "synthetic", "tables", f))
rec <- tab("recovery.csv"); null <- tab("recovery-null-world.csv"); cmp <- tab("recovery-fixest-collapse-check.csv")
ci <- rec[!is.na(rec$covered), ]
daily <- rec[grepl("daily", rec$quantity), ]
checks <- data.frame(
  check = c("planted effects inside their 95% confidence interval (share)",
            "days on which the daily curve is within 1.96 standard errors of the planted effect (lowest share of the four distances)",
            "simulation without effects: smallest P value of the joint tests",
            "daily curve: largest difference between using each control area and using their daily mean (share, 0-1)"),
  value = c(mean(ci$covered), min(daily$lo), min(null$p_wcr), max(abs(cmp$difference))),
  required = c(">= 0.85", ">= 0.80", ">= 0.01", "<= 1e-4"))
checks$passed <- c(checks$value[1] >= 0.85, checks$value[2] >= 0.80, checks$value[3] >= 0.01, checks$value[4] <= 1e-4)
print(checks, row.names = FALSE, right = FALSE)
utils::write.csv(checks, here::here("output", "validation", "results-pipeline", "synthetic", "checks.csv"), row.names = FALSE)
message(sprintf("Simulated run finished in %.1f minutes (%s settings). Simulated output is not a result of the paper.",
                as.numeric(difftime(Sys.time(), t0, units = "mins")), if (full) "full" else "fast"))
if (!all(checks$passed)) stop("At least one recovery check did not pass.", call. = FALSE)
