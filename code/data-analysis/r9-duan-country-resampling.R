# Compares the 22-country restriction of r8 with random sets of 22 countries: 10,000 uniform draws, and
# 10,000 uniform draws among the sets that also have 420 area-record pairs. Exploratory.
# Inputs: data/input/duan-countries.csv (see r8), the tables written by r3 and r8, and r3's pass cache.
# Run: DD_OUTCOMES=real Rscript code/data-analysis/r9-duan-country-resampling.R
started <- Sys.time()
out <- here::here("output", "validation", "country-resampling")
if (dir.exists(out)) stop("Refusing to replace ", out)
country_file <- here::here("data", "input", "duan-countries.csv")
if (!file.exists(country_file)) stop("Missing country list: ", country_file)
source(here::here("code", "R", "paths.R"))
source(here::here("code", "R", "results-guard.R"))
MODE <- dd_outcome_mode()
if (MODE != "real") stop("The coverage check requires DD_OUTCOMES=real.")
dd_check_real_run()
suppressPackageStartupMessages(library(data.table))

# Check that the list is the 22-country set used in the paper, whatever its row order or line endings.
countries <- fread(country_file, colClasses = "character")
stopifnot(identical(names(countries), "iso3"), nrow(countries) == 22L,
          !anyDuplicated(countries$iso3), all(grepl("^[A-Z]{3}$", countries$iso3)))
codes <- sort(countries$iso3, method = "radix")
if (digest::digest(paste(codes, collapse = ","), algo = "sha256", serialize = FALSE) !=
    "e4884ed530b3192d95d95bfc5de152087473ddda72e03f5c88817a03cb87dee7")
  stop("Country list differs from the 22 countries used in the paper.")

source(here::here("code", "R", "pipeline-config.R"))
source(here::here("code", "data-analysis", "r1-results-engine.R"))
source(here::here("code/R/results-scratch.R"))
scratch <- dd_results_context(); scratch_hash <- dd_verify_results_bundle(scratch$scratch)

# Same settings and cache identity as r3 (r3 is not modified, so its key is unchanged)
B <- as.integer(Sys.getenv("DD_RP_BOOT", "9999")); B_LEE <- as.integer(Sys.getenv("DD_RP_LEE_BOOT", "999")); SEED <- 54000L
CRITERION <- c("2a" = Sys.getenv("DD_T2A_PLACEBO_CRITERION", "met"), "2b" = Sys.getenv("DD_T2B_PLACEBO_CRITERION", "not_met"))
cache_key <- digest::digest(list(dd_sha256(file.path(here::here(), c("code/R/results-scratch.R", "code/data-analysis/r1-results-engine.R",
  "code/data-analysis/r2-results-synthetic.R", "code/data-analysis/r3-results-pipeline.R",
  "code/data-analysis/results-sensitivity-setups.R"))), B, B_LEE, SEED, CRITERION), algo = "sha256")
cache <- file.path(dirname(scratch$scratch), "results-cache", scratch_hash, cache_key, paste0("passes-", MODE, "-t1-t2a-t2b.rds"))
stopifnot(B == 9999L, B_LEE == 999L, CRITERION[["2a"]] == "met", CRITERION[["2b"]] == "not_met")
if (!file.exists(cache)) stop("Missing saved r3 passes: ", cache)
z <- readRDS(cache)
stopifnot(identical(z$mode, MODE))
A <- z$PS$t1$main
rm(z)
A <- rp_subset(A, !(A$occ$homonym_unresolved %in% TRUE))
F <- rp_frame(A, rp_window(A), "w1", RP$tested)
rm(A)
invisible(gc())
setDTthreads(1L)
population <- sort(unique(F$o$country))
sizes <- tabulate(match(F$o$country, population), nbins = length(population))
tables <- here::here("output", "results", "tables")
primary <- fread(file.path(tables, "table1-primary-tests.csv"))[tier == "Tier 1" & window == "w1"]
duan <- fread(file.path(tables, "table9-coverage-checks.csv"))[check == 2]
elig <- fread(file.path(tables, "table7-window-eligibility.csv"))[
  tier == "Tier 1" & window == "w1" & by == "country"]
stopifnot(nrow(primary) == 1L, nrow(duan) == 4L, nrow(elig) == 83L,
          length(population) == primary$G, all(sizes == elig$valid[match(population, elig$level)]),
          sum(sizes) == primary$n, all(sizes > 0), all(F$w == 1),
          identical(colnames(F$Y), c("b0", "b10_100", "b100p")))
V <- rp_signs(SEED, B, 400L)
# Keep all eligible pairs and the original clean-control means in selected
# countries. Reuse r3's fixed bootstrap signs, ordered by country factor level.
fit <- function(ids) {
  keep <- F$o$country %in% population[ids]
  y <- F$Y[keep, , drop = FALSE]
  r <- rp_wcr(y, matrix(1, nrow(y), 1), 1, F$o$country[keep], F$w[keep],
              V[, seq_along(ids), drop = FALSE])
  stopifnot(r$G == length(ids), r$n == sum(sizes[ids]), is.finite(r$p_wcr), is.finite(r$W))
  c(n_pairs = r$n, n_records = length(unique(F$o$stack[keep])), W = r$W,
    p_joint = r$p_wcr, setNames(as.numeric(r$est), RP$tested))
}
full <- fit(seq_along(population))
observed <- fit(match(codes, population))
stopifnot(abs(full["W"] - primary$W) < 1e-10, full["p_joint"] == primary$p_wcr,
          all(observed["n_pairs"] == duan$n_pairs), all(observed["n_records"] == duan$n_records),
          all(observed["p_joint"] == duan$p_joint),
          max(abs(observed[RP$tested] - duan$est[match(RP$tested, duan$band)])) < 1e-10)
print(rbind(full, observed))

# Count the subsets of the first i countries meeting each remaining constraint.
# Backward sampling proportional to the two counts (include vs exclude)
# is uniform over feasible sets, with no selection on outcomes.
matched_sets <- function(n, k, target, draws) {
  ways <- array(0, c(length(n) + 1L, k + 1L, target + 1L))
  ways[1, 1, 1] <- 1
  for (i in seq_along(n)) {
    ways[i + 1L, , ] <- ways[i, , ]
    if (n[i] > target) next
    j <- seq_len(target - n[i] + 1L)
    ways[i + 1L, 2:(k + 1L), j + n[i]] <-
      ways[i + 1L, 2:(k + 1L), j + n[i]] + ways[i, seq_len(k), j]
  }
  total <- ways[length(n) + 1L, k + 1L, target + 1L]
  stopifnot(total > 0)
  message("Fraction of 22-country sets matching the pair count: ", total / choose(length(n), k))
  left <- rep(k, draws)
  need <- rep(target, draws)
  selected <- matrix(FALSE, length(n), draws)
  for (i in rev(seq_along(n))) {
    denom <- ways[cbind(i + 1L, left + 1L, need + 1L)]
    without <- ways[cbind(i, left + 1L, need + 1L)]
    stopifnot(all(denom > 0), all(without <= denom))
    take <- runif(draws) >= without / denom
    selected[i, ] <- take
    need <- need - n[i] * take
    left <- left - take
  }
  stopifnot(all(left == 0L), all(need == 0L))
  apply(selected, 2L, which)
}

draws <- 10000L
k <- length(codes)
target <- as.integer(observed["n_pairs"])
set.seed(20261216L)
uniform <- replicate(draws, sort(sample.int(length(population), k, replace = FALSE)))
set.seed(20261217L)
matched <- matched_sets(sizes, k, target, draws)
sets <- cbind(uniform, matched)
stopifnot(all(apply(sets, 2L, anyDuplicated) == 0L), all(colSums(matrix(sizes[matched], k)) == target))
# Parallel workers use only precomputed subsets and signs. Change DD_WORKERS
# to 1 to use the serial path. A failed draw stops the run.
workers <- as.integer(Sys.getenv("DD_WORKERS", "4"))
batches <- split(seq_len(ncol(sets)), ceiling(seq_len(ncol(sets)) / 1000))
results <- lapply(batches, function(idx) {
  block <- parallel::mclapply(idx, function(i) fit(sets[, i]), mc.cores = workers, mc.set.seed = FALSE)
  stopifnot(all(vapply(block, is.numeric, logical(1))))
  message(format(Sys.time()), "  ", max(idx), " / ", ncol(sets))
  do.call(rbind, block)
})
d <- as.data.table(do.call(rbind, results))
d[, design := rep(c("22 countries", "22 countries and 420 pairs"), each = draws)]
d[, draw := rep(seq_len(draws), 2)]
d[, countries := apply(sets, 2L, function(ids) paste(population[ids], collapse = " "))]
stopifnot(nrow(d) == 2L * draws, all(is.finite(d$p_joint)), all(between(d$p_joint, 0, 1)))
summary_table <- d[, .(draws = .N, pairs_p25 = quantile(n_pairs, .25),
  pairs_median = median(n_pairs), pairs_p75 = quantile(n_pairs, .75),
  pairs_at_most_duan = mean(n_pairs <= target), median_p = median(p_joint),
  n_p_ge_05 = sum(p_joint >= .05), share_p_ge_05 = mean(p_joint >= .05),
  n_p_ge_duan = sum(p_joint >= observed["p_joint"]),
  share_p_ge_duan = mean(p_joint >= observed["p_joint"]),
  home_up_and_10_100_down = mean(b0 > 0 & b10_100 < 0)), by = design]
print(summary_table)
stopifnot(dir.create(out, recursive = TRUE))
fwrite(summary_table, file.path(out, "summary.csv"))
fwrite(d, file.path(out, "draws.csv"))
fwrite(data.table(bootstrap_draws = B, bootstrap_seed = SEED, outer_seeds = "20261216 20261217",
                  full_p = full["p_joint"], duan_p = observed["p_joint"],
                  elapsed_seconds = as.numeric(difftime(Sys.time(), started, units = "secs"))),
       file.path(out, "receipt.csv"))
