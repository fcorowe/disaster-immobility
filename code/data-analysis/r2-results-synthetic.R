# Synthetic panel with planted effects for the results pipeline. Sourced by
# r3-results-pipeline.R. No Meta data are read: countries, polygons, daily band shares,
# reporting and events are simulated, and known effects are added to the treated polygons, so
# the pipeline's recovery of them can be checked.
#
# Shares: polygon base shares (Dirichlet), a country-wide AR(1) shock per band shared by every
# polygon of the country (removed by the same-date control mean), a polygon AR(1) component and
# day-level noise (Meta privacy noise); < 10 km absorbs the rest so the four sum to one.
# Reporting: most polygons report on 99.5% of days, a third on 90%; country-wide gap days 0.5%;
# treated polygons lose a further 15% of days 0-6 (event-related missingness, for the bounds).
# Stacks: about one per four polygons, k = 1 (80%) or 2-3 treated polygons, no polygon treated
# twice within 120 days; clean controls are polygons with no treatment window (padded by 56 days
# before and 70 after) overlapping the stack's days -28 to +42, and baseline reporting >= 0.9.
# Planted effects (share points, by window and band; they sum to zero over the four bands):
#   all events, days 0-6: 0 km +0.10 pp, < 10 km -0.06, 10-100 km -0.06, 100+ km +0.02
#   all events, days 7-20: half of that; days 21-42 and the pre-period: none
#   recurrence (40% of stacks), days 0-6 only: 0 km +0.08, < 10 km -0.05, 100+ km -0.03
#   moderator m_dep (standard normal), days 0-6: 0 km +0.04 per SD, < 10 km -0.04 per SD

rp_synth_effects <- function(scale = 1) {
  list(base = rbind(pre = c(0, 0, 0, 0), w1 = c(10, -6, -6, 2), w2 = c(5, -3, -3, 1), w3 = c(0, 0, 0, 0)) * 1e-4 * scale,
       rec = c(8, -5, 0, -3) * 1e-4 * scale, mod = c(4, -4, 0, 0) * 1e-4 * scale)
}

rp_synth_world <- function(seed = 54100L, G = 30, effects = rp_synth_effects(), dates = seq(as.Date("2023-01-01"), as.Date("2025-12-31"), by = 1), last_event=as.Date("2025-11-10")) {
  set.seed(seed)
  cc <- sprintf("S%02d", seq_len(G)); N <- setNames(sample(60:200, G, replace = TRUE), cc)
  hz <- c("Flood", "Storm", "Landslide", "Wildfire", "Extreme temperature")
  recs <- list(); tr <- list(); ctl <- list()
  for (c0 in cc) {
    ids <- sprintf("%s.%d_1", c0, seq_len(N[[c0]])); nS <- round(N[[c0]] / 4)
    e0 <- sort(sample(seq(as.Date("2023-02-15"), last_event, by = 1), nS))
    busy <- list()                                          # polygon -> treated e0s
    for (s in seq_len(nS)) {
      k <- if (runif(1) < 0.8) 1L else sample(2:3, 1)
      free <- ids[!vapply(ids, function(g) { x <- busy[[g]]; !is.null(x) && any(abs(x - as.numeric(e0[s])) < 120) }, logical(1))]
      if (length(free) < k + 5) next
      g <- sample(free, k); for (x in g) busy[[x]] <- c(busy[[x]], as.numeric(e0[s]))
      sid <- sprintf("SYN-%s-%03d", c0, s)
      recs[[sid]] <- data.frame(event_ID = sid, country = c0, e0 = e0[s], hazard = sample(hz, 1, prob = c(.5, .2, .15, .1, .05)),
                                recurrence = as.integer(runif(1) < 0.4), episode_id = NA_character_, population = round(exp(rnorm(1, 12, 1))),
                                ratio_tercile = sample(1:3, 1), homonym_unresolved = FALSE, start_date_accuracy = sample(c("Day", ""), 1, prob = c(.1, .9)))
      tr[[sid]] <- data.frame(event_ID = sid, gadm_id = g, m_dep = rnorm(k), conc_province_same_hazard_7d = runif(k) < 0.1,
                              pop_polygon = round(exp(rnorm(k, 12, 1))))
    }
    # clean controls: no padded treatment window overlapping the stack window
    for (sid in names(recs)[startsWith(names(recs), paste0("SYN-", c0))]) {
      e <- as.numeric(recs[[sid]]$e0)
      bad <- names(busy)[vapply(busy, function(x) any(e - 28 <= x + 42 + 70 & e + 42 >= x - 28 - 56), logical(1))]
      ctl[[sid]] <- setdiff(ids, bad)
    }
  }
  recs <- do.call(rbind, recs); tr <- do.call(rbind, tr); rownames(recs) <- rownames(tr) <- NULL
  # episodes: same-country stacks within 10 days of the episode's first stack
  recs <- recs[order(recs$country, recs$e0), ]; ep <- character(nrow(recs)); cur <- ""; first <- as.Date(NA)
  for (i in seq_len(nrow(recs))) { if (i == 1 || recs$country[i] != recs$country[i - 1] || recs$e0[i] - first > 10) { cur <- paste0("EP-", recs$event_ID[i]); first <- recs$e0[i] }; ep[i] <- cur }
  recs$episode_id <- ep; recs$storm <- recs$hazard %in% "Storm"
  recs$in_tier1r <- TRUE; recs$conc_province <- FALSE
  # planted effect per occurrence, window and band
  tr$recurrence <- recs$recurrence[match(tr$event_ID, recs$event_ID)]
  truth <- rbindlist(lapply(rownames(effects$base), function(w) {
    eff <- matrix(effects$base[w, ], nrow(tr), 4, byrow = TRUE)
    if (w == "w1") eff <- eff + outer(tr$recurrence, effects$rec) + outer(tr$m_dep, effects$mod)
    data.table(stack = tr$event_ID, gadm_id = tr$gadm_id, window = w, b0 = eff[, 1], b0_10 = eff[, 2], b10_100 = eff[, 3], b100p = eff[, 4])
  }))
  world <- list(seed = seed, cc = cc, N = N, dates = dates, recs = recs, tr = tr, effects = effects, truth = truth)
  setup <- list(recs = recs, tr = tr, ctl = ctl[recs$event_ID], controls = "clean_main")
  attr(setup, "outcomes") <- "synthetic"
  # baseline reporting >= 0.9 for treated and controls, from the simulated reporting
  P <- lapply(setNames(cc, cc), function(c0) rp_synth_country(world, c0))
  okb <- function(c0, g, e) { Pc <- P[[c0]]; i <- match(g, Pc$ids); j <- match(e + (-28:-1), Pc$dates); rowMeans(!is.na(Pc$M$b0[i, j, drop = FALSE])) >= 0.9 }
  world$all_controls <- setup$ctl
  keep_tr <- unlist(lapply(seq_len(nrow(recs)), function(i) okb(recs$country[i], tr$gadm_id[tr$event_ID == recs$event_ID[i]], recs$e0[i])))
  setup$tr <- tr[order(match(tr$event_ID, recs$event_ID)), ][keep_tr, ]
  for (i in seq_len(nrow(recs))) { s <- recs$event_ID[i]; g <- setup$ctl[[s]]; setup$ctl[[s]] <- g[okb(recs$country[i], g, recs$e0[i])] }
  setup$recs <- recs[recs$event_ID %in% setup$tr$event_ID & lengths(setup$ctl[recs$event_ID]) > 0, ]
  setup$tr <- setup$tr[setup$tr$event_ID %in% setup$recs$event_ID, ]; setup$ctl <- setup$ctl[setup$recs$event_ID]
  world$P <- P; world$setup <- setup
  world
}

# One country's simulated matrices, with the planted effects and the event-related missingness
rp_synth_country <- function(world, c0, effects = TRUE) {
  set.seed(world$seed + match(c0, world$cc) * 101L)
  n <- world$N[[c0]]; T <- length(world$dates); ids <- sprintf("%s.%d_1", c0, seq_len(n))
  a <- matrix(rgamma(n * 4, shape = 200 * c(.42, .33, .20, .05)[rep(1:4, each = n)]), n, 4); base <- a / rowSums(a)
  ar <- function(m, sd, rho) { x <- matrix(0, m, T); e <- matrix(rnorm(m * T, 0, sd * sqrt(1 - rho^2)), m, T); x[, 1] <- rnorm(m, 0, sd)
    for (t in 2:T) x[, t] <- rho * x[, t - 1] + e[, t]; x }
  sds <- c(b0 = .006, b10_100 = .004, b100p = .002)
  M <- list()
  for (b in names(sds)) M[[b]] <- matrix(base[, match(b, RP$bands)], n, T) + matrix(ar(1, sds[[b]], .9), n, T, byrow = TRUE) +
    ar(n, sds[[b]], .7) + matrix(rnorm(n * T, 0, sds[[b]] / 2), n, T)
  M$b0_10 <- 1 - M$b0 - M$b10_100 - M$b100p
  rep_p <- ifelse(runif(n) < 1 / 3, 0.90, 0.995)
  miss <- matrix(runif(n * T), n, T) > rep_p; miss[, runif(T) < 0.005] <- TRUE
  if (effects) {
    tr <- world$tr[startsWith(world$tr$event_ID, paste0("SYN-", c0)), ]; e0 <- world$recs$e0[match(tr$event_ID, world$recs$event_ID)]
    tru <- world$truth[stack %in% tr$event_ID]
    for (i in seq_len(nrow(tr))) {
      r <- match(tr$gadm_id[i], ids)
      for (w in c("w1", "w2")) {
        rel <- if (w == "w1") 0:6 else 7:20; j <- match(e0[i] + rel, world$dates); j <- j[!is.na(j)]
        eff <- tru[stack == tr$event_ID[i] & gadm_id == tr$gadm_id[i] & window == w]
        for (b in RP$bands) M[[b]][r, j] <- M[[b]][r, j] + eff[[b]]
        if (w == "w1") miss[r, j] <- miss[r, j] | runif(length(j)) < 0.15
      }
    }
  }
  for (b in RP$bands) M[[b]][miss] <- NA
  list(ids = ids, dates = world$dates, M = M[RP$bands])
}
rp_synth_loader <- function(world) function(cc) world$P[[cc]]
