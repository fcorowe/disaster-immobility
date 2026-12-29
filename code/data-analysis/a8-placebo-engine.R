# Placebo engine for the validation of the tests of the first week, weeks 2-3 and the week before,
# with Equation (1). Sourced by a8-placebo-final-validation.R. Placebo data only: in every draw, k
# clean controls of a stack (k = its treated polygons) are relabelled as treated; the real
# treated polygons enter only through their reporting masks (the 'tr' variant) and through the
# eligibility tables, never through their outcome values.
#
# Equation (1): for placebo polygon i and window w,
#   d_iw = mean over eligible dates t in w of (y_it - Cbar_t) - the same over eligible reference
#          dates,
# where Cbar_t is the mean of the stack's other clean controls reported on date t, and a date is
# eligible if it has both a placebo observation and a same-date control mean. Half rule: >= 11 of
# 21 reference dates; >= 4 of 7 in days 0-6; >= 7 of 14 in days 7-20; and, for the pre-trend
# window, >= 4 of 7 in days -7 to -1 (storms: >= 2 of 4 in days -7 to -4). Fully missing windows
# are excluded and counted. Each eligible occurrence weighs one.
# Days: reference -28 to -8; pre-trend -7 to -1 (storms -7 to -4, before forecasts and evacuation);
# window 1 = 0-6; window 2 = 7-20.
# Output per draw x country: g = sum of d over valid placebo occurrences (3 windows x 3 tested
# bands) and h = number of valid occurrences (3 windows); a country contains every stack and
# control, so country-clustered and country-WCR inference follow from these sums.

suppressPackageStartupMessages({ library(DBI); library(duckdb) })

PLACEBO <- list(rel = c(-28:-8, -7:-1, 0:20))
PLACEBO$R <- 1:21; PLACEBO$PRE <- 22:28; PLACEBO$PRE_storm <- 22:25; PLACEBO$W1 <- 29:35; PLACEBO$W2 <- 36:49
PLACEBO$bands <- c("b0", "b10_100", "b100p")
PLACEBO$wins <- c("pre", "w1", "w2")
PLACEBO$half <- c(R = 11, pre = 4, pre_storm = 2, w1 = 4, w2 = 7)
PLACEBO$cols <- c(as.vector(outer(PLACEBO$wins, PLACEBO$bands, paste, sep = ".")), paste0("h.", PLACEBO$wins))

# Sample: the Tier 1 sample of s2-05 (no unresolved homonyms remain).
# controls = "clean_main" (padded rule, main) or "clean_unpadded" (sensitivity).
placebo_setup <- function(controls = "clean_main", include_unresolved = FALSE) {
  s2 <- function(...) dd_stage_dir("stage2-full", ...)
  recs <- read.csv(s2("tier1r", "records.csv")); recs$e0 <- as.Date(recs$e0)
  keep <- if (controls == "clean_main") recs$in_tier1r else recs$in_tier1r_unpadded
  if (!include_unresolved) keep <- keep & !recs$homonym_unresolved
  recs <- recs[keep, ]
  tr <- read.csv(s2("tier1r", "treated.csv")); tr$e0 <- as.Date(tr$e0)
  tr <- tr[tr$event_ID %in% recs$event_ID, ]
  # controls and treated rows in a fixed order: draws pick by position
  tr <- dd_sort_keyed(tr, c("event_ID", "gadm_id"))
  ctl <- dd_read_controls(s2("tier1r", "controls.parquet"))
  ctl <- ctl[ctl[[controls]] & ctl$event_ID %in% recs$event_ID, c("event_ID", "gadm_id")]
  con <- dd_duckdb(); on.exit(dbDisconnect(con, shutdown = TRUE))
  gaps <- dbGetQuery(con, sprintf("SELECT ds FROM read_parquet('%s') GROUP BY ds HAVING count_if(has_meta) = 0",
                                  dd_sql_path(file.path(s2("panel"), "*", "*.parquet"))))$ds
  recs$k <- as.integer(table(factor(tr$event_ID, levels = recs$event_ID)))
  recs$n <- as.integer(table(factor(ctl$event_ID, levels = recs$event_ID)))
  recs$storm <- recs$hazard %in% dd_cfg$forecast_hazards
  list(recs = recs[order(recs$country, recs$episode_id, recs$event_ID), ], tr = tr,
       ctl = split(ctl$gadm_id, ctl$event_ID), gaps = as.Date(gaps), controls = controls)
}

placebo_load_country <- function(cc) {
  con <- dd_duckdb(); on.exit(dbDisconnect(con, shutdown = TRUE))
  pd <- file.path(dd_stage_dir("stage2-full", "panel"), paste0("country=", cc))
  p <- if (dir.exists(pd)) {                       # Stage 2 panel (Tier 1 countries)
    dbGetQuery(con, sprintf("SELECT gadm_id, ds, b0, b10_100, b100p FROM read_parquet('%s') WHERE has_meta", dd_sql_path(file.path(pd, "*.parquet"))))
  } else {                                         # other countries (Tier 2): the Stage 0 extract, reported days only
    dbGetQuery(con, sprintf("SELECT gadm_id, ds, b0, b10_100, b100p FROM read_parquet('%s')",
                            dd_sql_path(file.path(dd_path("intermediate-data", "event-meta-join", "stage0", "mdm-wide-full"), paste0("country=", cc), "*.parquet"))))
  }
  ids <- sort(unique(p$gadm_id)); dates <- seq(min(p$ds), max(p$ds), by = 1)
  i <- match(p$gadm_id, ids); j <- as.integer(p$ds - dates[1]) + 1L
  M <- lapply(PLACEBO$bands, function(b) { m <- matrix(NA_real_, length(ids), length(dates)); m[cbind(i, j)] <- p[[b]]; m })
  names(M) <- PLACEBO$bands
  list(ids = ids, dates = dates, M = M)
}

placebo_rows <- function(P, g, e0) {
  i <- match(g, P$ids); j <- match(e0 + PLACEBO$rel, P$dates)
  lapply(P$M, function(m) { x <- matrix(NA_real_, length(g), length(PLACEBO$rel)); ok <- !is.na(i)
    if (any(ok) && any(!is.na(j))) x[ok, !is.na(j)] <- m[i[ok], j[!is.na(j)], drop = FALSE]; x })
}

placebo_rmean <- function(Z, cols) { x <- Z[, cols, drop = FALSE]; o <- rowSums(!is.na(x)); ifelse(o > 0, rowSums(x, na.rm = TRUE) / pmax(o, 1), NA_real_) }

# Valid occurrence-windows under the half rule, from eligible-date indicators E (k x 49)
placebo_valid <- function(E, storm) {
  pc <- if (storm) PLACEBO$PRE_storm else PLACEBO$PRE; pm <- if (storm) PLACEBO$half[["pre_storm"]] else PLACEBO$half[["pre"]]
  nR <- rowSums(E[, PLACEBO$R, drop = FALSE])
  cbind(pre = nR >= PLACEBO$half[["R"]] & rowSums(E[, pc, drop = FALSE]) >= pm,
        w1 = nR >= PLACEBO$half[["R"]] & rowSums(E[, PLACEBO$W1, drop = FALSE]) >= PLACEBO$half[["w1"]],
        w2 = nR >= PLACEBO$half[["R"]] & rowSums(E[, PLACEBO$W2, drop = FALSE]) >= PLACEBO$half[["w2"]])
}

# One draw on one stack. Y: list of 3 band matrices (pool rows x 49); S, nt: pool column sums
# and counts; P: placebo rows; Mtr: k x 49 treated masks (TRUE = keep) or NULL; storm: logical.
placebo_draw <- function(Y, S, nt, P, Mtr, storm) {
  k <- length(P)
  own <- lapply(Y, function(y) y[P, , drop = FALSE])
  Oown <- !is.na(own[[1]])
  Om <- if (is.null(Mtr)) Oown else Oown & Mtr
  ntC <- nt - colSums(Oown)
  Z <- lapply(seq_along(PLACEBO$bands), function(b) {
    cb <- (S[, b] - colSums(own[[b]], na.rm = TRUE)) / ntC; cb[ntC <= 0] <- NA
    z <- own[[b]]; z[!Om] <- NA; z - matrix(cb, k, length(PLACEBO$rel), byrow = TRUE) })
  E <- !is.na(Z[[1]])
  v <- placebo_valid(E, storm)
  pc <- if (storm) PLACEBO$PRE_storm else PLACEBO$PRE
  g <- sapply(Z, function(z) { r <- placebo_rmean(z, PLACEBO$R)
    c(sum((placebo_rmean(z, pc) - r)[v[, "pre"]]), sum((placebo_rmean(z, PLACEBO$W1) - r)[v[, "w1"]]), sum((placebo_rmean(z, PLACEBO$W2) - r)[v[, "w2"]])) })
  c(as.vector(g), colSums(v), full_missing = c(sum(rowSums(E[, PLACEBO$W1, drop = FALSE]) == 0), sum(rowSums(E[, PLACEBO$W2, drop = FALSE]) == 0)))
}

# Paired-date eligibility of the real treated occurrences (reporting masks only; no outcome
# values): eligible dates = treated reported and at least one clean control reported.
placebo_eligibility <- function(trm, nt, storm) {
  E <- trm & matrix(nt > 0, nrow(trm), length(PLACEBO$rel), byrow = TRUE)
  v <- placebo_valid(E, storm)
  data.frame(nR = rowSums(E[, PLACEBO$R, drop = FALSE]), npre = rowSums(E[, if (storm) PLACEBO$PRE_storm else PLACEBO$PRE, drop = FALSE]),
             nw1 = rowSums(E[, PLACEBO$W1, drop = FALSE]), nw2 = rowSums(E[, PLACEBO$W2, drop = FALSE]), v)
}

# Draws for the stacks of the given countries. subsets: named list of event_ID vectors; country
# sums are accumulated separately for each subset (e.g. stacks common to two control rules).
placebo_run <- function(setup, D, seed, variants = c("own", "tr"), countries = NULL, subsets = list(all = NULL)) {
  rc <- setup$recs
  out <- list(); elig <- list(); host <- list()
  for (cc in if (is.null(countries)) unique(rc$country) else countries) {
    P <- placebo_load_country(cc); st <- rc[rc$country == cc, ]
    acc <- list()
    for (s in seq_len(nrow(st))) {
      ev <- st$event_ID[s]; e0 <- st$e0[s]; storm <- st$storm[s]
      Y <- placebo_rows(P, setup$ctl[[ev]], e0)
      S <- sapply(Y, colSums, na.rm = TRUE); nt <- colSums(!is.na(Y[[1]]))
      trs <- setup$tr[setup$tr$event_ID == ev, ]; k <- nrow(trs)
      Mtr <- do.call(rbind, lapply(seq_len(k), function(j) !is.na(placebo_rows(P, trs$gadm_id[j], trs$e0[j])[[1]])))
      el <- placebo_eligibility(Mtr, nt, storm)
      elig[[length(elig) + 1]] <- cbind(data.frame(event_ID = ev, gadm_id = trs$gadm_id, country = cc, recurrence = st$recurrence[s], storm = storm), el)
      n <- nrow(Y[[1]]); host[[length(host) + 1]] <- data.frame(event_ID = ev, country = cc, k = k, n = n, hosts = n > k)
      if (n <= k) next
      set.seed(seed + 7919L * match(ev, rc$event_ID))
      picks <- if (k == 1) matrix(sample.int(n, D, replace = TRUE), 1) else replicate(D, sample.int(n, k))
      for (vn in variants) {
        m <- t(vapply(seq_len(D), function(d) placebo_draw(Y, S, nt, picks[, d], if (vn == "tr") Mtr else NULL, storm), numeric(14)))
        for (sb in names(subsets)) if (is.null(subsets[[sb]]) || ev %in% subsets[[sb]]) {
          key <- paste(vn, sb, sep = "|"); acc[[key]] <- if (is.null(acc[[key]])) m else acc[[key]] + m }
      }
    }
    out[[cc]] <- acc
    dd_log(cc, ": ", nrow(st), " stacks"); rm(P); gc(verbose = FALSE)
  }
  list(sums = out, eligibility = do.call(rbind, elig), hosting = do.call(rbind, host))
}

placebo_run_par <- function(setup, D, seed, variants = c("own", "tr"), subsets = list(all = NULL), cores = 2) {
  cn <- sort(table(setup$recs$country), decreasing = TRUE)
  grp <- split(names(cn), rep_len(c(seq_len(cores), rev(seq_len(cores))), length(cn)))
  o <- parallel::mclapply(grp, function(cs) placebo_run(setup, D, seed, variants, cs, subsets), mc.cores = cores, mc.preschedule = FALSE)
  for (x in o) if (inherits(x, "try-error")) stop(x)
  list(sums = do.call(c, unname(lapply(o, `[[`, "sums"))), eligibility = do.call(rbind, lapply(o, `[[`, "eligibility")),
       hosting = do.call(rbind, lapply(o, `[[`, "hosting")))
}

# Country x component matrix of one draw
placebo_mat <- function(res, key, d) {
  names(res$sums) <- sub("^[0-9]+\\.", "", names(res$sums))      # country codes only
  cs <- Filter(function(cc) !is.null(res$sums[[cc]][[key]]), names(res$sums))
  x <- do.call(rbind, lapply(cs, function(cc) res$sums[[cc]][[key]][d, 1:12]))
  dimnames(x) <- list(cs, PLACEBO$cols); x
}

# ---- Inference ------------------------------------------------------------------------------
# Joint test for window w over the three bands. Analytic country Wald (chi2(3) and F(3, G - 1))
# and the null-imposed joint country WCR (Rademacher, one sign per country across the bands);
# p = (1 + #{W* >= W}) / (B + 1).
qf3 <- function(b, M) {
  a <- M[, 1]; bb <- M[, 2]; c <- M[, 3]; d <- M[, 4]; e <- M[, 5]; f <- M[, 6]
  A11 <- d * f - e^2; A12 <- c * e - bb * f; A13 <- bb * e - c * d; A22 <- a * f - c^2; A23 <- bb * c - a * e; A33 <- a * d - bb^2
  (b[, 1]^2 * A11 + b[, 2]^2 * A22 + b[, 3]^2 * A33 + 2 * (b[, 1] * b[, 2] * A12 + b[, 1] * b[, 3] * A13 + b[, 2] * b[, 3] * A23)) /
    (a * A11 + bb * A12 + c * A13)
}
placebo_test <- function(x, w, V, shift = c(0, 0, 0), drop = NULL) {
  if (!is.null(drop)) { keep <- !rownames(x) %in% drop; x <- x[keep, , drop = FALSE]; V <- V[, keep, drop = FALSE] }
  h <- x[, paste0("h.", w)]; g <- x[, paste(w, PLACEBO$bands, sep = ".")] + outer(h, shift)
  G <- nrow(g); H <- sum(h)
  b <- colSums(g) / H; s <- g - outer(h, b); M <- G / (G - 1) * crossprod(s) / H^2
  W <- drop(t(b) %*% solve(M, b))
  bs <- (V %*% g) / H; u <- V %*% (h * g); M0 <- crossprod(g); h2 <- sum(h^2)
  # sum over clusters of v^2 g_i g_j: M0 for +-1 signs; per replication for Webb weights
  unit <- all(abs(V) == 1); V2 <- if (unit) NULL else V^2
  m0 <- function(i, j) if (unit) M0[i, j] else drop(V2 %*% (g[, i] * g[, j]))
  ent <- function(i, j) m0(i, j) - bs[, i] * u[, j] - u[, i] * bs[, j] + bs[, i] * bs[, j] * h2
  Ws <- qf3(bs, G / (G - 1) / H^2 * cbind(ent(1, 1), ent(1, 2), ent(1, 3), ent(2, 2), ent(2, 3), ent(3, 3)))
  c(beta = b, W = W, p_wcr = if (isTRUE(attr(V, "enumerated"))) sum(Ws >= W - 1e-12 * abs(W)) / nrow(V) else (1 + sum(Ws >= W)) / (nrow(V) + 1), p_chi2 = pchisq(W, 3, lower.tail = FALSE),
    p_F = pf(W / 3, 3, G - 1, lower.tail = FALSE), G = G, n = H)
}
# Rademacher signs, or Webb's six-point weights (see r1's rp_signs).
# placebo_signs_small: all 2^G Rademacher sign vectors when G <= 12 (exact p-value), else random.
placebo_signs <- function(seed, B, G, type = c("rademacher", "webb")) {
  type <- match.arg(type); set.seed(seed)
  matrix(sample(if (type == "webb") c(-sqrt(3 / 2), -1, -sqrt(1 / 2), sqrt(1 / 2), 1, sqrt(3 / 2)) else c(-1, 1), B * G, replace = TRUE), B)
}
placebo_signs_small <- function(seed, B, G) {
  if (G > 12L) return(placebo_signs(seed, B, G))
  V <- as.matrix(expand.grid(rep(list(c(-1, 1)), G), KEEP.OUT.ATTRS = FALSE)); dimnames(V) <- NULL
  attr(V, "enumerated") <- TRUE; V
}

# WCR bootstrap-t interval for one band's window effect by test inversion: theta is in the 95%
# interval if the null-imposed WCR test of beta = theta has p > 0.05 (same p convention).
placebo_wcr_p1 <- function(g, h, V, theta) {
  G <- length(g); H <- sum(h); b <- sum(g) / H
  se <- function(gg, bb) sqrt(G / (G - 1) * sum((gg - h * bb)^2)) / H
  t0 <- (b - theta) / se(g, b)
  r <- g - theta * h
  bs <- theta + drop(V %*% r) / H
  gs <- sweep(V, 2, r, `*`) + matrix(theta * h, nrow(V), G, byrow = TRUE)
  ses <- sqrt(G / (G - 1) * rowSums((gs - outer(bs, h))^2)) / H
  (1 + sum(abs((bs - theta) / ses) >= abs(t0))) / (nrow(V) + 1)
}
placebo_wcr_ci <- function(g, h, V, level = 0.95, tol = 1e-7) {
  H <- sum(h); b <- sum(g) / H; G <- length(g)
  se <- sqrt(G / (G - 1) * sum((g - h * b)^2)) / H
  a <- 1 - level
  edge <- function(dir) {
    lo <- b; hi <- b + dir * 3 * se
    while (placebo_wcr_p1(g, h, V, hi) > a) { lo <- hi; hi <- b + dir * 2 * abs(hi - b) }
    while (abs(hi - lo) > tol * max(se, 1e-12) * 100) { m <- (lo + hi) / 2; if (placebo_wcr_p1(g, h, V, m) > a) lo <- m else hi <- m }
    (lo + hi) / 2
  }
  c(est = b, lo = edge(-1), hi = edge(1), se = se)
}
