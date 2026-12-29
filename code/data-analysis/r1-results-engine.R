# Estimation functions behind the results in the paper, computed from one pass over the stacks.
# Sourced by r3-results-pipeline.R and by the r6 to r11 scripts. A "stack" is one event with its
# affected ("treated") areas and its control areas; an "occurrence" is one affected area in one stack.
#
# 1. Stack pass (rp_pass). For each stack and each treated polygon (an occurrence), days -28 to
#    +42 are read for the treated polygon (Yt) and for the same-date mean of the stack's clean
#    controls reported on that date (Cm; corrective weights are constant within a stack, so the
#    corrective-weighted mean is the plain mean). All four bands are kept. The pass reads one
#    country's panel at a time and handles every sample variant (control rule, day offset,
#    year-earlier block) in the same read.
# 2. Equation (1) (rp_window): d_iw = mean over eligible dates in w of (Yt - Cm) - the same over
#    eligible reference dates (-28 to -8). Half rule by default; "any" and "three_quarter" are
#    the missing-day sensitivities. Windows: pre (-7 to -1; storms -7 to -4), w1 (0-6), w2
#    (7-20), w3 (21-42, exploratory).
# 3. Inference (rp_wcr): weighted least squares of occurrence-level d on a design X, the tested
#    coefficient j jointly over m bands; the analytic country-clustered Wald (chi2(m), F(m,G-1))
#    and the null-imposed country wild cluster restricted bootstrap (Rademacher, one sign per
#    cluster shared across bands; p = (1 + #{W* >= W}) / (B + 1)). Intervals: WCR bootstrap-t by test
#    inversion (rp_wcr_ci). Two-way episode x polygon clustering (rp_twoway).
# 4. Bounds (rp_lee, rp_worstcase), compositional log-ratios (rp_alr), daily fixest curves on
#    stack-collapsed controls (rp_daily).

suppressPackageStartupMessages({ library(DBI); library(duckdb); library(data.table) })

RP <- list(rel = -28:42)
RP$idx <- list(R = 1:21, pre = 22:28, pre_storm = 22:25, w1 = 29:35, w2 = 36:49, w3 = 50:71)
RP$bands <- c("b0", "b0_10", "b10_100", "b100p")
RP$tested <- c("b0", "b10_100", "b100p")                 # < 10 km omitted: the four sum to one
RP$band_label <- c(b0 = "0 km", b0_10 = "< 10 km", b10_100 = "10-100 km", b100p = "100+ km")
RP$wins <- c("pre", "w1", "w2", "w3")
RP$win_label <- c(pre = "days -7 to -1", w1 = "days 0-6", w2 = "days 7-20", w3 = "days 21-42")
RP$rules <- list(                                        # minimum eligible dates: R, pre, pre_storm, w1, w2, w3
  half          = c(R = 11, pre = 4, pre_storm = 2, w1 = 4, w2 = 7, w3 = 11),
  any           = c(R = 1,  pre = 1, pre_storm = 1, w1 = 1, w2 = 1, w3 = 1),
  three_quarter = c(R = 16, pre = 6, pre_storm = 3, w1 = 6, w2 = 11, w3 = 17))

# ---- Data sources -----------------------------------------------------------------------------
# A loader returns list(ids, dates, M = list of 4 polygon x date matrices) for one country.
rp_loader_meta <- function() {
  function(cc) {
    con <- dd_duckdb(); on.exit(dbDisconnect(con, shutdown = TRUE))
    pd <- file.path(dd_stage_dir("stage2-full", "panel"), paste0("country=", cc))
    q <- if (dir.exists(pd)) sprintf("SELECT gadm_id, ds, b0, b0_10, b10_100, b100p FROM read_parquet('%s') WHERE has_meta", dd_sql_path(file.path(pd, "*.parquet")))
         else sprintf("SELECT gadm_id, ds, b0, b0_10, b10_100, b100p FROM read_parquet('%s')",
                      dd_sql_path(file.path(dd_path("intermediate-data", "event-meta-join", "stage0", "mdm-wide-full"), paste0("country=", cc), "*.parquet")))
    rp_matrices(dbGetQuery(con, q))
  }
}
rp_matrices <- function(p) {
  ids <- sort(unique(p$gadm_id)); dates <- seq(min(p$ds), max(p$ds), by = 1)
  i <- match(p$gadm_id, ids); j <- as.integer(p$ds - dates[1]) + 1L
  M <- lapply(RP$bands, function(b) { m <- matrix(NA_real_, length(ids), length(dates)); m[cbind(i, j)] <- p[[b]]; m })
  names(M) <- RP$bands
  list(ids = ids, dates = dates, M = M)
}
rp_rows <- function(P, g, dates) {
  i <- match(g, P$ids); j <- match(dates, P$dates)
  lapply(P$M, function(m) { x <- matrix(NA_real_, length(g), length(dates)); ok <- !is.na(i)
    if (any(ok) && any(!is.na(j))) x[ok, !is.na(j)] <- m[i[ok], j[!is.na(j)], drop = FALSE]; x })
}

# ---- Placebo relabelling ----------------------------------------------------------------------
# k clean controls of each stack (k = its treated polygons) become placebo treated polygons; the
# real treated polygons are dropped before any outcome is read. Stacks with n <= k are dropped
# and counted. Per-polygon attributes of the real treated rows are carried over in order, so the
# robustness filters keep their size. Picks are seeded per stack, identical across variants that
# share a control pool.
rp_placebo <- function(setup, seed) {
  tr <- setup$tr; out_tr <- list(); ctl <- setup$ctl; drop <- character(0)
  for (s in setup$recs$event_ID) {
    trs <- tr[tr$event_ID == s, , drop = FALSE]; pool <- ctl[[s]]; k <- nrow(trs)
    if (length(pool) <= k) { drop <- c(drop, s); next }
    set.seed(seed + sum(utf8ToInt(s) * seq_along(utf8ToInt(s))) %% 1000003L)
    pick <- sample(pool, k)
    trs$gadm_id <- pick; out_tr[[s]] <- trs; ctl[[s]] <- setdiff(pool, pick)
  }
  setup$recs <- setup$recs[!setup$recs$event_ID %in% drop, ]
  setup$tr <- do.call(rbind, out_tr); rownames(setup$tr) <- NULL
  setup$ctl <- ctl[setup$recs$event_ID]
  setup$placebo_dropped <- drop
  attr(setup, "outcomes") <- "placebo"
  setup
}

# ---- Stack pass -------------------------------------------------------------------------------
# variants: named list of list(setup, offset = 0L, extra = NULL). extra = -365 adds a block of
# the same days one year earlier (Yx, Cx). Returns one result per variant: occ (occurrence
# table) and arrays Yt, Cm (occ x 71 x 4), nC (controls reported), nCtl (controls in the stack).
rp_pass <- function(variants, loader, countries = NULL) {
  for (v in variants) if (identical(attr(v$setup, "outcomes"), "real")) dd_check_real_run()
  allc <- sort(unique(unlist(lapply(variants, function(v) v$setup$recs$country))))
  if (!is.null(countries)) allc <- intersect(allc, countries)
  acc <- setNames(lapply(variants, function(v) list()), names(variants))
  for (cc in allc) {
    P <- loader(cc)
    for (vn in names(variants)) {
      v <- variants[[vn]]; st <- v$setup$recs[v$setup$recs$country == cc, , drop = FALSE]
      if (!nrow(st)) next
      off <- if (is.null(v$offset)) 0L else v$offset
      for (s in seq_len(nrow(st))) {
        ev <- st$event_ID[s]; trs <- v$setup$tr[v$setup$tr$event_ID == ev, , drop = FALSE]
        if (!nrow(trs)) next
        blocks <- c(0L, v$extra)
        res <- lapply(blocks, function(b) {
          dts <- st$e0[s] + RP$rel + off + b
          Yc <- rp_rows(P, v$setup$ctl[[ev]], dts); Yt <- rp_rows(P, trs$gadm_id, dts)
          nC <- colSums(!is.na(Yc[[1]]))
          Cm <- sapply(Yc, function(y) { m <- colSums(y, na.rm = TRUE) / nC; m[nC == 0] <- NA; m })
          list(Yt = simplify2array(Yt), Cm = Cm, nC = nC)
        })
        k <- nrow(trs)
        one <- list(meta = cbind(trs, data.frame(n_ctl = length(v$setup$ctl[[ev]]))), Yt = res[[1]]$Yt,
                    Cm = array(rep(res[[1]]$Cm, each = k), c(k, length(RP$rel), 4)), nC = matrix(res[[1]]$nC, k, length(RP$rel), byrow = TRUE))
        if (length(blocks) > 1) { one$Yx <- res[[2]]$Yt; one$Cx <- array(rep(res[[2]]$Cm, each = k), c(k, length(RP$rel), 4)) }
        acc[[vn]][[length(acc[[vn]]) + 1]] <- one
      }
    }
    rm(P); gc(verbose = FALSE)
  }
  lapply(setNames(names(variants), names(variants)), function(vn) rp_bind(acc[[vn]], variants[[vn]]$setup))
}
rp_bind <- function(L, setup) {
  if (!length(L)) return(NULL)
  ab <- function(nm) { x <- lapply(L, `[[`, nm); if (is.null(x[[1]])) return(NULL)
    n <- sum(sapply(x, function(a) dim(a)[1])); out <- array(NA_real_, c(n, length(RP$rel), 4)); i <- 0L
    for (a in x) { k <- dim(a)[1]; out[i + seq_len(k), , ] <- a; i <- i + k }; dimnames(out) <- list(NULL, RP$rel, RP$bands); out }
  meta <- rbindlist(lapply(L, `[[`, "meta"), fill = TRUE)
  rec <- as.data.table(setup$recs); setnames(rec, "event_ID", "stack")
  meta <- cbind(meta, rec[match(meta$event_ID, rec$stack), setdiff(names(rec), intersect(names(rec), names(meta))), with = FALSE])
  meta[, stack := NULL]; setnames(meta, "event_ID", "stack"); meta[, occ := .I]   # the recs' own stack column duplicated event_ID
  list(occ = meta, Yt = ab("Yt"), Cm = ab("Cm"), nC = do.call(rbind, lapply(L, `[[`, "nC")), Yx = ab("Yx"), Cx = ab("Cx"),
       outcomes = attr(setup, "outcomes"))
}
rp_pass_par <- function(variants, loader, cores = 2) {
  allc <- unique(unlist(lapply(variants, function(v) v$setup$recs$country)))
  n <- table(unlist(lapply(variants, function(v) v$setup$recs$country)))[allc]
  allc <- names(sort(n, decreasing = TRUE))
  grp <- split(allc, rep_len(c(seq_len(cores), rev(seq_len(cores))), length(allc)))
  o <- parallel::mclapply(grp, function(cs) rp_pass(variants, loader, cs), mc.cores = cores, mc.preschedule = FALSE)
  for (x in o) if (inherits(x, "try-error")) stop(x)
  lapply(setNames(names(variants), names(variants)), function(vn) rp_merge(lapply(o, `[[`, vn)))
}
rp_merge <- function(parts) {
  parts <- Filter(Negate(is.null), parts); if (length(parts) == 1) return(parts[[1]])
  cat3 <- function(nm) { x <- lapply(parts, `[[`, nm); if (is.null(x[[1]])) return(NULL)
    out <- array(NA_real_, c(sum(sapply(x, function(a) dim(a)[1])), length(RP$rel), 4)); i <- 0L
    for (a in x) { k <- dim(a)[1]; out[i + seq_len(k), , ] <- a; i <- i + k }; dimnames(out) <- dimnames(x[[1]]); out }
  occ <- rbindlist(lapply(parts, `[[`, "occ"), fill = TRUE); occ[, occ := .I]
  list(occ = occ, Yt = cat3("Yt"), Cm = cat3("Cm"), nC = do.call(rbind, lapply(parts, `[[`, "nC")), Yx = cat3("Yx"), Cx = cat3("Cx"),
       outcomes = parts[[1]]$outcomes)
}
rp_subset <- function(A, keep) {
  keep <- which(keep); sub3 <- function(a) if (is.null(a)) NULL else a[keep, , , drop = FALSE]
  o <- A$occ[keep]; o[, occ := .I]
  list(occ = o, Yt = sub3(A$Yt), Cm = sub3(A$Cm), nC = A$nC[keep, , drop = FALSE], Yx = sub3(A$Yx), Cx = sub3(A$Cx), outcomes = A$outcomes)
}

# ---- Equation (1) --------------------------------------------------------------------------------
# contrast: "dd" (main), "pre_only" (treated polygon's own change, no controls), "ctrl_only"
# (treated minus controls in the window, no baseline), "year" (window minus the same window one
# year earlier, both control-differenced; needs Yx). Returns, per window, d (occ x 4) and valid.
rmeanR <- function(Z, cols) { x <- Z[, cols, , drop = FALSE]; o <- apply(!is.na(x), c(1, 3), sum)
  s <- apply(x, c(1, 3), sum, na.rm = TRUE); ifelse(o > 0, s / pmax(o, 1), NA_real_) }
rp_window <- function(A, rule = "half", contrast = "dd") {
  th <- RP$rules[[rule]]; storm <- A$occ$storm %in% TRUE
  Z <- switch(contrast, dd = A$Yt - A$Cm, ctrl_only = A$Yt - A$Cm, year = A$Yt - A$Cm,
              pre_only = { z <- A$Yt; z[is.na(A$Cm)] <- NA; z })
  E <- !is.na(Z[, , 1]); nR <- rowSums(E[, RP$idx$R, drop = FALSE])
  if (contrast == "year") { Zx <- A$Yx - A$Cx; Ex <- !is.na(Zx[, , 1]) }
  out <- list()
  for (w in RP$wins) {
    cols <- RP$idx[[w]]; colsS <- if (w == "pre") RP$idx$pre_storm else cols
    dW <- rmeanR(Z, cols); dS <- if (w == "pre") rmeanR(Z, colsS) else dW
    nW <- rowSums(E[, cols, drop = FALSE]); nS <- if (w == "pre") rowSums(E[, colsS, drop = FALSE]) else nW
    mW <- th[[w]]; mS <- if (w == "pre") th[["pre_storm"]] else mW
    win <- dW; win[storm, ] <- dS[storm, ]; nwin <- ifelse(storm, nS, nW); okw <- nwin >= ifelse(storm, mS, mW)
    if (contrast == "ctrl_only") { d <- win; ok <- okw }
    else if (contrast == "year") {
      ref <- rmeanR(Zx, cols); if (w == "pre") ref[storm, ] <- rmeanR(Zx, colsS)[storm, ]
      nx <- if (w == "pre") ifelse(storm, rowSums(Ex[, colsS, drop = FALSE]), rowSums(Ex[, cols, drop = FALSE])) else rowSums(Ex[, cols, drop = FALSE])
      d <- win - ref; ok <- okw & nx >= ifelse(storm, mS, mW)
    } else { d <- win - rmeanR(Z, RP$idx$R); ok <- okw & nR >= th[["R"]] }
    d[!ok, ] <- NA; colnames(d) <- RP$bands
    out[[w]] <- list(d = d, valid = ok, n_dates = nwin, nR = nR, full_missing = nwin == 0)
  }
  out
}

# ---- Inference ----------------------------------------------------------------------------------
qf_m <- function(num, M) {                       # num: B x m; M: list of B-vectors, M[[i,j]] packed
  m <- ncol(num)
  if (m == 1) return(num[, 1]^2 / M[[1]])
  if (m == 2) { det <- M[[1]] * M[[3]] - M[[2]]^2; return((num[, 1]^2 * M[[3]] - 2 * num[, 1] * num[, 2] * M[[2]] + num[, 2]^2 * M[[1]]) / det) }
  if (m == 3) {
    a <- M[[1]]; bb <- M[[2]]; c <- M[[3]]; d <- M[[4]]; e <- M[[5]]; f <- M[[6]]
    A11 <- d * f - e^2; A12 <- c * e - bb * f; A13 <- bb * e - c * d; A22 <- a * f - c^2; A23 <- bb * c - a * e; A33 <- a * d - bb^2
    return((num[, 1]^2 * A11 + num[, 2]^2 * A22 + num[, 3]^2 * A33 + 2 * (num[, 1] * num[, 2] * A12 + num[, 1] * num[, 3] * A13 + num[, 2] * num[, 3] * A23)) /
             (a * A11 + bb * A12 + c * A13))
  }
  stop("m > 3 not needed")
}
pack_idx <- function(m) { o <- list(); for (i in 1:m) for (j in i:m) o[[length(o) + 1]] <- c(i, j); o }
# Bootstrap weights, one per cluster and replication (B x G): Rademacher (+-1), used for every
# reported result, or Webb's six-point weights (+-sqrt(1/2), +-1, +-sqrt(3/2), each 1/6; mean 0,
# variance 1; MacKinnon and Webb). The WCR algebra below holds for any weights with mean 0 and
# variance 1.
RP$webb <- c(-sqrt(3 / 2), -1, -sqrt(1 / 2), sqrt(1 / 2), 1, sqrt(3 / 2))
rp_signs <- function(seed, B, G, type = c("rademacher", "webb")) {
  type <- match.arg(type); set.seed(seed)
  matrix(sample(if (type == "webb") RP$webb else c(-1, 1), B * G, replace = TRUE), B)
}
# Few clusters: with G <= RP$enum_max all 2^G Rademacher sign
# vectors are enumerated and the p-value is exact, #{W* >= W} / 2^G (the identity vector gives
# W* = W); above that, B random draws as rp_signs().
RP$enum_max <- 12L
rp_signs_enum <- function(G) {
  V <- as.matrix(expand.grid(rep(list(c(-1, 1)), G), KEEP.OUT.ATTRS = FALSE)); dimnames(V) <- NULL
  attr(V, "enumerated") <- TRUE; V
}
rp_signs_small <- function(seed, B, G) if (G <= RP$enum_max) rp_signs_enum(G) else rp_signs(seed, B, G)

# Y: n x m outcomes; X: n x K design; j: tested column; cl: cluster ids; w: weights; V: B x G
# Rademacher signs (columns in the order of levels(factor(cl))); theta: null values (length m).
rp_wcr <- function(Y, X, j, cl, w = rep(1, nrow(Y)), V = NULL, theta = rep(0, ncol(Y)), wcr = TRUE) {
  Y <- as.matrix(Y); X <- as.matrix(X); m <- ncol(Y); cl <- factor(cl); G <- nlevels(cl)
  if (any(theta != 0)) Y <- Y - outer(X[, j], theta)
  Xw <- X * w; Xi <- solve(crossprod(Xw, X)); a <- Xi[j, ]
  beta <- Xi %*% crossprod(Xw, Y); e <- Y - X %*% beta
  q <- sapply(seq_len(m), function(b) rowsum(Xw * e[, b], cl) %*% a)      # G x m
  q <- matrix(q, G, m); Vc <- G / (G - 1) * crossprod(q)
  est <- beta[j, ]
  if (G < 2 || rcond(Vc) < 1e-12) return(list(est = est + theta, se = sqrt(diag(Vc)), W = NA_real_, p_chi2 = NA_real_, p_F = NA_real_, p_wcr = NA_real_,
                                              G = G, n = nrow(Y), sumw = sum(w), m = m, note = "singular cluster covariance"))
  W <- drop(t(est) %*% solve(Vc, est))
  out <- list(est = est + theta, se = sqrt(diag(Vc)), W = W, p_chi2 = pchisq(W, m, lower.tail = FALSE),
              p_F = pf(W / m, m, G - 1, lower.tail = FALSE), G = G, n = nrow(Y), sumw = sum(w), m = m)
  if (!wcr) return(out)
  Xr <- X[, -j, drop = FALSE]
  er <- if (ncol(Xr)) { Xrw <- Xr * w; Y - Xr %*% solve(crossprod(Xrw, Xr), crossprod(Xrw, Y)) } else Y
  Qa <- rowsum(Xw * drop(X %*% a), cl); R <- Qa %*% Xi                      # G x K
  num <- matrix(NA_real_, nrow(V), m); S <- vector("list", m)
  for (b in seq_len(m)) {
    Ab <- rowsum(Xw * er[, b], cl); u <- drop(Ab %*% a)                     # G x K, G
    num[, b] <- V %*% u
    S[[b]] <- sweep(V, 2, u, `*`) - (V %*% Ab) %*% t(R)                      # B x G: a'S*_c
  }
  Ms <- lapply(pack_idx(m), function(ij) G / (G - 1) * rowSums(S[[ij[1]]] * S[[ij[2]]]))
  Ws <- qf_m(num, Ms)
  out$p_wcr <- if (isTRUE(attr(V, "enumerated"))) sum(Ws >= W - 1e-12 * abs(W)) / nrow(V) else (1 + sum(Ws >= W - 1e-12 * abs(W))) / (nrow(V) + 1)
  out
}
rp_wcr_ci <- function(y, X, j, cl, w, V, level = 0.95) {
  f <- rp_wcr(cbind(y), X, j, cl, w, V, wcr = FALSE); b <- unname(f$est); se <- unname(f$se); a <- 1 - level
  if (!is.finite(se) || se == 0 || is.na(f$W)) return(c(lo = NA_real_, hi = NA_real_))
  p <- function(th) rp_wcr(cbind(y), X, j, cl, w, V, theta = th)$p_wcr
  edge <- function(dir) {
    lo <- b; hi <- b + dir * 3 * se; it <- 0
    while (p(hi) > a && it < 20) { lo <- hi; hi <- b + dir * 2 * abs(hi - b); it <- it + 1 }
    for (i in 1:30) { mid <- (lo + hi) / 2; if (p(mid) > a) lo <- mid else hi <- mid; if (abs(hi - lo) < 1e-3 * se) break }
    (lo + hi) / 2
  }
  c(lo = unname(edge(-1)), hi = unname(edge(1)))
}
# Two-way clustering (episode x polygon; Cameron-Gelbach-Miller), analytic chi2(m)
rp_twoway <- function(Y, X, j, cl1, cl2, w = rep(1, nrow(Y))) {
  Y <- as.matrix(Y); m <- ncol(Y); Xw <- X * w; Xi <- solve(crossprod(Xw, X)); a <- Xi[j, ]
  beta <- Xi %*% crossprod(Xw, Y); e <- Y - X %*% beta
  vc <- function(cl) { cl <- factor(cl); G <- nlevels(cl); q <- matrix(sapply(seq_len(m), function(b) rowsum(Xw * e[, b], cl) %*% a), G, m); G / (G - 1) * crossprod(q) }
  Vc <- vc(cl1) + vc(cl2) - vc(paste(cl1, cl2))
  ev <- eigen(Vc, symmetric = TRUE); Vc <- ev$vectors %*% diag(pmax(ev$values, 0), m) %*% t(ev$vectors)
  est <- beta[j, ]; W <- drop(t(est) %*% MASS::ginv(Vc) %*% est)
  list(est = est, se = sqrt(diag(Vc)), W = W, p = pchisq(W, m, lower.tail = FALSE))
}
# Within transformation for fixed effects (weighted), so the WCR machinery applies by FWL
rp_demean <- function(M, fe, w) { M <- as.matrix(M); f <- factor(fe)
  mu <- rowsum(M * w, f) / as.vector(rowsum(w, f)); M - mu[as.integer(f), , drop = FALSE] }

# ---- One test from an occurrence frame ------------------------------------------------------------
# D: rp_window output; window w; bands; design: "mean" or a formula-like list of covariate columns
rp_frame <- function(A, D, w, bands = RP$tested, weight = NULL, extra = NULL) {
  ok <- D[[w]]$valid; if (!is.null(extra)) ok <- ok & extra
  o <- A$occ[ok]; Y <- D[[w]]$d[ok, bands, drop = FALSE]
  wt <- if (is.null(weight)) rep(1, sum(ok)) else weight[ok]
  list(o = o, Y = Y, w = wt)
}
rp_test <- function(F, V, X = NULL, j = 1, ci = TRUE, twoway = TRUE, cluster = "country") {
  if (!nrow(F$Y) || length(unique(F$o[[cluster]])) < 3) return(NULL)
  X <- if (is.null(X)) matrix(1, nrow(F$Y), 1) else X
  Vg <- V[, seq_len(length(unique(F$o[[cluster]]))), drop = FALSE]
  r <- rp_wcr(F$Y, X, j, F$o[[cluster]], F$w, Vg)
  out <- data.table(n = r$n, G = r$G, W = r$W, p_wcr = r$p_wcr, p_chi2 = r$p_chi2, p_F = r$p_F)
  bands <- colnames(F$Y)
  per <- rbindlist(lapply(seq_along(bands), function(b) {
    rb <- rp_wcr(F$Y[, b, drop = FALSE], X, j, F$o[[cluster]], F$w, Vg)
    cib <- if (ci) rp_wcr_ci(F$Y[, b], X, j, F$o[[cluster]], F$w, Vg) else c(lo = NA, hi = NA)
    data.table(band = bands[b], est = rb$est, se = rb$se, lo = cib[["lo"]], hi = cib[["hi"]], p_band_wcr = rb$p_wcr)
  }))
  if (twoway) { tw <- rp_twoway(F$Y, X, j, F$o$episode_id, F$o$gadm_id, F$w); out[, p_twoway := tw$p] }
  list(joint = out, bands = per)
}

# ---- Holm and Benjamini-Hochberg ------------------------------------------------------------------
rp_holm <- function(p) p.adjust(p, "holm")
rp_bh <- function(p) p.adjust(p, "BH")

# ---- Lee bounds ----------------------------------------------------------------------------------
# Monotonicity: the event can only reduce treated reporting. Within each hazard stratum and
# window, the trimming share is p = 1 - r_T,w / (r_T,R * r_C,w / r_C,R), with r the shares of
# days reported (treated) or of controls reported (controls), and max(p, 0) is used. The
# reference-period values of each occurrence, Yt - Cm on eligible reference dates, are trimmed by
# that share from the top (upper bound of d) or the bottom (lower bound), with fractional
# trimming. Interval: country pairs bootstrap (percentile, lower bound's 2.5% and upper bound's
# 97.5%). A stratum where reporting rose (p < 0 with a bootstrap 95% interval below zero) is
# flagged as doubtful for monotonicity; the worst-case bounds are its sensitivity.
rp_lee_prep <- function(A, D) {
  Z <- A$Yt - A$Cm; rT <- !is.na(A$Yt[, , 1]) & !is.na(A$Cm[, , 1]); rC <- A$nC / pmax(A$occ$n_ctl, 1)
  sortedR <- lapply(RP$bands, function(b) { z <- Z[, RP$idx$R, b]; S <- t(apply(z, 1, function(x) { x <- sort(x); c(x, rep(NA, 21 - length(x))) }))
    list(m = rowSums(!is.na(S)), cs = cbind(0, t(apply(S, 1, function(x) cumsum(ifelse(is.na(x), 0, x)))))) })
  names(sortedR) <- RP$bands
  sh <- list(TR = rowMeans(rT[, RP$idx$R]), CR = rowMeans(rC[, RP$idx$R]))
  for (w in c("w1", "w2")) sh[[w]] <- cbind(Tw = rowMeans(rT[, RP$idx[[w]]]), Cw = rowMeans(rC[, RP$idx[[w]]]))
  list(sortedR = sortedR, sh = sh, hz = A$occ$hazard, win = lapply(setNames(c("w1", "w2"), c("w1", "w2")), function(w) rmeanR(Z, RP$idx[[w]])))
}
trim_mean <- function(S, p, top) {               # S: list(m = counts, cs = n x 22 cumulative sums of sorted values)
  m <- S$m; cs <- S$cs
  keep <- m * (1 - p); f <- floor(keep); fr <- keep - f
  pick <- function(k) cs[cbind(seq_len(nrow(cs)), pmax(pmin(k, m), 0) + 1)]
  if (top) { tot <- pick(f) + fr * (pick(f + 1) - pick(f)) }
  else { tot <- (pick(m) - pick(m - f)) + fr * (pick(m - f) - pick(m - f - 1)) }
  ifelse(keep > 0, tot / keep, NA_real_)
}
rp_lee_point <- function(D, L, w, idx) {
  sm <- rowsum(cbind(L$sh$TR[idx], L$sh[[w]][idx, "Tw"], L$sh$CR[idx], L$sh[[w]][idx, "Cw"]), L$hz[idx])
  pz <- setNames(1 - sm[, 2] / (sm[, 1] * sm[, 4] / sm[, 3]), rownames(sm))
  p <- pmax(pz[L$hz], 0)                                          # all occurrences; strata absent from the draw: NA
  ok <- D[[w]]$valid & !is.na(p)
  res <- sapply(RP$bands, function(b) {
    up <- L$win[[w]][, b] - trim_mean(L$sortedR[[b]], ifelse(is.na(p), 0, p), top = TRUE)   # high reference values removed
    lo <- L$win[[w]][, b] - trim_mean(L$sortedR[[b]], ifelse(is.na(p), 0, p), top = FALSE)
    i <- idx[ok[idx]]; c(lower = mean(lo[i]), upper = mean(up[i]))
  })
  list(bounds = res, p = pz, n = sum(ok[idx]))
}
rp_lee <- function(A, D, w, B = 999, seed = 54001L) {
  L <- rp_lee_prep(A, D); all <- seq_len(nrow(A$occ)); pt <- rp_lee_point(D, L, w, all)
  cs <- split(all, A$occ$country); set.seed(seed)
  bs <- lapply(seq_len(B), function(i) { s <- sample(names(cs), length(cs), replace = TRUE); rp_lee_point(D, L, w, unlist(cs[s], use.names = FALSE)) })
  lowB <- sapply(bs, function(x) x$bounds["lower", ]); upB <- sapply(bs, function(x) x$bounds["upper", ])
  pB <- sapply(names(pt$p), function(h) quantile(sapply(bs, function(x) x$p[h]), 0.975, na.rm = TRUE))
  doubtful <- names(pt$p)[pt$p < 0 & pB < 0]
  data.table(window = w, band = RP$bands, lower = pt$bounds["lower", ], upper = pt$bounds["upper", ],
             ci_lo = apply(lowB, 1, quantile, 0.025, na.rm = TRUE), ci_hi = apply(upB, 1, quantile, 0.975, na.rm = TRUE), n = pt$n,
             trim_share = paste(sprintf("%s %.4f", names(pt$p), pt$p), collapse = "; "),
             monotonicity_doubtful = if (length(doubtful)) paste(doubtful, collapse = "; ") else "none")
}
# Worst-case bounds: occurrence-windows that fail the half rule are imputed at the smallest and
# the largest observed d in that band and window (empirical support).
rp_worstcase <- function(D, w, keep = rep(TRUE, nrow(D[[w]]$d))) {
  d <- D[[w]]$d[keep, , drop = FALSE]; v <- D[[w]]$valid[keep]
  rbindlist(lapply(RP$bands, function(b) { x <- d[v, b]; mn <- min(x); mx <- max(x)
    data.table(window = w, band = b, n_valid = sum(v), n_missing = sum(!v),
               lower = mean(c(x, rep(mn, sum(!v)))), upper = mean(c(x, rep(mx, sum(!v))))) }))
}

# ---- Compositional log-ratios of polygon means ----------------------------------------------------
# Window means of the treated polygon and of the same-date control mean on eligible dates;
# additive log-ratios against 0 km; window means <= 0 floored at `factor` x half the smallest
# positive window mean in that band. d = (alr_T,w - alr_C,w) - (alr_T,R - alr_C,R).
rp_alr <- function(A, D, factor = 1) {
  E <- !is.na(A$Yt[, , 1]) & !is.na(A$Cm[, , 1])
  wm <- function(Y, cols) sapply(RP$bands, function(b) { y <- Y[, cols, b, drop = FALSE][, , 1]; y[!E[, cols, drop = FALSE]] <- NA
    m <- rowMeans(matrix(y, nrow(Y)), na.rm = TRUE); m[is.nan(m)] <- NA; m })
  out <- list(); nfl <- 0
  win <- list(R = RP$idx$R, w1 = RP$idx$w1, w2 = RP$idx$w2)
  T_ <- lapply(win, function(cc) wm(A$Yt, cc)); C_ <- lapply(win, function(cc) wm(A$Cm, cc))
  allpos <- sapply(RP$bands, function(b) { x <- unlist(lapply(c(T_, C_), function(m) m[, b])); min(x[is.finite(x) & x > 0]) })
  fl <- function(m) { for (b in RP$bands) { f <- factor * allpos[[b]] / 2; bad <- is.finite(m[, b]) & m[, b] <= 0; nfl <<- nfl + sum(bad); m[bad, b] <- f }; m }
  T_ <- lapply(T_, fl); C_ <- lapply(C_, fl)
  alr <- function(m) log(m[, c("b0_10", "b10_100", "b100p"), drop = FALSE] / m[, "b0"])
  for (w in c("w1", "w2")) {
    d <- (alr(T_[[w]]) - alr(C_[[w]])) - (alr(T_$R) - alr(C_$R)); d[!D[[w]]$valid, ] <- NA
    colnames(d) <- c("alr_0_10", "alr_10_100", "alr_100p"); out[[w]] <- list(d = d, valid = D[[w]]$valid & rowSums(!is.finite(d)) == 0)
  }
  out$n_floored <- nfl; out
}

# Stack-pooled log-ratios (the version reported in the paper). A 7-day polygon mean is noisier than
# its 21-day reference mean, and the log of a noisier mean is lower on average. The treated polygons
# of a stack that pass the half rule for the window are therefore pooled: the stack's treated mean
# over all their eligible polygon-dates, and the control mean (Cm) over the same polygon-dates, for
# the reference period and the window.
#   blocks = FALSE: d_s = (alr_T,w - alr_C,w) - (alr_T,R - alr_C,R);
#   blocks = TRUE:  the reference is split into blocks as long as the window
#     (days -28 to -22, -21 to -15, -14 to -8 for days 0-6; -28 to -15 and -21 to -8 for days
#     7-20) and the blocks' (alr_T - alr_C) are averaged, so window and reference carry the same
#     averaging noise.
# One row per stack, weighted by its number of pooled polygons. Pooled means <= 0 are floored at
# `factor` x half the smallest positive pooled mean in that band.
rp_alr_pooled <- function(A, D, factor = 1, blocks = FALSE) {
  E <- !is.na(A$Yt[, , 1]) & !is.na(A$Cm[, , 1]); out <- list(); nfl <- 0
  sums <- function(Y, cols) sapply(RP$bands, function(b) { y <- Y[, cols, b, drop = FALSE][, , 1]; y[!E[, cols, drop = FALSE]] <- 0; rowSums(matrix(y, nrow(Y))) })
  cnt <- function(cols) rowSums(E[, cols, drop = FALSE])
  refs <- function(w) if (!blocks) list(RP$idx$R) else if (w == "w1") list(1:7, 8:14, 15:21) else list(1:14, 8:21)
  agg <- list()
  for (w in c("w1", "w2")) {
    v <- D[[w]]$valid; st <- A$occ$stack[v]
    pm <- function(Y, cols) { n <- rowsum(cnt(cols)[v], st); rowsum(sums(Y, cols)[v, , drop = FALSE], st) / as.vector(n) }
    agg[[w]] <- list(T = c(list(pm(A$Yt, RP$idx[[w]])), lapply(refs(w), function(b) pm(A$Yt, RP$idx$R[b]))),
                     C = c(list(pm(A$Cm, RP$idx[[w]])), lapply(refs(w), function(b) pm(A$Cm, RP$idx$R[b]))))
    agg[[w]]$stack <- rownames(agg[[w]]$T[[1]]); agg[[w]]$n <- as.vector(table(st)[agg[[w]]$stack])
  }
  pos <- sapply(RP$bands, function(b) { x <- unlist(lapply(agg, function(a) c(sapply(a$T, function(m) m[, b]), sapply(a$C, function(m) m[, b])))); min(x[is.finite(x) & x > 0]) })
  fl <- function(m) { for (b in RP$bands) { bad <- is.finite(m[, b]) & m[, b] <= 0; nfl <<- nfl + sum(bad); m[bad, b] <- factor * pos[[b]] / 2 }; m }
  alr <- function(m) log(m[, c("b0_10", "b10_100", "b100p"), drop = FALSE] / m[, "b0"])
  for (w in c("w1", "w2")) {
    a <- agg[[w]]; a$T <- lapply(a$T, fl); a$C <- lapply(a$C, fl)
    dif <- lapply(seq_along(a$T), function(i) alr(a$T[[i]]) - alr(a$C[[i]]))
    d <- dif[[1]] - Reduce(`+`, dif[-1]) / (length(dif) - 1); colnames(d) <- c("alr_0_10", "alr_10_100", "alr_100p")
    o <- A$occ[match(a$stack, A$occ$stack)]; ok <- rowSums(!is.finite(d)) == 0
    out[[w]] <- list(o = o[ok], Y = d[ok, , drop = FALSE], w = a$n[ok])
  }
  out$n_floored <- nfl; out
}
# Tier 2a countries linked by a shared storm: connected components of countries
# whose cohort stacks share an IBTrACS storm (episode id "2a-<ISO3>-<storm>"); one cluster each.
rp_storm_groups <- function(occ) {
  st <- unique(data.frame(country = occ$country, storm = sub("^2a-[A-Z]{3}-", "", occ$episode_id)))
  grp <- setNames(seq_along(unique(st$country)), unique(st$country))
  repeat { ch <- FALSE
    for (s in unique(st$storm)) { cs <- st$country[st$storm == s]; m <- min(grp[cs]); if (any(grp[cs] != m)) { grp[grp %in% grp[cs]] <- m; ch <- TRUE } }
    if (!ch) break }
  paste0("G", grp[occ$country])
}

# ---- Reporting outcome ("polygon reported on this day") -------------------------------------------
rp_reporting <- function(A) {
  r <- (!is.na(A$Yt[, , 1])) * 1 - A$nC / pmax(A$occ$n_ctl, 1)
  lapply(setNames(c("w1", "w2"), c("w1", "w2")), function(w) { d <- rowMeans(r[, RP$idx[[w]], drop = FALSE]) - rowMeans(r[, RP$idx$R, drop = FALSE])
    list(d = cbind(reported = d), valid = A$occ$n_ctl > 0) })
}

# ---- Daily curves (fixest) -------------------------------------------------------------------------
# Regression of each band on event-time x treated with unit x stack and date x stack effects,
# clustered by country. Controls enter as one stack-collapsed unit per stack (the same-date mean
# Cm, weight = k, the stack's treated count, so the stack's controls weigh as much as its treated
# polygons): with up to 2,847 controls per stack the polygon-level regression does not fit in
# memory. r2 compares the two on the synthetic panel. Reference: days -28 to -8 pooled.
# Tiers with more than 20,000 occurrences (Tier 2b, about 67,000 polygons in 1,946 stacks) do not
# fit polygon by polygon either; there the treated polygons of a stack also enter as one unit, the
# same-date mean of those reported, with weight k (collapse_treated; recorded in the output).
rp_daily <- function(A, band, collapse_treated = nrow(A$occ) > 20000) {
  o <- A$occ; nT <- nrow(o); rel <- RP$rel
  st <- o[, .(k = .N, first = occ[1]), by = stack]
  tr <- if (!collapse_treated) data.table(stack = rep(o$stack, each = length(rel)), unit = rep(paste0("T", o$occ), each = length(rel)), country = rep(o$country, each = length(rel)),
                   rel = rep(rel, nT), y = as.vector(t(A$Yt[, , band])), treated = 1, w = 1)
    else { ym <- rowsum(A$Yt[, , band], o$stack, na.rm = TRUE) / rowsum((!is.na(A$Yt[, , band])) * 1, o$stack); ym[!is.finite(ym)] <- NA
      ym <- ym[st$stack, , drop = FALSE]
      data.table(stack = rep(st$stack, each = length(rel)), unit = rep(paste0("T", st$stack), each = length(rel)), country = rep(o$country[st$first], each = length(rel)),
                 rel = rep(rel, nrow(st)), y = as.vector(t(ym)), treated = 1, w = rep(st$k, each = length(rel))) }
  ct <- data.table(stack = rep(st$stack, each = length(rel)), unit = rep(paste0("C", st$stack), each = length(rel)), country = rep(o$country[st$first], each = length(rel)),
                   rel = rep(rel, nrow(st)), y = as.vector(t(A$Cm[st$first, , band])), treated = 0, w = rep(st$k, each = length(rel)))
  dt <- rbind(tr, ct)[!is.na(y)]
  dt[, et := ifelse(rel <= -8, -99L, rel)]
  f <- fixest::feols(y ~ i(et, treated, ref = -99) | unit + rel^stack, dt, weights = ~w, cluster = ~country, notes = FALSE, warn = FALSE)
  ct <- fixest::coeftable(f); r <- as.integer(sub(".*::(-?[0-9]+):treated", "\\1", rownames(ct)))
  daily <- data.table(band = band, rel = r, est = ct[, 1], se = ct[, 2], p = ct[, 4])
  dt[, win := fifelse(et == -99L, "ref", fifelse(rel <= -1, "pre", fifelse(rel <= 6, "w1", fifelse(rel <= 20, "w2", "w3"))))]
  g <- fixest::feols(y ~ i(win, treated, ref = "ref") | unit + rel^stack, dt, weights = ~w, cluster = ~country, notes = FALSE, warn = FALSE)
  cg <- fixest::coeftable(g)
  unit <- if (collapse_treated) "stack-collapsed treated and controls" else "treated polygons, stack-collapsed controls"
  list(daily = daily[, daily_units := unit], windows = data.table(band = band, window = sub(".*::(.*):treated", "\\1", rownames(cg)), est = cg[, 1], se = cg[, 2], daily_units = unit))
}
