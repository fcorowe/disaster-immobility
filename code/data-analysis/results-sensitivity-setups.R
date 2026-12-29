# Turn stored treatment and control membership into the same setup used by Equation (1).
rp_scratch_setup <- function(path) {
  x <- readRDS(path)
  tr <- rbindlist(lapply(x, "[[", "treated"))
  ctl <- lapply(x,"[[","controls")
  recs <- tr[, .(e0=min(e0)), by=.(event_ID,country,hazard)]
  recs[, storm := hazard %in% dd_cfg$forecast_hazards]
  recs[, tier := "1"]
  recs[, homonym_unresolved := FALSE]
  recs[, episode_id := NA_character_]
  # These passes supply only the joint country-WCR robustness comparisons.
  tr <- as.data.frame(tr[, .(event_ID,gadm_id,baseline_reported_share)])
  recs <- as.data.frame(recs[order(event_ID)])
  z <- list(recs=recs,tr=dd_sort_keyed(tr,c("event_ID","gadm_id")),ctl=ctl[recs$event_ID])
  attr(z,"outcomes") <- "real"
  z
}

# Restrict the SQL selection to the polygon/date windows actually requested by the
# relabelled placebo setups. Movement columns from unrelated rows never enter R.
rp_placebo_loader <- function(variants) {
  stopifnot(all(vapply(variants,function(v) identical(attr(v$setup,"outcomes"),"placebo"),logical(1))))
  # The validation output of a9 identifies the exact placebo-hosting stacks, so that
  # a later sensitivity cannot silently use a different stack from the same country.
  records <- rbindlist(lapply(variants, function(v) as.data.table(v$setup$recs)[, .(tier, country, event_ID)]))
  countries <- unique(records$country)
  missing_panel <- countries[!dir.exists(file.path(dd_run_base(), "stage2-full/panel", paste0("country=", countries)))]
  if (length(missing_panel)) {
    receipt <- readRDS(file.path(dd_run_base(), "stage2-full/sample-check-tier2/placebo-tier2-validation.rds"))
    approved <- rbindlist(lapply(c("2a", "2b"), function(t) {
      hosts <- as.data.table(receipt[[if (t == "2a") "ra" else "rb"]]$hosting)
      hosts[hosts == TRUE, .(tier = t, country, event_ID)]
    }))
    requested <- unique(records[country %in% missing_panel])
    if (nrow(fsetdiff(requested, approved))) stop("Requested Stage 0 stack did not host a placebo in the validation.")
  }
  function(cc) {
    con <- dd_duckdb(); on.exit(DBI::dbDisconnect(con,shutdown=TRUE))
    keys <- rbindlist(lapply(variants,function(v) {
      z <- v$setup; recs <- z$recs[z$recs$country==cc,,drop=FALSE]
      if (!nrow(recs)) return(NULL)
      units <- rbindlist(list(as.data.table(z$tr)[event_ID %in% recs$event_ID,.(event_ID,gadm_id)],
        rbindlist(lapply(z$ctl[recs$event_ID],function(g) data.table(gadm_id=g)),idcol="event_ID")))
      units[as.data.table(recs),on="event_ID", day := i.e0]
      rbindlist(lapply(c(0L,v$extra),function(b)
        units[,.(gadm_id,lo=day+min(RP$rel)+(v$offset %||% 0L)+b,hi=day+max(RP$rel)+(v$offset %||% 0L)+b)]))
    }))
    setorder(keys,gadm_id,lo,hi)
    keys[, grp := cumsum(as.integer(lo)>shift(cummax(as.integer(hi)),fill=0L)+1L),by=gadm_id]
    intervals <- keys[,.(lo=min(lo),hi=max(hi)),by=.(gadm_id,grp)]
    DBI::dbWriteTable(con,"intervals",intervals)
    folder <- file.path(dd_run_base(),"stage2-full/panel",paste0("country=",cc))
    panel <- dir.exists(folder)
    if (!panel) {
      for (v in variants) if (any(v$setup$recs$country==cc) &&
          !all(v$setup$recs$tier[v$setup$recs$country==cc] %in% c("2a","2b")))
        stop("Stage 0 fallback is restricted to Tier 2.")
    }
    if (!panel) folder <- dd_path("intermediate-data","event-meta-join","stage0","mdm-wide-full",paste0("country=",cc))
    sql <- sprintf("SELECT p.gadm_id,p.ds,p.b0,p.b0_10,p.b10_100,p.b100p FROM read_parquet('%s') p
                    JOIN intervals i ON p.gadm_id=i.gadm_id AND p.ds BETWEEN i.lo AND i.hi %s",
                   dd_sql_path(file.path(folder,"*.parquet")),if(panel) "WHERE p.has_meta" else "")
    rp_matrices(DBI::dbGetQuery(con,sql))
  }
}

# Synthetic-only membership fixture. The index of each simulated polygon gives a
# one-dimensional location; active event polygons define the two distance buffers.
rp_synthetic_variants <- function(w, tier) {
  full <- w$setup
  ids <- seq_len(nrow(full$recs))
  full$recs$long_span_dates <- ids %% 13L == 0L
  full$recs$recurrence_uncertain <- ids %% 19L == 0L
  world_ids <- function(cc) w$P[[cc]]$ids
  subset_setup <- function(z) {
    keep <- z$recs$event_ID %in% z$tr$event_ID & lengths(z$ctl[z$recs$event_ID]) > 0L
    z$recs <- z$recs[keep,,drop=FALSE]
    z$tr <- z$tr[z$tr$event_ID %in% z$recs$event_ID,,drop=FALSE]
    z$ctl <- z$ctl[z$recs$event_ID]; z
  }
  broad <- full
  # Every thirteenth synthetic polygon hosts an extended-duration exposure.
  broad$ctl <- lapply(full$ctl,function(g) g[as.integer(sub(".*\\.([0-9]+)_1","\\1",g)) %% 13L != 0L])
  variants <- list(main=full,wide=subset_setup(broad))
  if (tier=="t2a") variants$no_intersection <- variants$wide
  if (tier!="t1") return(variants)
  variants$unpadded <- variants$threshold75 <- variants$thr100 <- variants$buffer50 <- full
  for (n in c("threshold75","thr100","buffer50","unpadded")) {
    z <- full
    z$recs <- w$recs
    z$tr <- w$tr; z$ctl <- w$all_controls
    thr <- switch(n,threshold75=.75,thr100=1,.9)
    keep_tr <- logical(nrow(z$tr))
    for (i in seq_len(nrow(z$recs))) {
      r <- z$recs[i,]; id <- r$event_ID; cc <- r$country; pp <- w$P[[cc]]
      rows <- which(z$tr$event_ID==id); units <- pp$ids
      baseline <- match(r$e0+(-28:-1),pp$dates)
      ok <- rowMeans(!is.na(pp$M$b0[,baseline,drop=FALSE]))>=thr
      keep_tr[rows] <- ok[match(z$tr$gadm_id[rows],units)]
      pool <- w$all_controls[[id]]
      if(n %in% c("buffer50","unpadded")) {
        # Synthetic polygon spacing is 60 km; another event at the same
        # location is always inside 50 km. Unpadded events use the stack dates.
        e <- w$recs[w$recs$country==cc,]
        pad <- if (n=="buffer50") 98L else 42L
        active <- w$tr$gadm_id[w$tr$event_ID %in% e$event_ID[abs(as.integer(e$e0-r$e0))<=pad]]
        pool <- setdiff(units,c(active,z$tr$gadm_id[rows]))
      }
      z$ctl[[id]] <- intersect(pool,units[ok])
    }
    z$tr <- z$tr[keep_tr,,drop=FALSE]
    variants[[n]] <- subset_setup(z)
  }
  variants
}
