# Build the Tier 1 sensitivity samples (reporting threshold 0.75, 50 km buffer, December 2025) from the
# reporting mask and exposure metadata only.
# All input paths are relative to the live pipeline run. No movement-distance columns are selected.
suppressPackageStartupMessages({library(data.table); library(DBI); library(duckdb)})
source(here::here("code/R/paths.R"))
source(here::here("code/R/pipeline-config.R"))
source(here::here("code/R/results-scratch.R"))
# Under the C locale the same rows serialise to different .rds bytes, so a UTF-8 locale is required.
if (!isTRUE(l10n_info()[["UTF-8"]])) stop("Run under a UTF-8 locale, e.g. LANG=en_US.UTF-8.", call. = FALSE)
ctx <- dd_results_context()
if (dir.exists(ctx$scratch)) { print(dd_verify_results_inputs(ctx$scratch)); quit(save = "no") }
build <- tempfile("results-inputs-", dirname(ctx$scratch))
stopifnot(dir.create(build))
read <- function(f, ...) fread(file.path(ctx$run, f), na.strings = c("", "NA"), ...)
s2 <- function(f, ...) read(file.path("stage2-full", f), ...)
con <- dd_duckdb()
qry <- function(sql) as.data.table(dbGetQuery(con, sql))
br <- read("stage1-full/bridge.csv")[bridge_status == "assigned"]
ev <- read("stage1-full/events.csv")
ms <- s2("main-sample.csv")
pts <- read("stage1-full/places.csv")
bx <- s2("buffer-exposure.csv")[dist_km <= 50]
cx <- s2("tier1r/exposure-register.csv")[rule %in% c("both","padded")]
cx[, country := sub("\\..*", "", gadm_id)]
tr0 <- s2("tier1r/treated.csv")
rr <- s2("tier1r/records.csv")
po <- read("validation/stage2-full/tier1r-homonym-to-tier2b.csv")
wide <- s2("sample-check-tier2/contamination-whole-month.csv")[source == "place" & wm_wide == TRUE]
wm <- unique(wide$src_id)
bridge_days <- br[in_main == TRUE, .(place_id, day = e0)]
pts[, day := date]; pts[bridge_days, on = "place_id", day := i.day]
point50 <- merge(bx, pts[, .(fid = place_id, src_id = s2b_event_ID, day)], by = "fid")
# Each extended interval starts on the shifted location day, as in s2-05.
extra <- unique(cx[source == "place (uncertain span)", .(src_id, gadm_id, c0, c1)])
places <- read("stage1-full/places.csv", select = c("place_id","s2b_event_ID","date"))
places[, day := date]; places[br, on = "place_id", day := i.e0]
near <- merge(bx, places[, .(fid = place_id, src_id = s2b_event_ID, c0 = day - 56L)], by = "fid")
extra <- merge(extra, unique(near[, .(src_id,gadm_id,c0)]), by = c("src_id","gadm_id","c0"))
re <- tr0[!is.na(reassigned_from)]
# SQLite random reads across a network share are slow. Work from a verified byte copy.
gpkg <- "stage1-full/meta-polygons-gadm36.gpkg"
local_geo <- tempfile(tmpdir=build, fileext=".gpkg")
stopifnot(file.copy(file.path(ctx$run,gpkg),local_geo),
          dd_sha256(local_geo) == read("MANIFEST.csv")[file==gpkg,sha256])
layer <- sf::st_layers(local_geo)$name[1]
sql <- sprintf("SELECT * FROM \"%s\" WHERE country IN (%s)", layer,
               paste(DBI::dbQuoteString(con, unique(re$country)),collapse=","))
geo <- sf::st_read(local_geo,query=sql,quiet=TRUE)
unlink(local_geo)
re50 <- rbindlist(lapply(seq_len(nrow(re)), function(i) {
  r <- re[i]; cc <- geo[geo$country == r$country & geo$in_meta %in% TRUE, ]
  ids <- sf::st_is_within_distance(cc[cc$gadm_id == r$gadm_id, ], cc, dist = 50000)[[1]]
  cx[src_id == r$event_ID & source == "place (reassigned)" & gadm_id %in% cc$gadm_id[ids], .(src_id,gadm_id,c0,c1,source)]
}))
mask50 <- rbindlist(list(cx[!source %in% c("place (uncertain span)", "place (reassigned)"), .(src_id,gadm_id,c0,c1,source)],
  extra[, source := "place (uncertain span)"], re50, point50[, .(src_id,gadm_id,c0=day-56L,c1=day+70L,source="point")]))
mask50[, country := sub("\\..*", "", gadm_id)]
dec <- br[in_robust_dec2025 == TRUE & in_main == FALSE & format(date,"%Y-%m") == "2025-12"]
audit <- unique(dec[, .(event_ID=s2b_event_ID,country=ISO3)])
audit[, status := "assessable"]
# The one December candidate in Gabon cannot be assessed: the run has no panel for that country.
audit[country == "GAB", status := "not assessable: no panel for this country in the run"]
stopifnot(nrow(audit)==107L, audit[status=="assessable",.N]==106L,
          !dir.exists(file.path(ctx$run,"stage2-full/panel/country=GAB")))
fwrite(audit, file.path(build, "december-candidates.csv"))
t <- ms[, .(event_ID,gadm_id,country,hazard,e0)]
t <- rbind(t, dec[s2b_event_ID %in% audit[status=="assessable",event_ID],
                  .(e0=min(e0)), by=.(event_ID=s2b_event_ID,gadm_id,country=ISO3,hazard)], use.names=TRUE)
t[, december := event_ID %in% audit$event_ID]
# Save the original window for base control exclusions, before the s2-05 revisions.
span <- t[, .(first=min(e0),last=max(e0)),by=.(event_ID,country,hazard)]
t <- t[!event_ID %in% c(po$event_ID,wm)]
t[re, on=.(event_ID,gadm_id=reassigned_from), gadm_id := i.gadm_id]
gaps <- as.IDate(readLines(file.path(ctx$run,"validation/stage2-full/meta-gap-days.txt")))
out <- list()
variants <- c("threshold75","buffer50","december")
for (variant in variants) out[[variant]] <- list()
# Expand intervals as dates on each polygon only when checking a stack window.
blocked <- function(reg, s, e, id) unique(reg[(c0 <= e & c1 >= s) |
    (src_id == id & source %in% c("place (reassigned)","province (homonym)","province (homonym, uncertain span)")), gadm_id])
for (cc in sort(unique(t$country))) {
  message("Building sample membership for ",cc)
  folder <- file.path(ctx$run,"stage2-full/panel",paste0("country=",cc))
  stopifnot(dir.exists(folder))
  p <- qry(sprintf("SELECT gadm_id, ds, has_meta, control_day, control_day_own_polygon FROM read_parquet('%s/*.parquet') ORDER BY ds,gadm_id",dd_sql_path(folder)))
  ids <- unique(p$gadm_id)   # preserve DuckDB matrix row order across locales
  days <- sort(unique(as.IDate(p$ds)))
  stopifnot(nrow(p) == length(ids)*length(days), all(diff(days)==1))
  prefix <- function(v) { a <- matrix(as.integer(v),nrow=length(ids)); for(j in seq.int(2,ncol(a))) a[,j] <- a[,j]+a[,j-1L]; cbind(0L,a) }
  reported <- prefix(p$has_meta); dirty <- prefix(!p$control_day); own <- prefix(!p$control_day_own_polygon)
  totals <- function(a,s,e) {
    left <- max(0L,min(length(days),as.integer(s-days[1])))
    right <- max(0L,min(length(days),as.integer(e-days[1])+1L))
    a[,right+1L]-a[,left+1L]
  }
  c100 <- cx[country==cc]; c50 <- mask50[country==cc]
  for (id in t[country==cc,unique(event_ID)]) {
    tr <- t[event_ID==id]; v <- span[event_ID==id]; s <- v$first-28L; e <- v$last+42L
    if (tr$december[1]) stopifnot(all(c(s,v$last+20L,e) %in% days))
    be <- v$first-if (v$hazard=="Storm") 4L else 1L
    rate <- function(a,b) round(totals(reported,a,b)/(as.integer(b-a)+1L-sum(gaps>=a & gaps<=b)),4)
    rates <- rate(max(s,days[1]),min(be,days[length(days)]))
    tr[, baseline_reported_share := vapply(seq_len(.N),function(i)
      rate(e0[i]-28L,e0[i]-if(hazard[i]=="Storm") 4L else 1L)[match(gadm_id[i],ids)],numeric(1))]
    for (variant in variants) {
      if (tr$december[1] && variant!="december") next
      thr <- if(variant=="threshold75") .75 else .9
      tt <- tr[baseline_reported_share>=thr]; if (!nrow(tt)) next
      # Base s2-01 rule uses the whole original span. Additional s2-05 exposures use retained treated dates.
      base <- if(variant=="buffer50") own else dirty
      reg <- if(variant=="buffer50") c50 else c100
      clean <- ids[which(totals(base,s,e)==0 & rates>=thr)]
      clean <- setdiff(clean,c(t[event_ID==id,gadm_id],ms[event_ID==id,gadm_id],
                               blocked(reg,min(tt$e0)-28L,max(tt$e0)+42L,id)))
      if (length(clean)) out[[variant]][[id]] <- list(treated=tt, controls=clean)
    }
  }
}
# Never publish a scratch build that changes the pre-December main sample or its controls.
main_keys <- rr[in_tier1r == TRUE,event_ID]
stopifnot(setequal(setdiff(names(out$december),audit$event_ID),main_keys))
control_file <- file.path(ctx$run,"stage2-full/tier1r/controls.parquet")
run_controls <- qry(sprintf("SELECT event_ID,gadm_id FROM read_parquet('%s') WHERE clean_main",dd_sql_path(control_file)))
by_record <- split(run_controls$gadm_id,run_controls$event_ID)
stopifnot(all(vapply(main_keys,function(id) setequal(by_record[[id]],out$december[[id]]$controls),logical(1))))
for (variant in variants) saveRDS(out[[variant]],file.path(build,paste0(variant,".rds")))
dbDisconnect(con,shutdown=TRUE)
manifest <- data.frame(file=dd_results_files,sha256=dd_sha256(file.path(build,dd_results_files)))
write.csv(manifest,file.path(build,"manifest.csv"),row.names=FALSE)
print(dd_verify_results_inputs(build))
stopifnot(file.rename(build,ctx$scratch))
