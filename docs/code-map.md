# Code map

## Names used in the code

The code uses short labels that the paper does not use.

| Label in the code | Meaning |
|---|---|
| Tier 1, `t1`, `tier1r` | Named-location sample (the main sample) |
| Tier 2a, `t2a` | Cyclone-wind sample |
| Tier 2b, `t2b` | Province sample |
| polygon | Area: a GADM 3.6 unit for which Meta reports mobility |
| `place`, `places.csv` | Location named in an IDMC record |
| treated, control | Affected area, control area |
| occurrence | Area–record pair: one affected area in one event |
| stack | Comparison set: the affected and control areas of one event |
| `b0`, `b0_10`, `b10_100`, `b100p` | Shares of users at home (0 km), under 10 km, 10–100 km, and 100 km or more from home |
| `pre`, `w1`, `w2`, `w3` | Days −7 to −1, 0 to 6, 7 to 20 and 21 to 42 after the event |
| Equation (1) | Main equation of the paper: the difference in differences for each affected area and window |
| WCR | Wild cluster restricted bootstrap, by country |
| homonym | Location that shares its name with a province |
| `sample-check`, `sample-check-tier2` | Folders with the sample tables of the named-location sample, and of the other two samples |
| `DD_T2A_PLACEBO_CRITERION`, `DD_T2B_PLACEBO_CRITERION` | Whether the sample met the placebo criterion (`met` or `not_met`) |
| recurrence, `rec_`, `conc_` | Earlier events (31–365 days before) and concurrent events (within 30 days) within 100 km |
| moderator | Area characteristic |

## What runs without restricted data

| Script | What it does |
|---|---|
| `run-figures.R` | Runs the four figure scripts |
| `run-synthetic.R` | Runs `r3-results-pipeline.R` on simulated data and checks the planted effects |
| `code/figures/fig1-data-design.R` | Fig. 1 (panel a needs GADM boundaries) |
| `code/figures/paper-figures.R` | Figs 2–6, Extended Data Figs 3 and 5 |
| `code/figures/extended-data.R` | Extended Data Figs 1, 2, 4, 6, 7 and 8 |
| `code/figures/ed-fig9-displacement-ratio.R` | Extended Data Fig. 9 |
| `code/figures/theme-dd.R` | Fonts, colours and export, used by all figure scripts |

## Full pipeline, in running order

These scripts need the restricted inputs described in `data-access.md`. Set `DD_DATA_ROOT` and `DD_SCRATCH` first.

| Step | Script | What it does |
|---|---|---|
| 1 | `data-engineering/s0-01-mdm-csv-to-parquet.R` | Converts Meta's daily files to Parquet and checks row counts |
| 2 | `data-engineering/s0-02-mdm-checks-and-extract.R` (with `DD_EXTRACT_ALL=true`) | Checks the shares; writes one row per area and day with the four shares |
| 3 | `data-engineering/run-full-series.R` | Runs steps 3a to 3f in a new run folder and verifies the outputs |
| 3a | `s1-10-full-series-places.R` | Selects the eligible locations and converts event dates to Pacific days |
| 3b | `s1-11-full-series-bridge.R` | Assigns each location to an area and assesses the name and province of the area |
| 3c | `s1-12-full-series-target-layer.R` | Builds the layer of area boundaries |
| 3d | `s2-00-buffer-exposure.R` | Lists the areas within 100 km of every recorded location |
| 3e | `s2-01-panel-and-treatment.R` | Builds the area-by-day panel, the affected areas and the control areas |
| 3f | `s2-03-episodes-and-displacement-ratio.R` | Builds disaster episodes and displacement relative to population |
| 4 | `data-engineering/s2t-01-tier2-stacks.R` | Builds the cyclone-wind and province samples |
| 5 | `data-engineering/s2-05-named-location-sample.R` | Builds the final named-location sample |
| 6 | `data-engineering/s3-01-covariates.R` | Attaches the area characteristics |
| 7 | `data-engineering/build-results-inputs.R` | Builds the samples of three alternative analyses |
| 8 | `data-analysis/a8-placebo-final-validation.R`, `a9-placebo-tier2-validation.R` | Placebo assessment of the tests (Extended Data Fig. 6) |
| 9 | `data-analysis/r3-results-pipeline.R` (with `DD_OUTCOMES=real`) | All main results, bounds, robustness and exploratory tables (tables 1 to 6) |
| 10 | `data-analysis/r6-exploratory-extras.R` | Hazard types; other earlier and concurrent events (tables 8, 8b, 9) |
| 11 | `data-analysis/r7-characteristic-intervals.R` | Confidence intervals for the area characteristics (table 6c) |
| 12 | `data-analysis/r8-meta-coverage-checks.R`, `r9-duan-country-resampling.R` | The 22 countries where Facebook users follow the population most closely |
| 13 | `data-analysis/r10-displacement-ratio.R` | Groups by recorded displacement (tables 10, 10b) |
| 14 | `data-analysis/r11-flagged-locations.R` | Results without the records with a flagged location (table 11) |
| 15 | `code/figures/fig1-prepare-areas.R` | Sample counts (table 0) and the areas of Fig. 1 |

`s0-04-timezone-offsets.R` documents the conversion of dates to Pacific days on a test extract that is not supplied; step 3a applies the same conversion to the full series.

Shared functions are in `code/R/` (paths, settings, GADM, exposure to earlier events, checks of the results inputs), `data-analysis/r1-results-engine.R` (estimation), `r2-results-synthetic.R` (simulated data), `results-sensitivity-setups.R` (samples of the alternative analyses) and `a8-placebo-engine.R` (placebo draws).

The full pipeline writes tables to `output/results/tables/`. The tables in `data/results/` are copies of those tables, with file checksums removed and some text labels reworded.
