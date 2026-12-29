# Trapped or sheltering? Weather-related disasters temporarily increase immobility

Replication code and aggregated data for the paper by Francisco Rowe, Francisco Martínez and Carmen Cabrera.

The paper compares the daily mobility of Facebook users in areas affected and not affected by 3,201 weather-related disasters in 83 countries between December 2022 and November 2025. In the first week after an event, the share of people at home rose by 0.15 percentage points (95% CI 0.05 to 0.22) and the share 10–100 km from home fell by 0.11 points (0.19 to 0.04), and these changes faded within four days.

## What you can do with this repository

1. **Redraw the figures** from aggregated tables. No restricted data are needed. The map in Fig. 1 also needs GADM boundaries, which you download yourself.
2. **Run the estimation code on simulated data** with known effects, and check that the code recovers them.
3. **Read the full data-preparation and estimation code**, and run it if you obtain the restricted data.

## Terms

- **Location**: a town, village, municipality or district named in a displacement record of the Internal Displacement Monitoring Centre (IDMC), with its coordinates.
- **Area**: the administrative unit for which Meta reports mobility. Areas follow GADM version 3.6. One area can contain several locations.
- **Named-location sample**: areas containing a location named in a record. This is the main sample of the paper (`Tier 1` in the tables).
- **Cyclone-wind sample**: areas under cyclone-force winds (`Tier 2a`).
- **Province sample**: all areas of the provinces named in records (`Tier 2b`).

`docs/data-dictionary.md` describes every column of every table. `docs/code-map.md` explains the labels used in the code.

## Quick start

You need R 4.5.3 and the packages in `renv.lock`. From the repository folder:

```r
install.packages("renv")
renv::activate()   # use the package versions of this repository
renv::restore()
```

Then, in a terminal:

```bash
Rscript run-figures.R           # figures, in output/figures/
Rscript run-synthetic.R         # simulated data, fast settings
Rscript run-synthetic.R full    # simulated data, the bootstrap settings of the paper
```

| Command | Time on an Apple M1 Max computer |
|---|---|
| `run-figures.R`, without the map | 20 seconds |
| Preparing the map of Fig. 1, first run only | 5 minutes |
| `run-synthetic.R`, fast settings (999 bootstrap replications) | 2.4 minutes |
| `run-synthetic.R full` (9,999 bootstrap replications) | 3.2 minutes |

**The output of `run-synthetic.R` is not a result of the paper.** It comes from invented countries, areas and events. It shows that the estimation code recovers effects of known size.

**Fonts.** The figures use IBM Plex Sans (https://github.com/IBM/plex, Open Font License). Without it, the scripts warn and use the default sans-serif font: the data shown are the same, and the lettering differs.

**Locale.** The figures need a UTF-8 locale. `run-figures.R` sets one when the session has none.

**Map.** Without GADM boundaries, `run-figures.R` skips panel a of Fig. 1 with a message and draws everything else. `docs/data-access.md` explains how to download them.

## Figures, scripts and tables

All figure scripts are in `code/figures/`. Tables are in `data/results/` unless stated.

| Figure | Script | Tables |
|---|---|---|
| Fig. 1 | `fig1-data-design.R` | `table0-sample`, `fig1-areas`, `fig1-countries`; `data/basemap/`; GADM 3.6 |
| Fig. 2 | `paper-figures.R` | `daily-curves`, `table2b-band-effects` |
| Fig. 3 | `paper-figures.R` | `table8-hazard-bands` |
| Fig. 4 | `paper-figures.R` | `daily-curves` |
| Fig. 5 | `paper-figures.R` | `table2-secondary`, `table9-other-exposure` |
| Fig. 6 | `paper-figures.R` | `table6c-characteristic-intervals`, `table6-exploratory-bh` |
| Extended Data Fig. 1 | `extended-data.R` | `data/validation/`: `funnel-by-rule`, `sample-check-main-sample`, `tier1r-funnel` |
| Extended Data Fig. 2 | `extended-data.R` | `table2b-band-effects` |
| Extended Data Fig. 3 | `paper-figures.R` | `table3-robustness` |
| Extended Data Fig. 4 | `extended-data.R` | `table2-secondary`, `table2b-band-effects`, `table4-bounds` |
| Extended Data Fig. 5 | `paper-figures.R` | `table6c-characteristic-intervals`, `table6-exploratory-bh` |
| Extended Data Fig. 6 | `extended-data.R` | `data/validation/`: the `placebo-` tables |
| Extended Data Fig. 7 | `extended-data.R` | `table5-compositional` |
| Extended Data Fig. 8 | `extended-data.R` | `table3b-drought-checks` |
| Extended Data Fig. 9 | `ed-fig9-displacement-ratio.R` | `table10-displacement-ratio` |

The other tables hold values reported in the text: `table1-primary-tests` (main tests), `table2c-compounding-checks` and `table2d-compounding-days7-20` (compounding), `table8b-hazard-daily` (daily estimates by hazard type), `table9-coverage-checks` and `data/validation/country-resampling-summary` (22 countries), `table10b-displacement-ratio-groups` (groups by recorded displacement) and `table11-flagged-locations` (results without the records with a flagged location).

## What cannot be reproduced without restricted data

The estimates in `data/results/` and `data/validation/` cannot be computed again from this repository alone. That requires:

- **Meta's Movement Distribution Maps**, available on request from Meta. Public versions exist and may differ from the extract used in the paper.
- **IDMC's displacement records**, available from IDMC, and the event export built from them. The export and the area characteristics were prepared in a separate project whose code is not included here.
- **The classification of 70 records whose location shares its name with a province**, made by the study team. The file holds record identifiers and is not supplied.
- **GADM boundaries**, which users download from gadm.org.

The full pipeline was not run again from this copy of the code. The figures and the simulated-data run were checked from it.

`docs/data-access.md` lists every source, its terms and the file formats the code expects.

## Contents

```
run-figures.R, run-synthetic.R    the two entry points
code/R/                           shared functions
code/data-engineering/            data preparation
code/data-analysis/               estimation, tests and simulated data
code/figures/                     figures
data/results/                     aggregated results
data/validation/                  placebo assessment and sample selection
data/basemap/                     country borders (Natural Earth)
docs/                             data access, data dictionary, code map
```

## Licence

- Code: MIT (`LICENSE`).
- Tables in `data/results/` and `data/validation/`: CC BY-NC 4.0 (`LICENSE-DATA`).
- Natural Earth borders: public domain. Data from others keep their own terms.

## Citation

Please cite the paper and the archived version of this repository (`CITATION.cff`).

- Paper: Rowe, F., Martínez, F. and Cabrera, C. Trapped or sheltering? Weather-related disasters temporarily increase immobility. [Journal and DOI to be added]
- Repository: https://github.com/fcorowe/disaster-immobility; archived version: https://doi.org/10.5281/zenodo.25746333

The DOI of the archived version resolves once the Zenodo record is published.

## Contact

Francisco Rowe, Geographic Data Science Lab, University of Liverpool (fcorowe@liverpool.ac.uk).

## Funding

Francisco Rowe and Carmen Cabrera acknowledge the support of the UK's Economic and Social Research Council (ES/Y010787/1). We thank the Internal Displacement Monitoring Centre for the disaster records and Meta's Data for Good programme for access to the Movement Distribution Maps.
