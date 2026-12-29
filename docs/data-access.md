# Data access

The paper combines four kinds of data. This repository contains none of the source datasets. It contains the aggregated tables behind the figures and results (`data/results/`, `data/validation/`) and the Natural Earth country borders (`data/basemap/`).

| Data | Used for | Access | Terms |
|---|---|---|---|
| Meta Movement Distribution Maps, 1 December 2022 to 12 February 2026 | Daily share of Facebook users at each distance from home, by area | On request from Meta: https://ai.meta.com/ai-for-good/datasets/movement-distribution-maps/. Public versions: https://data.humdata.org/dataset/movement-distribution. The public versions may differ from the extract used in the study | Meta's access terms. The authors cannot share the data |
| IDMC disaster displacement records, release updated on 31 August 2026, extracted on 23 October 2026 | Hazard events: location, day of onset, hazard type, people displaced | https://www.internal-displacement.org/database/displacement-data/ | CC BY-NC 4.0 |
| GADM 3.6 administrative boundaries | Boundaries of the areas for which Meta reports mobility | https://gadm.org/download_country_v3.html | https://gadm.org/license.html: academic and other non-commercial use, including maps in research articles; no redistribution or commercial use without permission |
| IBTrACS cyclone tracks and CLIMADA 6.1 | Areas under cyclone-force winds (Holland parametric wind model, 0.1° grid, maximum sustained wind of at least 17.5 m/s) | https://www.ncei.noaa.gov/products/international-best-track-archive and https://climada-python.readthedocs.io/ | See each source |

## Sources of the area characteristics

| Characteristic | Source |
|---|---|
| Relative deprivation | Global Gridded Relative Deprivation Index, version 1 (CIESIN 2022), https://doi.org/10.7927/3xxe-ap97 |
| Population | WorldPop R2025A, https://doi.org/10.5258/SOTON/WP00845 |
| Shares of the population under 15 and aged 65 and over | WorldPop R2025A, https://doi.org/10.5258/SOTON/WP00846 |
| Education index | Subnational Human Development Database (Smits and Permanyer 2019, Sci. Data 6, 190038) |
| Access to healthcare | Travel time to healthcare facilities (Weiss et al. 2020, Nat. Med. 26, 1835–1838) |
| Urban and rural shares | GHS-SMOD R2023A (Schiavina, Melchiorri and Pesaresi 2023) |
| Drought (SPEI-6) | ERA5–Drought (Keune et al. 2025, Sci. Data 12, 616) |

## GADM boundaries for the map in Fig. 1

1. `data/results/fig1-countries.csv` lists the 97 countries drawn and the GADM level of the areas in each.
2. Download the R (sf) file of each country and level from https://gadm.org/download_country_v3.html. The files are named `gadm36_<ISO3>_<level>_sf.rds`, for example `gadm36_AGO_2_sf.rds`.
3. Put them in one folder and set `DD_GADM_DIR` to that folder (`.Renviron.example`).
4. Run `Rscript code/figures/fig1-data-design.R`.

## Inputs prepared in a separate project

Three sets of inputs were built in a separate project whose code is not included here: the event export (IDMC records with verified locations, dates, coordinates, counts of neighbouring events and characteristics within 100 km), the area characteristics, and the links between records and cyclones or provinces. The files hold IDMC records or depend on restricted data, so they are not supplied. The tables below give the format the code expects.

## Folder layout for the full pipeline

Set `DD_DATA_ROOT` to a folder with this layout:

```
raw-input-data/meta-mdm/*.csv                          Meta files, one per day, name ending in _YYYY-MM-DD.csv
raw-input-data/covariates/idmc-export/                 events.csv.gz, places.csv.gz
raw-input-data/covariates/area-covariates/             area-static.parquet, area-year.parquet, area-month-spei.parquet
output-data/tier2-extract/                             links of records to cyclones and provinces
external/gadm36/                                       GADM files, downloaded by the code when absent
intermediate-data/                                     written by the code
```

`area-covariates/`:

| File | One row per | Columns used |
|---|---|---|
| `area-static.parquet` | area (39,653) | `gadm_id`, `country`, `grdi`, `healthcare_share_within60`, `healthcare_log1p_minutes`, `urban_share`, `rural_share`, `suburban_share`, `water_share` |
| `area-year.parquet` | area and year, 2022–2025 | `gadm_id`, `year`, `population`, `young_share`, `old_share`, `education_index`, `education_hold_2023` |
| `area-month-spei.parquet` | area and month | `gadm_id`, `month` (YYYY-MM), `spei03_area_share_le_minus1`, `spei06_area_share_le_minus1`, `spei12_area_share_le_minus1`, `spei06_mean`, `spei06_normality_failed_share_of_valid_spei`, `spei_centroid_fallback` |

`tier2-extract/`:

| File | One row per | Columns used |
|---|---|---|
| `tier2a-name-links.csv` | storm record and candidate cyclone | `s2b_event_ID` (record), `ISO3`, `disp` (people displaced), `date_ok`, `in_meta` |
| `tier2a-record-storm-links.csv` | storm record and linked cyclone | `s2b_event_ID`, `IBTrACS_ID`, `ISO3`, `storm` (name) |
| `tier2a-polygon-exposure.csv` | cyclone and area | `IBTrACS_ID`, `ISO3`, `gadm_id`, `max_wind` (m/s), `n_cells`, `first_active_utc`, `last_active_utc` |
| `cyclone-wind-footprints.gpkg` | cyclone and country | layer `tc_wind_17_5`: `IBTrACS_ID`, `ISO3`, geometry |
| `tier2b-record-provinces.csv` | record and province | record identifier, `ISO3`, `adm1`, dates and people displaced |

Locations that share the name of a province were classified by the study team from the wording of the IDMC records and the geography of the boundaries. The file with the classification holds IDMC record identifiers and is not supplied; the header of `code/data-engineering/s2-05-named-location-sample.R` describes its format.
