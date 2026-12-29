# Data dictionary

This file describes every column of the shared tables. All tables are aggregated: none contains a mobility value for an area or a day in an area, and none contains an IDMC record.

## Terms

- **Location**: a town, village, municipality or district named in an IDMC displacement record, with its coordinates.
- **Area**: an administrative unit (GADM 3.6) for which Meta reports mobility. One area can contain several locations.
- **Event** or **record**: one IDMC record of displacement by a weather-related hazard.
- **Area–record pair**: one affected area in one event. The estimates are means over these pairs.
- **Named-location sample** (`Tier 1`, `t1`): areas containing a location named in a record. This is the main sample of the paper.
- **Cyclone-wind sample** (`Tier 2a`, `t2a`): areas under cyclone-force winds.
- **Province sample** (`Tier 2b`, `t2b`): all areas of the provinces named in records. Its tests did not meet the placebo criterion in weeks 2–3, so its intervals are indicative only.
- **Distances from home**: `b0` = at home (0 km); `b0_10` = under 10 km; `b10_100` = 10–100 km; `b100p` = 100 km or more.
- **Windows**: `pre` = days −7 to −1; `w1` = days 0–6; `w2` = days 7–20; `w3` = days 21–42. Changes are relative to days −28 to −8.
- **Units**: shares run from 0 to 1. Multiply an estimate by 100 for percentage points.

Empty cells mean that the column does not apply to the row.

## `data/results/table0-sample.csv`

Size of each sample, and of the IDMC export, by hazard type. 69 rows.

| Column | Description |
|---|---|
| `def` | Sample or count: `t1` = named-location sample; `t2a` = cyclone-wind sample; `t2b` = province sample; `idmc_all`, `idmc_date_accuracy`, `idmc_geolocation` = all records of the IDMC export, in total, by precision of the start date, and by type of location |
| `records` | Number of IDMC records (events) |
| `occurrences` | Number of area–record pairs |
| `areas` | Number of distinct affected areas |
| `countries` | Number of countries |
| `hazard` | Hazard type; `all` = all types together. `Mass movement` = landslides |
| `accuracy` | Precision of the start date or type of location (rows `idmc_date_accuracy` and `idmc_geolocation`) |
| `note` | Reading note |

## `data/results/table1-primary-tests.csv`

Joint significance tests and estimates for the named-location sample. 4 rows.

| Column | Description |
|---|---|
| `tier` | Sample: `Tier 1` = named-location sample; `Tier 2a` = cyclone-wind sample; `Tier 2b` = province sample |
| `window` | Window after the event: `pre` = days −7 to −1; `w1` = days 0–6; `w2` = days 7–20; `w3` = days 21–42 |
| `n` | Number of area–record pairs in the estimate |
| `G` | Number of countries (clusters) |
| `W` | Wald statistic of the joint significance test (shares at home, 10–100 km, and 100 km or more) |
| `p_wcr` | P value from the wild cluster restricted bootstrap by country |
| `p_chi2` | P value of `W` from the chi-squared distribution |
| `p_F` | P value of `W` from the F distribution |
| `p_twoway` | P value of `W` with standard errors clustered by disaster episode and by area |
| `p_wcr_storm_linked` | Bootstrap P value with countries struck by the same storm grouped (not used for this sample; empty) |
| `G_storm_linked` | Number of such groups (empty) |
| `p_holm` | P value after the Holm adjustment within its family of tests |
| `family` | `primary` = the two main tests; `pre-trend` = week before the event; `exploratory` = weeks 4–6 |
| `test` | `Test 1` = first week; `Test 2` = weeks 2–3 |
| `window_label` | The days of the window |
| `est_b0` | Estimated change in the share at home (0 km) (share, 0–1) |
| `est_b0_10` | Estimated change in the share under 10 km from home (share, 0–1) |
| `est_b100p` | Estimated change in the share 100 km or more from home (share, 0–1) |
| `est_b10_100` | Estimated change in the share 10–100 km from home (share, 0–1) |
| `lo_b0` | Lower limit of the 95% confidence interval, share at home (0 km) |
| `lo_b0_10` | Lower limit of the 95% confidence interval, share under 10 km from home |
| `lo_b100p` | Lower limit of the 95% confidence interval, share 100 km or more from home |
| `lo_b10_100` | Lower limit of the 95% confidence interval, share 10–100 km from home |
| `hi_b0` | Upper limit of the 95% confidence interval, share at home (0 km) |
| `hi_b0_10` | Upper limit of the 95% confidence interval, share under 10 km from home |
| `hi_b100p` | Upper limit of the 95% confidence interval, share 100 km or more from home |
| `hi_b10_100` | Upper limit of the 95% confidence interval, share 10–100 km from home |

## `data/results/table2-secondary.csv`

Compounding test, tests of the cyclone-wind and province samples, and the effect of events on whether an area is reported. 13 rows.

| Column | Description |
|---|---|
| `family` | Family of tests the row belongs to |
| `test` | `R1`, `R2` = compounding test for the share at home and the share 100 km or more from home; `joint ...` = joint tests; `... reported on this day` = reporting outcome |
| `model` | Model or variant |
| `window` | Window after the event: `pre` = days −7 to −1; `w1` = days 0–6; `w2` = days 7–20; `w3` = days 21–42 |
| `band` | Distance from home; `joint` = test of the shares together; `reported` = daily reporting (1 if the area is reported, 0 if not) |
| `est` | Estimate (share, 0–1). Compounding rows: difference in the change between areas with and without an earlier event of the same type. `reported` rows: change in the share of days on which the area is reported |
| `lo` | Lower limit of the 95% confidence interval of `est` (same units) |
| `hi` | Upper limit of the 95% confidence interval of `est` (same units) |
| `p` | P value, not adjusted for multiple testing |
| `p_holm` | P value after the Holm adjustment within its family of tests |
| `n` | Number of area–record pairs in the estimate |
| `G` | Number of countries (clusters) |
| `p_storm_linked` | P value with countries struck by the same storm grouped into one cluster |
| `G_storm_linked` | Number of such clusters |
| `inference_note` | Reading note; filled for the province sample, whose tests did not meet the placebo criterion, so its intervals are indicative only |

## `data/results/table2b-band-effects.csv`

Estimates for each distance and window in the three samples. 48 rows.

| Column | Description |
|---|---|
| `tier` | Sample: `Tier 1` = named-location sample; `Tier 2a` = cyclone-wind sample; `Tier 2b` = province sample |
| `window` | Window after the event: `pre` = days −7 to −1; `w1` = days 0–6; `w2` = days 7–20; `w3` = days 21–42 |
| `window_label` | The days of the window |
| `band` | Distance from home: `b0`, `b0_10`, `b10_100` or `b100p`; `joint` = test of the shares together |
| `band_label` | The distance in words |
| `est` | Estimated change in the share of users, affected areas relative to control areas (share, 0–1; multiply by 100 for percentage points) |
| `se` | Standard error of `est`, clustered by country (same units) |
| `lo` | Lower limit of the 95% confidence interval of `est` (same units) |
| `hi` | Upper limit of the 95% confidence interval of `est` (same units) |
| `p_band_wcr` | Bootstrap P value of `est` for this distance alone |
| `inference_note` | Reading note; filled for the province sample, whose tests did not meet the placebo criterion, so its intervals are indicative only |

## `data/results/table2c-compounding-checks.csv`

Compounding test repeated without one country, with at least five control areas, and within areas that had both kinds of event. 10 rows.

| Column | Description |
|---|---|
| `model` | Variant of the compounding test. `within-polygon switchers` = areas with events both with and without an earlier event |
| `window` | Window after the event: `pre` = days −7 to −1; `w1` = days 0–6; `w2` = days 7–20; `w3` = days 21–42 |
| `band` | Distance from home: `b0`, `b0_10`, `b10_100` or `b100p`; `joint` = test of the shares together |
| `est` | Estimated difference in the change in the share between areas with and without an earlier event of the same type within 100 km (share, 0–1) |
| `se` | Standard error of `est`, clustered by country (same units) |
| `lo` | Lower limit of the 95% confidence interval of `est` (same units) |
| `hi` | Upper limit of the 95% confidence interval of `est` (same units) |
| `p_wcr` | P value from the wild cluster restricted bootstrap by country |
| `n` | Number of area–record pairs in the estimate |
| `G` | Number of countries (clusters) |

## `data/results/table2d-compounding-days7-20.csv`

Compounding model in weeks 2–3. 3 rows.

| Column | Description |
|---|---|
| `model` | Model: earlier exposure with hazard terms |
| `window` | Window after the event: `pre` = days −7 to −1; `w1` = days 0–6; `w2` = days 7–20; `w3` = days 21–42 |
| `band` | Distance from home: `b0`, `b0_10`, `b10_100` or `b100p`; `joint` = test of the shares together |
| `est` | Estimated difference in the change in the share between areas with and without an earlier event of the same type within 100 km (share, 0–1) |
| `se` | Standard error of `est`, clustered by country (same units) |
| `lo` | Lower limit of the 95% confidence interval of `est` (same units) |
| `hi` | Upper limit of the 95% confidence interval of `est` (same units) |
| `p_wcr` | P value from the wild cluster restricted bootstrap by country |
| `n` | Number of area–record pairs in the estimate |
| `G` | Number of countries (clusters) |

## `data/results/table3-robustness.csv`

Alternative analyses for the three samples. 106 rows.

| Column | Description |
|---|---|
| `tier` | Sample: `Tier 1` = named-location sample; `Tier 2a` = cyclone-wind sample; `Tier 2b` = province sample |
| `group` | Kind of alternative analysis |
| `spec` | Alternative analysis; `main` = the main analysis. `lab6` in `code/figures/paper-figures.R` gives the wording used in Extended Data Fig. 3 |
| `window` | Window after the event: `pre` = days −7 to −1; `w1` = days 0–6; `w2` = days 7–20; `w3` = days 21–42 |
| `n` | Number of area–record pairs in the estimate |
| `G` | Number of countries (clusters) |
| `W` | Wald statistic of the joint significance test (shares at home, 10–100 km, and 100 km or more) |
| `p_wcr` | P value from the wild cluster restricted bootstrap by country |
| `p_chi2` | P value of `W` from the chi-squared distribution |
| `p_F` | P value of `W` from the F distribution |
| `p_twoway` | P value of `W` with standard errors clustered by disaster episode and by area |
| `est_b0` | Estimated change in the share at home (0 km) (share, 0–1) |
| `est_b0_10` | Estimated change in the share under 10 km from home (share, 0–1) |
| `est_b100p` | Estimated change in the share 100 km or more from home (share, 0–1) |
| `est_b10_100` | Estimated change in the share 10–100 km from home (share, 0–1) |
| `lo_b0` | Lower limit of the 95% confidence interval, share at home (0 km) |
| `lo_b0_10` | Lower limit of the 95% confidence interval, share under 10 km from home |
| `lo_b100p` | Lower limit of the 95% confidence interval, share 100 km or more from home |
| `lo_b10_100` | Lower limit of the 95% confidence interval, share 10–100 km from home |
| `hi_b0` | Upper limit of the 95% confidence interval, share at home (0 km) |
| `hi_b0_10` | Upper limit of the 95% confidence interval, share under 10 km from home |
| `hi_b100p` | Upper limit of the 95% confidence interval, share 100 km or more from home |
| `hi_b10_100` | Upper limit of the 95% confidence interval, share 10–100 km from home |
| `inference_note` | Reading note; filled for the province sample, whose tests did not meet the placebo criterion, so its intervals are indicative only |

## `data/results/table3b-drought-checks.csv`

Association between the change in each share and drought in the month before the event. 96 rows.

| Column | Description |
|---|---|
| `tier` | Sample: `Tier 1` = named-location sample; `Tier 2a` = cyclone-wind sample; `Tier 2b` = province sample |
| `check` | Drought measure or exclusion |
| `variable` | Name of the drought variable (see `s3-moderator-spec.csv`) |
| `window` | Window after the event: `pre` = days −7 to −1; `w1` = days 0–6; `w2` = days 7–20; `w3` = days 21–42 |
| `band` | Distance from home: `b0`, `b0_10`, `b10_100` or `b100p`; `joint` = test of the shares together |
| `est` | Difference in the change in the share per unit of the drought measure (share, 0–1) |
| `p` | P value, not adjusted for multiple testing |
| `n` | Number of area–record pairs in the estimate |
| `G` | Number of countries (clusters) |
| `inference_note` | Reading note; filled for the province sample, whose tests did not meet the placebo criterion, so its intervals are indicative only |

## `data/results/table4-bounds.csv`

Bounds that allow for areas missing from the data. 48 rows.

| Column | Description |
|---|---|
| `tier` | Sample: `Tier 1` = named-location sample; `Tier 2a` = cyclone-wind sample; `Tier 2b` = province sample |
| `window` | Window after the event: `pre` = days −7 to −1; `w1` = days 0–6; `w2` = days 7–20; `w3` = days 21–42 |
| `band` | Distance from home: `b0`, `b0_10`, `b10_100` or `b100p`; `joint` = test of the shares together |
| `lower` | Lower bound of the change in the share (share, 0–1) |
| `upper` | Upper bound of the change in the share (share, 0–1) |
| `ci_lo` | Lower limit of the 95% confidence interval of the Lee bounds |
| `ci_hi` | Upper limit of the 95% confidence interval of the Lee bounds |
| `n` | Number of area–record pairs in the estimate |
| `trim_share` | Lee bounds: share of observations trimmed, by hazard type |
| `monotonicity_doubtful` | Lee bounds: hazard types in which reporting of affected areas rose after events relative to control areas, so the assumption behind the bounds may not hold |
| `type` | `Lee` or `worst case` |
| `n_valid` | Worst-case bounds: number of area–record pairs with enough data in the window |
| `n_missing` | Worst-case bounds: number of pairs without enough data in the window |
| `inference_note` | Reading note; filled for the province sample, whose tests did not meet the placebo criterion, so its intervals are indicative only |

## `data/results/table5-compositional.csv`

Analysis of log-ratios of the shares to the share at home. 36 rows.

| Column | Description |
|---|---|
| `tier` | Sample: `Tier 1` = named-location sample; `Tier 2a` = cyclone-wind sample; `Tier 2b` = province sample |
| `method` | How means were taken before the log-ratios: one reference period, or a reference period divided into blocks as long as the window |
| `floor_factor` | Multiple of the small positive value given to means that are zero or negative (1 = main) |
| `window` | Window after the event: `pre` = days −7 to −1; `w1` = days 0–6; `w2` = days 7–20; `w3` = days 21–42 |
| `stacks` | Number of events |
| `n_floored` | Number of events with at least one mean set to that value |
| `n` | Number of events in the test |
| `G` | Number of countries (clusters) |
| `W` | Wald statistic of the joint test of the three log-ratios |
| `p_wcr` | P value from the wild cluster restricted bootstrap by country |
| `p_chi2` | P value of `W` from the chi-squared distribution |
| `p_F` | P value of `W` from the F distribution |
| `bands` | Estimates and 95% confidence intervals of the three log-ratios: `alr_0_10`, `alr_10_100` and `alr_100p` = under 10 km, 10–100 km, and 100 km or more, each relative to home |
| `inference_note` | Reading note; filled for the province sample, whose tests did not meet the placebo criterion, so its intervals are indicative only |

## `data/results/table6-exploratory-bh.csv`

Exploratory estimates with false discovery rates, computed over one set of 1,060 P values. 1,064 rows.

| Column | Description |
|---|---|
| `tier` | Sample: `Tier 1` = named-location sample; `Tier 2a` = cyclone-wind sample; `Tier 2b` = province sample |
| `item` | Estimate or characteristic. `(per SD)` = per standard deviation. Names beginning `export_primary_` were measured within 100 km of the event; names beginning `area_` in the affected area (see `s3-moderator-spec.csv`) |
| `window` | Window, as above, or the day relative to the event for daily estimates |
| `band` | Distance from home: `b0`, `b0_10`, `b10_100` or `b100p`; `joint` = test of the shares together |
| `est` | Estimate (share, 0–1); for characteristics, the difference in the change per standard deviation; empty for joint tests |
| `p` | P value, not adjusted for multiple testing |
| `q_bh` | False discovery rate (Benjamini–Hochberg q value) |
| `inference_note` | Reading note; filled for the province sample, whose tests did not meet the placebo criterion, so its intervals are indicative only |

## `data/results/table6c-characteristic-intervals.csv`

Associations between the change in each share and area characteristics. 256 rows.

| Column | Description |
|---|---|
| `tier` | Sample: `Tier 1` = named-location sample; `Tier 2a` = cyclone-wind sample; `Tier 2b` = province sample |
| `item` | Estimate or characteristic. `(per SD)` = per standard deviation. Names beginning `export_primary_` were measured within 100 km of the event; names beginning `area_` in the affected area (see `s3-moderator-spec.csv`) |
| `moderator_set` | Set of characteristics: `Tier 1` = named-location sample; `primary (area level)` and `secondary (event level)` = cyclone-wind sample, measured in the affected area and within 100 km of the event |
| `window` | Window after the event: `pre` = days −7 to −1; `w1` = days 0–6; `w2` = days 7–20; `w3` = days 21–42 |
| `band` | Distance from home: `b0`, `b0_10`, `b10_100` or `b100p`; `joint` = test of the shares together |
| `est` | Difference in the change in the share where the characteristic is one standard deviation higher (share, 0–1) |
| `se` | Standard error of `est`, clustered by country (same units) |
| `lo` | Lower limit of the 95% confidence interval of `est` (same units) |
| `hi` | Upper limit of the 95% confidence interval of `est` (same units) |
| `p` | P value, not adjusted for multiple testing |
| `n` | Number of area–record pairs in the estimate |
| `G` | Number of countries (clusters) |
| `note` | Reading note |

## `data/results/table8-hazard-bands.csv`

Estimates by hazard type, named-location sample. 32 rows.

| Column | Description |
|---|---|
| `hazard` | Hazard type; `all` = all types together |
| `window` | Window after the event: `pre` = days −7 to −1; `w1` = days 0–6; `w2` = days 7–20; `w3` = days 21–42 |
| `records` | Number of records in the estimate |
| `joint_p_wcr` | Bootstrap P value of the joint significance test |
| `n` | Number of area–record pairs in the estimate |
| `G` | Number of countries (clusters) |
| `band` | Distance from home: `b0`, `b0_10`, `b10_100` or `b100p`; `joint` = test of the shares together |
| `est` | Estimated change in the share of users, affected areas relative to control areas (share, 0–1; multiply by 100 for percentage points) |
| `se` | Standard error of `est`, clustered by country (same units) |
| `lo` | Lower limit of the 95% confidence interval of `est` (same units) |
| `hi` | Upper limit of the 95% confidence interval of `est` (same units) |
| `p_band_wcr` | Bootstrap P value of `est` for this distance alone |
| `note` | Reading note |

## `data/results/table8b-hazard-daily.csv`

Daily estimates by hazard type, named-location sample. 800 rows.

| Column | Description |
|---|---|
| `hazard` | Hazard type; `all` = all types together |
| `band` | Distance from home: `b0`, `b0_10`, `b10_100` or `b100p`; `joint` = test of the shares together |
| `rel` | Day relative to the event (day 0 = day of the event) |
| `est` | Estimated change in the share of users, affected areas relative to control areas (share, 0–1; multiply by 100 for percentage points) |
| `se` | Standard error of `est`, clustered by country (same units) |
| `p` | P value, not adjusted for multiple testing |
| `daily_units` | How areas enter the daily regression: `treated polygons, stack-collapsed controls` = each affected area, and one daily mean of the control areas per event; `stack-collapsed treated and controls` = one daily mean of each per event |
| `note` | Reading note |

## `data/results/table9-other-exposure.csv`

Compounding model for the three other combinations of timing and hazard type. 24 rows.

| Column | Description |
|---|---|
| `exposure` | `rec_diff_365_100` = earlier event of a different type; `conc_same_30_100` and `conc_diff_30_100` = concurrent event of the same and of a different type |
| `label` | The other event in words |
| `window` | Window after the event: `pre` = days −7 to −1; `w1` = days 0–6; `w2` = days 7–20; `w3` = days 21–42 |
| `band` | Distance from home: `b0`, `b0_10`, `b10_100` or `b100p`; `joint` = test of the shares together |
| `est` | Estimated difference in the change in the share between areas with and without the other event (share, 0–1) |
| `se` | Standard error of `est`, clustered by country (same units) |
| `lo` | Lower limit of the 95% confidence interval of `est` (same units) |
| `hi` | Upper limit of the 95% confidence interval of `est` (same units) |
| `p_wcr` | P value from the wild cluster restricted bootstrap by country |
| `joint_p_wcr` | Bootstrap P value of the joint significance test |
| `exposed_share` | Share of area–record pairs with the other event (0–1) |
| `n` | Number of area–record pairs in the estimate |
| `G` | Number of countries (clusters) |
| `note` | Reading note |

## `data/results/table9-coverage-checks.csv`

Main analysis in the 22 countries where Facebook users follow the population most closely. 4 rows.

| Column | Description |
|---|---|
| `check` | Number of the check |
| `group` | Countries included |
| `band` | Distance from home: `b0`, `b0_10`, `b10_100` or `b100p`; `joint` = test of the shares together |
| `est` | Estimated change in the share of users, affected areas relative to control areas (share, 0–1; multiply by 100 for percentage points) |
| `lo` | Lower limit of the 95% confidence interval of `est` (same units) |
| `hi` | Upper limit of the 95% confidence interval of `est` (same units) |
| `p_joint` | Bootstrap P value of the joint significance test |
| `n_pairs` | Number of area–record pairs |
| `n_records` | Number of records |
| `G` | Number of countries (clusters) |
| `note` | Reading note |

## `data/results/table10-displacement-ratio.csv`

Estimates by recorded displacement relative to population, first week and weeks 2–3. 32 rows.

| Column | Description |
|---|---|
| `analysis` | `by group` = estimate for one group; `trend ...` = average difference between one group and the next |
| `group` | Group of records: `lowest`, `middle`, `highest`; `all` for the trend |
| `window` | Window after the event: `pre` = days −7 to −1; `w1` = days 0–6; `w2` = days 7–20; `w3` = days 21–42 |
| `band` | Distance from home: `b0`, `b0_10`, `b10_100` or `b100p`; `joint` = test of the shares together |
| `est` | Estimated change in the share of users, affected areas relative to control areas (share, 0–1; multiply by 100 for percentage points) |
| `se` | Standard error of `est`, clustered by country (same units) |
| `lo` | Lower limit of the 95% confidence interval of `est` (same units) |
| `hi` | Upper limit of the 95% confidence interval of `est` (same units) |
| `p_band_wcr` | Bootstrap P value of `est` for this distance alone |
| `joint_p_wcr` | Bootstrap P value of the joint significance test |
| `n` | Number of area–record pairs in the estimate |
| `G` | Number of countries (clusters) |
| `records` | Number of IDMC records (events) |
| `pairs_without_group` | Number of area–record pairs without a group |
| `note` | Reading note |

## `data/results/table10b-displacement-ratio-groups.csv`

Composition of the three groups. 3 rows.

| Column | Description |
|---|---|
| `group` | Group of records |
| `records` | Number of IDMC records (events) |
| `pairs` | Number of area–record pairs |
| `countries` | Number of countries |
| `ratio_min` | Smallest ratio of people recorded as displaced to population (0–1 scale; can exceed 1) |
| `ratio_median` | Median of that ratio |
| `ratio_max` | Largest value of that ratio |
| `displacement_median` | Median number of people recorded as displaced |
| `share_pairs_PER` | Share of pairs in Peru (0–1) |
| `share_pairs_BRA` | Share of pairs in Brazil (0–1) |
| `share_pairs_IDN` | Share of pairs in Indonesia (0–1) |
| `share_pairs_recurrence` | Share of pairs with an earlier event of the same type (0–1) |
| `pairs_recurrence_missing` | Number of pairs for which earlier exposure is unknown |
| `control_areas_median` | Median number of control areas per event |
| `note` | Reading note |

## `data/results/table11-flagged-locations.csv`

Main analysis without the records with a flagged location. 24 rows.

| Column | Description |
|---|---|
| `sample` | Records included |
| `window` | Window after the event: `pre` = days −7 to −1; `w1` = days 0–6; `w2` = days 7–20; `w3` = days 21–42 |
| `band` | Distance from home: `b0`, `b0_10`, `b10_100` or `b100p`; `joint` = test of the shares together |
| `est` | Estimated change in the share of users, affected areas relative to control areas (share, 0–1; multiply by 100 for percentage points) |
| `se` | Standard error of `est`, clustered by country (same units) |
| `lo` | Lower limit of the 95% confidence interval of `est` (same units) |
| `hi` | Upper limit of the 95% confidence interval of `est` (same units) |
| `p_band_wcr` | Bootstrap P value of `est` for this distance alone |
| `joint_W` | Wald statistic of the joint significance test |
| `joint_p_wcr` | Bootstrap P value of the joint significance test |
| `joint_p_holm` | Joint P value after the Holm adjustment over the two windows |
| `pairs` | Number of area–record pairs in the estimate |
| `records` | Number of records in the estimate |
| `countries` | Number of countries in the estimate |
| `sample_pairs` | Number of area–record pairs in the sample before the data requirement of the window |
| `sample_records` | Number of records in the sample |
| `sample_countries` | Number of countries in the sample |
| `note` | Reading note |

## `data/results/daily-curves.csv`

Daily estimates for the three samples (Figs 2 and 4). 600 rows.

| Column | Description |
|---|---|
| `tier` | Sample: `Tier 1` = named-location sample; `Tier 2a` = cyclone-wind sample; `Tier 2b` = province sample |
| `band` | Distance from home: `b0`, `b0_10`, `b10_100` or `b100p`; `joint` = test of the shares together |
| `rel` | Day relative to the event (day 0 = day of the event) |
| `est` | Estimated change in the share of users, affected areas relative to control areas (share, 0–1; multiply by 100 for percentage points) |
| `se` | Standard error of `est`, clustered by country (same units) |
| `p` | P value, not adjusted for multiple testing |
| `daily_units` | How areas enter the daily regression: `treated polygons, stack-collapsed controls` = each affected area, and one daily mean of the control areas per event; `stack-collapsed treated and controls` = one daily mean of each per event |
| `inference_note` | Reading note; filled for the province sample, whose tests did not meet the placebo criterion, so its intervals are indicative only |

## `data/results/run-receipt.csv`

Settings of the run that produced the tables. 4 rows.

| Column | Description |
|---|---|
| `item` | Setting: `mode` (`real` = estimated from the study data), `wcr_replications` (bootstrap replications), `lee_bootstrap` (replications for the bounds), `seed` |
| `value` | Value of the setting |

## `data/results/fig1-areas.csv`

Affected areas mapped in Fig. 1. An area appears once for each sample it belongs to. 21,159 rows.

| Column | Description |
|---|---|
| `gadm_id` | GADM 3.6 identifier of the area |
| `sample` | `t1` = named-location sample; `t2a` = cyclone-wind sample; `t2b` = province sample |

## `data/results/fig1-countries.csv`

Countries drawn from GADM in Fig. 1. 97 rows.

| Column | Description |
|---|---|
| `country` | ISO3 country code |
| `gadm_level` | GADM level of the areas in the country (1 = first administrative level, 2 = second) |

## `data/validation/funnel-by-rule.csv`

Records and locations left after each selection step, by group (Extended Data Fig. 1). 143 rows.

| Column | Description |
|---|---|
| `group` | `all`, a year, or a hazard type |
| `step` | Order of the step |
| `rule` | Step; `after: ...` = after removing locations with that property |
| `records_events` | Number of IDMC records left |
| `places` | Number of locations left |
| `countries` | Number of countries |

## `data/validation/sample-check-main-sample.csv`

Later selection steps: link to an area, reporting requirement, control areas (Extended Data Fig. 1). 3 rows.

| Column | Description |
|---|---|
| `step` | Step |
| `event_polygons` | Number of area–record pairs left |
| `events` | Number of records left |
| `countries` | Number of countries |

## `data/validation/tier1r-funnel.csv`

Final selection steps of the named-location sample, and variants of the sample (Extended Data Fig. 1). 9 rows.

| Column | Description |
|---|---|
| `step` | Step or variant |
| `records` | Number of IDMC records (events) |
| `event_polygons` | Number of area–record pairs |
| `countries` | Number of countries |
| `control_polygon_stacks` | Number of control area–event pairs |
| `controls_per_stack_median_iqr` | Control areas per event: median, with the interquartile range in brackets |
| `stacks_lt5_controls` | Number of events with fewer than five control areas |
| `displacement` | Sum of people recorded as displaced |

## `data/validation/placebo-val-size.csv`

Placebo assessment, named-location sample: rejection rates when there is no effect. 19 rows.

| Column | Description |
|---|---|
| `setting` | Variant of the placebo assessment: `main`; `treated masks` = control areas given the missing days of the affected areas; `without XXX` = country left out; `rule ...` = comparison rule with or without the 56 and 70 days added around other events; `storm-linked ...` = countries struck by the same storm grouped, with all sign combinations or 9,999 random draws |
| `test` | Window tested |
| `draws` | Number of placebo draws |
| `size_wcr` | Rejection rate at the 5% level with the bootstrap test, with its 95% interval in brackets |
| `passes_size_criterion` | TRUE if the 95% interval of the rejection rate includes 0.05 and lies below 0.075 |
| `size_chi2` | Rejection rate with the chi-squared test, with its 95% interval |
| `size_F` | Rejection rate with the F test, with its 95% interval |
| `valid_occurrences_mean` | Mean number of placebo areas per draw |

## `data/validation/placebo-val-familywise.csv`

Placebo assessment, named-location sample: false alarms over the two windows. 9 rows.

| Column | Description |
|---|---|
| `setting` | Variant of the placebo assessment: `main`; `treated masks` = control areas given the missing days of the affected areas; `without XXX` = country left out; `rule ...` = comparison rule with or without the 56 and 70 days added around other events; `storm-linked ...` = countries struck by the same storm grouped, with all sign combinations or 9,999 random draws |
| `draws` | Number of placebo draws |
| `holm_familywise_wcr` | Share of draws in which at least one of the two windows is significant after the Holm adjustment, bootstrap test, with its 95% interval |
| `passes_size_criterion` | TRUE if the 95% interval of the rejection rate includes 0.05 and lies below 0.075 |
| `holm_familywise_chi2` | As `holm_familywise_wcr`, with the chi-squared test |

## `data/validation/placebo-val-power.csv`

Placebo assessment, named-location sample: detection of a known shift. 10 rows.

| Column | Description |
|---|---|
| `shift_into` | Distance to which the known shift was added |
| `shift_pp` | Size of the shift (percentage points) |
| `test1_unadjusted` | Share of draws in which the planted shift was detected in the first week, before adjustment |
| `test1_holm` | Share of draws in which the planted shift was detected in the first week, after the Holm adjustment |
| `test2_unadjusted` | Share of draws in which it was detected in weeks 2–3, before adjustment |
| `test2_holm` | Share of draws in which it was detected in weeks 2–3, after the Holm adjustment |
| `both_windows_any_holm` | Share of draws in which it was detected in at least one window, after the Holm adjustment |

## `data/validation/placebo-t2-size.csv`

Placebo assessment, cyclone-wind and province samples: rejection rates when there is no effect. 18 rows.

| Column | Description |
|---|---|
| `tier` | `2a` = cyclone-wind sample; `2b` = province sample; text after `2a` names a variant |
| `setting` | Variant of the placebo assessment: `main`; `treated masks` = control areas given the missing days of the affected areas; `without XXX` = country left out; `rule ...` = comparison rule with or without the 56 and 70 days added around other events; `storm-linked ...` = countries struck by the same storm grouped, with all sign combinations or 9,999 random draws |
| `test` | Window tested (`pre-trend` = week before the event) |
| `draws` | Number of placebo draws |
| `size_wcr` | Rejection rate at the 5% level with the bootstrap test, with its 95% interval in brackets |
| `passes_size_criterion` | TRUE if the 95% interval of the rejection rate includes 0.05 and lies below 0.075 |

## `data/validation/placebo-t2-familywise.csv`

Placebo assessment, cyclone-wind and province samples: false alarms over the two windows. 8 rows.

| Column | Description |
|---|---|
| `tier` | `2a` = cyclone-wind sample; `2b` = province sample; text after `2a` names a variant |
| `setting` | Variant of the placebo assessment: `main`; `treated masks` = control areas given the missing days of the affected areas; `without XXX` = country left out; `rule ...` = comparison rule with or without the 56 and 70 days added around other events; `storm-linked ...` = countries struck by the same storm grouped, with all sign combinations or 9,999 random draws |
| `draws` | Number of placebo draws |
| `holm_familywise_wcr` | Share of draws in which at least one of the two windows is significant after the Holm adjustment, bootstrap test, with its 95% interval |
| `passes_size_criterion` | TRUE if the 95% interval of the rejection rate includes 0.05 and lies below 0.075 |

## `data/validation/placebo-t2-power.csv`

Placebo assessment, cyclone-wind and province samples: detection of a known shift. 24 rows.

| Column | Description |
|---|---|
| `tier` | `2a` = cyclone-wind sample; `2b` = province sample; text after `2a` names a variant |
| `shift_into` | Distance to which the known shift was added |
| `shift_pp` | Size of the shift (percentage points) |
| `test1_holm` | Share of draws in which the planted shift was detected in the first week, after the Holm adjustment |
| `test2_holm` | Share of draws in which it was detected in weeks 2–3, after the Holm adjustment |

## `data/validation/s3-moderator-spec.csv`

Area characteristics used in the analysis. Read by `r3` and `r7`. 23 rows.

| Column | Description |
|---|---|
| `variable` | Name in the code and tables |
| `level` | Where it is measured: within 100 km of the event, or in the affected area |
| `role` | `moderator` = characteristic analysed; `drought robustness` = alternative drought measure; `flag` = data-quality marker |
| `meaning` | Definition and units |

## `data/validation/country-resampling-summary.csv`

Joint significance test in 10,000 random sets of 22 countries. 2 rows.

| Column | Description |
|---|---|
| `design` | `22 countries` = any set of 22 countries; `22 countries and 420 pairs` = only sets with 420 area–record pairs |
| `draws` | Number of sets drawn |
| `pairs_p25` | 25th percentile of the number of area–record pairs |
| `pairs_median` | Median number of area–record pairs |
| `pairs_p75` | 75th percentile of the number of area–record pairs |
| `pairs_at_most_duan` | Share of sets with 420 pairs or fewer |
| `median_p` | Median joint P value |
| `n_p_ge_05` | Number of sets with a joint P value of 0.05 or more |
| `share_p_ge_05` | The same as a share (0–1) |
| `n_p_ge_duan` | Number of sets with a joint P value at least as large as in the 22 countries of `table9-coverage-checks.csv` |
| `share_p_ge_duan` | The same as a share (0–1) |
| `home_up_and_10_100_down` | Share of sets in which the share at home rose and the share 10–100 km from home fell |
