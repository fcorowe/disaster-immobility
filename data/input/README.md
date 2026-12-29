# Inputs that are not supplied

Two scripts look for files in this folder. None of them is supplied.

| File | Used by | Format |
|---|---|---|
| `duan-countries.csv` | `r8-meta-coverage-checks.R`, `r9-duan-country-resampling.R` | One column, `iso3`: the ISO3 codes of the 22 countries of the named-location sample with a correlation above 0.80 (all areas) in Supplementary Fig. 2 of Duan et al. (2026), doi:10.1038/s42949-026-00351-y |
| A 2023 test extract of IDMC records | `s0-04-timezone-offsets.R` and the default (`test`) setting of `s2-00` and `s2-01` | Not needed for the results of the paper, which use `DD_SERIES=full` |
