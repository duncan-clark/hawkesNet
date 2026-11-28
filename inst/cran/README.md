# CRAN dependency models

The hourly CRAN application fits normalized probability laws for complete
updates to the directed package-dependency network. An update includes the
selected major versions, births and simultaneous edge additions and deletions.
The paper compares PA, CS (`CS-1`) and CS-pair. All three use a two-component
release-and-edit mixture with a shared seven-day upstream edit coefficient.
The CS models also use dated shared personnel. Rates and mixture probabilities
are estimated jointly for each update law.

Use the [reproduction workflow](https://github.com/duncan-clark/hawkesNet/tree/main/reproduction)
for cache construction, the individual paper analyses and forecast scripts.
With the prepared hourly inputs, the package makes the update likelihood
available directly.

```r
library(hawkesNet)
cache <- "/path/to/work/bin_60"
people <- readRDS("/path/to/work/personnel.rds")
upstream <- file.path(cache, "actor_selection", "upstream_edit_history.npz")
data <- cran_update_data(cache, law = "CS-pair", bin_width = 3600L,
                         people = people, upstream_history = upstream)
fit <- fit_cran_updates(data, window = "train", starts = 2L)
fit$predictive
fit$upstream_edit_history
```

The `train` window fits 2020–2023 and reports chronological scores for 2024
and 2025. The `full` window fits 2020–2025. Each fit records convergence,
boundary flags and a projected score. `sqlite3` is required to read the
publication warehouse. Full-data fitting and cache construction can take
substantial time and disk space.

The exports `fit_cran_timing()`, `simulate_cran_updates()` and
`simulate_cran_joint()` also support independent analyses with the daily
calendar and graph-only release weights. The manuscript’s hourly recording
model and forecasts with upstream edit history use the reproduction workflow.

## Earlier ten-minute analysis

`refit_primary.R` and the checkout-based `gof.R` retain the ten-minute
workflow for PA, CS, CS-pair and TERGM. The refit takes a prepared ten-minute
cache, an empty output directory and the dated-personnel RDS.

```sh
Rscript /path/to/installed/hawkesNet/cran/refit_primary.R CRAN_CACHE OUTPUT PERSONNEL_RDS
```
