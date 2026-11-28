# CRAN application

The main analysis uses net UTC-hour updates, 2019 for baseline calibration
and excitation history, 2020–2023 for training, and 2024 and 2025 for
evaluation. It also refits on 2020–2025 for parameter reporting.
PA, CS and CS-pair models estimate the seven-day upstream-edit term jointly
with the remaining complete-update parameters. The ground clocks fit
separately and score occupancy across the whole calendar grid.

[Preparation and input requirements](PREPARATION.md) specify the
22 September 2026 data snapshot and its hashes. The original snapshot
is required to reproduce the reported numbers. The upstream services
publish mutable metadata, and the archived inputs are held separately.
The repository contains source, numerical starts, the dated calendar
intervals, and no research data or generated paths.

Run the main analysis from the checkout. Use separate local work and
output directories and select the number of workers for independent
forecast origins.

```sh
sh reproduction/cran/run.sh SNAPSHOT WORK OUTPUT 4
```

The full run prepares gigabyte-scale numerical caches, refits the mark
laws, performs Hessian calculations and simulates thousands of forecast
paths. Use an installed copy of this checkout's version of hawkesNet.
The driver can reuse a complete hourly cache in `WORK`. The fit and
forecast stages can resume from their own checkpoints. Use a new output
directory for modified inputs or specifications.

| Output under `OUTPUT` | Paper analysis |
| --- | --- |
| `timing/timing.csv`, `grid_scores.csv`, `pit.csv` | Hourly timing fits, chronological occupancy scores, and calibration |
| `timing/timing_parameters.csv`, `timing_se.csv`, `feedback_check.csv` | Timing estimates and information |
| `publication/scores.csv` and `constant_brier.csv` | Individual edits, native publications and hourly edit bundles |
| `results/history_*.rds`, `wald.csv` | Complete-update fits, held-out scores and Wald intervals |
| `results/rhem_fit.rds` | Conditional RHEM fit on case-control samples of 2020–2023 releasing lines |
| `results/major_release_gof_paths.rds`, `major_release_migration_counts.csv` | Joint and matched forecasts after 209 upstream major releases |
| `results/downstream_wait_summary.csv`, `joint_plot_curves.csv` | Downstream edit waits and counts for 48 sampled cohorts |
| `results/migration_wait_summary.csv`, `endpoint_proportions.csv`, `cumulative_paths.rds` | Migration and graph diagnostics at 23 network origins |
| `reports/` | Numerical table bodies, forecast figures, and shared-person cohort comparisons |

The four forecast modes can also run one at a time. The last argument
below limits the number of origins for a smoke run. Use a separate
output directory for the smoke run.

```sh
Rscript reproduction/cran/forecast/run.R WORK/bin_60 WORK/replay OUTPUT/timing OUTPUT/results SMOKE major 1 1
```

## Aggregation sensitivity

Use the different widths as separate analyses on the same archive. This
compares the fixed-zero upstream mark fits and the historical two-kernel
timing specifications within each width. The starting values in
`timing/sensitivity_starts.csv` initialise the optimizer.

```sh
for width in 10 60 180 720 1440; do
    if [ ! -f "WORK/bin_$width/manifest.json" ]; then
        python3 reproduction/cran/prepare.py SNAPSHOT WORK --minutes "$width"
    fi
    Rscript reproduction/cran/fit_updates.R WORK OUTPUT/results --minutes="$width" --without-history
    Rscript reproduction/cran/fit_timing.R "WORK/bin_$width" "OUTPUT/sensitivity/$width" sensitivity
done
Rscript reproduction/cran/report/update_sensitivity.R WORK OUTPUT/results OUTPUT/reports/update_sensitivity.csv
```
