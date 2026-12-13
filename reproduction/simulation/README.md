# Theory figures and simulations

Install hawkesNet from this checkout. R needs Rcpp, jsonlite and ggplot2, Python 3 needs NumPy and SciPy, and Rcpp needs a C++ compiler.

```sh
R CMD INSTALL .
python3 -m pip install numpy scipy
```

Run from a Git checkout and pass a writable output directory. Choose a separate directory for each run mode.

```sh
sh reproduction/simulation/run.sh paper-output
sh reproduction/simulation/run.sh smoke-output --smoke
```

The full run generates 600 paths for the six combinations of update law and timing model, fitting each path at three horizons (1,800 recovery fits). Section 6.1 reuses the 100 PA–M0 paths from these fits. The score check generates 400 separate paths with repeated or uniform anchors. The smoke run uses shorter horizons and one path per combination. Set `HAWKES_SIM_WORKERS` to change the default of four workers for recovery and Section 6.1, or `PYTHON` to select a Python interpreter.

| Output | Paper result |
| --- | --- |
| `fig_m0m1m2.pdf`, `fig_explosion.pdf`, `fig_explosion_rates.pdf` | Excitation illustration, explosion paths and amplitude growth |
| `recovery/summary.csv`, `recovery/run_summary.csv`, `recovery/sim_*.pdf` | PA and CS-1 recovery under M0, M1 and M2 at the three nested horizons, including counts, errors and coverage |
| `recovery/timing_benchmarks.csv` | Ordinary Hawkes and Poisson fits on the same recovery paths |
| `bundle_means.csv`, `bundle_path_means.csv` | Section 6.1 waiting times and next-update sizes by anchor degree, averaged over paths and by path |
| `bundle_summary.csv`, `bundle_fits.csv` | Table S2 and individual M0 versus M1 comparisons |
| `bundle_manifest.json` | Timing settings, seed for breaking ties and number of likelihood-ratio decisions changed by widening the bounds |
| `score_summary.csv`, `score_fits.csv` | Repeated- and uniform-anchor comparison for the score, Wald and likelihood-ratio tests |
| `package_example.csv` | Small simulation and fit through the installed package API |

The recovery driver preserves the archived simulator, seeds, numerical bounds, starts and likelihood kernels from the fit reported in the paper. Fit checkpoints can be resumed using the same settings and output directory. Library and compiler versions can affect optimizer results at numerical tolerances.

The score-check script independently implements the repeated- and uniform-anchor experiment. Its original script and seeds were unavailable during the audit, so this new Monte Carlo sample can give different percentages and quantiles.

## Reproduce Section 6.1 and Table S2 from saved paths

To repeat only the event comparison, point `--input` at the directory containing `PA_M0_001_path.npz` through `PA_M0_100_path.npz`. The command reads the saved paths and writes the five `bundle_*` files to the chosen output directory.

```sh
python3 -B reproduction/simulation/recovery/bundle_study.py \
    --input paper-output/recovery --output paper-output --workers 4
```

For a smoke run, use `--input smoke-output/recovery --output smoke-output --smoke`. The full comparison uses the entire window at T = 1600 and the smoke comparison uses T = 40.

The indicator equals one when the anchor has degree at least three immediately after the update. For each indicator value, `wait0` and `wait1` measure time to the next update, and `next_size0` and `next_size1` count its realised edge additions and deletions. The last update has no observed successor. Each path receives equal weight.

Table S2 counts whole updates, tied edge edits and edits spread by up to 0.01 or 0.1 time units. Tied edits use the same pre-update intensity and post-update indicator. For the spread rows, independent uniform delays are capped by the next update and the observation window. Both widths reuse the same random draws. We recompute the indicator after each edit and allow a second exponential component in both timing models. Vertex births retain their original times.

The four summary rows use bounds of ±3 on the feedback coefficient. The likelihood-ratio (LR) test uses all paths and a nominal 5% cutoff. The split-edit model is misspecified, so its rejection frequency need not be 5%. The Wald denominator excludes fits at a bound or with unstable observed information. In the individual fits, a blank Wald decision means unavailable. The additional tied fit at ±8 checks the sensitivity of each LR decision.

Run the small checks for edit order, waiting times, likelihood, gradients and test denominators without any recovery files.

```sh
python3 -B reproduction/simulation/recovery/test_bundle_study.py
```
