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

The smoke run uses short horizons and few replicates. The full run fits 1,800 recovery cells and runs another 600 simulated paths across the other two studies. Recovery defaults to four workers. Set `HAWKES_SIM_WORKERS` for another worker count or `PYTHON` to use a particular Python interpreter.

| Output | Paper result |
| --- | --- |
| `fig_m0m1m2.pdf`, `fig_explosion.pdf`, `fig_explosion_rates.pdf` | Excitation illustration, explosion paths and amplitude growth |
| `recovery/summary.csv`, `recovery/run_summary.csv`, `recovery/sim_*.pdf` | PA and CS-1 recovery under M0, M1 and M2 at the three nested horizons, including counts, errors and coverage |
| `recovery/timing_benchmarks.csv` | Ordinary Hawkes and Poisson fits on the same recovery paths |
| `bundle_summary.csv`, `bundle_fits.csv` | Whole-update and split-edit branching, feedback and false rejections, for both generating scenarios |
| `score_summary.csv`, `score_fits.csv` | Repeated- and uniform-anchor comparison for the score, Wald and likelihood-ratio tests |
| `package_example.csv` | Small simulation and fit through the installed package API |

The recovery driver preserves the archived simulator, seeds, numerical bounds, starts and likelihood kernels from the fit reported in the paper. Fit checkpoints can be resumed using the same settings and output directory. Library and compiler versions can affect optimizer results at numerical tolerances.

The bundling and score-check scripts independently implement the manuscript designs with seeds recorded in the code. They produce new Monte Carlo samples. The original scripts and seed records for those two simulations were unavailable during the audit, so the reported percentages and quantiles may differ from the new runs.
