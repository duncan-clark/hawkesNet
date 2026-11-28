# Prepare CRAN inputs and refit update laws

The analysis uses the 22 September 2026 CRAN metadata snapshot. Put these files
in the local input directory.

| Path under the input directory | Original metadata service |
| --- | --- |
| `raw/crandb_allall.json` | [CRANdb all-version export](https://crandb.r-pkg.org/-/allall) |
| `raw/PACKAGES.gz` | [Current CRAN package index](https://cran.r-project.org/src/contrib/PACKAGES.gz) |
| `raw/archive_index.html` | [CRAN archive index](https://cran.r-project.org/src/contrib/Archive/) |

These services publish changing metadata. The preparation script checks the
archived SHA-256 hashes before rebuilding the paper's inputs. Use
`--allow-other-snapshot` for a new analysis of a later download. Exact
reproduction requires an archived copy of the inputs.

With Python 3 and NumPy, and R with `stringi`, run from the Git checkout.

```sh
python3 reproduction/cran/prepare.py SNAPSHOT WORK
```

Alternatively provide the archived `cran_history.sqlite` directly under
`SNAPSHOT`, along with the archived CRANdb export. If you already have the
dated, integer-ID personnel history, pass `--personnel FILE.rds` to use it
directly. Preparing from the raw export parses the personnel fields and writes
only the resolved integer IDs to the analysis cache. The temporary
intermediate file is removed automatically. No package scripts are run.

`WORK/bin_60` holds the hourly input files, directed candidate arrays, dated
graph snapshots and the sparse seven-day upstream edit counts. The preparation
script verifies 2,497 calibration updates and 15,292 fitted updates, along
with the reported start and end graph sizes. The warehouse and personnel
history sit directly under `WORK`. For the paper's aggregation sensitivity,
repeat with `--minutes 10`, `--minutes 180`, `--minutes 720` and
`--minutes 1440`. Each width uses its own `WORK/bin_N` cache.

With the checkout's version of `hawkesNet` installed, run the complete-update
fits and use a separate local output directory for their results.

```sh
Rscript reproduction/cran/fit_updates.R WORK OUTPUT
Rscript reproduction/cran/fit_updates.R WORK OUTPUT CS-pair wald
```

The first command fits PA, CS and CS-pair on 2020–2023 and 2020–2025,
including the seven-day upstream term as a free parameter. It writes
`history_LAW_WINDOW.rds`; add a law and window to run one fit. The second
command computes the paper's full-window Wald intervals from the CS-pair fit.
The six vectors in [update_starts.csv](update_starts.csv) contain numerical
initializations from earlier optimization runs. The fitting script
re-estimates all free coefficients from the supplied cache.

For each aggregation sensitivity width, including 60, fit the model with the
upstream coefficient fixed at zero as follows.

```sh
Rscript reproduction/cran/fit_updates.R WORK OUTPUT --minutes=60 --without-history
```

This writes `updates_60_LAW_WINDOW.rds`. Larger runs need local disk for the
candidate caches and time for repeated likelihood evaluations.

Once the five widths have been fitted, generate the within-width comparison.

```sh
Rscript reproduction/cran/report/update_sensitivity.R WORK OUTPUT update_sensitivity.csv
```
