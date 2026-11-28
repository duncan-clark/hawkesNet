# Reproduce the paper analyses

Use a Git checkout and install its package version. Source builds need R,
a C++17 toolchain, and the CRAN workflow also uses `sqlite3` and `patch`.
The paper scripts use Python 3 with NumPy and SciPy and these R packages
in addition to hawkesNet's dependencies.

```sh
Rscript -e 'install.packages(c("Rcpp", "jsonlite", "ggplot2", "scales", "patchwork", "stringi", "survival"))'
R CMD INSTALL .
python3 -m pip install numpy scipy
```

- [Theory and simulation](simulation/README.md) covers the theory figures,
  edit bundling, parameter recovery and feedback score checks. It includes
  a quick smoke run that needs no research data.
- [CRAN application](cran/README.md) covers the release archive, hourly
  models, aggregation and timing comparisons, forecasts and report outputs.

Use local work and output directories. Both workflows generate result files
without requiring a manuscript checkout.
