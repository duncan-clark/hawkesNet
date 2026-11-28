#!/bin/sh
set -eu

if [ "$#" -lt 3 ] || [ "$#" -gt 4 ]; then
    echo "Usage: sh reproduction/cran/run.sh SNAPSHOT WORK OUTPUT [WORKERS]" >&2
    exit 2
fi
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
snapshot=$1
work=$2
output=$3
workers=${4:-1}
cache=$work/bin_60
people=$work/personnel.rds
replay=$work/replay
timing=$output/timing
results=$output/results
reports=$output/reports

if [ ! -f "$cache/manifest.json" ]; then
    python3 "$here/prepare.py" "$snapshot" "$work"
fi
Rscript --vanilla "$here/fit_timing.R" "$cache" "$timing"
Rscript --vanilla "$here/fit_updates.R" "$work" "$results"
Rscript --vanilla "$here/fit_updates.R" "$work" "$results" CS-pair wald
Rscript --vanilla "$here/fit_updates.R" "$work" "$results" CS-pair train --without-history
Rscript --vanilla "$here/publication/fit.R" "$cache/publication_counts.csv" "$timing" "$output/publication"
Rscript --vanilla "$here/replay/prepare.R" "$cache" "$people" "$replay"
Rscript --vanilla "$here/replay/downstream.R" "$cache" "$people" "$replay"
Rscript --vanilla "$here/forecast/refit_rhem.R" "$cache" "$replay" "$people" "$results" "$workers"
for mode in network major migration downstream; do
    Rscript --vanilla "$here/forecast/run.R" "$cache" "$replay" "$timing" "$results" "$results" "$mode" "$workers"
done
Rscript --vanilla "$here/report/tables.R" "$timing" "$results" "$reports"
Rscript --vanilla "$here/report/cohort_people.R" "$work/cran_history.sqlite" "$people" "$replay" "$reports"
Rscript --vanilla "$here/report/major_figure.R" "$results/major_release_gof_paths.rds" "$reports"
Rscript --vanilla "$here/report/downstream_figure.R" "$results" "$reports"
Rscript --vanilla "$here/report/migration_figure.R" "$results" "$reports"
Rscript --vanilla "$here/report/structure_figures.R" "$results" "$reports"
