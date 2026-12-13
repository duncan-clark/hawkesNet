#!/bin/sh
set -eu

if [ "$#" -lt 1 ] || [ "$#" -gt 2 ] || [ "${2:-}" != "${2:+--smoke}" ]; then
    echo "Usage: sh reproduction/simulation/run.sh OUTPUT [--smoke]" >&2
    exit 2
fi

scripts=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
mkdir -p -- "$1"
output=$(CDPATH='' cd -- "$1" && pwd)
export HAWKES_SIM_COMPILE_CACHE="$output/compile-cache"
export OPENBLAS_NUM_THREADS=1
mkdir -p "$HAWKES_SIM_COMPILE_CACHE"
python=${PYTHON:-python3}

Rscript --vanilla "$scripts/package_example.R" "$output"
Rscript --vanilla "$scripts/theory.R" "$output" ${2:+"$2"}
(
    cd "$scripts/recovery"
    Rscript --vanilla timing_server.R --compile
)
if [ "${2:-}" = "--smoke" ]; then
    "$python" -B "$scripts/recovery/run_study.py" --output "$output/recovery" \
        --replicates 1 --workers 1 --horizons 10 20 40
else
    "$python" -B "$scripts/recovery/run_study.py" --output "$output/recovery" \
        --workers "${HAWKES_SIM_WORKERS:-4}"
fi
"$python" -B "$scripts/recovery/timing_benchmarks.py" --input "$output/recovery"
"$python" -B "$scripts/recovery/retry_full.py" "$output/recovery"
"$python" -B "$scripts/recovery/timing_benchmarks.py" --input "$output/recovery"
"$python" -B "$scripts/recovery/summarize_full.py" "$output/recovery"
Rscript --vanilla "$scripts/recovery/plot_recovery.R" "$output/recovery"
"$python" -B "$scripts/recovery/bundle_study.py" --input "$output/recovery" \
    --output "$output" --workers "${HAWKES_SIM_WORKERS:-4}" ${2:+"$2"}
"$python" -B "$scripts/recovery/score_study.py" "$output" ${2:+"$2"}
