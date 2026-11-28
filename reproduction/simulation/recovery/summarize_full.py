"""Summarize the recovery fits and verify the same-window timing checks."""
import argparse
import csv
import json
from itertools import product
from pathlib import Path

import numpy as np


def write_csv(path, rows):
    with path.open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def summarize_parameter(cell, parameter, index, truth):
    usable = [fit for fit in cell if np.isfinite(fit["estimate"][index])]
    estimates = np.array([fit["estimate"][index] for fit in usable])
    errors = estimates - truth
    valid = [fit for fit in usable if fit["se_valid"] and np.isfinite(fit["se"][index])]
    standard_errors = np.array([fit["se"][index] for fit in valid])
    covered = [abs(fit["estimate"][index] - truth) <= 1.95996398454 * fit["se"][index]
               for fit in valid]
    coverage = np.mean(covered) if valid else np.nan
    empirical_sd = np.std(estimates, ddof=1) if len(estimates) > 1 else np.nan
    return {
        "parameter": parameter,
        "truth": truth,
        "n": len(estimates),
        "mean": np.mean(estimates) if usable else np.nan,
        "bias": np.mean(errors) if usable else np.nan,
        "rmse": np.sqrt(np.mean(errors ** 2)) if usable else np.nan,
        "empirical_sd": empirical_sd,
        "bias_mcse": empirical_sd / np.sqrt(len(estimates)) if usable else np.nan,
        "mean_se": np.mean(standard_errors) if valid else np.nan,
        "coverage": coverage,
        "coverage_n": len(valid),
        "coverage_mcse": np.sqrt(coverage * (1 - coverage) / len(valid)) if valid else np.nan,
        "at_bound": sum(fit["bound"][index] for fit in cell),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    output = parser.parse_args().output.resolve()
    manifest = json.loads((output / "MANIFEST.json").read_text())
    fits = [json.loads(path.read_text()) for path in sorted(output.glob("*_T*.json"))]
    cells = list(product(manifest["families"], manifest["models"], manifest["horizons"]))
    expected = manifest["replicates"] * len(cells)
    if len(fits) != expected or not all(fit["converged"] for fit in fits):
        raise RuntimeError("Some requested recovery fits are missing or failed their numerical checks")

    with (output / "timing_benchmarks.csv").open() as source:
        benchmarks = list(csv.DictReader(source))
    if len(benchmarks) != expected or any(
        row["status"] != "converged" or float(row["primary_minus_hawkes"]) < -1e-4
        for row in benchmarks
    ):
        raise RuntimeError("Some same-window timing benchmarks are missing or failed their numerical checks")

    status, results = [], []
    for family, model, horizon in cells:
        identity = dict(family=family, model=model, horizon=horizon)
        cell = [fit for fit in fits if all(fit[key] == value for key, value in identity.items())]
        if len(cell) != manifest["replicates"]:
            raise RuntimeError(f"Incomplete recovery cell {identity}")
        status.append(dict(
            **identity, requested=manifest["replicates"], recorded=len(cell),
            converged=len(cell), any_bound=sum(any(fit["bound"]) for fit in cell),
            valid_intervals=sum(fit["se_valid"] for fit in cell),
            median_events=np.median([fit["n_events"] for fit in cell]),
            median_nodes=np.median([fit["n_nodes_final"] for fit in cell]),
        ))
        for index, parameter in enumerate(cell[0]["parameters"]):
            results.append(dict(**identity, **summarize_parameter(
                cell, parameter, index, manifest["truth"][parameter],
            )))
    write_csv(output / "summary.csv", results)
    write_csv(output / "run_summary.csv", status)

    short, long = min(manifest["horizons"]), max(manifest["horizons"])
    rmse = {(row["family"], row["model"], row["parameter"], row["horizon"]): row["rmse"]
            for row in results}
    changes = [
        dict(family=family, model=model, parameter=parameter, short_rmse=value,
             long_rmse=rmse[family, model, parameter, long])
        for (family, model, parameter, horizon), value in rmse.items() if horizon == short
    ]
    nodes = [fit["n_nodes_final"] for fit in fits if fit["horizon"] == long]
    audit = dict(
        expected=expected, recorded=len(fits), converged=len(fits),
        timing_benchmarks=len(benchmarks), paths=len(list(output.glob("*_path.npz"))),
        original_score_retries=len(list((output / "original_attempts").glob("*.json"))),
        benchmark_retries=len(list((output / "benchmark_retries").glob("*.json"))),
        node_range=[min(nodes), max(nodes)], parameter_cells=len(changes),
        rmse_lower=sum(bool(row["long_rmse"] < row["short_rmse"]) for row in changes),
    )
    (output / "AUDIT.json").write_text(json.dumps(audit, indent=2) + "\n")
    (output / "RMSE_CHANGE.json").write_text(json.dumps(changes, indent=2) + "\n")
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()
