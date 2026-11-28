"""Repeat the score, Wald and likelihood-ratio comparison under the PA law."""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.stats import chi2, norm

from engine import TRUTH, simulate
from run_study import Timing


def fit_timing(timing, model, horizon, event_count, nested_start=None):
    feedback = int(model[1])
    bounds = [tuple(np.log(interval)) for interval in [(1e-4, 30), (1e-5, 15), (.001, 15)]]
    bounds.extend([(-8, 8)] * feedback)
    rate = max(.05, .7 * event_count / horizon)
    starts = [
        np.r_[np.log([rate, .15, .8]), [.2, .1][:feedback]],
        np.r_[np.log([rate, .6, 2]), [-.3, 0.][:feedback]],
    ]
    if nested_start is not None:
        starts.append(nested_start)

    def objective(parameters):
        evaluation = timing.evaluate(parameters, model)
        return -evaluation["loglik"], -np.array(evaluation["gradient"])

    fits = [
        minimize(objective, start, jac=True, method="L-BFGS-B", bounds=bounds,
                 options={"maxiter": 600, "ftol": 1e-13, "gtol": 1e-6})
        for start in starts
    ]
    return min(fits, key=lambda fit: fit.fun)


def threshold_crossings(path):
    degree = path["initial_degree"].copy()
    memory = np.zeros(len(degree))
    last = np.zeros(len(degree))
    crossings = 0
    kernel_weight = 0.
    for i, time in enumerate(path["times"]):
        indices = slice(path["cp"][i], path["cp"][i + 1])
        nodes = path["cu"][indices]
        next_degree = path["degree"][indices]
        changed = nodes[(degree[nodes] >= 3) != (next_degree >= 3)]
        crossings += len(changed)
        kernel_weight += np.sum(memory[changed] * np.exp(last[changed] - time))
        degree[nodes] = next_degree
        source = path["sources"][i]
        memory[source] = 1 + memory[source] * np.exp(last[source] - time)
        last[source] = time
    return crossings, kernel_weight


def feedback_statistics(timing, m1, m2):
    at_null = np.r_[m1.x, 0.]
    steps = np.eye(len(at_null)) * 1e-5
    intensity_gradients = []
    for step in steps:
        plus = timing.evaluate(at_null + step, "M2", details=True)
        minus = timing.evaluate(at_null - step, "M2", details=True)
        intensity_gradients.append((np.log(plus["intensity"]) - np.log(minus["intensity"])) / 2e-5)
    gradients = np.array(intensity_gradients).T
    null_fit, *_ = np.linalg.lstsq(gradients[:, :-1], gradients[:, -1], rcond=None)
    efficient = gradients[:, -1] - gradients[:, :-1] @ null_fit
    information = float(efficient @ efficient)
    delta = np.r_[np.zeros(len(m1.x)), 1e-4]
    score = (timing.evaluate(at_null + delta, "M2")["loglik"] -
             timing.evaluate(at_null - delta, "M2")["loglik"]) / 2e-4
    predicted = 1 / np.sqrt(information) if information > 0 else np.inf

    def derivative(parameters):
        return np.array(timing.evaluate(parameters, "M2")["gradient"])

    observed = -np.column_stack([(derivative(m2.x + step) - derivative(m2.x - step)) / 2e-5
                                 for step in steps])
    observed = (observed + observed.T) / 2
    try:
        np.linalg.cholesky(observed)
        wald_se = np.sqrt(np.linalg.solve(observed, np.eye(len(m2.x)))[-1, -1])
    except np.linalg.LinAlgError:
        wald_se = np.nan
    normal_critical = norm.ppf(.975)
    return {
        "predicted_se": predicted,
        "estimate": m2.x[-1],
        "wald_se": wald_se,
        "reject_score": information > 0 and abs(score) > normal_critical / predicted,
        "reject_wald": np.isfinite(wald_se) and abs(m2.x[-1]) > normal_critical * wald_se,
        "reject_lr": 2 * (m1.fun - m2.fun) > chi2.ppf(.95, 1),
        "m1_converged": m1.success,
        "m2_converged": m2.success,
    }


def summarize(cell):
    predicted = np.array([row["predicted_se"] for row in cell])
    estimates = np.array([row["estimate"] for row in cell])
    wald = np.array([row["wald_se"] for row in cell])
    median = np.median(estimates)
    return {
        "anchors": cell[0]["anchors"],
        "gamma_delta": cell[0]["gamma_delta"],
        "replicates": len(cell),
        "mean_events": np.mean([row["events"] for row in cell]),
        "mean_crossings": np.mean([row["crossings"] for row in cell]),
        "predicted_low": np.quantile(predicted, .25),
        "predicted_median": np.quantile(predicted, .5),
        "predicted_high": np.quantile(predicted, .75),
        "estimate_median": median,
        "estimate_robust_sd": 1.4826 * np.median(abs(estimates - median)),
        "wald_median": np.median(wald[np.isfinite(wald)]) if np.any(np.isfinite(wald)) else np.nan,
        "wald_count": np.isfinite(wald).sum(),
        "score_rejection": np.mean([row["reject_score"] for row in cell]),
        "wald_rejection": np.mean([row["reject_wald"] for row in cell]),
        "lr_rejection": np.mean([row["reject_lr"] for row in cell]),
    }


def write_csv(path, rows):
    with path.open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    horizon = 15 if args.smoke else 400
    replicates = 1 if args.smoke else 100
    timing = Timing()
    fits, summaries = [], []
    try:
        for design, repeat in enumerate([.9, 0.]):
            for scenario, effect in enumerate([0., 1.2]):
                cell = []
                for replicate in range(1, replicates + 1):
                    seed = 27114100 + 1000 * design + 100 * scenario + replicate
                    truth = dict(TRUTH, gamma_change=effect)
                    path = simulate("PA", "M2", truth, horizon, seed, repeat_probability=repeat)
                    timing.load(path, horizon)
                    event_count = len(path["times"])
                    m1 = fit_timing(timing, "M1", horizon, event_count)
                    m2 = fit_timing(timing, "M2", horizon, event_count, np.r_[m1.x, 0.])
                    crossings, weight = threshold_crossings(path)
                    cell.append(dict(anchors="uniform" if design else "repeated",
                                     gamma_delta=effect, replicate=replicate, events=event_count,
                                     crossings=crossings, crossing_kernel_weight=weight,
                                     **feedback_statistics(timing, m1, m2)))
                fits.extend(cell)
                summaries.append(summarize(cell))
    finally:
        timing.close()
    write_csv(args.output / "score_fits.csv", fits)
    write_csv(args.output / "score_summary.csv", summaries)


if __name__ == "__main__":
    main()
