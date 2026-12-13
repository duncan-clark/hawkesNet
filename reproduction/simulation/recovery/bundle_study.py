"""Section 6.1 and Table S2: analyse the PA–M0 paths saved by run_study.py."""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import minimize
from scipy.stats import chi2, norm

from engine import zvalue
from run_study import spec
from summarize_full import write_csv


WIDTHS = (0.01, 0.1)
OFFSET_SEED = 6112026
GAMMA_LIMIT = 3
WIDE_LIMIT = 8
LR_CUTOFF = chi2.ppf(0.95, 1)
WALD_CUTOFF = norm.ppf(0.975)


def edge_changes(path):
    """Recover signed edits from the saved post-update degrees.

    Each block in cu/degree lists the distinct other endpoints, then the
    anchor. Each other endpoint gains or loses exactly one edge. Births
    already have initial degree zero and never count as separate events.
    """
    blocks = path["cp"]
    ends = blocks[1:] - 1
    counts = np.diff(blocks) - 1
    nodes, degrees = path["cu"], path["degree"]
    if (blocks[0] != 0 or blocks[-1] != len(nodes) or len(nodes) != len(degrees)
            or np.any(counts < 1) or not np.array_equal(nodes[ends], path["sources"])
            or not np.array_equal(degrees[ends], path["trigger_degree"])):
        raise ValueError("Invalid anchor records in the recovery path")

    previous = path["initial_degree"].tolist()
    changes = np.empty(len(nodes), dtype=int)
    for i, (node, degree) in enumerate(zip(nodes.tolist(), degrees.tolist())):
        changes[i] = degree - previous[node]
        previous[node] = degree
    edits = np.delete(changes, ends)
    starts = np.r_[0, np.cumsum(counts)[:-1]]
    additions = np.add.reduceat(edits == 1, starts)
    deletions = np.add.reduceat(edits == -1, starts)
    if (not np.array_equal(additions + deletions, counts)
            or not np.array_equal(additions - deletions, changes[ends])
            or not np.array_equal(additions, path["ya"].sum(axis=1))
            or not np.array_equal(deletions, path["yd"].sum(axis=1))):
        raise ValueError("Replayed edits disagree with the saved recovery path")
    return counts, edits


def spread(times, horizon, degrees, counts, edits, offsets, width):
    """Break ties without changing the order of updates or losing terminal edits."""
    gaps = np.diff(times, append=horizon)
    edit_times = np.repeat(times, counts) + offsets * np.repeat(np.minimum(width, gaps), counts)
    order = np.argsort(edit_times)
    edit_times = edit_times[order]
    if np.any(np.diff(edit_times) <= 0) or edit_times[-1] >= horizon:
        raise ValueError("Spread times must be distinct and inside the observation window")

    # Work backwards from each observed final anchor degree. The partial
    # sum minus its value at the end of the bundle cancels all earlier edits.
    partial = np.cumsum(edits[order])
    end = np.cumsum(counts) - 1
    post_edit = partial + np.repeat(degrees - partial[end], counts)
    return edit_times, zvalue(post_edit)


def timing_objective(times, counts, indicator, horizon):
    """Negative timing log-likelihood and gradient in log(mu), log(K,beta) pairs, gamma_B."""
    gaps = np.diff(times, prepend=0.)
    remaining = horizon - times

    def evaluate(x):
        mu = np.exp(x[0])
        jumps = counts * np.exp(x[-1] * indicator)
        intensity = np.full(len(times), mu)
        derivatives = np.zeros((len(x), len(times)))
        derivatives[0] = mu
        integral = mu * horizon
        gradient = np.zeros_like(x)
        gradient[0] = integral

        for k in range(1, len(x) - 1, 2):
            height, rate = np.exp(x[k:k + 2])
            decay = np.exp(-rate * gaps[1:])
            # Solve h[i] = decay[i-1] * (h[i-1] + height * jumps[i-1]) and its
            # derivatives in linear time. All tied edits see the same h[i].
            bands = np.zeros((2, len(times)))
            bands[0] = 1.
            bands[1, :-1] = -decay
            rhs = np.zeros((len(times), 2))
            rhs[1:, 0] = decay * height * jumps[:-1]
            rhs[1:, 1] = rhs[1:, 0] * indicator[:-1]
            h, dg = solve_banded((1, 0), bands, rhs, check_finite=False).T
            intensity += h
            derivatives[k] = h
            derivatives[k + 1] = solve_banded((1, 0), bands, -rate * gaps * h, check_finite=False)
            derivatives[-1] += dg

            # Integrate through T, including the censored final interval.
            tail = np.exp(-rate * remaining)
            masses = (height / rate) * jumps * (1 - tail)
            integral += masses.sum()
            gradient[k] = masses.sum()
            gradient[k + 1] = (height * jumps * remaining * tail).sum() - gradient[k]
            gradient[-1] += (masses * indicator).sum()

        gradient -= np.sum(derivatives * (counts / intensity), axis=1)
        return integral - np.sum(counts * np.log(intensity)), gradient

    return evaluate


def optimise(objective, starts, bounds, n):
    def scaled(x):
        value, gradient = objective(x)
        return value / n, gradient / n

    fits = [minimize(scaled, x, jac=True, method="L-BFGS-B", bounds=bounds,
                     options=dict(maxiter=500, gtol=2e-9, ftol=2e-14, maxls=60, maxcor=15))
            for x in starts]
    fit = min(fits, key=lambda r: r.fun)
    lower, upper = np.array(bounds).T
    score = fit.jac * n
    score[(fit.x <= lower + 1e-8) & (score > 0)] = 0
    score[(fit.x >= upper - 1e-8) & (score < 0)] = 0
    fit.projected = np.max(np.abs(score))
    if not np.isfinite(fit.fun) or not fit.projected < 0.02:
        raise RuntimeError(f"Timing fit failed: {fit.message}, projected score {fit.projected}")
    fit.distance = np.minimum(fit.x - lower, upper - fit.x)
    fit.interior = bool(fit.distance.min() > 1e-4)
    fit.loglik = -n * fit.fun
    return fit


def wald_se(objective, fit):
    """Withhold Wald inference at a bound or with unstable observed information."""
    if not fit.interior:
        return np.nan
    steps = 2e-4 * np.maximum(1., np.abs(fit.x))
    hessian = np.column_stack([
        (objective(fit.x + dx)[1] - objective(fit.x - dx)[1]) / (2 * step)
        for dx, step in zip(np.diag(steps), steps)
    ])
    info = (hessian + hessian.T) / 2
    eigen = np.linalg.eigvalsh(info)
    if eigen[0] <= 1e-7 or eigen[-1] / eigen[0] >= 1e10:
        return np.nan
    return np.sqrt(np.linalg.inv(info)[-1, -1])


def compare(times, counts, indicator, horizon, width=None, limit=GAMMA_LIMIT):
    full = timing_objective(times, counts, indicator, horizon)

    def null(x):
        value, gradient = full(np.append(x, 0.))
        return value, gradient[:-1]

    n = counts.sum()
    bounds = spec("PA", "M0")[2][:3]
    if width is None:
        starts = [np.log([.7 * n / horizon, k, b])
                  for k, b in [(.15, .8), (.6, 2.), (.01, .05), (.8, 12.)]]
    else:
        # Both hypotheses allow a fast component for the short artificial gaps.
        bounds += [np.log([1e-5, 1e5]), np.log([.001, 1e5])]
        starts = [np.log([.25 * n / horizon, k, b, .7 * fast / width, fast / width])
                  for k, b, fast in [(.15, .8, 2.), (.4, 2., 4.), (.05, .2, 6.)]]
    m0 = optimise(null, starts, bounds, n)
    starts1 = [np.append(m0.x, 0.)]
    starts1.extend(np.append(x, g) for x, g in zip(starts, [.2, -.2, .4, -.5]))
    m1 = optimise(full, starts1, bounds + [(-limit, limit)], n)
    lr = 2 * (m1.loglik - m0.loglik)
    if lr < -1e-5:
        raise RuntimeError("M1 failed to reach its nested M0 log-likelihood")
    se = wald_se(full, m1)
    gamma = m1.x[-1]
    return dict(limit=limit, gamma=gamma, ll0=m0.loglik, ll1=m1.loglik, lr=max(lr, 0.),
                reject=int(lr > LR_CUTOFF), gamma_bound=int(m1.distance[-1] <= 1e-6),
                interior=int(m1.interior),
                se=se, wald=int(abs(gamma) > WALD_CUTOFF * se) if np.isfinite(se) else None,
                projected=max(m0.projected, m1.projected))


def path_means(times, counts, indicator):
    # Group the *next* size and waiting time by the current post-update degree.
    result = dict(n=len(times), edits=counts.sum())
    for z in (0, 1):
        select = indicator[:-1] == z
        result[f"wait{z}"] = np.diff(times)[select].mean() if select.any() else np.nan
        result[f"next_size{z}"] = counts[1:][select].mean() if select.any() else np.nan
    return result


def analyse_path(job):
    source, rep, horizon = job
    with np.load(source, allow_pickle=False) as path:
        seed = int(path["seed"])
        if (path["horizon"] != horizon or path["repeat_probability"] != .9
                or seed != 30260926 + rep):
            raise ValueError(f"Incorrect recovery design, horizon or seed in {source}")
        times, degrees = path["times"], path["trigger_degree"]
        if (len(times) < 2 or len(times) != len(degrees) or not np.isfinite(times).all()
                or times[0] < 0 or times[-1] >= horizon or np.any(np.diff(times) <= 0)):
            raise ValueError(f"Invalid update times in {source}")
        counts, edits = edge_changes(path)

    z = zvalue(degrees)
    means = dict(rep=rep, seed=seed, **path_means(times, counts, z))
    fits = []

    def add(name, *args, **kwargs):
        fits.append(dict(rep=rep, seed=seed, analysis=name, **compare(*args, **kwargs)))

    add("updates", times, np.ones_like(counts), z, horizon)
    add("tied", times, counts, z, horizon)
    add("tied", times, counts, z, horizon, limit=WIDE_LIMIT)
    # Use the same within-update permutations for both widths.
    offsets = np.random.default_rng([seed, OFFSET_SEED]).random(len(edits))
    for width in WIDTHS:
        t, post = spread(times, horizon, degrees, counts, edits, offsets, width)
        add(f"w{width}", t, np.ones(len(t)), post, horizon, width=width)
    return fits, means


def summarise(fits):
    """Keep the sensitivity check separate from the four Table S2 rows."""
    primary = [row for row in fits if row["limit"] == GAMMA_LIMIT]
    summary = []
    for name in dict.fromkeys(row["analysis"] for row in primary):
        rows = [row for row in primary if row["analysis"] == name]
        wald = [row["wald"] for row in rows if row["wald"] is not None]
        summary.append(dict(
            analysis=name, paths=len(rows), median_gamma=np.median([r["gamma"] for r in rows]),
            on_bound=sum(r["gamma_bound"] for r in rows),
            lr_rejections=sum(r["reject"] for r in rows),
            wald_rejections=sum(wald), wald_available=len(wald),
            lr_interior=sum(r["reject"] for r in rows if r["interior"]),
        ))
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path, help="Recovery path directory")
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    replicates, horizon = (1, 40) if args.smoke else (100, 1600)
    jobs = [(args.input / f"PA_M0_{i:03d}_path.npz", i, horizon)
            for i in range(1, replicates + 1)]
    for source, _, _ in jobs:
        if not source.is_file():
            parser.error(f"Missing {source}. Supply saved PA–M0 recovery paths with --input.")

    fits, means = [], []
    with ProcessPoolExecutor(max_workers=min(args.workers, replicates)) as pool:
        for rows, stats in pool.map(analyse_path, jobs):
            fits.extend(rows)
            means.append(stats)

    decisions = {(r["rep"], r["limit"]): r["reject"] for r in fits if r["analysis"] == "tied"}
    changed = sum(decisions[i, GAMMA_LIMIT] != decisions[i, WIDE_LIMIT] for _, i, _ in jobs)
    manifest = dict(
        paths=replicates, horizon=horizon, threshold=3, repeat_probability=.9,
        widths=WIDTHS, offset_seed=OFFSET_SEED, gamma_limit=GAMMA_LIMIT,
        tied_sensitivity_limit=WIDE_LIMIT, tied_lr_decisions_changed=changed,
        lr_cutoff=LR_CUTOFF, wald_cutoff=WALD_CUTOFF,
    )
    averages = {key: np.mean([m[key] for m in means])
                for key in ("n", "edits", "wait0", "wait1", "next_size0", "next_size1")}
    args.output.mkdir(parents=True, exist_ok=True)
    write_csv(args.output / "bundle_fits.csv", fits)
    write_csv(args.output / "bundle_summary.csv", summarise(fits))
    write_csv(args.output / "bundle_path_means.csv", means)
    write_csv(args.output / "bundle_means.csv", [averages])
    (args.output / "bundle_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"Section 6.1 used {replicates} PA–M0 path(s). "
          f"Widening the bound changed {changed} LR decisions.")


if __name__ == "__main__":
    main()
