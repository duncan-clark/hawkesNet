"""Same-window ordinary Hawkes and Poisson timing benchmarks for saved paths.

This is a timing recovery/sensitivity comparison, not held-out, predictive or
causal evidence. Every available primary cell is retained; finite sample gains
are in-sample likelihood differences. There is no network mark contribution in
any displayed score. All fits use a single persistent exact R/C++ timing server.

Run ``python timing_benchmarks.py --input pilot`` or ``--input main``. Missing or
partially written cells are skipped and reported; rerunning adds newly completed
cells. Existing rows are reused only when the cell and path files are unchanged.
"""
from pathlib import Path
import argparse
import csv
import hashlib
import json
import math
import os
import time
import numpy as np
from run_study import Timing, spec
from scipy.optimize import minimize


FIELDS = ['family', 'generating_model', 'rep', 'horizon', 'n',
          'primary_timing_ll', 'hawkes_ll', 'poisson_ll', 'mu', 'K', 'beta',
          'poisson_mu', 'convergence', 'optimizer_success', 'bound',
          'boundary_parameters', 'maxgrad', 'primary_minus_hawkes',
          'primary_minus_poisson', 'hawkes_minus_poisson', 'seconds',
          'primary_converged', 'primary_status', 'status', 'optimizer_message',
          'cell_sha256', 'path_size', 'path_mtime_ns']


def key(row):
    return (str(row['family']), str(row['generating_model']), int(row['rep']),
            float(row['horizon']))


def prefix_timing(path, T):
    """Load only the timing arrays, avoiding dense network-mark caches."""
    times = path['times']
    n = int(np.searchsorted(times, T, side='left'))
    out = {name: path[name][:n] for name in ('times', 'sources', 'trigger_degree')}
    out['initial_degree'] = path['initial_degree']
    out['cp'] = path['cp'][:n + 1]
    end = int(out['cp'][-1])
    out['cu'], out['degree'] = path['cu'][:end], path['degree'][:end]
    # The provider's unused mark cache is a one-column placeholder here.
    for k in ['ha','hd','ya','yd']:out[k]=np.zeros((n,1),dtype=np.int32)
    out['fe']=np.array([],dtype=int);out['anchor_logpmf']=np.zeros(n)
    out['births']=np.zeros(n,dtype=np.int32);out['node_count']=np.full(n,len(out['initial_degree']),dtype=np.int32)
    return out


def fit_benchmark(timing, data, T, cell):
    began = time.perf_counter()
    n = len(data['times'])
    timing.load(data, T)
    nt = 3 + (cell['model'] != 'M0') + (cell['model'] == 'M2')
    primary = (float(timing.evaluate(np.asarray(cell['x'][:nt]), cell['model'])['loglik'])
               if 'x' in cell else float('nan'))
    poisson_mu = n / T
    poisson = n * math.log(poisson_mu) - n if n else 0.
    bounds = spec('PA', 'M0')[2][:3]
    lower, upper = np.array(bounds).T
    cache = {}

    def objective(x):
        k = tuple(x)
        if k not in cache:
            value = timing.evaluate(x, 'M0')
            cache.clear()
            cache[k] = (-float(value['loglik']), -np.asarray(value['gradient']))
        return cache[k]

    # Prespecified starts depend on observed event frequency, never generating truth.
    base_mu = max(.7 * n / T, .05)
    starts = [np.log([base_mu, .15, .8]), np.log([base_mu, .6, 2.])]
    attempts = [minimize(objective, np.clip(s, lower, upper), jac=True, method='L-BFGS-B',
                         bounds=bounds, options=dict(maxiter=1000, ftol=1e-12,
                         gtol=1e-6, maxls=40, maxcor=15)) for s in starts]
    fit = min(attempts, key=lambda f: f.fun)
    _, gradient = objective(fit.x)
    projected = gradient.copy()
    at_bound = np.minimum(fit.x - lower, upper - fit.x) < 1e-4
    projected[(fit.x <= lower + 1e-6) & (gradient > 0)] = 0.
    projected[(fit.x >= upper - 1e-6) & (gradient < 0)] = 0.
    maxgrad = float(np.max(np.abs(projected)))
    converged = bool(np.isfinite(fit.fun) and maxgrad < .02)
    params = np.exp(fit.x)
    hawkes = -float(fit.fun)
    return dict(n=n, primary_timing_ll=primary, hawkes_ll=hawkes, poisson_ll=poisson,
                mu=float(params[0]), K=float(params[1]), beta=float(params[2]),
                poisson_mu=poisson_mu, convergence=converged,
                optimizer_success=bool(fit.success), bound=bool(np.any(at_bound)),
                boundary_parameters=';'.join(np.array(['mu', 'K', 'beta'])[at_bound]),
                maxgrad=maxgrad, primary_minus_hawkes=primary - hawkes,
                primary_minus_poisson=primary - poisson, hawkes_minus_poisson=hawkes - poisson,
                seconds=time.perf_counter() - began,
                primary_converged=cell.get('converged', False), primary_status=cell.get('status', ''),
                status='converged' if converged else 'optimization_check_failed',
                optimizer_message=str(fit.message))


def save_rows(file, rows):
    temporary = file.with_suffix(file.suffix + '.tmp')
    with temporary.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows[k] for k in sorted(rows))
    os.replace(temporary, file)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True, help='Directory containing saved paths and primary cell JSON')
    parser.add_argument('--output', default='timing_benchmarks.csv', help='CSV filename, relative to input unless absolute')
    parser.add_argument('--limit', type=int, default=None, help='Maximum new/revised cells this invocation')
    parser.add_argument('--recompute', action='store_true', help='Recompute even unchanged successful benchmarks')
    args = parser.parse_args()
    directory = Path(args.input).resolve()
    if not directory.is_dir():
        raise FileNotFoundError(directory)
    output = Path(args.output)
    if not output.is_absolute():
        output = directory / output
    rows = {}
    if output.exists():
        with output.open() as handle:
            for row in csv.DictReader(handle):
                rows[key(row)] = row
    files = sorted(directory.glob('*_T*.json'))
    started = time.perf_counter()
    completed, reused, unavailable, errors = 0, 0, [], []
    timing = None
    current_path, loaded = None, None
    try:
        for file in files:
            if args.limit is not None and completed >= args.limit:
                break
            try:
                contents = file.read_bytes()
                cell = json.loads(contents)
                identity = dict(family=cell['family'], generating_model=cell['model'],
                                rep=int(cell['replicate']), horizon=float(cell['horizon']))
                path = directory / f'{cell["family"]}_{cell["model"]}_{cell["replicate"]:03d}_path.npz'
                stat = path.stat()
                digest = hashlib.sha256(contents).hexdigest()
            except (OSError, ValueError, KeyError, TypeError) as error:
                unavailable.append(dict(file=file.name, reason=str(error)))
                continue
            k = key(identity)
            previous = rows.get(k, {})
            unchanged = (previous.get('cell_sha256') == digest and
                         str(previous.get('path_size')) == str(stat.st_size) and
                         str(previous.get('path_mtime_ns')) == str(stat.st_mtime_ns))
            if not args.recompute and unchanged and previous.get('status') == 'converged':
                reused += 1
                continue
            try:
                if timing is None:
                    timing = Timing()
                if path != current_path:
                    with np.load(path, allow_pickle=False) as archive:
                        loaded = {name: archive[name] for name in
                                  ('times', 'sources', 'initial_degree', 'trigger_degree', 'cu', 'degree', 'cp')}
                    current_path = path
                data = prefix_timing(loaded, identity['horizon'])
                if cell.get('n_events') is not None and int(cell['n_events']) != len(data['times']):
                    raise ValueError('Saved cell count does not match its deterministic path prefix')
                result = fit_benchmark(timing, data, identity['horizon'], cell)
            except Exception as error:
                result = dict(status='exception', optimizer_message=str(error), convergence=False,
                              primary_status=cell.get('status', ''), primary_converged=cell.get('converged', False))
                errors.append(dict(file=file.name, reason=str(error)))
            rows[k] = dict(identity, **result, cell_sha256=digest,
                           path_size=stat.st_size, path_mtime_ns=stat.st_mtime_ns)
            completed += 1
            save_rows(output, rows)
            if completed % 25 == 0:
                print(f'Completed {completed} new benchmark cells ({reused} unchanged reused)', flush=True)
    finally:
        if timing is not None:
            timing.close()
    save_rows(output, rows)
    report = dict(purpose='In-sample timing recovery/sensitivity benchmarks, not predictive or causal evidence',
                  input=str(directory), output=str(output), existing_primary_cells=len(files),
                  new_or_revised_cells=completed, unchanged_reused=reused, total_benchmark_rows=len(rows),
                  unavailable=unavailable, errors=errors, elapsed_seconds=time.perf_counter() - started,
                  timing_models=['same primary M0/M1/M2 parameters', 'ordinary untyped Hawkes', 'constant Poisson MLE'],
                  penalty=0, holdout=False, baseline='constant; no seasonal effects', deadtime=0,
                  optimizer='L-BFGS-B, exact analytic gradient, two prespecified nontruth starts',
                  bounds_natural=dict(mu=[1e-4, 30], K=[1e-5, 15], beta=[.001, 15]),
                  source_constant='Mark terms, including the history-dependent anchor law, excluded from every timing score',
                  convergence='finite objective and max absolute projected analytic gradient below .02; optimizer flag also reported')
    output.with_suffix('.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
