"""Major-line nodes and minimum-required-major edges; raw warehouse read only."""
import csv
import datetime as dt
import gzip
import json
import re

import numpy as np

from .warehouse import version_key
DAY = 86400.0
ORIGIN = dt.datetime(2019, 1, 1, tzinfo=dt.timezone.utc).timestamp()
START = dt.datetime(2020, 1, 1, tzinfo=dt.timezone.utc).timestamp()
END = dt.datetime(2026, 1, 1, tzinfo=dt.timezone.utc).timestamp()
KINDS = ('Dependency',)


def major_node(package, major):
    return f"{package}@{(major if major is not None else 'unspecified')}"

def required_major(raw):
    s = re.sub('<U\\+([0-9a-fA-F]{4,6})>', lambda m: chr(int(m.group(1), 16)), raw or '').strip()
    if s in ('', '*'):
        return (None, 'unversioned')
    tokens = re.findall('(>=|<=|==|=|>|<)\\s*([0-9]+(?:[.-][0-9]+)*)', s)
    if not tokens:
        return (None, 'unparsed')
    rest = re.sub('(>=|<=|==|=|>|<)\\s*([0-9]+(?:[.-][0-9]+)*)', '', s)
    if rest.strip(' (),;\t\n'):
        return (None, 'unparsed')
    lower = [version_key(v) for (op, v) in tokens if op in ('>=', '>', '=', '==')]
    if not lower:
        return (None, 'upper_bound_only')
    return (max(lower)[0], 'minimum_required_major')

def write_csv(path, header, rows):
    with gzip.open(path, 'wt', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)

def write_batches(output, events, deps, audit, batches, width):

    def write(name, header, rows):
        write_csv(output / (name + '.csv.gz'), header, rows)
    names = sorted({e['package'] for e in events} | {t for e in events for (k, t) in deps[e['release_id']]})
    ix = {p: i for (i, p) in enumerate(names)}
    degree = np.zeros(len(names), dtype=np.int64)
    state = {}
    outgoing = {}
    seen = set()
    published = set()
    initial = None
    rows = []
    tr = []
    ch = []
    members = []
    payloads = []
    positive = []
    cancelled = 0
    known_boundary_first_publications = 0
    for (start, batch) in batches:
        final = {e['package']: e for e in batch}
        newnames = (set(final) | {t for e in batch for (k, t) in deps[e['release_id']]}) - seen
        updates = []
        for (p, e) in sorted(final.items()):
            before = state.get(p, {})
            after = deps[e['release_id']]
            if before != after:
                updates.append(dict(
                    package=p,
                    before=sorted((KINDS[k], t, v) for (k, t), v in before.items()),
                    after=sorted((KINDS[k], t, v) for (k, t), v in after.items()),
                ))
            state[p] = after
        for (p, e) in final.items():
            if p in seen and p not in published:
                known_boundary_first_publications += 1
        published.update(final)
        if not updates and (not newnames):
            cancelled += 1
            continue
        if initial is None and start >= ORIGIN:
            initial = degree.copy()
        seen.update(newnames)
        old = {}
        for (p, e) in final.items():
            u = ix[p]
            after = {ix[t] for (k, t) in deps[e['release_id']]}
            before = outgoing.get(u, set())
            for v in before ^ after:
                old.setdefault(v, int(degree[v]))
                degree[v] += 1 if v in after else -1
            outgoing[u] = after
        if ORIGIN <= start < END:
            bid = len(rows)
            year = dt.datetime.fromtimestamp(start, dt.timezone.utc).year
            rows.append([bid, (start - ORIGIN) / DAY, 0, len(batch), len(final), year])
            for (v, prev) in sorted(old.items()):
                if degree[v] != prev:
                    ch.append([bid, v, int(degree[v])])
            for p in sorted(final):
                d = int(degree[ix[p]])
                tr.append([bid, ix[p], 0, 1 / len(final), d])
                if start >= START and d > 0:
                    positive.append(d)
            for e in batch:
                members.append([bid, e['release_id'], ix[e['package']], e['package'], e['version'], e['type'], e['epoch'], e['precision']])
            releases = [
                dict(package=e['package'], base_package=e['base_package'],
                     release_type=e['type'], version=e['version'])
                for e in batch
            ]
            payloads.append(dict(
                batch=bid, time=(start - ORIGIN) / DAY, births=sorted(newnames),
                updates=updates, releases=releases, node_only=not updates,
                boundary_births=sorted(newnames - set(final)),
            ))
    assert initial is not None and np.all(degree >= 0)
    scale = float(np.quantile(positive, 0.75, method='median_unbiased')) if positive else 1.0
    write('batches', ['batch', 'time', 'type', 'releases', 'packages', 'year'], rows)
    write('triggers', ['batch', 'package', 'source', 'weight', 'degree'], tr)
    write('degree_changes', ['batch', 'package', 'degree'], ch)
    write('members', ['batch', 'release_id', 'package_id', 'package', 'version', 'release_type', 'epoch', 'precision'], members)
    write('packages', ['package', 'name', 'initial_degree'], [(i, p, int(initial[i])) for (i, p) in enumerate(names)])
    with (output / 'marks.jsonl').open('w') as stream:
        for row in payloads:
            stream.write(json.dumps(row) + '\n')
    design = dict(
        batch_seconds=width, time_origin='2019-01-01 UTC', time_unit='day',
        degree_scale=scale, timing_batches=len(rows), packages=len(names),
        cancelled_endpoint_batches=cancelled,
        known_boundary_first_publications=known_boundary_first_publications,
        counts_by_year={
            str(year): dict(
                batches=sum(row[-1] == year for row in rows),
                node_only=sum(item['node_only'] for item, row in zip(payloads, rows)
                              if row[-1] == year),
                births=sum(len(item['births']) for item, row in zip(payloads, rows)
                           if row[-1] == year),
            ) for year in range(2019, 2026)
        },
        audit=audit,
    )
    (output / 'DESIGN.json').write_text(json.dumps(design, indent=2) + '\n')
