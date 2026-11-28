"""Resolve dependency episodes against the available publication history."""
import collections
import sqlite3
import datetime as dt
import bisect
import json
import gzip
import csv
from .batches import required_major, major_node, START, END
from .warehouse import version_key
BASE = set('R base compiler datasets graphics grDevices grid methods parallel splines stats stats4 tcltk tools translations utils'.split())
RMAJORS = [('2000-02-29', 1), ('2004-10-04', 2), ('2013-04-03', 3), ('2020-04-24', 4)]
SOURCES = ['https://stat.ethz.ch/pipermail/r-announce/2000/000127.html', 'https://stat.ethz.ch/pipermail/r-announce/2004/000427.html', 'https://stat.ethz.ch/pipermail/r-announce/2013/000561.html', 'https://journal.r-project.org/news/RJ-2020-2-core/', 'https://search.r-project.org/CRAN/refmans/sessioninfo/html/package_info.html']

def resolve_history(db, output):
    c = sqlite3.connect(db.as_uri() + '?mode=ro', uri=True)
    c.row_factory = sqlite3.Row
    raw = collections.defaultdict(dict)
    mapping = collections.Counter()
    same = 0
    for r in c.execute("select * from dependencies where kind in ('Depends','Imports')"):
        if r['source_package'] == r['target_package']:
            same += 1
            continue
        (major, status) = required_major(r['constraint_raw'])
        mapping[status] += 1
        # Keep the strongest available major across Depends and Imports.
        prev = raw[r['release_id']].get(r['target_package'])
        if prev is None or (major is not None and (prev[0] is None or major > prev[0])):
            raw[r['release_id']][r['target_package']] = (major, status, r['constraint_raw'])
    releases = []
    quarantine = 0
    index = collections.defaultdict(list)
    for row in c.execute('select * from releases order by epoch,package,release_id'):
        r = dict(row)
        v = version_key(r['version']) if r['version'] else None
        if r['epoch'] is None or r['epoch'] < 852076800 or r['epoch'] >= END or (r['date_source'] != 'Date/Publication') or (v is None):
            quarantine += 1
            continue
        releases.append((r, v))
        index[r['package']].append((r['epoch'], v, r['version']))
    c.close()
    lookup = {}
    first_publication = {}
    for (r, v) in releases:
        first_publication.setdefault(major_node(r['package'], v[0]), r['epoch'])
    for (package, entries) in index.items():
        times = []
        best = []
        last = None
        for (epoch, v, version) in entries:
            if last is None or v > last[0]:
                last = (v, version, epoch)
            times.append(epoch)
            best.append(last)
        lookup[package] = (times, best)
    rtimes = [dt.datetime.fromisoformat(d).replace(tzinfo=dt.timezone.utc).timestamp() + 86400 for (d, m) in RMAJORS]

    def latest(package, epoch):
        if package in BASE:
            i = bisect.bisect_right(rtimes, epoch) - 1
            return (RMAJORS[i][1], f'{RMAJORS[i][1]}.0.0', rtimes[i], 'official_R_major_history') if i >= 0 else None
        if package not in lookup:
            return None
        (times, best) = lookup[package]
        i = bisect.bisect_right(times, epoch) - 1
        if i < 0:
            return None
        (v, version, publication) = best[i]
        return (v[0], version, publication, 'warehouse_asof_max_version')
    events = []
    deps = {}
    prior = {}
    assigned = {}
    seen_packages = set()
    seen_sources = set()
    counts = collections.Counter()
    decisions = []
    excluded = []
    stats = collections.Counter()
    for (r, v) in releases:
        package = r['package']
        source = major_node(package, v[0])
        old = assigned.get(source, {})
        now = {}
        after = {}
        for (target, (explicit, status, constraint)) in raw[r['release_id']].items():
            mode = ('explicit', explicit) if explicit is not None else ('imputed', None)
            # Retain the assigned target until the declaration starts a new episode.
            if target in old and old[target][0] == mode:
                node = old[target][1]
                stats['retained_assignment'] += 1
            elif explicit is not None:
                node = major_node(target, explicit)
                stats['explicit_assignments'] += 1
            else:
                result = latest(target, r['epoch'])
                node = major_node(target, result[0]) if result else None
                decisions.append(dict(
                    release_id=r['release_id'], source=source, target=target, epoch=r['epoch'],
                    constraint=constraint, status=status, assigned=node,
                    version=result[1] if result else None,
                    version_epoch=result[2] if result else None,
                    provenance=result[3] if result else 'unresolved',
                ))
                stats['resolved_assignments' if result else 'unresolved_assignments'] += 1
            unavailable = node is not None and first_publication.get(node, float('inf')) > r['epoch']
            if unavailable:
                excluded.append(dict(release_id=r['release_id'], source=source, target=target, epoch=r['epoch'], constraint=constraint, reason='target_major_has_no_observed_publication_at_episode_start'))
                stats['unpublished_target_episodes'] += 1
                node = None
            now[target] = (mode, node)
            if node is None and (not unavailable):
                excluded.append(dict(release_id=r['release_id'], source=source, target=target, epoch=r['epoch'], constraint=constraint, reason='unresolved_or_previously_excluded_dependency_episode'))
            if node is not None:
                after[0, node] = ''
        assigned[source] = now
        deps[r['release_id']] = after
        e = dict(r)
        e.update(base_package=package, package=source, major=v[0])
        new = source not in seen_sources
        e['type'] = 'new_package' if package not in seen_packages else 'new_major' if new else 'dependency_update'
        e['first_source_publication'] = new
        if new or prior.get(source, {}) != after:
            events.append(e)
            if START <= r['epoch'] < END:
                counts[e['type']] += 1
        prior[source] = after
        seen_sources.add(source)
        seen_packages.add(package)
    audit = dict(
        mapping_counts=dict(mapping), self_package_declarations_excluded=same,
        quarantined_or_outside_history=quarantine, qualifying_releases_2020_2025=dict(counts),
        resolution_counts=dict(stats), excluded_declaration_rows=len(excluded),
        excluded_target_counts=dict(collections.Counter(row['target'] for row in excluded)),
        publication_backed_nodes_only=True, official_sources=SOURCES,
    )
    for (name, rows) in [('version_assignments', decisions), ('excluded_dependencies', excluded)]:
        with gzip.open(output / (name + '.csv.gz'), 'wt', newline='') as f:
            if rows:
                w = csv.DictWriter(f, fieldnames=rows[0])
                w.writeheader()
                w.writerows(rows)
    assert all(('@unspecified' not in node for ds in deps.values() for (_, node) in ds))
    assert all((r['version_epoch'] <= r['epoch'] for r in decisions if r['assigned']))
    (output / 'version_resolution.json').write_text(json.dumps(audit, indent=2) + '\n')
    return (events, deps, audit)
