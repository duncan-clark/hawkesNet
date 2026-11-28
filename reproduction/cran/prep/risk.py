"""Sparse, predictable package-family risk sets for unordered release batches."""
import collections
import json

import numpy as np

from .batches import START, END
from .marks import YEAR

def reach(out, inc, u):
    """Distinct one-step and exactly-two-step neighbours, excluding self."""

    def counts(adj):
        direct = adj[u] - {u}
        second = set().union(*(adj[v] for v in direct)) if direct else set()
        return (len(direct), len(second - direct - {u}))
    (i, j) = counts(inc)
    (k, l) = counts(out)
    return np.log1p([i, k, j, l])

def write_risk_sets(output, events, batches, deps):
    recent_edits = collections.deque()
    history_ptr = [0]
    history_family = []
    history_count = []
    first_publication = {e['package']: e['epoch'] for e in events if e['first_source_publication']}
    names = sorted({e['base_package'] for e in events})
    ix = {v: i for (i, v) in enumerate(names)}
    out = collections.defaultdict(set)
    inc = collections.defaultdict(set)
    arcs = collections.Counter()
    state = {}
    nodes = set()
    families = set()
    major_count = collections.Counter()
    last = {}
    features = {}
    initial = None
    changes = []
    ptr = [0]
    selected = []
    sptr = [0]
    times = []
    newcounts = []

    def row(u):
        return [u, last[u], *features[u]]
    for (epoch, batch) in batches:
        if epoch >= END:
            break
        final = {e['package']: e for e in batch}
        final = {s: e for (s, e) in final.items() if s not in nodes or state[s] != deps[e['release_id']]}
        if not final:
            continue
        born_families = [e['base_package'] for (s, e) in final.items() if s not in nodes]
        if epoch >= START:
            assert len(born_families) == len(set(born_families)), 'Multiple major births within one family need an extended birth law'
        if initial is None and epoch >= START:
            initial = [row(u) for u in sorted(families)]
        scored = epoch >= START
        while recent_edits and recent_edits[0][0] < epoch - 7 * 86400:
            recent_edits.popleft()
        if scored:
            # Count earlier edit-bearing family-hours along current pre-bin arcs.
            counts = collections.Counter()
            for (_, upstream) in recent_edits:
                counts.update(inc[upstream])
            for (family, count) in sorted(counts.items()):
                history_family.append(family)
                history_count.append(count)
            history_ptr.append(len(history_family))
            times.append((epoch - START) / YEAR)
            nnew = 0
            newmajor = set()
            for (s, e) in final.items():
                u = ix[e['base_package']]
                if u not in families:
                    nnew += 1
                elif s not in nodes:
                    assert u not in newmajor, 'Multiple new majors of one family in a batch'
                    newmajor.add(u)
                    selected.append([u, 0, 1])
                else:
                    selected.append([u, 1, major_count[u]])
            newcounts.append(nnew)
            sptr.append(len(selected))
        touched = set()
        delta = collections.Counter()
        newfamilies = set()
        edited = set()
        for (s, e) in final.items():
            u = ix[e['base_package']]
            if u not in families:
                newfamilies.add(u)
            if s not in nodes:
                last[u] = max(last.get(u, -np.inf), (first_publication[s] - START) / YEAR)
                major_count[u] += 1
                touched.add(u)
            before = state.get(s, {})
            after = deps[e['release_id']]
            if before != after:
                edited.add(u)
            for (_, v) in before.keys() - after.keys():
                delta[u, ix[v.rsplit('@', 1)[0]]] -= 1
            for (_, v) in after.keys() - before.keys():
                delta[u, ix[v.rsplit('@', 1)[0]]] += 1
            state[s] = after
            nodes.add(s)
        recent_edits.extend(((epoch, family) for family in edited))
        families.update(newfamilies)
        for ((u, v), d) in delta.items():
            if u == v:
                continue
            old = arcs[u, v]
            arcs[u, v] += d
            assert arcs[u, v] >= 0
            if bool(old) == bool(arcs[u, v]):
                continue
            touched.update({u, v} | inc[u] | out[v])
            if arcs[u, v]:
                out[u].add(v)
                inc[v].add(u)
            else:
                out[u].discard(v)
                inc[v].discard(u)
            touched.update(inc[u] | out[v])
        touched.update(newfamilies)
        for u in sorted(touched):
            assert u in families, 'Target publication absent from replay'
            features[u] = reach(out, inc, u)
            if scored:
                changes.append(row(u))
        if scored:
            ptr.append(len(changes))
    np.savez_compressed(
        output / 'risk_sets.npz', initial=np.asarray(initial), changes=np.asarray(changes),
        change_ptr=np.asarray(ptr, dtype=np.int64), selected=np.asarray(selected, dtype=np.int64),
        selected_ptr=np.asarray(sptr, dtype=np.int64), time=np.asarray(times),
        new_count=np.asarray(newcounts),
    )
    (output / 'families.json').write_text(json.dumps(names) + '\n')
    np.savez_compressed(
        output / 'upstream_edit_history.npz', ptr=np.asarray(history_ptr, dtype=np.int64),
        family=np.asarray(history_family, dtype=np.int64),
        count=np.asarray(history_count, dtype=np.int64),
    )
