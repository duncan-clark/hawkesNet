"""Write directed edit arrays and sparse candidate caches for the update likelihood."""
import collections
import datetime as dt
import json
import numpy as np
from .batches import START, END
YEAR = 365.25 * 86400

def triangle_linear(source, target, out, inc):
    if source == target:
        return 0
    return len(out[source] & out[target]) + len(inc[source] & inc[target]) + len(out[source] & inc[target])

def write_marks(output, batches, deps):
    state = {}
    birth = {}
    degree = collections.Counter()
    outs = collections.defaultdict(set)
    ins = collections.defaultdict(set)
    arrays = collections.defaultdict(list)
    records = []
    initial = None
    payload = (output / 'batch_payloads.jsonl').open('w')
    motif_file = (output / 'motif_candidates.bin').open('wb')
    motif_offsets = [0]
    birth_ids = {}
    birth_values = []
    motif_codes = {}
    for (identifier, (start, batch)) in enumerate(batches, 1):
        if start >= END:
            break
        final = {r['package']: r for r in batch}
        sources = sorted(final)
        newnames = set(sources)
        for r in batch:
            newnames.update((t for (k, t) in deps[r['release_id']]))
        newnames -= birth.keys()
        if not newnames and (not any((state.get(source, {}) != deps[final[source]['release_id']] for source in sources))):
            continue
        if start >= START and initial is None:
            initial = [(degree[p], birth[p]) for p in sorted(birth)]
        bid = len(records)
        for name in sorted(newnames):
            birth[name] = (start - START) / YEAR
            birth_ids[name] = len(birth_values)
            birth_values.append(birth[name])
            if start >= START:
                arrays['update_batch'].append(bid)
                arrays['update_birth'].append(birth[name])
                arrays['update_old_degree'].append(-1)
                arrays['update_new_degree'].append(0)
                arrays['update_multiplicity'].append(1)
                arrays['update_kind'].append(-1)
        year = dt.datetime.fromtimestamp(start, dt.timezone.utc).year
        scored = START <= start < END
        if start >= START:
            records.append(dict(batch_id=identifier, epoch=start, year=year, sources=len(sources), releases=len(batch), births=len(newnames), scored=scored))
            payload.write(json.dumps(dict(batch_id=identifier, epoch=start, birth_identities=sorted(newnames), sources=[dict(package=s, version=final[s]['version'], before=sorted(((k, t, v) for ((k, t), v) in state.get(s, {}).items())), after=sorted(((k, t, v) for ((k, t), v) in deps[final[s]['release_id']].items()))) for s in sources])) + '\n')
        if scored:
            for source in sources:
                before = state.get(source, {})
                after = deps[final[source]['release_id']]
                group = len(arrays['group_batch'])
                arrays['group_batch'].append(bid)
                arrays['group_outdegree'].append([len(before)])
                arrays['group_has_existing'].append(bool(before))
                arrays['group_has_addition'].append(len(birth) - 1 > len(before))
                arrays['group_source_degree'].append([degree[source]])
                arrays['group_source_birth'].append(birth[source])
                motif_rows = []
                counts = collections.Counter()
                for w in outs[source]:
                    counts.update(ins[w])
                    counts.update(outs[w])
                for w in ins[source]:
                    counts.update(outs[w])
                cycles = collections.Counter()
                for w in ins[source]:
                    cycles.update(ins[w])
                counts.pop(source, None)
                cycles.pop(source, None)
                dout = len(before)
                for target in counts.keys() | cycles.keys():
                    if (0, target) not in before:
                        d = degree[target]
                        tri = counts[target]
                        cyc = cycles[target]
                        assert max(d, dout, tri, cyc) < 65536
                        code = d << 48 | dout << 32 | tri << 16 | cyc
                        sid = motif_codes.setdefault(code, len(motif_codes))
                        motif_rows.append((sid, birth_ids[target]))
                if motif_rows:
                    np.asarray(motif_rows, dtype=np.uint32).tofile(motif_file)
                motif_offsets.append(motif_offsets[-1] + len(motif_rows))
                for ((kind, target), value) in before.items():
                    outcome = 1 if (kind, target) not in after else 2 if value != after[kind, target] else 0
                    arrays['existing_group'].append(group)
                    arrays['existing_degree'].append(degree[target])
                    arrays['existing_birth'].append(birth[target])
                    arrays['existing_outcome'].append(outcome)
                    arrays['existing_triangle'].append(triangle_linear(source, target, outs, ins))
                    arrays['existing_outdegree'].append(len(before))
                    arrays['existing_cycle'].append(0 if source == target else len(ins[source] & outs[target]))
                for (kind, target) in after.keys() - before.keys():
                    arrays['added_group'].append(group)
                    arrays['added_degree'].append(degree[target])
                    arrays['added_birth'].append(birth[target])
                    arrays['added_triangle'].append(triangle_linear(source, target, outs, ins))
                    arrays['added_outdegree'].append(len(before))
                    arrays['added_cycle'].append(0 if source == target else len(ins[source] & outs[target]))
        changes = collections.Counter()
        for source in sources:
            before = state.get(source, {})
            after = deps[final[source]['release_id']]
            for (kind, target) in before.keys() - after.keys():
                changes[kind, target] -= 1
                if source != target:
                    outs[source].discard(target)
                    ins[target].discard(source)
            for (kind, target) in after.keys() - before.keys():
                changes[kind, target] += 1
                if source != target:
                    outs[source].add(target)
                    ins[target].add(source)
            state[source] = after
        for ((kind, target), delta) in changes.items():
            old = degree[target]
            degree[target] += delta
            assert degree[target] >= 0
            if start >= START and delta:
                arrays['update_batch'].append(bid + 1)
                arrays['update_birth'].append(birth[target])
                arrays['update_old_degree'].append(old)
                arrays['update_new_degree'].append(degree[target])
                arrays['update_multiplicity'].append(1)
                arrays['update_kind'].append(kind)
        if start >= START and len(records) % 2000 == 0:
            print(f"batches={len(records)} groups={len(arrays['group_batch'])}", flush=True)
    payload.close()
    motif_file.close()
    np.save(output / 'motif_codes.npy', np.asarray(list(motif_codes), dtype=np.uint64))
    np.savez(output / 'motif_index.npz', offsets=np.asarray(motif_offsets, dtype=np.int64), birth=np.asarray(birth_values))
    arrays['initial_degree'] = [r[0] for r in initial]
    arrays['initial_birth'] = [r[1] for r in initial]
    for name in list(arrays):
        arrays[name] = np.asarray(arrays[name], dtype=np.float64 if 'birth' in name else np.int64)
    np.savez_compressed(output / 'broad_arrays.npz', **arrays)
    (output / 'batches.json').write_text(json.dumps(records) + '\n')
    print('Wrote directed candidate features for', len(records), 'updates', flush=True)
