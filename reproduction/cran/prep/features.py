"""Sparse candidate and observed indicators for copying and migration."""

from collections import defaultdict
import json

import numpy as np

from .batches import END, START
from .marks import YEAR, triangle_linear


def split_major(node):
    family, major = node.rsplit("@", 1)
    return family, int(major)


def write_features(cache, output, batches, dependencies):
    records = json.loads((cache / "marks/batches.json").read_text())
    with np.load(cache / "marks/broad_arrays.npz") as archive:
        arrays = {name: archive["added_" + name]
                  for name in ("group", "degree", "birth", "outdegree", "triangle", "cycle")}
        groups = len(archive["group_batch"])
    observed = np.zeros((len(arrays["group"]), 2))
    offsets = np.r_[0, np.cumsum(np.bincount(arrays["group"], minlength=groups))]

    state, birth = {}, {}
    outgoing, incoming = defaultdict(set), defaultdict(set)
    nodes_by_family, published = defaultdict(set), defaultdict(dict)
    group_ids, features, flags = [], [], []
    batch_index = group = 0

    def feature(source, target):
        return (len(incoming[target]), birth[target], len(outgoing[source]),
                triangle_linear(source, target, outgoing, incoming),
                len(incoming[source] & outgoing[target]))

    for epoch, rows in batches:
        if epoch >= END:
            break
        final = {release["package"]: dependencies[release["release_id"]] for release in rows}
        new_nodes = (set(final) | {target for targets in final.values() for _, target in targets}) - birth.keys()
        retained = new_nodes or any(state.get(line, {}) != targets for line, targets in final.items())
        if not retained:
            continue
        for node in sorted(new_nodes):
            birth[node] = (epoch - START) / YEAR
            nodes_by_family[split_major(node)[0]].add(node)
        if epoch >= START:
            record = records[batch_index]
            assert record["epoch"] == epoch and record["births"] == len(new_nodes)
            for source, after in sorted(final.items()):
                before = state.get(source, {})
                family, major = split_major(source)
                lower = [version for version in published[family] if version < major]
                predecessor = published[family][max(lower)] if lower else None
                copied = {target for _, target in state.get(predecessor, {})} if not before else set()
                old = defaultdict(list)
                for _, target in before:
                    target_family, previous = split_major(target)
                    old[target_family].append(previous)
                candidates = copied.union(*(nodes_by_family[key] for key in old))
                candidates.difference_update(target for _, target in before)
                candidates.discard(source)

                def indicators(target):
                    package, version = split_major(target)
                    return (int(any(previous < version for previous in old[package])),
                            int(target in copied))

                for target in sorted(candidates):
                    flag = indicators(target)
                    if any(flag):
                        group_ids.append(group)
                        features.append(feature(source, target))
                        flags.append(flag)

                # A score row need not be unique. Preserve the archived
                # ordering convention when matching such rows to edit flags.
                observed_by_feature = defaultdict(list)
                for _, target in after.keys() - before.keys():
                    observed_by_feature[feature(source, target)].append(indicators(target))
                for values in observed_by_feature.values():
                    values.sort()
                for index in range(offsets[group], offsets[group + 1]):
                    key = tuple(arrays[name][index] for name in
                                ("degree", "birth", "outdegree", "triangle", "cycle"))
                    observed[index] = observed_by_feature[key].pop()
                assert all(not values for values in observed_by_feature.values())
                group += 1
            batch_index += 1

        for source, after in final.items():
            before = state.get(source, {})
            for _, target in before.keys() - after.keys():
                outgoing[source].discard(target)
                incoming[target].discard(source)
            for _, target in after.keys() - before.keys():
                outgoing[source].add(target)
                incoming[target].add(source)
            state[source] = after
            family, major = split_major(source)
            published[family][major] = source

    assert batch_index == len(records) and group == groups
    np.savez_compressed(output / "directed_features.npz",
                        group=np.asarray(group_ids, dtype=np.int64),
                        features=np.asarray(features, dtype=float).reshape(-1, 5),
                        flags=np.asarray(flags, dtype=float).reshape(-1, 2),
                        selected_flags=observed)
