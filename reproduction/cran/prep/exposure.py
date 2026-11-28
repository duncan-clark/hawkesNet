"""Build the distinct downstream-family degrees used by the timing model."""

from collections import Counter
import csv
import gzip

import numpy as np

from .batches import DAY, END, ORIGIN, write_csv


def read_csv(root, name):
    with gzip.open(root / (name + ".csv.gz"), "rt") as stream:
        return list(csv.DictReader(stream))


def write_exposure(cache, output, batches, dependencies):
    packages = read_csv(cache, "packages")
    events = read_csv(cache, "batches")
    triggers = iter(read_csv(cache, "triggers"))
    names = [row["name"] for row in packages]
    node_ids = {name: index for index, name in enumerate(names)}
    families = sorted({name.rsplit("@", 1)[0] for name in names})
    family_ids = {name: index for index, name in enumerate(families)}
    family = np.asarray([family_ids[name.rsplit("@", 1)[0]] for name in names])

    references = Counter()
    degree = np.zeros(len(names), dtype=np.int64)
    family_degree = np.zeros(len(families), dtype=np.int64)
    state = {}
    initial = None
    trigger_rows, change_rows = [], []
    batch_index = 0
    for epoch, releases in batches:
        if epoch >= END:
            break
        if initial is None and epoch >= ORIGIN:
            initial = family_degree.copy()
            np.testing.assert_array_equal(degree, [int(row["initial_degree"]) for row in packages])
        previous = {}
        for release in releases:
            source = node_ids[release["package"]]
            source_family = family[source]
            after = {node_ids[target] for _, target in dependencies[release["release_id"]]}
            before = state.get(source, set())
            for target in before ^ after:
                change = 1 if target in after else -1
                degree[target] += change
                target_family = family[target]
                key = source_family, target_family
                old = references[key]
                new = old + change
                assert new >= 0
                if bool(old) != bool(new):
                    previous.setdefault(target_family, int(family_degree[target_family]))
                    family_degree[target_family] += 1 if new else -1
                if new:
                    references[key] = new
                else:
                    del references[key]
            state[source] = after
        if epoch < ORIGIN:
            continue
        assert abs(float(events[batch_index]["time"]) - (epoch - ORIGIN) / DAY) < 1e-10
        for target_family, old in sorted(previous.items()):
            if family_degree[target_family] != old:
                change_rows.append([batch_index, target_family, family_degree[target_family]])
        for source_name in sorted(release["package"] for release in releases):
            source = node_ids[source_name]
            source_family = family[source]
            original = next(triggers)
            assert int(original["batch"]) == batch_index and int(original["package"]) == source
            assert int(original["degree"]) == degree[source]
            trigger_rows.append([batch_index, source_family, int(original["source"]),
                                 float(original["weight"]), family_degree[source_family]])
        batch_index += 1
    assert initial is not None and batch_index == len(events) and next(triggers, None) is None

    # Deduplicate the family arcs directly and verify their final in-degrees.
    distinct = [set() for _ in families]
    for source, targets in state.items():
        for target in targets:
            distinct[family[target]].add(family[source])
    np.testing.assert_array_equal(family_degree, [len(sources) for sources in distinct])
    write_csv(output / "packages.csv.gz", ["package", "name", "initial_degree"],
              [(index, name, initial[index]) for index, name in enumerate(families)])
    write_csv(output / "triggers.csv.gz", ["batch", "package", "source", "weight", "degree"],
              trigger_rows)
    write_csv(output / "degree_changes.csv.gz", ["batch", "package", "degree"], change_rows)
