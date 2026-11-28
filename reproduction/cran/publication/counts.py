"""Count recorded dependency edits and edit-bearing releases by UTC second."""
import csv
from collections import Counter


def write_counts(output, events, dependencies, origin, end):
    """Replay declarations at native publication times using the resolved major lines."""
    previous = {}
    publications = Counter()
    edits = Counter()
    identities = set()
    for release in events:
        epoch = release["epoch"]
        if epoch >= end:
            break
        package = release["package"]
        release_id = release["release_id"]
        current = dependencies[release_id].keys()
        old = previous.get(package, set())
        previous[package] = current
        if epoch < origin or current == old:
            continue
        if release_id in identities:
            raise ValueError(f"Duplicate publication {release_id}")
        identities.add(release_id)
        second = round(epoch - origin)
        publications[second] += 1
        edits[second] += len(current ^ old)

    with output.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("second", "pubs", "edits"))
        writer.writerows((second, publications[second], edits[second])
                         for second in sorted(publications))
