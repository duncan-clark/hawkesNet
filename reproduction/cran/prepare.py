"""Build the paper's UTC-hour CRAN cache in a fresh local work directory."""

import argparse
import datetime as dt
import itertools
import json
from pathlib import Path
import subprocess
import tempfile

from prep.batches import END, ORIGIN, START, write_batches, write_csv
from prep.exposure import write_exposure
from prep.features import write_features
from prep.marks import write_marks
from prep.personnel import write_personnel_metadata
from prep.resolve import resolve_history
from prep.risk import write_risk_sets
from prep.warehouse import build_warehouse, digest
from publication.counts import write_counts


PAPER_WAREHOUSE_SHA256 = "677ed2ecdec220c9ab04af82ceb56a814d4b50f286e66b9c3f21ef2ed670440a"
PAPER_SNAPSHOT_SHA256 = {
    "PACKAGES.gz": "0de5db7730bd74e76c9b69609e335b42b81d841e63d2371bf6313d34ab35a77d",
    "archive_index.html": "175aea44e5e024ee6f0cc17e83d7e8abee23c06ea357962df98e60c949feabd6",
    "crandb_allall.json": "3b6c702cde24ee41314d49f3fae5b399b5281132833b9104b4f1daff43c22ab3",
}


def aggregate(events, dependencies, width):
    """Compare each line's last declaration in a UTC bin with its prior graph state."""
    previous = {}
    for hour, rows in itertools.groupby(events, key=lambda release: int(release["epoch"] // width)):
        retained = []
        for line, release in {release["package"]: release for release in rows}.items():
            targets = dependencies[release["release_id"]]
            if line not in previous or previous[line] != targets:
                retained.append(release)
                previous[line] = targets
        if retained:
            yield hour * width, sorted(retained, key=lambda release: release["epoch"])


def write_snapshots(output, batches, dependencies):
    graph = {}
    snapshot_dates = sorted([*(f"{year}-12-31" for year in range(2018, 2026)), "2019-03-31"])
    updates = iter(batches)
    next_batch = next(updates, None)
    counts = {}
    for date in snapshot_dates:
        cutoff = (dt.datetime.fromisoformat(date).replace(tzinfo=dt.timezone.utc)
                  + dt.timedelta(days=1)).timestamp()
        while next_batch is not None and next_batch[0] < cutoff:
            for release in next_batch[1]:
                source = release["package"]
                graph[source] = dependencies[release["release_id"]]
            next_batch = next(updates, None)
        edges = sorted((source, target, "Dependency")
                       for source, targets in graph.items() for _, target in targets)
        names = set(graph) | {target for _, target, _ in edges}
        write_csv(output / f"{date}_nodes.csv.gz", ["node"], ((name,) for name in sorted(names)))
        write_csv(output / f"{date}_edges.csv.gz", ["source", "target", "layer"], edges)
        counts[date] = {"vertices": len(names), "edges": len(edges)}
    return counts


def check_input(path, sha256, allow_other):
    if not path.is_file():
        raise FileNotFoundError(path)
    record = digest(path)
    if record["sha256"] != sha256 and not allow_other:
        raise ValueError(f"{path} differs from the paper snapshot; use --allow-other-snapshot for a new data run")
    return record


def prepare(args):
    inputs = args.inputs.resolve(strict=True)
    work = args.work.resolve()
    raw = inputs / "raw"
    handed_warehouse = inputs / "cran_history.sqlite"
    raw_metadata = raw / "crandb_allall.json"
    personnel = args.personnel.resolve(strict=True) if args.personnel else None
    if inputs == work:
        raise ValueError("Use different input and work directories")
    manifest = {"inputs": []}
    if not handed_warehouse.is_file():
        for name, expected in PAPER_SNAPSHOT_SHA256.items():
            manifest["inputs"].append(check_input(raw / name, expected, args.allow_other_snapshot))
    else:
        manifest["inputs"].append(check_input(handed_warehouse, PAPER_WAREHOUSE_SHA256,
                                              args.allow_other_snapshot))
        if not personnel:
            manifest["inputs"].append(check_input(raw_metadata, PAPER_SNAPSHOT_SHA256[raw_metadata.name],
                                                  args.allow_other_snapshot))
    if personnel:
        manifest["inputs"].append(digest(personnel))
    else:
        subprocess.run(["Rscript", "--vanilla", "-e",
                        'stopifnot(requireNamespace("stringi", quietly = TRUE))'], check=True)
    work.mkdir(parents=True, exist_ok=True)
    width = args.minutes * 60
    cache = work / f"bin_{args.minutes}"
    if (cache / "manifest.json").is_file():
        raise ValueError(f"Complete cache already exists at {cache}")
    if cache.exists():
        raise ValueError(f"Incomplete cache at {cache}; use a fresh work directory")
    warehouse = work / "cran_history.sqlite"
    warehouse_manifest = work / "warehouse_source.json"
    source = manifest["inputs"][:1 if handed_warehouse.is_file() else len(PAPER_SNAPSHOT_SHA256)]
    if warehouse.is_file():
        if warehouse_manifest.is_file():
            saved = json.loads(warehouse_manifest.read_text())
            if saved != {"source": source, "warehouse": digest(warehouse)}:
                raise ValueError("The existing work warehouse came from different inputs")
        elif handed_warehouse.is_file() and warehouse.samefile(handed_warehouse):
            pass
        else:
            raise ValueError("Use a work directory with a matching prepared warehouse")
    elif handed_warehouse.is_file():
        warehouse.symlink_to(handed_warehouse)
    else:
        build_warehouse(raw, work)
    warehouse_manifest.write_text(json.dumps({"source": source, "warehouse": digest(warehouse)},
                                             indent=2) + "\n")

    cache.mkdir()
    marks = cache / "marks"
    risk = cache / "actor_selection"
    features = cache / "cs_popularity_20260924"
    exposure = cache / "excitation_exploration_20260923" / "family_source_package"
    pairs = cache / "cs2_paired_20260924"
    snapshots = cache / "summaries"
    for path in (marks, risk, features, exposure, pairs, snapshots):
        path.mkdir(parents=True)
    print("Resolving package-major dependency episodes", flush=True)
    events, dependencies, audit = resolve_history(warehouse, cache)
    write_counts(cache / "publication_counts.csv", events, dependencies, ORIGIN, END)
    batches = list(aggregate(events, dependencies, width))
    manifest["updates_2019"] = sum(ORIGIN <= epoch < START for epoch, _ in batches)
    manifest["updates_2020_2025"] = sum(START <= epoch < END for epoch, _ in batches)
    manifest["snapshots"] = write_snapshots(snapshots, batches, dependencies)
    if not args.allow_other_snapshot and width == 3600:
        assert (manifest["updates_2019"], manifest["updates_2020_2025"]) == (2497, 15292)
        assert manifest["snapshots"]["2019-12-31"] == {"vertices": 21214, "edges": 68006}
        assert manifest["snapshots"]["2025-12-31"] == {"vertices": 38316, "edges": 168648}
    write_batches(cache, events, dependencies, audit, batches, width)
    write_exposure(cache, exposure, batches, dependencies)
    write_risk_sets(risk, events, batches, dependencies)
    write_marks(marks, batches, dependencies)
    write_features(cache, features, batches, dependencies)
    with (marks / "batch_payloads.jsonl").open() as payloads:
        groups = [{"batch": batch, "source": source["package"]}
                  for batch, row in enumerate(payloads) for source in json.loads(row)["sources"]]
    (pairs / "groups.json").write_text(json.dumps(groups) + "\n")
    personnel_path = work / "personnel.rds"
    if personnel and not personnel_path.is_file():
        personnel_path.symlink_to(personnel)
    elif not personnel_path.is_file():
        with tempfile.TemporaryDirectory(dir=work) as temp:
            metadata = Path(temp) / "personnel.csv"
            write_personnel_metadata(warehouse, raw_metadata, metadata)
            subprocess.run(["Rscript", "--vanilla", str(Path(__file__).with_name("personnel.R")),
                            str(metadata), str(personnel_path)], check=True)
    (cache / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"Prepared {manifest['updates_2020_2025']} fitted updates in {cache}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path, help="Directory containing raw/ or the paper warehouse")
    parser.add_argument("work", type=Path, help="New output directory for local caches")
    parser.add_argument("--minutes", type=int, choices=(10, 60, 180, 720, 1440),
                        default=60, help="UTC bin width (default 60)")
    parser.add_argument("--personnel", type=Path, help="Use an existing integer-ID personnel history RDS")
    parser.add_argument("--allow-other-snapshot", action="store_true", help="Allow inputs that differ from the paper")
    prepare(parser.parse_args())
