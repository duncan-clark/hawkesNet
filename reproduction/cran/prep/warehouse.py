"""Build whole-registry CRAN version/dependency ledgers from cached public metadata.

CRANdb's /-/allall includes archived projects; official PACKAGES and Archive
inventories independently audit coverage. Stream one project at a time.
"""
from __future__ import annotations
import collections
import datetime as dt
import gzip
import hashlib
import html.parser
import json
import re
import sqlite3

KINDS = ("Depends", "Imports", "LinkingTo", "Suggests", "Enhances")


def iter_json_map(path):
    decoder = json.JSONDecoder()
    with path.open(encoding="utf8") as stream:
        buf, pos, eof = "", 0, False
        def refill():
            nonlocal buf, pos, eof
            block = stream.read(1 << 20)
            buf, pos = buf[pos:] + block, 0
            eof = not block
        refill()
        while True:
            while pos < len(buf) and (buf[pos].isspace() or buf[pos] in "{,"):
                pos += 1
            if pos == len(buf):
                if eof:
                    raise ValueError("Truncated top-level JSON")
                refill()
                continue
            if buf[pos] == "}":
                break
            start = pos
            try:
                key, end = decoder.raw_decode(buf, pos)
                pos = end
                while pos < len(buf) and (buf[pos].isspace() or buf[pos] == ":"):
                    pos += 1
                value, pos = decoder.raw_decode(buf, pos)
            except json.JSONDecodeError:
                pos = start
                if eof:
                    raise
                refill()
                continue
            yield key, value


def read_dcf(text):
    current, key = {}, None
    for line in text.splitlines() + [""]:
        if not line.strip():
            if current:
                yield current
                current, key = {}, None
        elif line[0].isspace() and key:
            current[key] += " " + line.strip()
        elif ":" in line:
            key, val = line.split(":", 1)
            current[key] = val.strip()


class Links(html.parser.HTMLParser):
    def __init__(self):
        super().__init__()
        self.names = set()
    def handle_starttag(self, tag, attrs):
        for key, val in attrs:
            if tag == "a" and key == "href" and re.fullmatch(r"[A-Za-z][A-Za-z0-9.]+/", val or ""):
                self.names.add(val[:-1])


def date_value(value):
    if not isinstance(value, str) or not value:
        return None
    value = value.strip().replace(" UTC", "+00:00").replace(" GMT", "+00:00").replace("Z", "+00:00")
    try:
        parsed = dt.datetime.fromisoformat(value)
        return parsed.replace(tzinfo=parsed.tzinfo or dt.timezone.utc).timestamp()
    except ValueError:
        return None


def version_key(version):
    if re.fullmatch(r"[0-9]+(?:[.-][0-9]+)*", version):
        return tuple(int(x) for x in re.split(r"[.-]", version))
    return None


def release_type(previous, current):
    a, b = version_key(previous or ""), version_key(current)
    if not a:
        return "new" if not previous else "other"
    if not b:
        return "other"
    width = max(3, len(a), len(b))
    a, b = a + (0,) * (width-len(a)), b + (0,) * (width-len(b))
    if b < a:
        return "backport_or_version_reversal"
    if b[0] != a[0]:
        return "major"
    if b[1] != a[1]:
        return "minor"
    return "patch"


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return {"path": path.name, "bytes": path.stat().st_size, "sha256": h.hexdigest()}


def build_warehouse(raw, output):
    current = {r["Package"]: r for r in read_dcf(gzip.decompress((raw / "PACKAGES.gz").read_bytes()).decode())}
    parser = Links()
    parser.feed((raw / "archive_index.html").read_text())
    archive = parser.names
    tmp = output / "cran_history.building.sqlite"
    if tmp.exists():
        tmp.unlink()
    c = sqlite3.connect(tmp)
    c.executescript("""
      CREATE TABLE packages(package TEXT PRIMARY KEY, current_official INTEGER, archive_directory INTEGER,
        crandb_archived INTEGER, latest_version TEXT, archive_epoch REAL, timeline_json TEXT);
      CREATE TABLE releases(release_id INTEGER PRIMARY KEY, package TEXT, version TEXT, epoch REAL,
        date_source TEXT, precision TEXT, publication_raw TEXT, normalized_date_raw TEXT,
        date_discrepancy_seconds REAL, maintainer_hash TEXT, release_type TEXT,
        needs_compilation TEXT, license TEXT, metadata_fields_json TEXT);
      CREATE TABLE dependencies(release_id INTEGER, source_package TEXT, target_package TEXT,
        kind TEXT, constraint_raw TEXT, optional INTEGER);
      CREATE TABLE marks(release_id INTEGER PRIMARY KEY, previous_release_id INTEGER,
        additions_json TEXT, removals_json TEXT, constraint_changes_json TEXT,
        n_additions INTEGER, n_removals INTEGER, n_constraint_changes INTEGER);
      CREATE TABLE inventory(package TEXT PRIMARY KEY,current_official INTEGER,archive_directory INTEGER,in_crandb INTEGER);
    """)
    names, releases, dep_count, mismatches = set(), 0, 0, []
    years, precision_counts, kind_counts, types = collections.Counter(), collections.Counter(), collections.Counter(), collections.Counter()
    minimum, maximum = float("inf"), float("-inf")
    for name, document in iter_json_map(raw / "crandb_allall.json"):
        if not isinstance(document, dict) or not isinstance(document.get("versions"), dict):
            continue
        names.add(name)
        timeline = document.get("timeline") or {}
        c.execute("INSERT INTO packages VALUES(?,?,?,?,?,?,?)", (name, int(name in current), int(name in archive), int(document.get("archived", False)), document.get("latest"), date_value(timeline.get("archived")), json.dumps(timeline)))
        records = []
        for number, meta in document["versions"].items():
            if not isinstance(meta, dict):
                continue
            pub, normalized = meta.get("Date/Publication"), meta.get("date")
            pub_epoch, norm_epoch = date_value(pub), date_value(normalized)
            if pub_epoch is not None and re.search(r"(?:UTC|GMT|Z|[+-][0-9]{2}:?[0-9]{2})$", pub or "") and re.search(r"\d:\d", pub or ""):
                epoch, source, precision = pub_epoch, "Date/Publication", "explicit_timezone_seconds"
            elif pub_epoch is not None:
                epoch, source, precision = pub_epoch, "Date/Publication", "naive_publication_assumed_UTC"
            else:
                epoch = norm_epoch or date_value(timeline.get(number))
                source, precision = "crandb_normalized_or_timeline", "derived_timestamp_uncertain"
            delta = None if pub_epoch is None or norm_epoch is None else norm_epoch-pub_epoch
            if delta and len(mismatches) < 30:
                mismatches.append({"package": name, "version": number, "publication": pub, "normalized": normalized, "difference_seconds": delta})
            maintainer = re.sub(r"\s+", " ", str(meta.get("Maintainer", ""))).strip().lower()
            maintainer_hash = hashlib.sha256(maintainer.encode()).hexdigest()[:20] if maintainer else None
            deps = {}
            for kind in KINDS:
                val = meta.get(kind)
                if isinstance(val, dict):
                    for target, constraint in val.items():
                        deps[(kind, target)] = str(constraint)
                elif val and isinstance(val, str):
                    for part in val.split(","):
                        match = re.fullmatch(r"\s*([A-Za-z][A-Za-z0-9.]*)\s*(?:\((.*?)\))?\s*", part)
                        if match:
                            deps[(kind, match.group(1))] = match.group(2) or "*"
                        else:
                            raise ValueError((name, number, kind, val))
            records.append((epoch, number, meta, pub, normalized, delta, maintainer_hash, source, precision, deps))
        records.sort(key=lambda r: (r[0] is None, r[0] or 0, version_key(r[1]) or (), r[1]))
        previous_number, previous_id, previous_deps = None, None, {}
        for epoch, number, meta, pub, normalized, delta, maintainer_hash, source, precision, deps in records:
            releases += 1
            rtype = release_type(previous_number, number)
            retained = {key: meta[key] for key in ("Package", "Version", "Date", "Packaged", "crandb_file_date", "Repository", "OS_type", "SystemRequirements", "Additional_repositories") if key in meta}
            c.execute("INSERT INTO releases VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?)", (releases, name, number, epoch, source, precision, pub, normalized, delta, maintainer_hash, rtype, meta.get("NeedsCompilation"), meta.get("License"), json.dumps(retained)))
            c.executemany("INSERT INTO dependencies VALUES(?,?,?,?,?,?)", ((releases, name, target, kind, constraint, int(kind in ("Suggests", "Enhances"))) for (kind, target),constraint in deps.items()))
            adds = [[kind,target,deps[(kind,target)]] for kind,target in sorted(deps.keys()-previous_deps.keys())]
            removes = [[kind,target,previous_deps[(kind,target)]] for kind,target in sorted(previous_deps.keys()-deps.keys())]
            changes = [[kind,target,previous_deps[(kind,target)],deps[(kind,target)]] for kind,target in sorted(deps.keys()&previous_deps.keys()) if deps[(kind,target)] != previous_deps[(kind,target)]]
            c.execute("INSERT INTO marks VALUES(?,?,?,?,?,?,?,?)", (releases, previous_id, json.dumps(adds), json.dumps(removes), json.dumps(changes), len(adds), len(removes), len(changes)))
            previous_number, previous_id, previous_deps = number, releases, deps
            dep_count += len(deps)
            kind_counts.update(kind for kind,target in deps)
            precision_counts[precision] += 1
            types[rtype] += 1
            if epoch is not None:
                years[dt.datetime.fromtimestamp(epoch, dt.timezone.utc).year] += 1
                minimum, maximum = min(minimum,epoch), max(maximum,epoch)
        if len(names) % 1000 == 0:
            c.commit()
            print(f"packages={len(names)} releases={releases} dependencies={dep_count}", flush=True)
    c.executemany("INSERT INTO inventory VALUES(?,?,?,?)", ((name,int(name in current),int(name in archive),int(name in names)) for name in sorted(names|archive|current.keys())))
    c.executescript("""
      CREATE UNIQUE INDEX release_package_version ON releases(package,version);
      CREATE INDEX release_time ON releases(epoch);
      CREATE INDEX dependency_release ON dependencies(release_id);
      CREATE INDEX dependency_target ON dependencies(target_package);
      CREATE INDEX dependency_source ON dependencies(source_package);
    """)
    c.commit()
    audit = {"built_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
             "packages_crandb":len(names),"packages_current_official":len(current),"packages_archive_directory":len(archive),
             "inventory_union":len(names|archive|current.keys()),"current_missing_crandb":sorted(current.keys()-names),
             "archive_missing_crandb":sorted(archive-names),"crandb_not_current_or_archive":sorted(names-archive-current.keys()),
             "versions":releases,"dependency_rows":dep_count,"dependency_kinds":dict(kind_counts),
             "releases_by_year":dict(sorted(years.items())),"timestamp_precision":dict(precision_counts),"release_types":dict(types),
             "timestamp_range":[dt.datetime.fromtimestamp(x,dt.timezone.utc).isoformat() for x in (minimum,maximum)],
             "publication_vs_normalized_mismatches":c.execute("SELECT count(*) FROM releases WHERE date_discrepancy_seconds!=0").fetchone()[0],
             "discrepancy_histogram":dict(c.execute("SELECT date_discrepancy_seconds,count(*) FROM releases WHERE date_discrepancy_seconds!=0 GROUP BY date_discrepancy_seconds")),
             "mismatch_examples":mismatches,"integrity":c.execute("PRAGMA integrity_check").fetchone()[0],
             "updates_with_constraint_change":c.execute("SELECT count(*) FROM marks WHERE n_constraint_changes>0").fetchone()[0],
             "updates_with_edge_type_addition_or_removal":c.execute("SELECT count(*) FROM marks WHERE n_additions+n_removals>0").fetchone()[0],
             "complete_history_claim":False,"archival_caveat":"CRANdb is a secondary metadata archive; current+Archive directory inventory cross-checks membership, not completeness of every version or every archival/reactivation interval."}
    assert audit["integrity"] == "ok"
    c.close()
    tmp.replace(output / "cran_history.sqlite")
    (output / "warehouse_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
    return output / "cran_history.sqlite"
