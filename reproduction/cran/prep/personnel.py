"""Stream archived DESCRIPTION personnel fields for dated releases."""
import csv
import sqlite3

from .warehouse import iter_json_map


def write_personnel_metadata(database, archive, output):
    with sqlite3.connect(database.as_uri() + '?mode=ro', uri=True) as db:
        epochs = {(p, v): t for p, v, t in db.execute("""
            SELECT package, version, epoch FROM releases
            WHERE date_source = 'Date/Publication' AND epoch < 1767225600
        """)}

    with output.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(['package', 'version', 'epoch', 'maintainer', 'author', 'structured'])
        for package, document in iter_json_map(archive):
            if not isinstance(document, dict):
                continue
            for version, fields in document.get('versions', {}).items():
                stamp = epochs.pop((package, version), None)
                if stamp is not None and isinstance(fields, dict):
                    values = [fields.get(name) or '' for name in ('Maintainer', 'Author', 'Authors@R')]
                    if isinstance(values[-1], list):
                        values[-1] = '\n'.join(values[-1])
                    writer.writerow([package, version, stamp, *values])
        if epochs:
            raise ValueError(f'{len(epochs)} dated releases lack raw metadata')
