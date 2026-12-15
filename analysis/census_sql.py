"""Export, restore or summarize a seven-column case study dataset using the standard library."""

import argparse
import csv
from collections import Counter
import gzip
import json
import math
import sqlite3
from pathlib import Path

RARE = "Sc Y La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu".split()
MARKER = "/* derived_same_database */"
HEADER = """-- Rare-earth alloys and hydrides: case study results
-- SQLite. Import into an empty database. Split database_id at its first colon.
-- Formation energy in eV/atom. NULL indicates missing energy.
-- The comment derived_same_database marks elemental-reference estimates.
-- Density in g/cm^3. Volume in Angstrom^3 for the representative cell.
BEGIN TRANSACTION;
CREATE TABLE structures (
 database_id TEXT PRIMARY KEY NOT NULL,
 formula TEXT NOT NULL,
 rare_earths TEXT NOT NULL,
 formation_energy REAL,
 density REAL NOT NULL CHECK(density>0),
 volume REAL NOT NULL CHECK(volume>0),
 material_class TEXT NOT NULL CHECK (material_class IN ('Rare-earth alloy','Rare-earth alloy hydride'))
);
"""


def quote(value):
    if not value or not value.isascii() or not value.isprintable() or MARKER in value:
        raise ValueError("Invalid identifier or formula")
    return "'" + value.replace("'", "''") + "'"


def encode(row):
    counts = row["counts"]
    key = row["source"] + ":" + str(row["id"])
    rare = ",".join(e for e in RARE if counts.get(e, 0) > 0)
    label = "Rare-earth alloy hydride" if counts.get("H", 0) > 0 else "Rare-earth alloy"
    density, volume = float(row["density"]), float(row["volume"])
    if not all(math.isfinite(x) and x > 0 for x in (density, volume)):
        raise ValueError(key)
    fe = row.get("formation_energy")
    if fe is not None and not math.isfinite(fe):
        raise ValueError(key)
    energy = "NULL" if fe is None else repr(float(fe))
    if row["derived"]:
        if fe is None:
            raise ValueError(key)
        energy += MARKER
    return (
        "("
        + ",".join(
            [
                quote(key),
                quote(row["formula"]),
                quote(rare),
                energy,
                repr(density),
                repr(volume),
                quote(label),
            ]
        )
        + ")"
    )


def export(records, target):
    with target.open("x", encoding="ascii", newline="\n") as stream:
        stream.write(HEADER)
        batch = []
        for row in records:
            batch.append(encode(row))
            if len(batch) == 500:
                stream.write("INSERT INTO structures VALUES\n" + ",\n".join(batch) + ";\n")
                batch.clear()
        if batch:
            stream.write("INSERT INTO structures VALUES\n" + ",\n".join(batch) + ";\n")
        stream.write("COMMIT;\n")


def restore(dump, target, reported_only=False):
    """Import a trusted dump. Optionally replace estimates with NULL in memory."""
    target.touch(exist_ok=False)
    con = sqlite3.connect(target)
    try:
        con.execute("PRAGMA cache_size=-160000")
        lines = []
        with dump.open(encoding="ascii") as src:
            for line in src:
                if reported_only and MARKER in line:
                    before, after = line.split(MARKER)
                    line = before.rsplit(",", 1)[0] + ",NULL" + after
                lines.append(line)
                if line.rstrip().endswith(";"):
                    statement = "".join(lines)
                    if sqlite3.complete_statement(statement):
                        con.execute(statement)
                        lines.clear()
        if (
            lines
            or con.in_transaction
            or con.execute("PRAGMA integrity_check").fetchone()[0] != "ok"
        ):
            raise ValueError("Incomplete or invalid SQL dump")
        for row in con.execute(
            "SELECT material_class,COUNT(*),COUNT(formation_energy) FROM structures GROUP BY material_class"
        ):
            print(*row)
    except BaseException:
        con.close()
        target.unlink(missing_ok=True)
        raise
    finally:
        con.close()


def records(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf8") as stream:
        for line in stream:
            yield json.loads(line)


def summary(database, dest):
    """Summarize only properties actually present in the SQL file."""
    dest.mkdir(exist_ok=True, parents=True)

    def save(name, header, rows):
        with (dest / (name + ".csv")).open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream)
            writer.writerow(header.split())
            writer.writerows(rows)

    con = sqlite3.connect(database.resolve().as_uri() + "?mode=ro", uri=True)
    try:
        rows = con.execute("""SELECT substr(database_id,1,instr(database_id,':')-1) AS src,
                           material_class, count(*),count(formation_energy),avg(density),avg(volume)
                           FROM structures GROUP BY src, material_class ORDER BY src, material_class""")
        save("overview", "source class structures with_energy mean_density mean_volume", rows)
        rare = Counter()
        for src, items in con.execute(
            "SELECT substr(database_id,1,instr(database_id,':')-1),rare_earths FROM structures"
        ):
            rare.update((src, e) for e in items.split(","))
        save(
            "rare_earths",
            "source element structures",
            ([s, e, rare[s, e]] for s in sorted({x[0] for x in rare}) for e in RARE),
        )
    finally:
        con.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["export", "restore", "summary"])
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--reported-only", action="store_true")
    args = parser.parse_args()
    if args.reported_only and args.action != "restore":
        parser.error("--reported-only applies to restore")
    if args.action == "summary":
        summary(args.input, args.output)
    elif args.action == "export":
        export(records(args.input), args.output)
    else:
        restore(args.input, args.output, args.reported_only)
