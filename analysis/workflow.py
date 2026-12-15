"""Cluster standardized terminal structures and identify host frameworks and parent pairs.
Each input block must contain all sources for one fractional composition.
"""

import argparse
import csv
import gzip
import json
import sqlite3
import tempfile
from collections import Counter
from contextlib import ExitStack
from pathlib import Path

import framework
import numpy as np
import prototypes
from analyze import formula, parent_key, records
from structure_matching import (
    ALLOY_ELEMENTS,
    RARE_EARTH,
    composition_block,
    occupied_sites,
)


def geometry(x):
    return [
        [x[k] for k in ("a", "b", "c", "alpha", "beta", "gamma")],
        x["els"],
        x["frac"],
        x["counts"],
    ]


def labels(tags):
    names = {
        "AB5 · CaCu5": "AB5",
        "AB2 · MgCu2": "C15",
        "AB2 · MgZn2": "C14",
        "AB2 · MgNi2": "C36",
        "Superlattice": "SL",
        "Mg-rich": "Mg",
    }
    return {names[n] for n in tags if n in names}


def assignments(write, i, tags, evidence, hydride):
    for name in sorted(labels(tags)):
        if name == "Mg":
            kind = "composition"
        else:
            candidates = [
                e
                for e in evidence
                if name in labels([e["family_display"]])
                or (name == "SL" and e["label"] in prototypes.SUPERLATTICE)
            ]
            direct = any(
                e["match_kind"] == "symmetry_confirmed" if hydride else not e["is_derivative"]
                for e in candidates
            )
            kind = "direct" if direct else "derivative"
        write([i, name, kind])


def resolve_families(independent, parent_tags):
    """Keep hydride evidence independent of ambiguity between verified parents."""
    tags = set(independent)
    excluded = {"Other", "Mg-rich", "Superlattice"}
    signatures = [set(parent) - excluded for parent in parent_tags]
    signatures = [s for s in signatures if s]
    ambiguous = len(signatures) > 1 and not set.intersection(*signatures)
    # A single parent can match two distinct prototypes. Its geometry remains
    # valid but cannot establish exclusive membership by inheritance alone.
    inherited = set().union(*signatures)
    if len(inherited) == 1 and not tags - excluded:
        tags.discard("Other")
        tags.update(inherited)
        if any("Superlattice" in parent for parent in parent_tags):
            tags.add("Superlattice")
    return tags, ambiguous


def classify(database, references, families, pairs):
    prototypes.initialize(references)
    for i, g in database.execute("SELECT i,geom FROM cells WHERE hydride=0"):
        cell = json.loads(g)
        details = framework.classify_framework(cell)
        tags = details["families"]
        assignments(families, i, tags, details["prototype_evidence"], False)
        database.execute("UPDATE cells SET tags=? WHERE i=?", (json.dumps(tags), i))
    framework.initialize_hydride_search(references)
    for i, key, g in database.execute("SELECT i,host,geom FROM cells WHERE hydride=1"):
        cell = json.loads(g)
        details = framework.classify_framework(cell)
        supported = []
        parent_tags = []
        try:
            hydride = framework.framework_structure(cell)
        except ValueError:
            hydride = None
        if hydride is not None:
            for j, raw, tag in database.execute(
                "SELECT i,geom,tags FROM cells WHERE host=? AND hydride=0", (key,)
            ):
                try:
                    proof = framework.structural_pair(
                        hydride, framework.framework_structure(json.loads(raw))
                    )
                except (ValueError, ArithmeticError):
                    continue
                if not proof["supported"]:
                    continue
                supported.append((j, proof))
                parent_tags.append(json.loads(tag))
        tags, ambiguous = resolve_families(details["families"], parent_tags)
        for j, p in supported:
            pairs(
                [
                    i,
                    j,
                    int(ambiguous),
                    p["cell_ratio"],
                    p["rms"],
                    p["max_site"],
                    p["shape_strain"],
                    int(p["group_embedding"]["verified"]),
                    int(p["continuous_coordination"]["verified"]),
                ]
            )
        assignments(families, i, tags, details["prototype_evidence"], True)


def generate(blocks, db, counts, yb, policy="medoid"):
    index = 0
    joint = 0
    seen = set()
    for group in blocks:
        block = []
        keys = set()
        for x in group:
            _, ct, _ = occupied_sites(x)
            x["counts"] = dict(sorted(ct.items()))
            non_h = set(ct) - {"H"}
            if len(non_h) < 2 or not non_h & RARE_EARTH or not non_h <= ALLOY_ELEMENTS:
                continue
            keys.add(formula(x["counts"]))
            counts[x["source"], int("H" in ct)] += 1
            block.append(x)
        if not block:
            continue
        if len(keys) != 1 or keys & seen:
            raise ValueError("Composition block split or mixed")
        seen.update(keys)
        for units in composition_block(block, policy=policy):
            if len(units) > 1:
                joint += 1
            for x in units:
                index += 1
                c = x["counts"]
                hydride = int("H" in c)
                key = parent_key({e: n for e, n in c.items() if e != "H"})
                uid = f"{x['source']}:{x['id']}"
                fe = x.get("formation_energy")
                if fe is not None and not np.isfinite(fe):
                    raise ValueError(f"Nonfinite formation energy for {uid}")
                if not isinstance(x["derived"], bool) or (x["derived"] and fe is None):
                    raise ValueError(f"Invalid energy provenance for {uid}")
                db.execute(
                    "INSERT INTO cells(i,uid,host,hydride,geom) VALUES(?,?,?,?,?)",
                    (index, uid, key, hydride, json.dumps(geometry(x))),
                )
                if x["source"] == "Alexandria" and "Yb" in c:
                    q = x["yb_charges"]
                    if not q or not np.isfinite(q).all():
                        raise ValueError(f"Missing or nonfinite Yb site charges for {x['id']}")
                    yb(
                        [
                            index,
                            uid,
                            formula(c),
                            x.get("year"),
                            x["dimension"],
                            x["space_group"],
                            len(x["frac"]),
                            min(q),
                            np.mean(q),
                            max(q),
                            x.get("dos_ef"),
                            x.get("mean_abs_moment"),
                        ]
                    )
                yield {
                    "row_no": index,
                    "source": x["source"],
                    "id": x["id"],
                    "counts": c,
                    "formation_energy": fe,
                    "derived": x["derived"],
                    "native_hull": x.get("native_hull"),
                    "joint_cluster": joint if len(units) > 1 else None,
                    **{field: x[field] for field in ("formula", "density", "volume") if field in x},
                }


def run(args):
    args.work.mkdir(parents=True, exist_ok=False)
    with ExitStack() as stack:

        def writer(filename, header):
            p = args.work / filename
            opener = gzip.open if p.suffix == ".gz" else open
            stream = stack.enter_context(opener(p, "wt", encoding="utf8", newline=""))
            w = csv.writer(stream, lineterminator="\n")
            w.writerow(header.split())
            return w.writerow

        temp = stack.enter_context(tempfile.TemporaryDirectory())
        db = sqlite3.connect(Path(temp) / "cells.db")
        stack.callback(db.close)
        db.executescript(
            "CREATE TABLE cells(i INTEGER PRIMARY KEY,uid TEXT UNIQUE,host TEXT,hydride INTEGER,geom TEXT,tags TEXT); CREATE INDEX host ON cells(host,hydride)"
        )
        counts = Counter()
        yb = writer(
            "yb_protocols.csv.gz",
            "row_no database_id formula year dimension space_group site_count min_charge mean_charge max_charge dos_ef mean_abs_moment",
        )
        with gzip.open(args.work / "representatives.jsonl.gz", "wt", encoding="utf8") as stream:
            for row in generate(records(args.blocks), db, counts, yb, args.representative):
                stream.write(json.dumps(row, separators=(",", ":"), allow_nan=False) + "\n")
        src = writer("sources.csv", "source reported_records alloy_inputs hydride_inputs")
        for s in sorted({k[0] for k in counts}):
            src([s, None, counts[s, 0], counts[s, 1]])
        exp = writer("experimental.csv", "collection formula_key multiplicity")
        if args.experiments:
            keys = Counter(
                (x["collection"], formula(dict(sorted(x["counts"].items()))))
                for x in records(args.experiments)
            )
            for k, n in keys.items():
                exp([*k, n])
        families = writer("families.csv.gz", "row_no family assignment")
        pairs = writer(
            "correspondence.csv.gz",
            "hydride_row parent_row ambiguous cell_ratio rms max_site strain symmetry continuous_path",
        )
        classify(db, args.references, families, pairs)
        if args.benchmark:
            from structure_matching import benchmark

            calibration = writer(
                "calibration.csv",
                "rms controls_passed domain split positive_pairs negative_pairs macro_tpr macro_fpr",
            )
            for row in benchmark(records(args.benchmark)):
                calibration(row)
            sensitivity = writer("sensitivity.csv", "source rms inputs independent")
            totals = Counter()
            for block in records(args.blocks):
                for rms in (
                    0.0025,
                    0.005,
                    0.0075,
                    0.010,
                    0.015,
                    0.020,
                    0.025,
                    0.030,
                    0.040,
                    0.050,
                    0.075,
                    0.100,
                ):
                    for group in composition_block(block, rms, policy=args.representative):
                        for x in group:
                            totals[x["source"], rms] += 1
            for (s, rms), n in sorted(totals.items()):
                sensitivity([s, rms, counts[s, 0] + counts[s, 1], n])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("blocks", type=Path)
    parser.add_argument("references", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument(
        "--representative",
        choices=("medoid", "energy"),
        default="medoid",
        help="Within-source representative: geometric medoid (default) or eligible minimum energy (display export).",
    )
    parser.add_argument("--experiments", type=Path)
    parser.add_argument("--benchmark", type=Path)
    run(parser.parse_args())
