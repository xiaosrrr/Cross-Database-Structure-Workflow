"""Compute analysis tables from a working directory created by workflow.py."""

import csv
import gzip
import math
import json
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import energy
import numpy as np
from structure_matching import RARE_EARTH


def records(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf8") as stream:
        for line in stream:
            yield json.loads(line)


def read(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f)


def parse(text):
    return {e: float(n) for e, n in (part.split(":") for part in text.split("|"))}


def formula(counts):
    """Round occupancies before reducing an integer ratio."""
    numbers = [Fraction(str(round(n, 10))) for n in counts.values()]
    denominator = math.lcm(*(x.denominator for x in numbers))
    whole = [int(x * denominator) for x in numbers]
    divisor = math.gcd(*whole)
    return "|".join(f"{e}:{n // divisor}" for e, n in zip(counts, whole))


def parent_key(counts):
    """Match normalized non-H amounts at the source key precision."""
    smallest = min(counts.values())
    return "|".join(f"{e}{round(n / smallest, 4):g}" for e, n in counts.items())


def calibration(save, read):
    groups = defaultdict(list)
    for row in read("calibration.csv"):
        groups[float(row["rms"]), row["split"]].append(row)
    stats = {}
    for key, rows in groups.items():
        rates = np.array([(float(x["macro_tpr"]), float(x["macro_fpr"])) for x in rows])
        tpr, fpr = rates.mean(axis=0)
        stats[key] = (
            tpr,
            fpr,
            10 * fpr + 1 - tpr,
            all(int(x["controls_passed"]) == 12 for x in rows),
            min(rates[:, 0]) >= 0.97 and max(rates[:, 1]) <= 0.001,
        )
    best = min(x[2] for (_, split), x in stats.items() if split == "development" and x[3])
    eligible = [
        r
        for (r, s), x in stats.items()
        if s == "development" and x[3] and x[4] and x[2] <= best + 0.002 + 1e-12
    ]
    save(
        "calibration",
        "rms split tpr fpr loss controls_passed domain_limits_met eligible",
        ([r, s, *x, r in eligible] for (r, s), x in stats.items()),
    )
    print("Eligible RMS thresholds:", eligible)
    save(
        "sensitivity",
        "source rms inputs independent duplicate_fraction",
        (
            [
                x["source"],
                x["rms"],
                x["inputs"],
                x["independent"],
                1 - int(x["independent"]) / int(x["inputs"]),
            ]
            for x in read("sensitivity.csv")
        ),
    )


def experiments(save, ex, nearest, exact):
    results = []
    for src, keys in ex.items():
        hits = keys & exact
        distances = sorted(nearest[k] for k in keys - hits if k in nearest)
        outside = [k for k in keys - hits if k not in nearest]
        results.append(
            [
                src,
                len(keys),
                len(hits),
                len(keys) - len(outside),
                len(distances),
                len(outside),
                *(np.quantile(distances, [0.25, 0.5, 0.75]) if distances else [None] * 3),
                sum(x <= 0.05 + 1e-12 for x in distances),
                sum(x <= 0.10 + 1e-12 for x in distances),
                sum(k.count("|") >= 3 for k in outside),
            ]
        )
    save(
        "experimental",
        "collection formulas exact represented missed_ratio missed_system q25 median q75 within_005 within_010 high_arity_unseen",
        results,
    )
    save(
        "formula_distances",
        "formula_key exact nearest",
        ([k, int(k in exact), nearest.get(k)] for k in sorted(ex["Union"])),
    )


def run(inputs, dest, *, census_fraction_decimals=None, tb_ref_diff=energy.TB_REF_DIFF):
    def read_input(name):
        return read(inputs / name)

    dest.mkdir(exist_ok=True, parents=True)

    def save(name, header, rows):
        with (dest / (name + ".csv")).open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(header.split())
            writer.writerows(rows)

    if (inputs / "calibration.csv").is_file():
        calibration(save, read_input)
    sources = list(read_input("sources.csv"))
    bit = {s["source"]: 1 << i for i, s in enumerate(sources)}
    families = defaultdict(list)
    for row in read_input("families.csv.gz"):
        families[int(row["row_no"])].append((row["family"], row["assignment"]))
    supported = set()
    verified_parents = defaultdict(set)
    for row in read_input("correspondence.csv.gz"):
        if (
            int(row["ambiguous"])
            or int(row["symmetry"]) != 1
            or int(row["continuous_path"]) != 1
            or not 1 <= int(row["cell_ratio"]) <= 4
            or float(row["rms"]) > 0.05
            or float(row["max_site"]) > 0.1
            or float(row["strain"]) > 0.2
        ):
            continue
        h_row = int(row["hydride_row"])
        p_row = int(row["parent_row"])
        verified_parents[h_row].add(p_row)
        supported.add(p_row)

    yb_data = list(read_input("yb_protocols.csv.gz"))
    yb_ids = {int(x["row_no"]) for x in yb_data}
    yb_records = {}
    ex = defaultdict(set)
    for row in read_input("experimental.csv"):
        ex[row["collection"]].add(row["formula_key"])
    if ex:
        ex["Union"] = set.union(*ex.values())
    targets = defaultdict(list)
    for key in ex["Union"]:
        d = parse(key)
        targets[tuple(d)].append((key, np.array(list(d.values())) / sum(d.values())))
    observed = defaultdict(set)
    exact = set()
    parents = {}
    parent_source = {}
    hydrides = defaultdict(list)
    loading = defaultdict(list)
    totals = Counter()
    incidence = defaultdict(Counter)
    cooccurrence = Counter()
    arities = Counter()
    assign = Counter()
    hull = defaultdict(Counter)
    clusters = defaultdict(dict)
    energy_sources = {src for pair in energy.PAIRS for src in pair}

    for i, row in enumerate(records(inputs / "representatives.jsonl.gz"), 1):
        s = row["source"]
        uid = f"{s}:{row['id']}"
        if row["row_no"] != i or s not in bit:
            raise ValueError(f"Invalid representative at row {i}: {uid}")
        c = row["counts"]
        nh = c.pop("H", 0.0)
        h = int(nh > 0)
        rare = ",".join(sorted(RARE_EARTH.intersection(c)))
        fe = None if row["derived"] else row.get("formation_energy")
        hu = row.get("native_hull")
        cluster = row.get("joint_cluster")
        if i in yb_ids:
            yb_records[i] = (uid, fe, hu)
        if cluster:
            values = clusters[cluster]
            if s in values:
                raise ValueError("Repeated source in joint cluster")
            weight = (
                (sum(c.values()) + nh) / c[rare]
                if s in energy_sources and "," not in rare
                else None
            )
            values[s] = (fe, hu, rare, weight)
        elements = tuple(c)
        totals[s, h] += 1
        incidence[s].update(elements)
        cooccurrence.update(combinations(elements, 2))
        arities[s, h, len(c)] += 1
        key = parent_key(c)
        if h:
            hydrides[s].append((key, i))
            loading[s].append(nh / sum(c.values()))
        else:
            parents[key] = parents.get(key, 0) | bit[s]
            parent_source[i] = s
            if elements in targets:
                observed[elements].add(tuple(c.values()))
        labels = families.get(i, ())
        for name, assignment in labels:
            for cat in [name, "Laves"] if name.startswith("C") else [name]:
                assign[s, h, cat, assignment] += 1
                if i in supported and not h:
                    assign[s, h, cat, "paired"] += 1
        if s in energy.HULL:
            for cut in (None, 0.1, 0.05):
                if cut is not None and (hu is None or hu > cut):
                    continue
                tally = hull[s, cut]
                tally[h] += 1
                if h and len(c) <= 3:
                    tally["low"] += 1
                for name, _ in labels:
                    tally[name, h] += 1

    nearest = {}
    for system, vectors in observed.items():
        comp = np.array(sorted(vectors), dtype=float)
        for v in vectors:
            f = formula(dict(zip(system, v)))
            if f in ex["Union"]:
                exact.add(f)
        comp /= comp.sum(axis=1, keepdims=True)
        # Test the precision of stored census fractions separately from the
        # reduction of stoichiometric amounts and the exact formula match.
        if census_fraction_decimals is not None:
            np.round(comp, decimals=census_fraction_decimals, out=comp)
        for name, v in targets[system]:
            nearest[name] = np.min(np.sum(abs(comp - v), axis=1)) * 0.5
    experiments(save, ex, nearest, exact)
    energy.anchors(clusters, save)
    energy.tb_alignment(clusters, save, ref_diff=tb_ref_diff)
    if yb_data:
        energy.yb(yb_data, yb_records, save)
    coverage = []
    for row in sources:
        src = row["source"]
        same = 0
        any_source = 0
        same_geom = 0
        any_geom = 0
        ext_local_comp = 0
        ext_missing_comp = 0
        for k, i in hydrides[src]:
            has_local_comp = bool(parents.get(k, 0) & bit[src])
            if has_local_comp:
                same += 1
            if k in parents:
                any_source += 1
            vp = verified_parents.get(i)
            if vp:
                any_geom += 1
                if any(parent_source[j] == src for j in vp):
                    same_geom += 1
                elif has_local_comp:
                    ext_local_comp += 1
                else:
                    ext_missing_comp += 1
        coverage.append(
            [
                src,
                totals[src, 0],
                totals[src, 1],
                same,
                any_source,
                same_geom,
                any_geom,
                any_geom - same_geom,
                ext_local_comp,
                ext_missing_comp,
                1 - totals[src, 0] / int(row["alloy_inputs"]) if int(row["alloy_inputs"]) else None,
                1 - totals[src, 1] / int(row["hydride_inputs"]) if totals[src, 1] else None,
            ]
        )
    save(
        "coverage",
        "source alloys hydrides same_source any_source same_source_verified verified external_verified_gain external_local_composition external_missing_composition alloy_duplicate_rate hydride_duplicate_rate",
        coverage,
    )
    save(
        "families",
        "source family parents paired hydrides direct_parent derivative_parent direct_hydride derivative_hydride",
        (
            [
                s,
                n,
                sum(assign[s, 0, n, t] for t in ("direct", "derivative", "composition")),
                assign[s, 0, n, "paired"],
                sum(assign[s, 1, n, t] for t in ("direct", "derivative", "composition")),
                *[assign[s, h, n, t] for h in (0, 1) for t in ("direct", "derivative")],
            ]
            for s in bit
            for n in ("AB5", "Laves", "SL", "Mg", "C15", "C14", "C36")
        ),
    )
    save(
        "hull",
        "source cut alloy hyd low AB5a AB5h C15a C15h C14a C14h C36a C36h SLa SLh Mga Mgh",
        (
            [s, cut, c[0], c[1], c["low"]]
            + [c[n, h] for n in ("AB5", "C15", "C14", "C36", "SL", "Mg") for h in (0, 1)]
            for (s, cut), c in hull.items()
        ),
    )
    save("arity", "source hydride arity count", ([*k, n] for k, n in sorted(arities.items())))
    total = sum(incidence.values(), Counter())
    save(
        "incidence",
        "source element count",
        ([s, e, n] for s, d in {**incidence, "Total": total}.items() for e, n in sorted(d.items())),
    )
    save(
        "cooccurrence",
        "a b pairs cosine",
        (
            [a, b, n, n / math.sqrt(total[a] * total[b])]
            for a, b in combinations(sorted(total), 2)
            for n in [cooccurrence[a, b]]
        ),
    )
    loading["Total"] = [x for group in loading.values() for x in group]
    save(
        "loading",
        "source n q25 median q75 maximum le_half above_three",
        (
            [
                src,
                len(x),
                *np.quantile(x, [0.25, 0.5, 0.75]),
                max(x),
                sum(y <= 0.5 for y in x),
                sum(y > 3 for y in x),
            ]
            for src, x in loading.items()
            if x
        ),
    )
    overlap = Counter()
    for group in clusters.values():
        overlap.update((s, t) for s in group for t in group)
    save(
        "overlap",
        "source target shared directional_fraction",
        (
            [
                s,
                t if t != s else "Any other",
                overlap[s, t],
                overlap[s, t] / sum(totals[s, h] for h in (0, 1)),
            ]
            for s in bit
            for t in bit
            if totals[s, 0] + totals[s, 1]
        ),
    )
    print("Shared clusters:", len(clusters))
    print("Independent structures:", sum(totals.values()))
    print(
        "Same source, any source, same-source verified, verified, external gain (local comp / missing comp):",
        *[sum(row[j] for row in coverage) for j in (3, 4, 5, 6, 7, 8, 9)],
    )
    print("Results:", dest)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path, help="Working directory produced by workflow.py")
    parser.add_argument("--output", type=Path, default=Path("results"))
    parser.add_argument(
        "--census-fraction-decimals",
        type=int,
        metavar="N",
        help="Round census atomic fractions to N decimal places only for the experimental distance calculation.",
    )
    parser.add_argument(
        "--tb-ref-diff",
        type=float,
        default=energy.TB_REF_DIFF,
        help="Independent elemental Tb reference difference E_ref(OQMD) - E_ref(Alexandria) in eV/Tb (default: -0.6554).",
    )
    args = parser.parse_args()
    if args.census_fraction_decimals is not None and not 0 <= args.census_fraction_decimals <= 15:
        parser.error("--census-fraction-decimals requires N between 0 and 15")
    if not (args.inputs / "representatives.jsonl.gz").is_file():
        parser.error("Expected a workflow directory containing representatives.jsonl.gz")
    run(
        args.inputs,
        args.output,
        census_fraction_decimals=args.census_fraction_decimals,
        tb_ref_diff=args.tb_ref_diff,
    )
