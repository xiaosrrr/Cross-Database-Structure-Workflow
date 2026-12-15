"""Compare reported formation energies for independent structure representatives."""

from collections import defaultdict

import numpy as np

PAIRS = [
    ("OQMD", "CAMD2022"),
    ("Alexandria", "OQMD"),
    ("Alexandria", "Materials Project"),
    ("Alexandria", "JARVIS-DFT"),
    ("Alexandria", "GNoME"),
    ("Alexandria", "CAMD2022"),
    ("Materials Project", "OQMD"),
    ("Materials Project", "JARVIS-DFT"),
    ("OQMD", "JARVIS-DFT"),
    ("OQMD", "GNoME"),
]
HULL = {"Alexandria", "Materials Project", "OQMD", "CAMD2022"}


def differences(data):
    if not data:
        return [0] + [None] * 10
    a, b, ha, hb, weight = np.array(data, dtype=float).T
    d = a - b

    def disagreement(c):
        valid = np.isfinite(ha) & np.isfinite(hb)
        return np.mean((ha[valid] <= c) != (hb[valid] <= c)) if valid.any() else None

    return [
        len(d),
        np.median(d),
        np.median(abs(d)),
        np.quantile(abs(d), 0.9),
        np.mean(abs(d) > 0.05),
        np.mean(abs(d) > 0.10),
        disagreement(0.05),
        disagreement(0.10),
        np.quantile(d, 0.25),
        np.quantile(d, 0.75),
        np.median(d * weight) if np.isfinite(weight).all() else None,
    ]


def anchors(clusters, save):
    output = []
    for a, b in PAIRS:
        groups = defaultdict(list)
        for members in clusters.values():
            if a not in members or b not in members:
                continue
            fa, ha, rare, w = members[a]
            fb, hb, rb, _ = members[b]
            if fa is None or fb is None:
                continue
            if rare != rb:
                raise ValueError("Different RE sets in a joint cluster")
            entry = (fa, fb, ha, hb, w)
            groups["all"].append(entry)
            if "," not in rare:
                groups[rare].append(entry)
                if rare in ("Sc", "Y", "La"):
                    groups["Sc/Y/La"].append(entry)
        for re, values in groups.items():
            output.append([a, b, re, *differences(values)])
    save(
        "energy_offsets",
        "source_a source_b subset n median median_abs p90_abs above_005 above_010 disagree_005 disagree_010 q25 q75 median_per_re",
        output,
    )


def yb_protocol(row):
    year = row["year"]
    dimension = row["dimension"]
    if dimension not in ("3D", "2D", "1D"):
        raise ValueError(f"Invalid Alexandria dimension for {row['database_id']}")
    if year in ("2017", "2018", "2019"):
        protocol = "Yb_2"
    elif year in ("2021", "2022", "2023", "2024", "2025") or (
        not year and dimension in ("1D", "2D")
    ):
        protocol = "Yb"
    else:
        raise ValueError(f"Unsupported Alexandria release for {row['database_id']}")
    lo, mean, hi = (float(row[k]) for k in ("min_charge", "mean_charge", "max_charge"))
    # The observed gap separates the two groups. Check every site's range.
    if not (
        np.isfinite([lo, mean, hi]).all()
        and lo - 1e-10 <= mean <= hi + 1e-10
        and lo <= hi
        and (hi < 15 if protocol == "Yb_2" else lo > 15)
    ):
        raise ValueError(f"Inconsistent Yb site charges for {row['database_id']}")
    return protocol


def yb(rows, records, save):
    groups = defaultdict(list)
    for x in rows:
        key, fe, hull = records[int(x["row_no"])]
        if key != x["database_id"] or fe is None or hull is None:
            raise ValueError(key)
        groups[yb_protocol(x)].append((x, fe, hull))
    save(
        "yb_groups",
        "protocol n min_charge max_charge median_structure_mean_charge",
        (
            [
                k,
                len(v),
                min(float(t[0]["min_charge"]) for t in v),
                max(float(t[0]["max_charge"]) for t in v),
                np.median([float(t[0]["mean_charge"]) for t in v]),
            ]
            for k, v in groups.items()
        ),
    )
    table = []
    for name in ("all", "3D", "3D_sg_sites"):

        def minima(group):
            selected = {}
            for x, fe, hull in groups[group]:
                if name != "all" and x["dimension"] != "3D":
                    continue
                key = (x["formula"],)
                if name == "3D_sg_sites":
                    key += (x["space_group"], x["site_count"])
                value = (fe, hull, x["database_id"])
                if key not in selected or value < selected[key]:
                    selected[key] = value
            return selected

        a, b = minima("Yb_2"), minima("Yb")
        common = sorted(a.keys() & b.keys())
        data = [(a[k][0], b[k][0], a[k][1], b[k][1], 1.0) for k in common]
        table.append([name, *differences(data)[:8]])
        if name == "all":
            save(
                "yb_pairs",
                "formula frozen_energy frozen_hull frozen_id explicit_energy explicit_hull explicit_id",
                ([k[0], *a[k], *b[k]] for k in common),
            )
    save(
        "yb_summary",
        "subset n median median_abs p90_abs above_005 above_010 disagree_005 disagree_010",
        table,
    )
