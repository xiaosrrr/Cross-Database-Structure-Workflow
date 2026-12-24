"""Pinned proper-rotation adapter and explicit structure identity controls."""

from __future__ import annotations

import collections
import math
import warnings

import numpy as np
from pymatgen.analysis.structure_matcher import ElementComparator, StructureMatcher
from pymatgen.core import Lattice, Structure
from scipy.optimize import linear_sum_assignment

OCC_TOL = 1e-8
SLAB_PADDING_A = 30.0
RARE_EARTH = {
    "Sc",
    "Y",
    "La",
    "Ce",
    "Pr",
    "Nd",
    "Pm",
    "Sm",
    "Eu",
    "Gd",
    "Tb",
    "Dy",
    "Ho",
    "Er",
    "Tm",
    "Yb",
    "Lu",
}
ALLOY_ELEMENTS = {
    # alkali and alkaline earth
    "Li",
    "Na",
    "K",
    "Rb",
    "Cs",
    "Fr",
    "Be",
    "Mg",
    "Ca",
    "Sr",
    "Ba",
    "Ra",
    # group 3-12 transition metals
    "Sc",
    "Y",
    "Ti",
    "Zr",
    "Hf",
    "V",
    "Nb",
    "Ta",
    "Cr",
    "Mo",
    "W",
    "Mn",
    "Tc",
    "Re",
    "Fe",
    "Ru",
    "Os",
    "Co",
    "Rh",
    "Ir",
    "Ni",
    "Pd",
    "Pt",
    "Cu",
    "Ag",
    "Au",
    "Zn",
    "Cd",
    "Hg",
    # post-transition metals
    "Al",
    "Ga",
    "In",
    "Tl",
    "Sn",
    "Pb",
    "Bi",
    # metalloids, all of them
    "B",
    "Si",
    "Ge",
    "As",
    "Sb",
    "Te",
    # lanthanides and actinides (all metallic)
    "La",
    "Ce",
    "Pr",
    "Nd",
    "Pm",
    "Sm",
    "Eu",
    "Gd",
    "Tb",
    "Dy",
    "Ho",
    "Er",
    "Tm",
    "Yb",
    "Lu",
    "Ac",
    "Th",
    "Pa",
    "U",
    "Np",
    "Pu",
    "Am",
    "Cm",
    "Bk",
    "Cf",
    "Es",
    "Fm",
    "Md",
    "No",
    "Lr",
    # hydrogen, tolerated because the hydride category is defined by it
    "H",
}


def occupied_sites(rec):
    """Recover each periodic site and its full occupancy; preserve all species."""
    if len(rec["els"]) != len(rec["frac"]):
        raise ValueError("species/coordinate length mismatch")
    merged = {}
    repeated = 0
    for label, xyz in zip(rec["els"], rec["frac"]):
        xyz = [float(x) for x in xyz]
        if len(xyz) != 3 or not all(math.isfinite(x) for x in xyz):
            raise ValueError("nonfinite/invalid fractional coordinate")
        # Cache precision is six decimals. This merges only identical periodic
        # coordinates, never two nearby physical atoms.
        key = tuple(round(x % 1, 8) % 1 for x in xyz)
        if key in merged:
            repeated += 1
        site = merged.setdefault(key, {})
        for component in label.split(","):
            parts = component.strip().split(":")
            if len(parts) > 2:
                raise ValueError("unsupported species label")
            element = parts[0].strip()
            occ = float(parts[1]) if len(parts) == 2 else 1.0
            if not element or not math.isfinite(occ) or occ < 0:
                raise ValueError("invalid occupancy")
            if occ > 0:
                site[element] = site.get(element, 0.0) + occ
    if not merged:
        raise ValueError("empty structure")
    totals = collections.defaultdict(float)
    for site in merged.values():
        if not site or sum(site.values()) > 1 + OCC_TOL:
            raise ValueError("empty or overoccupied periodic site")
        for el, occ in site.items():
            totals[el] += occ
    if not totals:
        raise ValueError("empty composition")
    return merged, dict(totals), repeated


class OccupancyComparator(ElementComparator):
    def are_equal(self, sp1, sp2):
        d1, d2 = sp1.get_el_amt_dict(), sp2.get_el_amt_dict()
        return d1.keys() == d2.keys() and all(abs(d1[e] - d2[e]) <= OCC_TOL for e in d1)


class ProperMatcher(StructureMatcher):
    """Require the physical lattice map to have positive determinant.

    The integer basis matrix may have either sign. This adapter targets the
    pymatgen version listed in requirements.txt.
    """

    def _get_lattices(self, target_lattice, s, supercell_size=1):
        for lattice, rotation, matrix in s.lattice.find_all_mappings(
            target_lattice, ltol=self.ltol, atol=self.angle_tol, skip_rotation_matrix=False
        ):
            if math.isclose(abs(np.linalg.det(matrix)), supercell_size, abs_tol=0.5, rel_tol=0):
                if np.linalg.det(rotation) > 0:
                    yield lattice, matrix

    def _process_species(self, structures):
        assert not self._ignored_species
        return structures

    def _get_reduced_structure(self, structure, primitive_cell=True, niggli=True):
        # Objects passed to this adapter were prepared exactly once. Every
        # comparison receives a fresh mutable copy for volume scaling.
        return structure.copy()


class ProperSlabMatcher(ProperMatcher):
    """Use RMS / sqrt(in-plane area / site count), independent of vacuum."""

    def _preprocess(self, struct1, struct2, niggli=True, skip_structure_reduction=False):
        first, second = struct1.copy(), struct2.copy()
        fu, first_super = self._get_supercell_size(first, second)
        mult = fu if first_super else 1 / fu
        if self._scale:
            a1 = np.linalg.norm(np.cross(first.lattice.matrix[0], first.lattice.matrix[1]))
            a2 = np.linalg.norm(np.cross(second.lattice.matrix[0], second.lattice.matrix[1]))
            ratio = (a2 / (a1 * mult)) ** 0.25
            m1, m2 = first.lattice.matrix.copy(), second.lattice.matrix.copy()
            m1[:2] *= ratio
            m2[:2] /= ratio
            first.lattice, second.lattice = Lattice(m1), Lattice(m2)
        return first, second, fu, first_super

    def _get_lattices(self, target_lattice, s, supercell_size=1):
        for lattice, matrix in super()._get_lattices(target_lattice, s, supercell_size):
            if not np.any(matrix[:2, 2]) and not np.any(matrix[2, :2]) and abs(matrix[2, 2]) == 1:
                yield lattice, matrix

    def _strict_match(
        self, struct1, struct2, fu, s1_supercell=True, use_rms=False, break_on_match=False
    ):
        if fu < 1:
            raise ValueError("fu cannot be less than 1")
        mask, s1_t_inds, s2_t_ind = self._get_mask(struct1, struct2, fu, s1_supercell)
        if mask.shape[0] > mask.shape[1]:
            raise ValueError("incompatible supercell mask")
        if mask.shape[1] != mask.shape[0]:
            return None
        rows, cols = linear_sum_assignment(mask)
        if mask[rows, cols].sum() > 0:
            return None
        best = None
        for s1fc, s2fc, avg_l, sc_m in self._get_supercells(struct1, struct2, fu, s1_supercell):
            # Slabs are reduced in-plane only and retain the 30-A normal axis.
            area = np.linalg.norm(np.cross(avg_l.matrix[0], avg_l.matrix[1]))
            norm = math.sqrt(len(s1fc) / area)
            frac_tol = np.array(avg_l.reciprocal_lattice.abc) * self.stol / (np.pi * norm)
            for s1i in s1_t_inds:
                t = s1fc[s1i] - s2fc[s2_t_ind]
                ts2 = s2fc + t
                if not self._cmp_fstruct(s1fc, ts2, frac_tol, mask):
                    continue
                inv = np.array(avg_l.get_lll_reduced_lattice().reciprocal_lattice.abc)
                dist, t_adj, mapping = self._cart_dists(
                    s1fc, ts2, avg_l, mask, norm, inv * self.stol / (np.pi * norm)
                )
                value = np.linalg.norm(dist) / math.sqrt(len(dist)) if use_rms else max(dist)
                if best is None or value < best[0]:
                    total_t = t + t_adj
                    total_t -= np.round(total_t)
                    best = value, dist, sc_m, total_t, mapping
                    if (break_on_match or value < 1e-5) and value < self.stol:
                        return best
        return best if best is not None and best[0] < self.stol else None


def build(rec, drop_h=False):
    sites, _, _ = occupied_sites(rec)
    species, coords = [], []
    for xyz, site in sites.items():
        site = {e: v for e, v in site.items() if not drop_h or e != "H"}
        if site:
            species.append(site)
            coords.append(xyz)
    if not species:
        return None
    lattice = Lattice.from_parameters(*(rec[k] for k in ("a", "b", "c", "alpha", "beta", "gamma")))
    if not math.isfinite(lattice.volume) or lattice.volume < 1e-8:
        raise ValueError("degenerate lattice")
    return Structure(lattice, species, coords, validate_proximity=True)


def canonical_slab(s):
    """Detect physical vacuum and unwrap the layer without changing positions.

    Detection requires a normal periodic gap >8 A and occupied height <45%.
    The two periodic in-plane vectors and all relative atomic Cartesian
    positions are retained; only empty vacuum and the normal lattice shear
    are removed. Structures without such a gap stay fully three-dimensional.
    """
    matrix = s.lattice.matrix
    choices = []
    for axis in range(3):
        plane = [a for a in range(3) if a != axis]
        area = np.linalg.norm(np.cross(matrix[plane[0]], matrix[plane[1]]))
        height = s.volume / area
        f = np.sort(s.frac_coords[:, axis] % 1)
        gaps = np.diff(np.r_[f, f[0] + 1])
        index = int(np.argmax(gaps))
        gap = float(gaps[index])
        if gap * height > 8.0 and 1 - gap < 0.45:
            choices.append((gap * height, axis, f[(index + 1) % len(f)]))
    if not choices:
        return s, {"dimension": 3}
    if len(choices) > 1:
        # Ambiguous low-dimensional objects retain the deposited 3-D rule;
        # they are reported rather than coerced to a slab.
        return s, {"dimension": 3, "ambiguous_vacuum_axes": len(choices)}
    gap, axis, origin = max(choices)
    p, q = [a for a in range(3) if a != axis]
    u = matrix[p] / np.linalg.norm(matrix[p])
    normal = np.cross(matrix[p], matrix[q])
    normal /= np.linalg.norm(normal)
    v = np.cross(normal, u)
    orientation = np.stack((u, v, normal))
    assert np.linalg.det(orientation) > 0
    frac = np.array(s.frac_coords)
    frac[:, axis] = (frac[:, axis] - origin) % 1
    cart = frac @ matrix @ orientation.T
    thickness = float(np.ptp(cart[:, 2]))
    cart[:, 2] += SLAB_PADDING_A / 2 - (cart[:, 2].max() + cart[:, 2].min()) / 2
    newlat = Lattice([matrix[p] @ orientation.T, matrix[q] @ orientation.T, [0, 0, SLAB_PADDING_A]])
    slab = Structure(newlat, s.species_and_occu, cart, coords_are_cartesian=True, to_unit_cell=True)
    return slab, {
        "dimension": 2,
        "raw_vacuum_gap_A": gap,
        "layer_thickness_A": thickness,
        "vacuum_axis": axis,
    }


def prepare(rec):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        s = build(rec)
        s, notes = canonical_slab(s)
        # Primitive reduction is a representation operation, with a fixed
        # 0.0001-A tolerance (cache precision), not a relaxation tolerance.
        # No spglib symmetry averaging is performed.
        p = s.get_primitive_structure(tolerance=0.0001)
        if notes["dimension"] == 3:
            p = p.get_reduced_structure("niggli")
        else:
            # LLL may permute the normal axis. Keep the in-plane axes and
            # canonical normal direction fixed for 2-D RMS normalization.
            p = p.copy()
        notes["raw_sites"] = len(s)
        notes["primitive_sites"] = len(p)
        notes["primitive_tolerance_A"] = 0.0001
        notes["warnings"] = [str(w.message) for w in caught]
        return p, notes


def complete_linkage(ids, distances, cutoff):
    """Deterministic diameter-constrained clustering of a finite match graph.

    Absent edges have infinite distance. Merge the minimum complete-linkage
    pair, tie-breaking on stable raw IDs. This never assumes transitivity.
    """
    clusters = {i: (i,) for i in ids}
    active = set(ids)
    import heapq

    heap = [(float(d), min(i, j), max(i, j)) for (i, j), d in distances.items() if d <= cutoff]
    heapq.heapify(heap)
    dmap = {tuple(sorted((i, j))): float(d) for (i, j), d in distances.items() if d <= cutoff}
    while heap:
        distance, a, b = heapq.heappop(heap)
        if a not in active or b not in active or dmap.get((a, b)) != distance:
            continue
        if distance > cutoff:
            break
        others = active - {a, b}
        for c in others:
            da = dmap.get(tuple(sorted((a, c))), math.inf)
            db = dmap.get(tuple(sorted((b, c))), math.inf)
            dnew = max(da, db)
            key = tuple(sorted((a, c)))
            if math.isfinite(dnew):
                dmap[key] = dnew
                heapq.heappush(heap, (dnew, *key))
            else:
                dmap.pop(key, None)
        clusters[a] = tuple(sorted(clusters[a] + clusters[b]))
        del clusters[b]
        active.remove(b)
        dmap.pop((a, b), None)
    return sorted(clusters.values(), key=lambda c: c[0])


def medoid(cluster, distances):
    if len(cluster) == 1:
        return cluster[0]
    return min(
        cluster, key=lambda i: (sum(distances[tuple(sorted((i, j)))] for j in cluster if i != j), i)
    )


def matcher_for(config, dimension):
    cls = ProperSlabMatcher if dimension == 2 else ProperMatcher
    return cls(
        stol=config["stol"],
        ltol=config["ltol"],
        angle_tol=config["angle_tol"],
        primitive_cell=False,
        scale=True,
        attempt_supercell=True,
        supercell_size="num_sites",
        allow_subset=False,
        comparator=OccupancyComparator(),
    )


def necessary_guard(a, b, dimension, size):
    c1, c2 = (
        a.composition.fractional_composition.get_el_amt_dict(),
        b.composition.fractional_composition.get_el_amt_dict(),
    )
    if c1.keys() != c2.keys() or any(abs(c1[e] - c2[e]) > OCC_TOL for e in c1):
        return "composition"
    if max(len(a), len(b)) % min(len(a), len(b)):
        return "incommensurate_site_count"
    ratio = max(a.volume / len(a), b.volume / len(b)) / min(a.volume / len(a), b.volume / len(b))
    if size is not None and ratio > (1 + size) ** dimension + 1e-12:
        return "physical_size"
    return None


def crystallographic_controls(config=None, require_pass=True):
    import numpy as np
    from pymatgen.core import Lattice, Structure
    from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

    config = settings() if config is None else config

    def reduced(s):
        return s.get_primitive_structure(tolerance=0.0001).get_reduced_structure()

    base = Structure(
        Lattice.from_parameters(4.2, 5.1, 6.3, 76, 83, 69),
        ["La", "Ni", "Al", "H"],
        [[0.13, 0.17, 0.19], [0.34, 0.27, 0.41], [0.57, 0.72, 0.63], [0.86, 0.52, 0.91]],
    )
    shifted = base.copy()
    shifted.translate_sites(range(len(base)), [0.25, 0.32, -0.11], to_unit_cell=True)
    reordered = Structure(
        base.lattice, list(reversed(base.species_and_occu)), list(reversed(base.frac_coords))
    )
    rotation = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
    rotated = Structure(
        Lattice(base.lattice.matrix @ rotation.T),
        base.species_and_occu,
        base.cart_coords @ rotation.T,
        coords_are_cartesian=True,
    )
    basis = base.copy()
    basis.make_supercell([[-1, 0, 0], [0, 1, 0], [0, 0, 1]])
    supercell = base.copy()
    supercell.make_supercell([[2, 1, 0], [0, 1, 0], [0, 0, 1]])
    mirror = Structure(base.lattice, base.species_and_occu, -base.frac_coords)
    swapped = base.copy()
    swapped.replace(0, "Ni")
    swapped.replace(1, "La")
    no_h = base.copy()
    no_h.remove_species(["H"])
    mixed = base.copy()
    mixed.replace(1, {"Ni": 0.5, "Co": 0.5})
    changed = mixed.copy()
    changed.replace(1, {"Ni": 0.6, "Co": 0.4})
    slab = Structure(
        Lattice.orthorhombic(5, 6, 20),
        ["La", "Ni", "H"],
        [[0.13, 0.17, 0.43], [0.38, 0.61, 0.52], [0.72, 0.32, 0.57]],
    )
    vacuum = Structure(
        Lattice.orthorhombic(5, 6, 40),
        slab.species_and_occu,
        slab.cart_coords,
        coords_are_cartesian=True,
    )
    s1, n1 = canonical_slab(slab)
    s2, n2 = canonical_slab(vacuum)
    assert n1["dimension"] == n2["dimension"] == 2
    c14 = Structure.from_spacegroup(
        194,
        Lattice.hexagonal(5.2, 8.5),
        ["La", "Ni", "Ni"],
        [[1 / 3, 2 / 3, 0.0625], [0, 0, 0], [0.833333, 0.666667, 0.25]],
    )
    c15 = Structure.from_spacegroup(
        227, Lattice.cubic(7.4), ["La", "Ni"], [[0.125, 0.125, 0.125], [0.5, 0.5, 0.5]]
    )
    if abs(c15.composition["Ni"] / c15.composition["La"] - 2) > 1e-10:
        c15 = Structure(
            c15.lattice, ["Ni" if str(s.specie) == "La" else "La" for s in c15], c15.frac_coords
        )
    assert abs(c14.composition["Ni"] / c14.composition["La"] - 2) < 1e-10
    assert abs(c15.composition["Ni"] / c15.composition["La"] - 2) < 1e-10
    assert SpacegroupAnalyzer(c14, symprec=0.01).get_space_group_number() == 194
    assert SpacegroupAnalyzer(c15, symprec=0.01).get_space_group_number() == 227
    fixtures = [
        ("origin shift", base, shifted, True, 3),
        ("site ordering", base, reordered, True, 3),
        ("proper rotation", base, rotated, True, 3),
        ("negative determinant basis", base, basis, True, 3),
        ("equivalent supercell", base, supercell, True, 3),
        ("chiral inversion", base, mirror, False, 3),
        ("element site exchange", base, swapped, False, 3),
        ("different hydrogen content", base, no_h, False, 3),
        ("full mixed occupancy", mixed, mixed.copy(), True, 3),
        ("different mixed occupancy", mixed, changed, False, 3),
        ("vacuum invariance", s1, s2, True, 2),
        ("same-composition C14/C15 polymorphs", c14, c15, False, 3),
    ]
    checks = []
    for title, a, b, expected, dimension in fixtures:
        if dimension == 3:
            a, b = reduced(a), reduced(b)
        reason = necessary_guard(a, b, dimension, config["size_drift"])
        result = None if reason else matcher_for(config, dimension).get_rms_dist(a, b)
        got = result is not None
        checks.append(
            {
                "fixture": title,
                "expected_match": expected,
                "matched": got,
                "normalized_RMS": float(result[0]) if got else None,
                "pass": got == expected,
            }
        )
    if require_pass:
        assert all(x["pass"] for x in checks), checks
    return checks


def settings(rms=0.020):
    return {"stol": rms, "ltol": 0.05, "angle_tol": 2.0, "size_drift": None}


def composition_block(records, rms=0.020, *, policy="medoid"):
    """Cluster a single fractional composition. Each ID denotes one terminal record."""
    from itertools import combinations, product

    config = settings(rms)
    by_source = collections.defaultdict(list)
    prepared = {}
    for i, record in enumerate(records):
        _, counts, _ = occupied_sites(record)
        elements = set(counts) - {"H"}
        if len(elements) < 2 or not elements & RARE_EARTH or not elements <= ALLOY_ELEMENTS:
            continue
        by_source[record["source"]].append(i)
        prepared[i] = prepare(record)
    matchers = {d: matcher_for(config, d) for d in (2, 3)}
    edges = {}
    for i, j in combinations(prepared, 2):
        u, a = prepared[i]
        v, b = prepared[j]
        d = a["dimension"]
        if d != b["dimension"] or necessary_guard(u, v, d, None):
            continue
        match = matchers[d].get_rms_dist(u, v)
        if match is not None and match[0] <= rms:
            edges[i, j] = float(match[0])
    units = {}
    for group in by_source.values():
        own = set(group)
        links = {k: v for k, v in edges.items() if k[0] in own and k[1] in own}
        for cluster in complete_linkage(group, links, rms):
            units[min(cluster)] = cluster
    between = {}
    for i, j in combinations(sorted(units), 2):
        if records[i]["source"] == records[j]["source"]:
            continue
        diameter = max(
            edges.get(tuple(sorted(pair)), math.inf) for pair in product(units[i], units[j])
        )
        if diameter <= rms:
            between[i, j] = diameter
    for joint in complete_linkage(sorted(units), between, rms):
        yield [
            representative(
                [records[j] for j in units[k]], units[k].index(medoid(units[k], edges)), policy
            )
            for k in joint
        ]


def representative(unit, index, policy="medoid"):
    """Choose one member after clustering, before any protocol-specific analysis."""
    central = unit[index]
    if policy == "medoid":
        return central
    if policy != "energy":
        raise ValueError(f"Unknown representative policy: {policy}")
    if any(
        x.get("selection_energy") is None or not math.isfinite(x["selection_energy"]) for x in unit
    ):
        return central
    best = min(unit, key=lambda x: x["selection_energy"])
    return central if central["selection_energy"] <= best["selection_energy"] + 1e-8 else best


def benchmark(pairs):
    """Evaluate labelled pairs independently at each RMS in the calibration grid."""
    import hashlib
    from collections import defaultdict
    from statistics import mean

    grid = (0.0025, 0.005, 0.0075, 0.010, 0.015, 0.020, 0.025, 0.030, 0.040, 0.050, 0.075, 0.100)
    groups = defaultdict(list)
    for pair in pairs:
        if pair["label"] == "uncertain":
            continue
        if pair["label"] not in {"positive", "negative"}:
            raise ValueError(pair["label"])
        key = pair["key"]
        split = (
            "holdout"
            if int(hashlib.sha256(key.encode()).hexdigest()[:8], 16) % 5 == 0
            else "development"
        )
        a, da = prepare(pair["first"])
        b, db = prepare(pair["second"])
        dim = da["dimension"]
        eligible = dim == db["dimension"] and not necessary_guard(a, b, dim, None)
        for rms in grid:
            ok = eligible and matcher_for(settings(rms), dim).get_rms_dist(a, b) is not None
            groups[rms, pair["domain"], split, pair["label"], key].append(int(ok))
    by_domain = defaultdict(lambda: defaultdict(list))
    for (rms, domain, split, label, key), hits in groups.items():
        by_domain[rms, domain, split][label].append(hits)
    controls = {
        r: sum(x["pass"] for x in crystallographic_controls(settings(r), require_pass=False))
        for r in grid
    }
    for (rms, domain, split), classes in sorted(by_domain.items()):
        if len(classes) != 2:
            raise ValueError("Both label classes are needed in each split")
        yield [
            rms,
            controls[rms],
            domain,
            split,
            *[sum(map(len, classes[c])) for c in ("positive", "negative")],
            *[mean(map(mean, classes[c])) for c in ("positive", "negative")],
        ]


if __name__ == "__main__":
    for row in crystallographic_controls():
        print(row["fixture"], row["pass"])
