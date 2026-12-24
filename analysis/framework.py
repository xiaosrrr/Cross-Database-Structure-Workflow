"""Explicit periodic structure relations in Angstrom, degree and fractional coordinates.

This module proves structure correspondence, never synthesis or phase-transition
history. Original cells, occupancies and chemistry are not modified in place.
"""

from __future__ import annotations

import collections
import hashlib
import json

import numpy as np
import prototypes as classifier
from pymatgen.analysis.structure_matcher import (
    ElementComparator,
    SiteOrderedIStructure,
    StructureMatcher,
)
from pymatgen.core import Lattice, Structure

REVISION = "symmetry-embedding-shell-path-v2"
SYMPREC = classifier.SYMPREC


class ExactCacheStructureMatcher(StructureMatcher):
    """Same pymatgen reduction, cached by exact bytes instead of equality scans.

    Structures sharing composition collide in pymatgen's LRU hash buckets. A
    catalog sweep otherwise spends most time comparing unrelated cached cells.
    This cache never bins coordinates or changes the reduction algorithm.
    """

    _exact_reductions = collections.OrderedDict()

    @classmethod
    def _get_reduced_structure(cls, struct, primitive_cell=True, niggli=True):
        key = (
            struct.lattice.matrix.tobytes(),
            struct.frac_coords.tobytes(),
            tuple(
                tuple((str(species), amount) for species, amount in site.species.items())
                for site in struct
            ),
            repr(struct.properties),
            tuple(repr(site.properties) for site in struct),
            primitive_cell,
            niggli,
        )
        if key not in cls._exact_reductions:
            cls._exact_reductions[key] = StructureMatcher._get_reduced_istructure.__wrapped__(
                SiteOrderedIStructure.from_sites(struct), primitive_cell, niggli
            )
            if len(cls._exact_reductions) > 2048:
                cls._exact_reductions.popitem(last=False)
        cls._exact_reductions.move_to_end(key)
        return Structure.from_sites(cls._exact_reductions[key])

    def _get_lattices(self, target_lattice, structure, supercell_size=1):
        candidates = []
        for lattice, matrix in super()._get_lattices(target_lattice, structure, supercell_size):
            stretches = np.linalg.svd(
                np.linalg.solve(target_lattice.matrix, lattice.matrix), compute_uv=False
            )
            stretches /= np.prod(stretches) ** (1 / 3)
            strain = float(np.max(np.abs(stretches - 1)))
            candidates.append((strain, tuple(matrix.flat), lattice, matrix))
        # Pymatgen stops on tiny site RMS. Sorting the admissible bases prevents
        # an equal-RMS, distorted basis from outranking an exact self-isometry.
        for _, _, lattice, matrix in sorted(candidates, key=lambda row: row[:2]):
            yield lattice, matrix


def fast_matcher(**overrides):
    options = dict(
        ltol=0.15,
        stol=0.10,
        angle_tol=5,
        primitive_cell=False,
        scale=True,
        attempt_supercell=False,
        comparator=ElementComparator(),
    )
    options.update(overrides)
    return ExactCacheStructureMatcher(**options)


_point_orders = {}


def point_order(number):
    if not _point_orders:
        import spglib

        for hall in range(1, 531):
            kind = spglib.get_spacegroup_type(hall)
            if kind.number not in _point_orders:
                operations = spglib.get_symmetry_from_database(hall)
                _point_orders[kind.number] = len(
                    {tuple(rotation.flat) for rotation in operations["rotations"]}
                )
    return _point_orders[number]


def digest(value):
    return hashlib.sha256(
        json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def operation_dataset(structure, tolerance=SYMPREC):
    signatures = {}
    numbers = [signatures.setdefault(str(site.species), len(signatures) + 1) for site in structure]
    request = {
        "cell": [structure.lattice.matrix.tolist(), structure.frac_coords.tolist(), numbers],
        "symprec": tolerance,
        "operations": True,
    }
    result = classifier.symmetry_request(request)
    if result.get("number") and "primitive_lattice" not in result:
        classifier.close_symmetry_process()
        result = classifier.symmetry_request(request)
    return result


def complete_group_index(parent, child, gd, hd):
    parent_multiplicity = round(parent.volume / abs(np.linalg.det(gd["primitive_lattice"])))
    child_multiplicity = round(child.volume / abs(np.linalg.det(hd["primitive_lattice"])))
    translations = parent_multiplicity / child_multiplicity
    point_ratio = point_order(gd["number"]) / point_order(hd["number"])
    total = translations * point_ratio
    if abs(translations - round(translations)) > 1e-6 or abs(total - round(total)) > 1e-6:
        return {"valid": False, "reason": "noninteger_complete_space_group_index"}
    return {
        "valid": True,
        "index": round(total),
        "translation_index": round(translations),
        "point_group_index": point_ratio,
        "parent_cell_primitive_multiplicity": parent_multiplicity,
        "child_cell_primitive_multiplicity": child_multiplicity,
        "common_cell_stabilizer_index": len(gd["rotations"]) / len(hd["rotations"]),
        "operation_dataset_schema": 2,
        "parent_symmetry_version": gd.get("spglib"),
        "child_symmetry_version": hd.get("spglib"),
    }


def projected_structure(geometry, evidence):
    lattice, occupied, coords = classifier.sites(geometry)
    assignment = [None] * len(occupied)
    site_indices = evidence.get("role_site_indices")
    if site_indices is None:
        site_indices = {
            role: [i for i, site in enumerate(occupied) if set(site) <= set(elements)]
            for role, elements in evidence["role_mapping"].items()
        }
    for role, indices in site_indices.items():
        for i in indices:
            if not 0 <= i < len(assignment) or assignment[i] is not None:
                raise ValueError("Role sites must partition occupied sites exactly")
            assignment[i] = role
            if not set(occupied[i]) <= set(evidence["role_mapping"][role]):
                raise ValueError("Role indices disagree with actual species")
    if any(role is None for role in assignment):
        raise ValueError("Unassigned occupied site")
    if any(abs(sum(site.values()) - 1) > 1e-6 for site in occupied):
        raise ValueError("A fully occupied relation cannot absorb a vacancy")
    # Atomic-number labels are only role encodings, not fictitious chemistry.
    from pymatgen.core import Element

    markers = ("H", "He", "Li", "Ne", "Na", "Mg") + tuple(
        Element.from_Z(z).symbol for z in range(13, 39)
    )
    symbols = {role: markers[j] for j, role in enumerate(sorted(set(assignment)))}
    raw = Structure(lattice, [symbols[role] for role in assignment], coords)
    target = classifier.strict_primitive(raw)
    parent = classifier.reference(
        evidence["label"], tuple(symbols[chr(65 + j)] for j in range(len(symbols)))
    )
    return target, parent


def symmetry_embedding(child, parent):
    """Embed operations through a role-preserving site bijection, in one cell basis.

    Parent and child sites must already have corresponding indices. Each child
    operation must induce the same site permutation as a parent operation with
    the identical integral rotation. Translation differences must have one
    common origin shift. The finite translation-quotient group index is checked.
    """
    if len(child) != len(parent) or [str(s.species) for s in child] != [
        str(s.species) for s in parent
    ]:
        return {"verified": False, "reason": "no_role_preserving_bijection"}
    gd, hd = operation_dataset(parent), operation_dataset(child)
    if not gd.get("number") or not hd.get("number"):
        return {"verified": False, "reason": "native_symmetry_unavailable"}
    g_rot, g_trans = np.asarray(gd["rotations"]), np.asarray(gd["translations"])
    h_rot, h_trans = np.asarray(hd["rotations"]), np.asarray(hd["translations"])
    if len(g_rot) % len(h_rot):
        return {
            "verified": False,
            "reason": "noninteger_group_index",
            "parent_order": len(g_rot),
            "child_order": len(h_rot),
        }
    q, y = parent.frac_coords, child.frac_coords
    du = (y - q + 0.5) % 1 - 0.5
    origin = du.mean(axis=0)
    labels = np.array([str(site.species) for site in child])
    g_by_rotation = collections.defaultdict(list)
    for i, rot in enumerate(g_rot):
        g_by_rotation[tuple(rot.flat)].append(i)
    embeddings, max_origin_error = [], 0.0
    for rotation, translation in zip(h_rot, h_trans):
        moved = y @ rotation.T + translation
        distances = child.lattice.get_all_distances(moved, y)
        distances[labels[:, None] != labels[None, :]] = np.inf
        permutation = distances.argmin(axis=1)
        if (
            len(set(permutation)) != len(y)
            or distances[np.arange(len(y)), permutation].max() > 2 * SYMPREC
        ):
            return {"verified": False, "reason": "child_operation_does_not_biject_sites"}
        parent_translations = (q[permutation] - q @ rotation.T) % 1
        inferred = parent_translations[0]
        spread = (parent_translations - inferred + 0.5) % 1 - 0.5
        if np.max(np.linalg.norm(spread @ parent.lattice.matrix, axis=1)) > 2 * SYMPREC:
            return {"verified": False, "reason": "child_permutation_not_parent_operation"}
        hit = None
        for i in g_by_rotation[tuple(rotation.flat)]:
            delta = (g_trans[i] - inferred + 0.5) % 1 - 0.5
            if np.linalg.norm(delta @ parent.lattice.matrix) <= 2 * SYMPREC:
                hit = i
                break
        if hit is None:
            return {"verified": False, "reason": "rotation_translation_not_in_parent"}
        delta = (translation - g_trans[hit] - (np.eye(3) - rotation) @ origin + 0.5) % 1 - 0.5
        error = float(np.linalg.norm(delta @ child.lattice.matrix))
        max_origin_error = max(error, max_origin_error)
        if error > 4 * SYMPREC:
            return {"verified": False, "reason": "inconsistent_common_origin", "error_A": error}
        embeddings.append(hit)
    if len(set(embeddings)) != len(h_rot):
        return {"verified": False, "reason": "noninjective_operation_embedding"}
    # Verify the embedded set is closed modulo lattice translations. Space-group
    # numbers or point-group inclusion alone never substitute for this check.
    for a in embeddings:
        for b in embeddings:
            rot = g_rot[a] @ g_rot[b]
            trans = (g_rot[a] @ g_trans[b] + g_trans[a]) % 1
            hit = False
            for i in g_by_rotation[tuple(rot.flat)]:
                delta = (g_trans[i] - trans + 0.5) % 1 - 0.5
                if i in embeddings and np.max(np.abs(delta)) < 1e-6:
                    hit = True
                    break
            if not hit:
                return {"verified": False, "reason": "embedded_operations_not_closed"}
    index = complete_group_index(parent, child, gd, hd)
    if not index["valid"]:
        return {"verified": False, **index}
    return {
        "verified": True,
        "parent_sg": gd["number"],
        "child_sg": hd["number"],
        "parent_order": len(g_rot),
        "child_order": len(h_rot),
        **index,
        "common_origin_shift_fractional": origin.tolist(),
        "origin_residual_A": max_origin_error,
        "parent_operation_indices": embeddings,
        "operation_set_sha256": digest([gd, hd]),
        "identity_subgroup_only": len(h_rot) == 1,
    }


def continuous_shell_path(child, parent):
    """Prove a separated coordination shell along an affine Cartesian path.

    Both endpoints are volume-normalized to N Angstrom^3. No bond-radius table
    or guessed valence is used. Edge squared length is quadratic in path
    parameter: its extrema on [0,1] are checked analytically, not sampled.
    A singular-value/displacement bound excludes all more distant image edges.
    The reference boundary is the largest relative radial gap whose inner
    radius is within 1.35 times its nearest neighbor, with at most 24 neighbors.
    Near-equal reference distances are grouped, not split into artificial shells.
    """
    n = len(parent)
    l0 = parent.lattice.matrix * (n / parent.volume) ** (1 / 3)
    l1 = child.lattice.matrix * (n / child.volume) ** (1 / 3)
    u, _, vt = np.linalg.svd(l0.T @ l1)
    l0 = l0 @ (u @ vt)  # Remove arbitrary rigid orientation only.
    q = parent.frac_coords
    delta = (child.frac_coords - q + 0.5) % 1 - 0.5
    y = q + delta
    ref = Structure(Lattice(l0), parent.species, q)
    radius = 2.5
    while True:
        center, other, image, distance = ref.get_neighbor_list(radius, numerical_tol=1e-9)
        complete = all(
            len(distance[center == i]) >= 2 and np.ptp(distance[center == i]) > 1e-5
            for i in range(n)
        )
        if complete or radius >= 2 * max(ref.lattice.abc):
            break
        radius = min(2 * radius, 2 * max(ref.lattice.abc))
    cutoffs, relative_gaps = [], []
    for i in range(n):
        values = np.sort(distance[center == i])
        if len(values) < 2:
            return {"verified": False, "reason": "first_shell_unavailable"}
        choices = [
            (float(values[k + 1] / values[k] - 1), k)
            for k in range(min(24, len(values) - 1))
            if values[k] <= 1.35 * values[0] and values[k + 1] - values[k] > 1e-5
        ]
        if not choices:
            return {"verified": False, "reason": "second_distance_shell_unavailable"}
        gap, boundary = max(choices, key=lambda item: (item[0], -item[1]))
        relative_gaps.append(gap)
        cutoffs.append(float((values[boundary] + values[boundary + 1]) / 2))
    transform = np.linalg.solve(l0, l1)
    lower_stretch = 1 - float(np.linalg.norm(transform - np.eye(3), 2))
    displacement = delta @ l1
    umax = float(np.linalg.norm(displacement, axis=1).max(initial=0))
    if lower_stretch <= 0:
        return {"verified": False, "reason": "no_positive_uniform_path_bound"}
    search_radius = (max(cutoffs) + 2 * umax) / lower_stretch + 1e-6
    center, other, image, distance = ref.get_neighbor_list(search_radius, numerical_tol=1e-9)
    edge0 = (q[other] + image - q[center]) @ l0
    edge1 = (y[other] + image - y[center]) @ l1
    step = edge1 - edge0
    a = np.sum(step * step, axis=1)
    b = 2 * np.sum(edge0 * step, axis=1)
    c = np.sum(edge0 * edge0, axis=1)
    minima_at = np.clip(-b / (2 * np.maximum(a, 1e-30)), 0, 1)
    minima = a * minima_at**2 + b * minima_at + c
    maxima = np.maximum(c, a + b + c)
    cuts = np.asarray(cutoffs)[center] ** 2
    edges = c < cuts
    crossed_edges = int(np.sum(edges & (maxima >= cuts - 1e-10)))
    crossed_nonedges = int(np.sum(~edges & (minima <= cuts + 1e-10)))
    collisions = int(np.sum(minima < 1e-12))
    verified = crossed_edges == crossed_nonedges == collisions == 0
    return {
        "verified": verified,
        "reason": "continuous_first_shell_preserved"
        if verified
        else "site_collision_on_path"
        if collisions
        else "first_shell_changes_on_path",
        "broken_directed_edges": crossed_edges,
        "formed_directed_edges": crossed_nonedges,
        "colliding_periodic_pairs": collisions,
        "path_minimum_normalized_distance": float(np.sqrt(minima.min())),
        "directed_edges": int(edges.sum()),
        "coordination_numbers": np.bincount(center[edges], minlength=n).tolist(),
        "normalized_shell_cutoffs": cutoffs,
        "finite_image_search_radius": search_radius,
        "relative_radial_gaps": relative_gaps,
        "shell_rule": "max relative radial gap; inner radius <=1.35 nearest; degree <=24",
        "uniform_stretch_lower_bound": lower_stretch,
        "max_normalized_displacement": umax,
        "path": "Cartesian affine endpoints and cell; analytic quadratic extrema for all potentially crossing periodic images",
    }


def audit_distortion(geometry, evidence):
    target, parent = projected_structure(geometry, evidence)
    if len(target) != len(parent):
        return {
            "status": "not_reproduced",
            "reason": "primitive_site_counts_differ_after_translation_reduction",
            "target_sites": len(target),
            "reference_sites": len(parent),
            "geometry_sha256": digest(geometry),
        }
    transform = classifier._matcher.get_transformation(target, parent)
    if transform is None:
        return {"status": "not_reproduced", "reason": "stored_geometric_match_not_reproduced"}
    matrix, translation, mapping = transform
    aligned = parent.copy()
    aligned.make_supercell(matrix)
    aligned.translate_sites(range(len(aligned)), translation)
    if len(mapping) != len(target) or any(i is None for i in mapping):
        return {"status": "not_reproduced", "reason": "incomplete_site_bijection"}
    aligned = Structure.from_sites([aligned[i] for i in mapping])
    fit = classifier.fit(target, parent, allow_symmetry_change=True)
    if fit is None:
        return {"status": "not_reproduced", "reason": "current_geometry_threshold_not_reproduced"}
    group = symmetry_embedding(target, aligned)
    shell = continuous_shell_path(target, aligned) if group["verified"] else None
    status = (
        "verified_displacive_relation"
        if group["verified"] and shell["verified"]
        else "group_only_coordination_changes"
        if group["verified"]
        else "no_group_embedding"
    )
    # Mappings below refer explicitly to primitive role cells; occupied original
    # site-index partitions are preserved in the original evidence unchanged.
    return {
        "status": status,
        "revision": REVISION,
        "group_subgroup_verified": group["verified"],
        "local_coordination_verified": bool(shell and shell["verified"]),
        "symprec_A": SYMPREC,
        "group_embedding": group,
        "continuous_coordination": shell,
        "fit": fit,
        "reference_to_target_cell_matrix": np.asarray(matrix).tolist(),
        "reference_origin_translation": np.asarray(translation).tolist(),
        "primitive_target_to_transformed_reference_sites": list(map(int, mapping)),
        "target_primitive_cell": [
            target.lattice.matrix.tolist(),
            target.frac_coords.tolist(),
            [str(s.species) for s in target],
        ],
        "geometry_sha256": digest(geometry),
        "scope": "structural relation; no synthesis or phase-transition history inferred",
    }


MAX_CELL_RATIO = 4
RMS_MAX = 0.05
MAX_SITE = 0.10
SEARCH_STRAIN_MAX = 0.20
_pair_matcher = None


def initialize_hydride_search(reference_path):
    global _pair_matcher
    classifier.initialize(reference_path)
    classifier.PROTOTYPE_SHAPE_STRAIN_MAX = SEARCH_STRAIN_MAX
    classifier._matcher = fast_matcher(ltol=0.25, angle_tol=10)
    _pair_matcher = fast_matcher(
        ltol=0.25, angle_tol=10, attempt_supercell=True, supercell_size="num_sites"
    )


def framework_structure(geometry):
    from pymatgen.core import Structure

    lattice, occupied, positions = classifier.sites(geometry, remove_h=True)
    if any(abs(sum(site.values()) - 1) > 1e-6 for site in occupied):
        raise ValueError("partial_nonhydrogen_occupancy")
    structure = Structure(lattice, occupied, positions)
    if (
        len(structure) > 1
        and (structure.distance_matrix + __import__("numpy").eye(len(structure)) * 1e6).min() < 0.1
    ):
        raise ValueError("overlapping_nonhydrogen_sites")
    return classifier.strict_primitive(structure)


def structural_pair(hydride, parent, strain_max=SEARCH_STRAIN_MAX):
    """Conservative, element/occupancy-preserving structural correspondence.

    Isotropic volume change is measured separately. A broad geometric search
    alone is insufficient: require an explicit integral cell/site bijection,
    operation embedding and an analytically continuous coordination shell.
    """
    import numpy as np
    from pymatgen.core import Structure

    nh, np_ = len(hydride), len(parent)
    large, small = max(nh, np_), min(nh, np_)
    if large % small or large // small > MAX_CELL_RATIO:
        return {"supported": False, "reason": "primitive_cell_ratio_outside_1_to_4"}
    if hydride.composition.fractional_composition != parent.composition.fractional_composition:
        return {"supported": False, "reason": "nonhydrogen_occupancy_composition_differs"}
    # get_transformation constructs the second argument in the first cell.
    reverse = np_ > nh
    target, ref = (parent, hydride) if reverse else (hydride, parent)
    distance = _pair_matcher.get_rms_dist(target, ref)
    if distance is None:
        return {"supported": False, "reason": "no_complete_geometric_correspondence"}
    rms, maximum = map(float, distance)
    if rms > RMS_MAX or maximum > MAX_SITE:
        return {
            "supported": False,
            "reason": "site_displacement_exceeds_limit",
            "rms": rms,
            "max_site": maximum,
        }
    transformation = _pair_matcher.get_transformation(target, ref)
    if transformation is None:
        return {"supported": False, "reason": "missing_integral_cell_correspondence"}
    matrix, translation, mapping = transformation
    aligned = ref.copy()
    aligned.make_supercell(matrix)
    aligned.translate_sites(range(len(aligned)), translation)
    if (
        len(mapping) != len(target)
        or any(j is None for j in mapping)
        or len(set(mapping)) != len(target)
    ):
        return {"supported": False, "reason": "site_mapping_not_bijective"}
    aligned = Structure.from_sites([aligned[j] for j in mapping])
    if [str(s.species) for s in target] != [str(s.species) for s in aligned]:
        return {"supported": False, "reason": "species_or_occupancy_not_preserved"}
    stretch = np.linalg.svd(
        np.linalg.solve(target.lattice.matrix, aligned.lattice.matrix), compute_uv=False
    )
    stretch /= np.prod(stretch) ** (1 / 3)
    strain = float(np.max(np.abs(stretch - 1)))
    out = {
        "supported": False,
        "rms": round(rms, 9),
        "max_site": round(maximum, 9),
        "shape_strain": round(strain, 9),
        "cell_ratio": large // small,
        "mapping_direction": "hydride_into_parent_cell" if reverse else "parent_into_hydride_cell",
        "integral_cell_matrix": np.asarray(matrix).tolist(),
        "origin_translation_fractional": np.asarray(translation).tolist(),
        "target_to_transformed_reference_sites": list(map(int, mapping)),
        "volume_change_per_nonhydrogen_atom_percent": 100
        * ((hydride.volume / nh) / (parent.volume / np_) - 1),
    }
    if strain > strain_max:
        return {**out, "reason": "shape_strain_exceeds_search_envelope"}
    child, mother = (aligned, target) if reverse else (target, aligned)
    group = symmetry_embedding(child, mother)
    out["group_embedding"] = group
    if not group["verified"]:
        return {**out, "reason": "operation_embedding_not_verified"}
    shell = continuous_shell_path(child, mother)
    out["continuous_coordination"] = shell
    if not shell["verified"]:
        return {**out, "reason": "continuous_coordination_not_verified"}
    unchanged = group.get("index") == 1 and rms <= 0.005 and strain <= 0.02
    return {
        **out,
        "supported": True,
        "reason": "verified_structural_correspondence",
        "change": "retained" if unchanged else "distorted",
        "physical_hydrogenation_history_proven": False,
    }


def classify_framework(geometry):
    """Classify occupied metal sites under the active parent or hydride search limits."""
    from pymatgen.core import Structure

    lattice, occupied, positions = classifier.sites(geometry)
    totals = collections.Counter()
    for site in occupied:
        totals.update(site)
    rich = totals["Mg"] > 0.5 * sum(totals.values())
    if any(abs(sum(site.values()) - 1) > 1e-6 for site in occupied):
        return {
            "families": ["Mg-rich", "Other"] if rich else ["Other"],
            "status": "partial_nonhydrogen_occupancy",
            "prototype_evidence": [],
            "candidates": [],
        }
    rare = set(totals) & classifier.RARE
    if not rare:
        return {
            "families": ["Other"],
            "status": "no_rare_earth_in_nonhydrogen_framework",
            "prototype_evidence": [],
            "candidates": [],
        }
    row = {
        "geometry": geometry,
        "kind": 0,
        "properties": {},
        "family": 8 if rich else 0,
    }
    _, exact, status = classifier.classify_sites(row, ())
    chemical = Structure(lattice, occupied, positions)
    sg = classifier.spacegroup(chemical)
    candidates = row.get("prototype_candidates", [])
    extra_candidates = []
    extra = classifier.framework_derivative_hits(
        lattice,
        occupied,
        positions,
        sorted(totals),
        totals,
        rare,
        sg,
        None,
        candidates=extra_candidates,
        exhaustive_candidates=True,
    )
    exact.extend(extra)
    candidates.extend(extra_candidates)
    accepted, pending = [], []
    seen = set()
    for evidence in exact + candidates:
        key = (
            evidence["label"],
            digest(evidence.get("role_site_indices", evidence["role_mapping"])),
        )
        if key in seen:
            continue
        seen.add(key)
        if (
            evidence.get("match_kind") == "candidate_distorted_derivative"
            or evidence["shape_strain"] > 0.10
        ):
            audit = audit_distortion(geometry, evidence)
            evidence["framework_review"] = audit
            if audit["status"] != "verified_displacive_relation":
                pending.append(evidence)
                continue
            evidence.update(
                match_kind="verified_derivative",
                derivative_type="verified_framework_distortion",
                group_subgroup_verified=True,
            )
        accepted.append(evidence)
    auxiliary = {"Mg-rich"} if row["family"] else set()
    families, accepted, status = classifier.finish_classification(auxiliary, accepted, pending)
    sensitivity = {}
    for tolerance in (SYMPREC,):
        labels = {}
        numbers = [labels.setdefault(str(site.species), len(labels) + 1) for site in chemical]
        value = classifier.symmetry_request(
            {
                "cell": [lattice.matrix.tolist(), chemical.frac_coords.tolist(), numbers],
                "symprec": tolerance,
            }
        )
        sensitivity[str(tolerance)] = value.get("number")
    return {
        "families": families,
        "status": status,
        "prototype_evidence": accepted,
        "candidates": pending,
        "nonhydrogen_space_groups": sensitivity,
        "coordinates_relaxed": False,
        "geometry_sha256": digest(geometry),
    }
