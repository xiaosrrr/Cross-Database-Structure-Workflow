"""Site-role validation of storage prototypes on occupied host frameworks."""

from __future__ import annotations

import atexit
import collections
import itertools
import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
from pymatgen.core import Lattice, Structure

RARE = set("Sc Y La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu".split())
A_ALLOWED = RARE | set(
    "Li Na K Rb Cs Fr Be Mg Ca Sr Ba Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr".split()
)
SUPERLATTICE = {
    "AB3_hP24_194_cf_abdk-001",
    "A2B7_hP36_194_2f_aefhk-001",
    "A7B2_hR18_166_a2cdh_2c-001",
    "A5B19_hR24_166_a2c_b3c2h-001",
    "LIT_PuNi3_Hayakawa2005",
    "LIT_Pr5Co19_Hayakawa2005",
    "MODEL_AB4_3R_Khan1974",
    "MODEL_AB4_2H_Khan1974",
}
SYMPREC = 0.01
PROTOTYPE_SHAPE_STRAIN_MAX = 0.10
SOURCE_SPACE_GROUP_POLICY = "separate_source_and_local_geometry"
# Explicit conventional roles for references whose chemistry alone cannot
# identify the storage-alloy A sublattice. AFLOW's lexical role is unchanged.
CONVENTIONAL_A = {
    "AB3_cP4_221_a_c-001": "Au",  # L12, AuCu3
    "AB2_hP3_191_a_d-001": "Al",  # C32, AlB2
    "AB5_cF24_216_a_ce-001": "Au",  # C15b: 4a, not all Be sites
    "AB4_hP30_194_h_afhk-001": "Ba",  # Registered BaLi4 layered reference
}
C15 = "A2B_cF24_227_c_b-001"
# Frozen AFLOW catalogue: C15b (AuBe5, ICSD 611643), ordered
# Cu4MgSn (ICSD 103055), and C15 MgCu2 (ICSD 108388).
# C15b 4a + 4c -> C15 8b (A); C15b 16e -> C15 16c (B).
# A shared chemical element may occupy both roles: never collapse by element.
PARENT_RELATIONS = {
    "AB5_cF24_216_a_ce-001": {
        "parent": C15,
        "wyckoff_roles": {"a": "A", "c": "A", "e": "B"},
        "basis": "C15b-to-C15: 4a+4c -> 8b; 16e -> 16c; AFLOW C15b, ICSD 611643",
    },
    "A4BC_cF24_216_e_a_c-001": {
        "parent": C15,
        "wyckoff_roles": {"a": "A", "c": "A", "e": "B"},
        "basis": "ordered C15b decoration Cu4MgSn, ICSD 103055; 4a+4c -> C15 8b; 16e -> 16c",
    },
}
FRAMEWORK_DERIVATIVE_BASIS = (
    "Complete occupied-site role decoration of the reference framework; "
    "structural membership, not a synthesis or phase-transition history"
)
LITERATURE_REFERENCES = {
    "LIT_PuNi3_Hayakawa2005": {
        "prototype": "PuNi3",
        "sg": 166,
        "n_species": 2,
        "reference_role_formula": "A3B",
        "lattice": [5.0559, 5.0559, 24.486, 90, 90, 120],
        "species": ["Pu", "Pu", "Ni", "Ni", "Ni"],
        "coords": [
            [0, 0, 0],
            [0, 0, 0.1415],
            [0, 0, 0.5],
            [0, 0, 0.3315],
            [0.5001, -0.5001, 0.0828],
        ],
        "table": 5,
        "conventional_sites": 36,
        "primitive_sites": 12,
    },
    "LIT_Pr5Co19_Hayakawa2005": {
        "prototype": "Pr5Co19",
        "sg": 194,
        "n_species": 2,
        "reference_role_formula": "A19B5",
        "lattice": [5.0403, 5.0403, 32.232, 90, 90, 120],
        "species": ["Pr", "Pr", "Pr", "Co", "Co", "Co", "Co", "Co", "Co", "Co"],
        "coords": [
            [1 / 3, 2 / 3, 0.25],
            [1 / 3, 2 / 3, 0.1280],
            [1 / 3, 2 / 3, 0.0193],
            [0, 0, 0],
            [0, 0, 0.25],
            [2 / 3, 1 / 3, 0.25],
            [0, 0, 0.1261],
            [2 / 3, 1 / 3, 0.1244],
            [0.1694, 0.3388, -0.0625],
            [0.1658, 0.3316, -0.1888],
        ],
        "table": 6,
        "conventional_sites": 48,
        "primitive_sites": 48,
    },
}
LITERATURE_SOURCE = {
    "reference_catalog": "literature",
    "doi": "10.2320/matertrans.46.1393",
    "source_url": "https://www.jstage.jst.go.jp/article/matertrans/46/6/46_6_1393/_pdf",
    "reference_note": "Binary role projection of the reported La/Mg and Ni/Co Rietveld framework; prototype names identify the stacking type, not a new AFLOW entry or measured pure-binary lattice",
}


def stacking_model(n, polytype):
    """Ideal [A2B4]+n[AB5] sites; a model, never a measured refinement.

    Each block has one triangular B plane, n AB2 planes, n+1 B3
    kagome planes and two terminal A planes. The 2H blocks alternate
    their in-plane orientation; 3R blocks use the R centering translations.
    Lengths are in angstrom and coordinates are fractional.
    """
    if n < 1 or polytype not in ("2H", "3R"):
        raise ValueError("Unsupported stacking model")
    multiplicity = 3 if polytype == "3R" else 2
    layers = [
        ("Ni", [0, 0], 0),
        ("La", [1 / 3, 2 / 3], 1 / 6),
        ("La", [1 / 3, 2 / 3], n + 1 - 1 / 6),
    ]
    for k in range(1, n + 1):
        layers.extend([("La", [1 / 3, 2 / 3], k), ("Ni", [0, 0], k), ("Ni", [2 / 3, 1 / 3], k)])
    for k in range(n + 1):
        layers.extend(
            ("Ni", xy, k + 0.5) for xy in ([5 / 6, 1 / 6], [1 / 3, 1 / 6], [5 / 6, 2 / 3])
        )
    species, positions = [], []
    for block in range(multiplicity):
        for element, xy, z in layers:
            planar = (
                [(xy[0] + block * 2 / 3) % 1, (xy[1] + block / 3) % 1]
                if polytype == "3R"
                else [(value * (-1 if block else 1)) % 1 for value in xy]
            )
            species.append(element)
            positions.append([*planar, (z / (n + 1) + block) / multiplicity])
    # Use La5MgNi24 lattice parameters (Zhang et al., 2012) with ideal internal coordinates.
    return Structure(
        Lattice.hexagonal(5.0344, multiplicity * (n + 1) * 60.322 / 15), species, positions
    )


for _polytype in ("3R", "2H"):
    _model = stacking_model(4, _polytype)
    LITERATURE_REFERENCES["MODEL_AB4_" + _polytype + "_Khan1974"] = {
        "prototype": "AB4-" + _polytype,
        "sg": 166 if _polytype == "3R" else 194,
        "n_species": 2,
        "reference_role_formula": "AB4",
        "lattice": list(_model.lattice.parameters),
        "species": [site.specie.symbol for site in _model],
        "coords": _model.frac_coords.tolist(),
        "table": None,
        "conventional_sites": len(_model),
        "primitive_sites": 30 if _polytype == "3R" else 60,
        "reference_catalog": "literature",
        "ideal_stacking_model": True,
        "expanded_sites": True,
        "doi": "10.1002/pssa.2210230211",
        "source_url": "https://doi.org/10.1002/pssa.2210230211",
        "reference_note": "Explicit ideal [A2B4]+4[AB5] "
        + _polytype
        + " role framework, not measured atomic coordinates; metric anchor "
        "a=5.0344 A, c(3R)=60.322 A from La5MgNi24, "
        "doi:10.1016/j.ijhydene.2011.12.096. AB4-3R observed; "
        "AB4-2H is the corresponding ideal polytype. Membership still "
        "requires complete occupied-site and symmetry/metric verification.",
    }
del _model, _polytype


def read_reference_catalog(pool):
    catalog = {label: dict(x["meta"]) for label, x in pool.items()}
    for label, data in LITERATURE_REFERENCES.items():
        catalog[label] = {**LITERATURE_SOURCE, **data}
    return catalog


REFERENCE_AUDIT = {}
_pool = _catalog = _matcher = None
_references = collections.OrderedDict()
_primitive_templates = collections.OrderedDict()
_sg_process = None
_reference_index = collections.defaultdict(list)
_framework_index = collections.defaultdict(list)
_derivative_index = collections.defaultdict(list)
_derivative_fractions = set()
_indexed_labels = set()
_sg_cache = collections.OrderedDict()


class SymmetryFailure(ValueError):
    """An isolated native calculation failed without invalidating its caller."""


def close_symmetry_process():
    global _sg_process
    process, _sg_process = _sg_process, None
    if process is not None:
        if process.poll() is None:
            process.terminate()
        process.wait()
        process.stdin.close()
        process.stdout.close()


atexit.register(close_symmetry_process)


def symmetry_request(payload):
    global _sg_process
    encoded = json.dumps(payload, separators=(",", ":"))
    if _sg_process is None or _sg_process.poll() is not None:
        close_symmetry_process()
        _sg_process = subprocess.Popen(
            [sys.executable, str(Path(__file__).resolve()), "--space-group"],
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL,
            text=True,
            encoding="utf-8",
            creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
        )
    try:
        _sg_process.stdin.write(encoded + "\n")
        _sg_process.stdin.flush()
        line = _sg_process.stdout.readline()
        if not line:
            code = _sg_process.wait()
            raise SymmetryFailure(f"native symmetry process exited: {code}")
        return json.loads(line)
    except (OSError, ValueError) as error:
        close_symmetry_process()
        raise SymmetryFailure(str(error)) from error


# Non-storage prototypes are needed to detect competing parent assignments.
COMPETING_REFERENCES = {
    "AB3C2_hR6_166_a_d_c-001",  # GaRh3Y2
    "AB3_cP4_221_a_c-001",  # AuCu3
    "AB_cP2_221_a_b-002",  # CsCl
    "AB_cF8_225_a_b-001",  # NaCl
    "AB_hR2_166_a_b-003",  # K/S sites
}


def reference_pool(reference_path):
    """Load storage references and the alternative parent frameworks used in the audit."""
    from pymatgen.io.cif import CifParser

    path = Path(reference_path)
    labels = {x for x in SUPERLATTICE if not x.startswith(("MODEL_", "LIT_"))}
    labels.update(PARENT_RELATIONS)
    labels.update(COMPETING_REFERENCES)
    labels.update([C15, "AB2_hP12_194_f_ah-001", "AB2_hP24_194_ef_fgh-001", "AB5_hP6_191_a_cg-001"])
    if path.is_file():
        pool = json.loads(path.read_text(encoding="utf-8"))
        if missing := labels - pool.keys():
            raise ValueError(f"Missing AFLOW references: {sorted(missing)}")
        return pool
    pool = {}
    for name in sorted(labels):
        folder = path / name
        info = json.loads((folder / "info.json").read_text(encoding="utf8"))
        crystal = CifParser(str(folder / "aflow.cif")).parse_structures(primitive=False)[0]
        pool[name] = {
            "meta": {"prototype": info["prototype"], "sg": info["space_group_number"]},
            "species": [site.specie.symbol for site in crystal],
            "lattice": crystal.lattice.matrix.tolist(),
            "frac_coords": crystal.frac_coords.tolist(),
        }
    return pool


def initialize(reference_path):
    global _pool, _catalog, _matcher, PROTOTYPE_SHAPE_STRAIN_MAX
    PROTOTYPE_SHAPE_STRAIN_MAX = 0.10
    REFERENCE_AUDIT.clear()
    REFERENCE_AUDIT["excluded"] = {}
    _reference_index.clear()
    _framework_index.clear()
    _derivative_index.clear()
    _derivative_fractions.clear()
    _indexed_labels.clear()
    _references.clear()
    _primitive_templates.clear()
    _sg_cache.clear()
    _pool = reference_pool(reference_path)
    _catalog = read_reference_catalog(_pool)
    for label, data in LITERATURE_REFERENCES.items():
        structure = (
            Structure(Lattice.from_parameters(*data["lattice"]), data["species"], data["coords"])
            if data.get("expanded_sites")
            else Structure.from_spacegroup(
                data["sg"],
                Lattice.from_parameters(*data["lattice"]),
                data["species"],
                data["coords"],
            )
        )
        if len(structure) != data["conventional_sites"]:
            raise ValueError("literature reference site multiplicity mismatch: " + label)
        _pool[label] = {
            "lattice": structure.lattice.matrix.tolist(),
            "species": [site.specie.symbol for site in structure],
            "frac_coords": structure.frac_coords.tolist(),
        }
    for label, ref in _pool.items():
        try:
            from pymatgen.core import Element

            symbols = sorted(set(ref["species"]))
            formula_elements = set(re.findall(r"[A-Z][a-z]?", _catalog[label]["prototype"]))
            formula = _catalog[label].get("reference_role_formula") or label.split("_", 1)[0]
            expected = [int(n or 1) for _, n in re.findall(r"([A-Z])([0-9]*)", formula)]
            counts = collections.Counter(ref["species"])
            if (
                any(not Element.is_valid_symbol(el) for el in symbols)
                or len(expected) != len(symbols)
                or any(
                    abs(counts[el] / len(ref["species"]) - n / sum(expected)) > 1e-8
                    for el, n in zip(symbols, expected)
                )
            ):
                REFERENCE_AUDIT["excluded"][label] = {
                    "reason": "reference atomic roles disagree with label stoichiometry",
                    "reference_species": symbols,
                }
                continue
            if (set(symbols) & {"Nh", "No"}) - formula_elements:
                REFERENCE_AUDIT["excluded"][label] = {
                    "reason": "molecular pseudo-species cannot define atomic family roles",
                    "reference_species": symbols,
                }
                continue
            encoded = dict(zip(symbols, (Element.from_Z(j + 1) for j in range(len(symbols)))))
            raw = Structure(
                Lattice(ref["lattice"]), [encoded[x] for x in ref["species"]], ref["frac_coords"]
            )
            primitive = strict_primitive(raw)
            fractions = tuple(
                sorted(
                    round(float(v) / len(primitive), 8)
                    for v in primitive.composition.get_el_amt_dict().values()
                )
            )
            sg = spacegroup(primitive)
            if sg == int(_catalog[label]["sg"]):
                _indexed_labels.add(label)
                _reference_index[(len(primitive), fractions, sg)].append(label)
                if len(symbols) <= 2 and (
                    len(symbols) == 1
                    or label in CONVENTIONAL_A
                    or sum(el in A_ALLOWED for el in symbols) == 1
                ):
                    _framework_index[(len(primitive), fractions)].append(label)
                if label not in PARENT_RELATIONS and (
                    len(symbols) > 2
                    or len(symbols) == 1
                    or label in CONVENTIONAL_A
                    or sum(el in A_ALLOWED for el in symbols) == 1
                ):
                    _derivative_index[(len(primitive), fractions)].append(label)
                    _derivative_fractions.add(fractions)
            else:
                REFERENCE_AUDIT["excluded"][label] = {
                    "actual_sg": sg,
                    "catalog_sg": int(_catalog[label]["sg"]),
                }
        except (ValueError, TypeError, ArithmeticError) as error:
            REFERENCE_AUDIT["excluded"][label] = str(error)
    REFERENCE_AUDIT["total"] = len(_pool)
    REFERENCE_AUDIT["indexed"] = sum(map(len, _reference_index.values()))
    if missing := COMPETING_REFERENCES - _indexed_labels:
        raise ValueError(f"Unusable competing references: {sorted(missing)}")
    from framework import fast_matcher

    _matcher = fast_matcher()


def sites(geometry, remove_h=True):
    if len(geometry) < 3 or len(geometry[1]) != len(geometry[2]):
        raise ValueError("missing or inconsistent geometry")
    lattice = Lattice.from_parameters(*geometry[0])
    coords = np.asarray(geometry[2], dtype=float)
    if coords.shape != (len(geometry[1]), 3) or not np.isfinite(coords).all():
        raise ValueError("invalid fractional coordinates")
    if not np.isfinite(lattice.matrix).all() or lattice.volume <= 1e-6:
        raise ValueError("invalid lattice")
    occupied, positions = [], []
    for text, coord in zip(geometry[1], coords):
        composition = collections.defaultdict(float)
        for token in text.split(","):
            part = token.strip().split(":")
            element = part[0].strip()
            value = float(part[1]) if len(part) == 2 else 1.0
            if not np.isfinite(value) or value <= 0:
                raise ValueError("invalid occupancy")
            if not remove_h or element != "H":
                composition[element] += value
        if composition:
            occupied.append(dict(composition))
            positions.append(coord % 1.0)
    if not occupied:
        raise ValueError("empty structure")
    return lattice, occupied, positions


def symmetry_cache_key(structure):
    signatures = {}
    numbers = [signatures.setdefault(str(site.species), len(signatures) + 1) for site in structure]
    # Cache the exact spglib input, not chemical names that spglib never sees.
    # Relabelling species preserves the equality partition and all symmetry.
    key = (structure.lattice.matrix.tobytes(), tuple(numbers), structure.frac_coords.tobytes())
    return key, numbers


def spacegroup(structure):
    key, numbers = symmetry_cache_key(structure)
    if key in _sg_cache:
        _sg_cache.move_to_end(key)
        return int(_sg_cache[key]["number"])
    result = symmetry_request(
        {
            "cell": [structure.lattice.matrix.tolist(), structure.frac_coords.tolist(), numbers],
            "symprec": SYMPREC,
        }
    )
    if not result.get("number"):
        raise ValueError("symmetry unavailable")
    number = int(result["number"])
    _sg_cache[key] = result
    if len(_sg_cache) > 4096:
        _sg_cache.popitem(last=False)
    return number


def spacegroup_provenance(structure):
    spacegroup(structure)
    key, _ = symmetry_cache_key(structure)
    return dict(_sg_cache[key])


def strict_primitive(structure, require_minimal_period=True):
    def validate(reduced):
        ratio = len(structure) / len(reduced)
        if (
            abs(ratio - round(ratio)) > 1e-8
            or abs(structure.volume / reduced.volume - ratio) > 1e-5
        ):
            raise ValueError("primitive reduction lost site/volume correspondence")
        if (
            structure.composition.fractional_composition
            != reduced.composition.fractional_composition
        ):
            raise ValueError("primitive reduction changed occupied composition")
        if len(structure) != len(reduced) and spacegroup(structure) != spacegroup(reduced):
            raise ValueError("primitive reduction changed symmetry")
        return reduced

    try:
        reduced = validate(structure.get_primitive_structure(tolerance=SYMPREC))
        from functools import reduce
        from math import gcd

        counts = collections.Counter(str(site.species) for site in reduced)
        # A translation period must divide every occupied-species count. Most
        # reduced cells are excluded by this exact condition without a call.
        if require_minimal_period and reduce(gcd, counts.values()) > 1:
            dataset = spacegroup_provenance(reduced)
            if not dataset.get("primitive_lattice"):
                signatures = {}
                numbers = [
                    signatures.setdefault(str(site.species), len(signatures) + 1)
                    for site in reduced
                ]
                dataset = symmetry_request(
                    {
                        "cell": [
                            reduced.lattice.matrix.tolist(),
                            reduced.frac_coords.tolist(),
                            numbers,
                        ],
                        "symprec": SYMPREC,
                        "operations": True,
                    }
                )
            multiplicity = reduced.volume / abs(np.linalg.det(dataset["primitive_lattice"]))
            if multiplicity > 1 + 1e-6:
                raise ValueError("primitive reduction retained repeated translation cells")
        return reduced
    except ValueError as initial_error:
        # A valid structure is not an invalid source merely because two
        # reduction algorithms choose different near-boundary translations.
        # spglib no_idealize preserves the observed Cartesian geometry.
        signatures, species = {}, []
        for site in structure:
            key = tuple(
                sorted((str(element), float(amount)) for element, amount in site.species.items())
            )
            if key not in signatures:
                signatures[key] = len(signatures) + 1
                species.append(site.species)
        numbers = [
            signatures[
                tuple(
                    sorted(
                        (str(element), float(amount)) for element, amount in site.species.items()
                    )
                )
            ]
            for site in structure
        ]
        request = {
            "cell": [structure.lattice.matrix.tolist(), structure.frac_coords.tolist(), numbers],
            "symprec": SYMPREC,
            "primitive": True,
        }
        result = symmetry_request(request)
        if "primitive_cell" not in result:
            close_symmetry_process()
            result = symmetry_request(request)
        if not result.get("primitive_cell"):
            raise ValueError(str(initial_error) + "; nonidealized primitive unavailable")
        lattice, coords, encoded = result["primitive_cell"]
        reduced = validate(Structure(lattice, [species[number - 1] for number in encoded], coords))
        if spacegroup(reduced) != spacegroup(structure):
            raise ValueError("nonidealized primitive changed the local space group")
        primitive_dataset = spacegroup_provenance(reduced)
        if (
            require_minimal_period
            and primitive_dataset.get("primitive_lattice")
            and abs(reduced.volume / abs(np.linalg.det(primitive_dataset["primitive_lattice"])) - 1)
            > 1e-6
        ):
            raise ValueError("nonidealized primitive still contains repeated translation cells")
        integer_cell = structure.lattice.matrix @ np.linalg.inv(reduced.lattice.matrix)
        if np.max(np.abs(integer_cell - np.rint(integer_cell))) > 1e-8:
            raise ValueError("nonidealized primitive does not generate the original lattice")
        original = structure.cart_coords @ np.linalg.inv(reduced.lattice.matrix)
        source_labels = np.asarray(numbers)
        target_labels = np.asarray(encoded)
        best = None
        for anchor in np.flatnonzero(target_labels == source_labels[0]):
            shift = original[0] - reduced.frac_coords[anchor]
            distances = reduced.lattice.get_all_distances(original, reduced.frac_coords + shift)
            distances[source_labels[:, None] != target_labels[None, :]] = np.inf
            mapping = distances.argmin(axis=1)
            maximum = float(distances[np.arange(len(structure)), mapping].max())
            multiplicity = len(structure) // len(reduced)
            if maximum <= SYMPREC + 1e-9 and np.all(
                np.bincount(mapping, minlength=len(reduced)) == multiplicity
            ):
                best = (maximum, shift, mapping)
                break
        if best is None:
            raise ValueError(
                "nonidealized primitive lacks composition-preserving site correspondence"
            )
        reduced.properties["primitive_fallback"] = {
            "method": "spglib.standardize_cell",
            "to_primitive": True,
            "no_idealize": True,
            "symprec_A": SYMPREC,
            "initial_error": str(initial_error),
            "original_cell_matrix": np.rint(integer_cell).astype(int).tolist(),
            "original_to_primitive_site_indices": best[2].tolist(),
            "origin_shift_fractional": best[1].tolist(),
            "max_site_correspondence_error_A": best[0],
        }
        return reduced


def index_key(structure, sg):
    return (
        len(structure),
        tuple(
            sorted(
                round(float(v) / len(structure), 8)
                for v in structure.composition.get_el_amt_dict().values()
            )
        ),
        sg,
    )


def valid_space_group(value):
    if (
        isinstance(value, (int, float))
        and not isinstance(value, bool)
        and np.isfinite(value)
        and 1 <= value <= 230
        and float(value).is_integer()
    ):
        return int(value)
    return None


def reference(label, role_symbols):
    key = (label, tuple(role_symbols))
    if key not in _references:
        ref = _pool[label]
        elements = sorted(set(ref["species"]))
        # Preserve the primitive reducer's exact lexical species-group order.
        # Renaming chemistry with the same group order leaves every numerical
        # operation unchanged and permits reuse across chemical substitutions.
        from pymatgen.core import Element

        canonical = ("H", "He", "Li", "Ne") + tuple(Element.from_Z(j).symbol for j in range(11, 37))
        ordered = sorted(role_symbols)
        encode = dict(zip(ordered, canonical))
        signature = tuple(encode[symbol] for symbol in role_symbols)
        template_key = (label, signature)
        if template_key not in _primitive_templates:
            mapping = dict(zip(elements, signature))
            _primitive_templates[template_key] = Structure(
                Lattice(ref["lattice"]), [mapping[x] for x in ref["species"]], ref["frac_coords"]
            )
            _primitive_templates[template_key] = strict_primitive(
                _primitive_templates[template_key]
            )
            if len(_primitive_templates) > 2048:
                _primitive_templates.popitem(last=False)
        _primitive_templates.move_to_end(template_key)
        result = _primitive_templates[template_key].copy()
        result.replace_species({encode[symbol]: symbol for symbol in role_symbols})
        _references[key] = result
        if len(_references) > 512:
            _references.popitem(last=False)
    _references.move_to_end(key)
    return _references[key]


def fit(target, ref, allow_symmetry_change=False, target_sg=None, reference_sg=None):
    if len(target) != len(ref):
        return None
    target_sg = spacegroup(target) if target_sg is None else int(target_sg)
    reference_sg = spacegroup(ref) if reference_sg is None else int(reference_sg)
    if target_sg != reference_sg and not allow_symmetry_change:
        return None
    distance = _matcher.get_rms_dist(target, ref)
    if distance is None or distance[0] > 0.05 or distance[1] > 0.10:
        return None
    aligned = _matcher.get_s2_like_s1(target, ref)
    if aligned is None:
        return None
    deformation = np.linalg.solve(target.lattice.matrix, aligned.lattice.matrix)
    stretches = np.linalg.svd(deformation, compute_uv=False)
    stretches /= np.prod(stretches) ** (1 / 3)
    strain = float(np.max(np.abs(stretches - 1)))
    if strain > PROTOTYPE_SHAPE_STRAIN_MAX:
        return None
    key, _ = symmetry_cache_key(target)
    symmetry_provenance = _sg_cache.get(key) or {}
    return {
        "rms": round(float(distance[0]), 7),
        "max_site": round(float(distance[1]), 7),
        "shape_strain": round(strain, 7),
        "role_space_group": target_sg,
        "reference_role_space_group": reference_sg,
        "match_kind": "symmetry_confirmed",
        **(
            {"primitive_reduction_provenance": target.properties["primitive_fallback"]}
            if target.properties.get("primitive_fallback")
            else {}
        ),
        **(
            {"role_symmetry_calculation": symmetry_provenance}
            if symmetry_provenance.get("native_library_fallback")
            else {}
        ),
    }


def formula_from_counts(counts):
    from functools import reduce
    from math import gcd

    values = [int(round(x)) for x in counts]
    divisor = reduce(gcd, values)
    return "".join(
        chr(65 + j) + (str(n // divisor) if n // divisor != 1 else "") for j, n in enumerate(values)
    )


def parent_description(label):
    source = sorted(set(_pool[label]["species"]))
    if len(source) == 1:
        order = source
    else:
        a = (
            [CONVENTIONAL_A[label]]
            if label in CONVENTIONAL_A
            else [el for el in source if el in A_ALLOWED]
        )
        if len(a) != 1:
            raise ValueError("reference has no unambiguous conventional A role")
        order = a + [el for el in source if el not in a]
    counts = collections.Counter(_pool[label]["species"])
    family = formula_from_counts([counts[el] for el in order])
    # Catalogue formula coefficients, not unit-cell multiplicities.
    raw = dict(
        (el, int(n or 1))
        for el, n in re.findall(r"([A-Z][a-z]?)([0-9]*)", _catalog[label]["prototype"])
    )
    if set(source) <= set(raw):
        prototype = "".join(el + (str(raw[el]) if raw[el] != 1 else "") for el in order)
    else:
        prototype = _catalog[label]["prototype"]
    return family, prototype, order


def role_partitions(elements, rare):
    """Enumerate disjoint element partitions with every rare earth on A."""
    optional_a = sorted((set(elements) - rare) & A_ALLOWED)
    for size in range(len(optional_a) + 1):
        for extra in itertools.combinations(optional_a, size):
            a = sorted(rare | set(extra))
            rest = sorted(set(elements) - set(a))
            groups = []

            def partition(j):
                if j == len(rest):
                    yield [a] + [list(group) for group in groups]
                    return
                for group in groups:
                    group.append(rest[j])
                    yield from partition(j + 1)
                    group.pop()
                groups.append([rest[j]])
                yield from partition(j + 1)
                groups.pop()

            yield from partition(0)


def framework_derivative_hits(
    lattice,
    occupied,
    positions,
    elements,
    totals,
    rare,
    chemical_sg,
    displayed_sg,
    candidate_labels=(),
    candidates=None,
    exhaustive_candidates=False,
    candidate_filter=None,
):
    """Validate site decorations against every eligible reference, not a shortlist.

    Coarse composition is only a prefilter. Every occupied site is assigned to
    exactly one role, followed by primitive, role-symmetry and geometric checks.
    This proves framework membership without asserting historical ancestry.
    """
    hits = {}
    candidate_hits = {}
    candidate_labels = set(candidate_labels)
    total = float(sum(totals.values()))
    disordered = any(len(comp) > 1 for comp in occupied)
    from pymatgen.core import Element

    symbols = [Element.from_Z(j + 1).symbol for j in range(len(elements))]
    for groups in role_partitions(elements, rare):
        # Keep chemical compounds separate from anonymous unary lattices.
        if len(groups) == 1 and len(elements) > 1:
            continue
        if len(groups) == len(elements) and not disordered and not exhaustive_candidates:
            continue
        fractions = tuple(
            sorted(round(sum(totals[el] for el in group) / total, 8) for group in groups)
        )
        if fractions not in _derivative_fractions:
            continue
        element_roles = {el: j for j, group in enumerate(groups) for el in group}
        site_roles = []
        for comp in occupied:
            roles = {element_roles[el] for el in comp}
            if len(roles) != 1:
                break
            site_roles.append(next(iter(roles)))
        if len(site_roles) != len(occupied):
            continue
        try:
            target = strict_primitive(
                Structure(lattice, [symbols[j] for j in site_roles], positions)
            )
            labels = _derivative_index.get(index_key(target, chemical_sg)[:2], ())
            if not labels:
                continue
            role_sg = spacegroup(target)
        except (ValueError, KeyError, TypeError, ArithmeticError):
            continue
        for label in labels:
            same_symmetry = role_sg == int(_catalog[label]["sg"])
            if same_symmetry and len(groups) == len(elements) and not disordered:
                continue  # Exact one-to-one references have their own classifier.
            if not same_symmetry and not exhaustive_candidates and label not in candidate_labels:
                continue
            if candidate_filter is not None and not candidate_filter(label, role_sg):
                continue
            source = sorted(set(_pool[label]["species"]))
            counts = collections.Counter(_pool[label]["species"])
            if len(source) <= 2:
                _, _, conventional = parent_description(label)
                orders = [tuple(source.index(el) for el in conventional)]
            else:
                orders = itertools.permutations(range(len(source)))
            for order in orders:
                if any(
                    abs(
                        counts[source[j]] / len(_pool[label]["species"])
                        - sum(totals[el] for el in groups[k]) / total
                    )
                    > 1e-8
                    for k, j in enumerate(order)
                ):
                    continue
                source_symbols = [None] * len(source)
                for k, j in enumerate(order):
                    source_symbols[j] = symbols[k]
                try:
                    candidate = reference(label, tuple(source_symbols))
                    distance = fit(
                        target,
                        candidate,
                        allow_symmetry_change=not same_symmetry,
                        target_sg=role_sg,
                        reference_sg=int(_catalog[label]["sg"]),
                    )
                except (ValueError, KeyError, TypeError, ArithmeticError):
                    continue
                if distance is None:
                    continue
                family_order = [order[0]] + sorted(order[1:])
                family_groups = [groups[order.index(j)] for j in family_order]
                family = formula_from_counts([counts[source[j]] for j in family_order])
                prototype = (
                    parent_description(label)[1]
                    if len(source) <= 2
                    else _catalog[label]["prototype"]
                )
                original_mapping = {
                    chr(65 + j): sorted(groups[order.index(j)]) for j in range(len(source))
                }
                family_mapping = {
                    chr(65 + k): sorted(group) for k, group in enumerate(family_groups)
                }
                original_indices = {
                    chr(65 + j): [i for i, role in enumerate(site_roles) if role == order.index(j)]
                    for j in range(len(source))
                }
                family_indices = {
                    chr(65 + k): original_indices[chr(65 + j)] for k, j in enumerate(family_order)
                }
                evidence = {
                    "label": label,
                    "family": family,
                    "family_display": family + " · " + prototype,
                    "prototype_formula": prototype,
                    "role_mapping": original_mapping,
                    "family_role_mapping": family_mapping,
                    "role_site_indices": original_indices,
                    "family_site_indices": family_indices,
                    **distance,
                    "match_kind": "verified_derivative",
                    "chemical_space_group": chemical_sg,
                    "displayed_space_group": displayed_sg,
                    "catalog_space_group": int(_catalog[label]["sg"]),
                    "symmetry_discrepancy": chemical_sg != int(_catalog[label]["sg"]),
                    "derivative_type": "substitutional_disorder"
                    if disordered
                    else "ordered_substitution",
                    "relation_child_label": label,
                    "relation_basis": FRAMEWORK_DERIVATIVE_BASIS,
                }
                destination = hits if same_symmetry else candidate_hits
                if not same_symmetry:
                    evidence.update(
                        match_kind="candidate_distorted_derivative",
                        candidate_reason="projected_symmetry_not_restored",
                        group_subgroup_verified=False,
                    )
                key = (label, evidence["family_display"])
                previous = destination.get(key)
                if previous is None or (
                    evidence["rms"],
                    evidence["max_site"],
                    evidence["shape_strain"],
                ) < (previous["rms"], previous["max_site"], previous["shape_strain"]):
                    destination[key] = evidence
    if candidates is not None:
        candidates.extend(candidate_hits.values())
    return list(hits.values())


def exact_reference_hits(
    lattice,
    occupied,
    positions,
    elements,
    rare,
    chemical_sg,
    displayed_sg,
    known_labels=(),
    label_filter=None,
):
    parents, exact = [], []
    others = [el for el in elements if el not in rare and el in A_ALLOWED]
    # Direct binary matches only. Multicomponent ancestry requires the
    # explicit child relation and occupied-site verification below.
    for size in range(len(others) + 1) if len(elements) <= 2 else ():
        for subset in itertools.combinations(others, size):
            a_elements = rare | set(subset)
            symbols = []
            for comp in occupied:
                roles = {"H" if el in a_elements else "He" for el in comp}
                if len(roles) != 1:
                    break
                symbols.append(next(iter(roles)))
            if len(symbols) != len(occupied):
                continue
            # Do not identify compounds as pure-element derivatives.
            if len(set(symbols)) == 1 and len(elements) > 1:
                continue
            target = strict_primitive(Structure(lattice, symbols, positions))
            for label in _framework_index.get(index_key(target, chemical_sg)[:2], ()):
                if label_filter is not None and label not in label_filter:
                    continue
                if label in known_labels:
                    continue
                if chemical_sg != int(_catalog[label]["sg"]):
                    continue
                family, prototype, order = parent_description(label)
                source = sorted(set(_pool[label]["species"]))
                roles = tuple("H" if el == order[0] else "He" for el in source)
                candidate = reference(label, roles)
                if (
                    target.composition.fractional_composition
                    != candidate.composition.fractional_composition
                ):
                    continue
                distance = fit(
                    target,
                    candidate,
                    target_sg=chemical_sg,
                    reference_sg=int(_catalog[label]["sg"]),
                )
                if distance is None:
                    continue
                family_mapping = {"A": sorted(a_elements)}
                if len(order) > 1:
                    family_mapping["B"] = sorted(set(elements) - a_elements)
                mapping = {
                    chr(65 + j): family_mapping["A" if el == order[0] else "B"]
                    for j, el in enumerate(source)
                }
                sg = int(_catalog[label]["sg"])
                derived = (
                    len(elements) != len(source)
                    or any(len(c) != 1 for c in occupied)
                    or chemical_sg != sg
                    or distance["role_space_group"] != sg
                )
                evidence = {
                    "label": label,
                    "family": family,
                    "family_display": family + " · " + prototype,
                    "prototype_formula": prototype,
                    "role_mapping": mapping,
                    "family_role_mapping": family_mapping,
                    **distance,
                    "match_kind": "verified_derivative" if derived else "symmetry_confirmed",
                    "chemical_space_group": chemical_sg,
                    "displayed_space_group": displayed_sg,
                    "catalog_space_group": sg,
                    "symmetry_discrepancy": chemical_sg != sg,
                    "derivative_type": (
                        "ordered_or_substitution"
                        if chemical_sg == distance["role_space_group"]
                        else "ordering"
                    )
                    if derived
                    else None,
                }
                # Geometric/stoichiometric agreement alone does not prove
                # physical ancestry. Ordered derivatives are handled only
                # through the registered, occupied-site relation below.
                if derived:
                    continue
                if label in PARENT_RELATIONS:
                    exact.append(evidence)
                    continue
                parents.append(evidence)
    # Exact ordered structures remain searchable independently of parent-family assignment.
    if 2 <= len(elements) <= 26 and all(len(c) == 1 for c in occupied):
        ordered = strict_primitive(Structure(lattice, [next(iter(c)) for c in occupied], positions))
        for label in _reference_index.get(index_key(ordered, chemical_sg), ()):
            if label_filter is not None and label not in label_filter:
                continue
            if label in known_labels:
                continue
            if len(elements) == 2 and label not in PARENT_RELATIONS:
                continue
            source = sorted(set(_pool[label]["species"]))
            if len(source) != len(elements):
                continue
            counts = collections.Counter(_pool[label]["species"])
            for mapping in itertools.permutations(elements):
                rare_positions = [j for j, el in enumerate(mapping) if el in rare]
                if not rare_positions or (
                    len(rare_positions) != 1 and label not in PARENT_RELATIONS
                ):
                    continue
                if any(
                    abs(
                        counts[source[j]] / len(_pool[label]["species"])
                        - ordered.composition[el] / len(ordered)
                    )
                    > 1e-8
                    for j, el in enumerate(mapping)
                ):
                    continue
                candidate = reference(label, mapping)
                distance = fit(
                    ordered,
                    candidate,
                    target_sg=chemical_sg,
                    reference_sg=int(_catalog[label]["sg"]),
                )
                if distance is None:
                    continue
                a = rare_positions[0]
                order = [a] + [j for j in range(len(source)) if j != a]
                family = formula_from_counts([counts[source[j]] for j in order])
                prototype = _catalog[label]["prototype"]
                evidence = {
                    "label": label,
                    "family": family,
                    "family_display": family + " · " + prototype,
                    "prototype_formula": prototype,
                    "role_mapping": {chr(65 + j): [el] for j, el in enumerate(mapping)},
                    "family_role_mapping": {chr(65 + k): [mapping[j]] for k, j in enumerate(order)},
                    **distance,
                    "chemical_space_group": chemical_sg,
                    "displayed_space_group": displayed_sg,
                    "catalog_space_group": int(_catalog[label]["sg"]),
                    "symmetry_discrepancy": False,
                    "derivative_type": None,
                }
                exact.append(evidence)
                break
    exact = list(
        {(e["label"], json.dumps(e["role_mapping"], sort_keys=True)): e for e in exact}.values()
    )
    return parents, exact


def classify_sites(row, hits):
    row["prototype_candidates"] = []
    if int(row.get("kind", 0)) == 1:
        return [], [], "hydride"
    auxiliary = {"Mg-rich"} if int(row.get("family", 0) or 0) & 8 else set()
    try:
        lattice, occupied, positions = sites(row.get("geometry") or [])
        if any(abs(sum(comp.values()) - 1) > 1e-6 for comp in occupied):
            return sorted(auxiliary | {"Other"}), [], "unresolved_partial_occupancy"
        elements = sorted(set().union(*(set(x) for x in occupied)))
        rare = set(elements) & RARE
        if not rare:
            return sorted(auxiliary | {"Other"}), [], "no_rare_earth"
        totals = collections.Counter()
        for comp in occupied:
            totals.update(comp)
        chemical_sg = spacegroup(Structure(lattice, occupied, positions))
        displayed_sg = valid_space_group((row.get("properties") or {}).get("sg"))
        if (
            displayed_sg is not None
            and chemical_sg != displayed_sg
            and SOURCE_SPACE_GROUP_POLICY == "require_source_agreement"
        ):
            return sorted(auxiliary | {"Other"}), [], "symmetry_discrepancy"
        parents, exact = exact_reference_hits(
            lattice, occupied, positions, elements, rare, chemical_sg, displayed_sg
        )
        registered = framework_derivative_hits(
            lattice,
            occupied,
            positions,
            elements,
            totals,
            rare,
            chemical_sg,
            displayed_sg,
            [hit[0] for hit in hits],
            row["prototype_candidates"],
        )
        for child in exact:
            relation = PARENT_RELATIONS.get(child["label"])
            if relation is None:
                continue
            signatures = {}
            numbers = [
                signatures.setdefault(tuple(sorted(comp.items())), len(signatures) + 1)
                for comp in occupied
            ]
            dataset = symmetry_request(
                {
                    "cell": [lattice.matrix.tolist(), np.asarray(positions).tolist(), numbers],
                    "symprec": SYMPREC,
                    "wyckoffs": True,
                }
            )
            letters = dataset.get("wyckoffs", [])
            if len(letters) != len(occupied) or any(
                w not in relation["wyckoff_roles"] for w in letters
            ):
                continue
            site_roles = [relation["wyckoff_roles"][w] for w in letters]
            if any(
                (set(comp) & rare and role != "A") or (role == "A" and not set(comp) <= A_ALLOWED)
                for comp, role in zip(occupied, site_roles)
            ):
                continue
            target = strict_primitive(
                Structure(lattice, ["H" if r == "A" else "He" for r in site_roles], positions)
            )
            label = relation["parent"]
            candidate = reference(label, ("He", "H"))
            distance = fit(target, candidate)
            if distance is None:
                continue
            indices = {
                role: [i for i, r in enumerate(site_roles) if r == role] for role in ("A", "B")
            }
            mapping = {
                role: sorted(set().union(*(set(occupied[i]) for i in ids)))
                for role, ids in indices.items()
            }
            if not rare <= set(mapping["A"]):
                continue
            family, prototype, _ = parent_description(label)
            registered.append(
                {
                    "label": label,
                    "family": family,
                    "family_display": family + " · " + prototype,
                    "prototype_formula": prototype,
                    "role_mapping": {"A": mapping["B"], "B": mapping["A"]},
                    "role_site_indices": {"A": indices["B"], "B": indices["A"]},
                    "family_role_mapping": mapping,
                    "family_site_indices": indices,
                    **distance,
                    "match_kind": "verified_derivative",
                    "chemical_space_group": chemical_sg,
                    "displayed_space_group": displayed_sg,
                    "catalog_space_group": 227,
                    "symmetry_discrepancy": chemical_sg != 227,
                    "derivative_type": "registered_ordering",
                    "relation_child_label": child["label"],
                    "relation_basis": relation["basis"],
                }
            )
        parents.extend(registered)
        parents = list(
            {
                (
                    e["label"],
                    json.dumps(
                        e.get("family_site_indices", e["family_role_mapping"]), sort_keys=True
                    ),
                ): e
                for e in parents
            }.values()
        )
        if parents:
            # Only a registered child is relabelled with its specific parent.
            # Independent exact multicomponent prototypes keep their own family.
            child = []
            for e in exact:
                relation = PARENT_RELATIONS.get(e["label"])
                if relation is None:
                    child.append(e)
                    continue
                for parent in parents:
                    if (
                        parent.get("relation_child_label") != e["label"]
                        or parent["label"] != relation["parent"]
                    ):
                        continue
                    item = dict(e)
                    item.update(
                        family=parent["family"],
                        family_display=parent["family_display"],
                        family_role_mapping=parent["family_role_mapping"],
                        parent_label=parent["label"],
                        is_derivative=True,
                        derivative_type="ordered_child",
                    )
                    if "family_site_indices" in parent:
                        item["family_site_indices"] = parent["family_site_indices"]
                        item["relation_basis"] = parent["relation_basis"]
                    child.append(item)
            confirmed = parents + child
        else:
            # A registered child cannot fall back to an incompatible nominal
            # family (e.g. reverse C15b occupancy as A5B) when ancestry fails.
            exact = [
                e
                for e in exact
                if e["label"] not in PARENT_RELATIONS and rare <= set(e["family_role_mapping"]["A"])
            ]
            confirmed = exact
        # Multiple independently verified frameworks remain visible; a match
        # ambiguity is not evidence of multiple physical phases.
        return finish_classification(auxiliary, confirmed, row["prototype_candidates"])
    except SymmetryFailure:
        return sorted(auxiliary | {"Other"}), [], "native_symmetry_failure"
    except (ValueError, KeyError, TypeError, ArithmeticError):
        return sorted(auxiliary | {"Other"}), [], "invalid_or_unresolved_sites"


def finish_classification(auxiliary, confirmed, candidates):
    # Prefer registered parent relations over generic decorations of the same framework.
    ordered = sorted(confirmed, key=lambda e: e.get("derivative_type") == "registered_ordering")
    confirmed = sorted(
        {(e["label"], e["match_kind"], e["family_display"]): e for e in ordered}.values(),
        key=lambda e: (e["label"], e["match_kind"], e["family_display"]),
    )
    displays = sorted(set(e["family_display"] for e in confirmed))
    for e in confirmed + candidates:
        e["is_derivative"] = e.get("is_derivative", e["match_kind"] == "verified_derivative")
        e["equivalence_group"] = e["label"]
        entry = _catalog[e["label"]]
        if entry.get("reference_geometry_correction"):
            e["reference_geometry_correction"] = entry["reference_geometry_correction"]
        e["reference_catalog"] = entry.get("reference_catalog", "AFLOW")
        if e["reference_catalog"] == "literature":
            e["reference_role_formula"] = entry["reference_role_formula"]
            e["reference_source"] = {
                key: entry[key] for key in ("doi", "table", "source_url", "reference_note")
            }
    tags = auxiliary | set(displays)
    if any(e["label"] in SUPERLATTICE for e in confirmed):
        tags.add("Superlattice")
    if not confirmed:
        tags.add("Other")
    kinds = {e["match_kind"] for e in confirmed}
    status = (
        "mixed"
        if len(kinds) > 1
        else "derived"
        if "verified_derivative" in kinds
        else "confirmed"
        if confirmed
        else "unconfirmed"
    )
    return sorted(tags), confirmed, status


def symmetry_worker():
    import spglib

    for line in sys.stdin:
        try:
            payload = json.loads(line)
            if isinstance(payload, dict):
                cell, tolerance = payload["cell"], payload["symprec"]
            else:
                geometry, tolerance = payload
                lattice, occupied, positions = sites(geometry, remove_h=False)
                signatures = {}
                numbers = []
                for comp in occupied:
                    key = tuple(sorted(comp.items()))
                    numbers.append(signatures.setdefault(key, len(signatures) + 1))
                cell = (lattice.matrix, positions, numbers)
            result = spglib.get_symmetry_dataset(cell, symprec=tolerance, angle_tolerance=-1)
            value = int(result.number) if result is not None else None
            response = {
                "number": value,
                "spglib": spglib.__version__,
                "symprec": tolerance,
                "angle_tolerance": -1,
            }
            if result is not None:
                response["primitive_lattice"] = result.primitive_lattice.tolist()
            if isinstance(payload, dict) and payload.get("wyckoffs") and result is not None:
                response["wyckoffs"] = list(result.wyckoffs)
            if isinstance(payload, dict) and payload.get("operations") and result is not None:
                response.update(
                    rotations=result.rotations.tolist(),
                    translations=result.translations.tolist(),
                    equivalent_atoms=result.equivalent_atoms.tolist(),
                    transformation_matrix=result.transformation_matrix.tolist(),
                    origin_shift=result.origin_shift.tolist(),
                    primitive_lattice=result.primitive_lattice.tolist(),
                )
            if isinstance(payload, dict) and payload.get("primitive"):
                primitive = spglib.standardize_cell(
                    cell, to_primitive=True, no_idealize=True, symprec=tolerance, angle_tolerance=-1
                )
                response["primitive_cell"] = (
                    [part.tolist() for part in primitive] if primitive is not None else None
                )
            print(json.dumps(response), flush=True)
        except Exception as error:
            print(json.dumps({"number": None, "error": str(error)}), flush=True)


if __name__ == "__main__":
    if sys.argv[1:] == ["--space-group"]:
        symmetry_worker()
    else:
        raise SystemExit("Import this module from the structure workflow.")
