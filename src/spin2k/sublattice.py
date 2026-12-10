"""Magnetic sublattice partitioning and structure inspection using pymatgen."""

from __future__ import annotations

import itertools
import re
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Literal

import numpy as np
from pymatgen.analysis.magnetism import MagneticStructureEnumerator
from pymatgen.core import Molecule, Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

from spin2k.calculator import Direction
from spin2k.ions import IonPreset

AxisName = Literal["a", "b", "c"]
TolUnit = Literal["frac", "ang"]

AXIS_INDEX_MAP: dict[str, int] = {"a": 0, "b": 1, "c": 2}
_RANGE_TOKEN_RE = re.compile(r"^(\d+)(?:\s*-\s*(\d+))?$")


@dataclass(frozen=True)
class SiteAssignment:
    """Spin and alias assignment for a single atomic site in a structure."""

    index_1based: int
    index_0based: int
    element: str
    alias: str
    direction: Direction
    frac_coords: tuple[float, float, float]
    cart_coords: tuple[float, float, float]
    layer_index: int | None = None


@dataclass
class MagneticOrdering:
    """A single collinear magnetic ordering with site aliases and structure metadata."""

    name: str
    strategy: str
    structure: Structure
    sites: list[SiteAssignment]
    metadata: dict[str, Any] = field(default_factory=dict)

    @property
    def up_count(self) -> int:
        return sum(1 for s in self.sites if s.direction == 1)

    @property
    def down_count(self) -> int:
        return sum(1 for s in self.sites if s.direction == -1)


@dataclass(frozen=True)
class InspectedSite:
    """Flattened site metadata for the `spin2k inspect` command."""

    index_1based: int
    index_0based: int
    element: str
    frac_coords: tuple[float, float, float] | None
    cart_coords: tuple[float, float, float]
    layer_index: int | None = None


def load_structure(path: str | Path) -> Structure:
    """Load a periodic crystal structure from CIF, POSCAR, extended-XYZ, etc."""
    filepath = Path(path)
    if not filepath.exists():
        raise FileNotFoundError(f"Structure file not found: {filepath}")
    try:
        return Structure.from_file(filepath)
    except Exception as exc:
        raise ValueError(
            f"Failed to read periodic crystal structure from '{filepath}'. "
            "Supported formats include .cif, POSCAR/CONTCAR, and extended .xyz with Lattice info."
        ) from exc


def inspect_structure(
    path: str | Path,
    elements: Sequence[str] | None = None,
    sort_axis: AxisName | None = None,
    layer_tol: float = 0.05,
    tol_unit: TolUnit = "frac",
) -> tuple[Structure | Molecule, list[InspectedSite]]:
    """Inspect atomic indices, coordinates, and optional axis layering of a structure file."""
    filepath = Path(path)
    if not filepath.exists():
        raise FileNotFoundError(f"Structure file not found: {filepath}")

    is_periodic = True
    try:
        obj: Structure | Molecule = Structure.from_file(filepath)
    except Exception:
        if filepath.suffix.lower() == ".xyz":
            obj = Molecule.from_file(filepath)
            is_periodic = False
        else:
            raise

    elem_filter = {e[0].upper() + e[1:].lower() for e in elements} if elements else None

    selected_indices: list[int] = []
    for idx, site in enumerate(obj):
        symbol = site.specie.symbol
        if elem_filter is None or symbol in elem_filter:
            selected_indices.append(idx)

    layer_map: dict[int, int] = {}
    if sort_axis is not None:
        if not is_periodic or not isinstance(obj, Structure):
            raise ValueError("--sort-axis requires a periodic crystal structure with a unit cell.")
        axis_idx = AXIS_INDEX_MAP[sort_axis]
        frac_tol = _resolve_frac_tol(obj, axis_idx, layer_tol, tol_unit)
        clusters = _cluster_sites_along_axis(obj, selected_indices, axis_idx, frac_tol)
        ordered_indices: list[int] = []
        for layer_id, cluster in enumerate(clusters, start=1):
            for idx in cluster:
                layer_map[idx] = layer_id
                ordered_indices.append(idx)
        selected_indices = ordered_indices

    inspected: list[InspectedSite] = []
    for idx in selected_indices:
        site = obj[idx]
        frac = (
            tuple(float(x) for x in site.frac_coords)  # type: ignore[attr-defined]
            if is_periodic
            else None
        )
        cart = tuple(float(x) for x in site.coords)
        inspected.append(
            InspectedSite(
                index_1based=idx + 1,
                index_0based=idx,
                element=site.specie.symbol,
                frac_coords=frac,  # type: ignore[arg-type]
                cart_coords=cart,  # type: ignore[arg-type]
                layer_index=layer_map.get(idx),
            )
        )
    return obj, inspected


def parse_indices(spec: str, *, one_based: bool = True) -> list[int]:
    """Parse an atom index expression like '1,3,5,28-30' into a sorted-free integer list.

    Preserves the requested index base (1-based by default, or 0-based if one_based=False)
    and rejects malformed tokens, reversed ranges, duplicates, and out-of-base values.
    """
    stripped = spec.strip()
    if not stripped:
        return []

    min_allowed = 1 if one_based else 0
    base_label = "1-based" if one_based else "0-based"

    parsed: list[int] = []
    seen: set[int] = set()
    raw_tokens = [tok.strip() for tok in stripped.split(",")]
    for tok in raw_tokens:
        if not tok:
            raise ValueError(f"Empty token in index specification '{spec}'.")
        match = _RANGE_TOKEN_RE.match(tok)
        if not match:
            raise ValueError(
                f"Invalid index token '{tok}' in '{spec}'. Expected integer or 'start-end' range."
            )
        start = int(match.group(1))
        end = int(match.group(2)) if match.group(2) is not None else start

        if start < min_allowed or end < min_allowed:
            raise ValueError(
                f"{base_label} atom indices must be >= {min_allowed}; invalid token '{tok}'."
            )
        if start > end:
            raise ValueError(f"Reversed index range '{tok}' in '{spec}' (start > end).")

        for val in range(start, end + 1):
            if val in seen:
                raise ValueError(f"Duplicate atom index {val} in specification '{spec}'.")
            seen.add(val)
            parsed.append(val)

    return parsed


def _assign_aliases_and_build_ordering(
    name: str,
    strategy: str,
    structure: Structure,
    directions_by_site: Sequence[Direction],
    magnetic_elements: set[str],
    layer_map: dict[int, int] | None = None,
    metadata: dict[str, Any] | None = None,
) -> MagneticOrdering:
    """Assign consistent CP2K aliases ({El}, {El}_A, {El}_B, {El}_0) to every site."""
    if len(directions_by_site) != len(structure):
        raise ValueError("directions_by_site length must match number of sites in structure.")

    dirs_per_element: dict[str, set[Direction]] = {}
    for site, direction in zip(structure, directions_by_site, strict=True):
        el = site.specie.symbol
        dirs_per_element.setdefault(el, set()).add(direction)

    sites: list[SiteAssignment] = []
    for idx, (site, direction) in enumerate(zip(structure, directions_by_site, strict=True)):
        el = site.specie.symbol
        if el not in magnetic_elements:
            alias = el
        else:
            el_dirs = dirs_per_element[el]
            # Keep original symbol when all sites of that element are uniform spin-up (e.g. FM)
            # or uniform non-magnetic; otherwise disambiguate with _A / _B / _0.
            if el_dirs == {1} or el_dirs == {0}:
                alias = el
            elif direction == 1:
                alias = f"{el}_A"
            elif direction == -1:
                alias = f"{el}_B"
            else:
                alias = f"{el}_0"

        frac = (
            float(site.frac_coords[0]),
            float(site.frac_coords[1]),
            float(site.frac_coords[2]),
        )
        cart = (float(site.coords[0]), float(site.coords[1]), float(site.coords[2]))
        sites.append(
            SiteAssignment(
                index_1based=idx + 1,
                index_0based=idx,
                element=el,
                alias=alias,
                direction=direction,
                frac_coords=frac,
                cart_coords=cart,
                layer_index=layer_map.get(idx) if layer_map else None,
            )
        )

    return MagneticOrdering(
        name=name,
        strategy=strategy,
        structure=structure,
        sites=sites,
        metadata=dict(metadata or {}),
    )


def build_fm_ordering(
    structure: Structure,
    ion_map: dict[str, IonPreset],
    name: str = "FM",
) -> MagneticOrdering:
    """Build a ferromagnetic ordering where all specified magnetic elements are spin-up (+1)."""
    magnetic_elements = {el for el, preset in ion_map.items() if preset.true_unpaired > 0}
    if not magnetic_elements:
        raise ValueError("No magnetic element with true_unpaired > 0 was provided.")

    present_elements = {site.specie.symbol for site in structure}
    missing = magnetic_elements - present_elements
    if missing:
        raise ValueError(
            f"Target magnetic element(s) {sorted(missing)} not found in structure "
            f"(available: {sorted(present_elements)})."
        )

    directions: list[Direction] = [
        1 if site.specie.symbol in magnetic_elements else 0 for site in structure
    ]
    return _assign_aliases_and_build_ordering(
        name=name,
        strategy="fm",
        structure=structure,
        directions_by_site=directions,
        magnetic_elements=magnetic_elements,
        metadata={"origin": "fm"},
    )


def build_indices_ordering(
    structure: Structure,
    ion_map: dict[str, IonPreset],
    up_spec: str,
    down_spec: str,
    *,
    one_based: bool = True,
    name: str = "AFM_indices",
) -> MagneticOrdering:
    """Build a magnetic ordering from explicit --up and --down atom index lists."""
    magnetic_elements = {el for el, preset in ion_map.items() if preset.true_unpaired > 0}
    if not magnetic_elements:
        raise ValueError("No magnetic element with true_unpaired > 0 was provided.")

    up_raw = parse_indices(up_spec, one_based=one_based)
    down_raw = parse_indices(down_spec, one_based=one_based)
    if not up_raw and not down_raw:
        raise ValueError("At least one of --up or --down must be non-empty for 'indices' strategy.")

    overlap = sorted(set(up_raw) & set(down_raw))
    if overlap:
        raise ValueError(
            f"Overlapping atom indices between --up and --down: {overlap}."
        )

    n_sites = len(structure)
    up_0: list[int] = []
    down_0: list[int] = []
    for raw_idx, target_list, label in (
        (up_raw, up_0, "--up"),
        (down_raw, down_0, "--down"),
    ):
        for val in raw_idx:
            idx0 = val - 1 if one_based else val
            if not (0 <= idx0 < n_sites):
                max_idx = n_sites if one_based else n_sites - 1
                min_idx = 1 if one_based else 0
                raise ValueError(
                    f"Index {val} in {label} is out of bounds for structure with {n_sites} atoms "
                    f"(valid range: {min_idx}..{max_idx})."
                )
            site_el = structure[idx0].specie.symbol
            if site_el not in magnetic_elements:
                raise ValueError(
                    f"Index {val} in {label} points to element '{site_el}', which is not among "
                    f"target magnetic elements {sorted(magnetic_elements)}."
                )
            target_list.append(idx0)

    up_set = set(up_0)
    down_set = set(down_0)
    directions: list[Direction] = []
    unassigned_magnetic: list[int] = []
    for idx, site in enumerate(structure):
        if idx in up_set:
            directions.append(1)
        elif idx in down_set:
            directions.append(-1)
        else:
            directions.append(0)
            if site.specie.symbol in magnetic_elements:
                unassigned_magnetic.append(idx + 1 if one_based else idx)

    metadata: dict[str, Any] = {
        "one_based": one_based,
        "unassigned_magnetic_indices": unassigned_magnetic,
    }
    return _assign_aliases_and_build_ordering(
        name=name,
        strategy="indices",
        structure=structure,
        directions_by_site=directions,
        magnetic_elements=magnetic_elements,
        metadata=metadata,
    )


def _resolve_frac_tol(
    structure: Structure,
    axis_idx: int,
    layer_tol: float,
    tol_unit: TolUnit,
) -> float:
    if layer_tol <= 0:
        raise ValueError(f"layer_tol must be > 0, got {layer_tol}.")
    if tol_unit == "frac":
        return layer_tol
    if tol_unit == "ang":
        axis_len = float(structure.lattice.abc[axis_idx])
        return layer_tol / axis_len
    raise ValueError(f"Unsupported tol_unit '{tol_unit}'; expected 'frac' or 'ang'.")


def _snap_frac(val: float) -> float:
    wrapped = float(val % 1.0)
    if abs(wrapped - 1.0) < 1e-9 or abs(wrapped) < 1e-9:
        return 0.0
    return wrapped


def _cluster_sites_along_axis(
    structure: Structure,
    site_indices: Sequence[int],
    axis_idx: int,
    frac_tol: float,
) -> list[list[int]]:
    """Cluster sites into layers along a crystal axis with PBC boundary wrap-around merging."""
    if not site_indices:
        return []

    coords_and_idx = sorted(
        ((_snap_frac(structure[i].frac_coords[axis_idx]), i) for i in site_indices),
        key=lambda item: (item[0], item[1]),
    )

    clusters: list[list[tuple[float, int]]] = [[coords_and_idx[0]]]
    for frac_val, idx in coords_and_idx[1:]:
        prev_val = clusters[-1][-1][0]
        if frac_val - prev_val <= frac_tol:
            clusters[-1].append((frac_val, idx))
        else:
            clusters.append([(frac_val, idx)])

    # Merge head and tail half-layers across the periodic boundary (z ~ 0 and z ~ 1)
    if len(clusters) > 1:
        head_min = clusters[0][0][0]
        tail_max = clusters[-1][-1][0]
        if (head_min + 1.0) - tail_max <= frac_tol:
            tail = clusters.pop()
            clusters[0] = tail + clusters[0]

    return [[idx for _, idx in cluster] for cluster in clusters]


def build_axis_layers_ordering(
    structure: Structure,
    ion_map: dict[str, IonPreset],
    *,
    axis: AxisName = "c",
    layer_tol: float = 0.05,
    tol_unit: TolUnit = "frac",
    pattern: str = "+-",
    name: str | None = None,
) -> MagneticOrdering:
    """Partition magnetic atoms into layers along an axis and assign alternating spin signs."""
    if axis not in AXIS_INDEX_MAP:
        raise ValueError(f"Invalid axis '{axis}'; expected 'a', 'b', or 'c'.")
    if not pattern or any(ch not in "+-0" for ch in pattern):
        raise ValueError(
            f"Invalid layer spin pattern '{pattern}'. Only characters '+', '-', '0' are allowed."
        )

    magnetic_elements = {el for el, preset in ion_map.items() if preset.true_unpaired > 0}
    if not magnetic_elements:
        raise ValueError("No magnetic element with true_unpaired > 0 was provided.")

    mag_indices = [
        idx for idx, site in enumerate(structure) if site.specie.symbol in magnetic_elements
    ]
    if not mag_indices:
        raise ValueError(
            f"No sites matching magnetic elements {sorted(magnetic_elements)} found in structure."
        )

    axis_idx = AXIS_INDEX_MAP[axis]
    frac_tol = _resolve_frac_tol(structure, axis_idx, layer_tol, tol_unit)
    clusters = _cluster_sites_along_axis(structure, mag_indices, axis_idx, frac_tol)

    directions: list[Direction] = [0] * len(structure)
    layer_map: dict[int, int] = {}
    layer_summaries: list[dict[str, Any]] = []

    for layer_idx, cluster in enumerate(clusters):
        ch = pattern[layer_idx % len(pattern)]
        sign: Direction = 1 if ch == "+" else (-1 if ch == "-" else 0)
        for site_idx in cluster:
            directions[site_idx] = sign
            layer_map[site_idx] = layer_idx + 1
        mean_frac = float(
            np.mean([_snap_frac(structure[i].frac_coords[axis_idx]) for i in cluster])
        )
        layer_summaries.append(
            {
                "layer": layer_idx + 1,
                "mean_frac": round(mean_frac, 5),
                "count": len(cluster),
                "direction": sign,
            }
        )

    pbc_commensurate = len(clusters) % len(pattern) == 0
    all_up = all(d == 1 for d in directions if d != 0) and "-" not in pattern
    inferred_name = name or ("FM" if all_up else f"AFM_layers_{axis}")
    metadata: dict[str, Any] = {
        "axis": axis,
        "layer_tol": layer_tol,
        "tol_unit": tol_unit,
        "pattern": pattern,
        "layer_count": len(clusters),
        "pbc_commensurate": pbc_commensurate,
        "layers": layer_summaries,
    }
    return _assign_aliases_and_build_ordering(
        name=inferred_name,
        strategy="axis-layers",
        structure=structure,
        directions_by_site=directions,
        magnetic_elements=magnetic_elements,
        layer_map=layer_map,
        metadata=metadata,
    )


def _extract_scalar_magmom(raw_magmom: Any) -> float:
    """Safely extract a scalar collinear magnetic moment across pymatgen versions."""
    if raw_magmom is None:
        return 0.0
    if isinstance(raw_magmom, (int, float, np.number)):
        return float(raw_magmom)
    # pymatgen.electronic_structure.core.Magmom or sequence/array
    moment = getattr(raw_magmom, "moment", None)
    if moment is not None:
        return _extract_scalar_magmom(moment)
    if hasattr(raw_magmom, "__len__") and not isinstance(raw_magmom, (str, bytes)):
        arr = [float(x) for x in raw_magmom]
        if not arr:
            return 0.0
        for component in reversed(arr):
            if abs(component) > 1e-8:
                return component
        return 0.0
    return float(raw_magmom)


def _classify_ordering_name(
    directions: Sequence[Direction],
    origin: str | None,
    afm_counter: int,
    fim_counter: int,
) -> tuple[str, int, int]:
    nonzero = [d for d in directions if d != 0]
    if not nonzero:
        return "NM", afm_counter, fim_counter
    if all(d > 0 for d in nonzero) or all(d < 0 for d in nonzero):
        return "FM", afm_counter, fim_counter
    if sum(nonzero) == 0 or (origin and "afm" in origin.lower()):
        afm_counter += 1
        return f"AFM_{afm_counter}", afm_counter, fim_counter
    fim_counter += 1
    return f"FiM_{fim_counter}", afm_counter, fim_counter


def _symmetry_permutations(
    structure: Structure,
    mag_indices: Sequence[int],
) -> list[tuple[int, ...]]:
    """Compute unique permutations of magnetic site indices induced by space-group ops."""
    n_mag = len(mag_indices)
    if n_mag <= 1:
        return [tuple(range(n_mag))]

    coords = np.array([structure[i].frac_coords % 1.0 for i in mag_indices])
    elems = [structure[i].specie.symbol for i in mag_indices]
    sga = SpacegroupAnalyzer(structure)
    ops = sga.get_symmetry_operations(cartesian=False)

    perms: set[tuple[int, ...]] = set()
    for op in ops:
        perm: list[int] = []
        valid = True
        for idx_a, coord in enumerate(coords):
            moved = op.operate(coord) % 1.0
            diff = (coords - moved + 0.5) % 1.0 - 0.5
            dists = np.linalg.norm(structure.lattice.get_cartesian_coords(diff), axis=1)
            target = int(np.argmin(dists))
            if dists[target] > 0.25 or elems[target] != elems[idx_a]:
                valid = False
                break
            perm.append(target)
        if valid and len(set(perm)) == n_mag:
            perms.add(tuple(perm))

    return list(perms) if perms else [tuple(range(n_mag))]


def _stabilizer_and_canon(
    vec: tuple[int, ...],
    perms: Sequence[tuple[int, ...]],
) -> tuple[int, tuple[int, ...]]:
    """Return (magnetic stabilizer count, canonical vector up to spacegroup + time-reversal)."""
    best: tuple[int, ...] | None = None
    stab = 0
    for perm in perms:
        pv = tuple(vec[j] for j in perm)
        npv = tuple(-x for x in pv)
        if pv == vec:
            stab += 1
        if npv == vec:
            stab += 1
        cand = pv if pv <= npv else npv
        if best is None or cand < best:
            best = cand
    assert best is not None
    return stab, best


def _bipartite_2coloring(structure: Structure, mag_indices: Sequence[int]) -> list[Direction]:
    """Produce a nearest-neighbor 2-coloring (G-type AFM heuristic) on magnetic sites."""
    n_mag = len(mag_indices)
    if n_mag < 2:
        return [1] * n_mag

    coords = np.array([structure[i].frac_coords % 1.0 for i in mag_indices])
    dist_mat = np.full((n_mag, n_mag), np.inf)
    for i in range(n_mag):
        for j in range(i + 1, n_mag):
            d = structure.lattice.get_distance_and_image(coords[i], coords[j])[0]
            dist_mat[i, j] = d
            dist_mat[j, i] = d

    min_d = float(np.min(dist_mat))
    cutoff = min_d * 1.15
    adj: list[list[int]] = [[] for _ in range(n_mag)]
    for i in range(n_mag):
        for j in range(i + 1, n_mag):
            if dist_mat[i, j] <= cutoff:
                adj[i].append(j)
                adj[j].append(i)

    colors: list[int] = [0] * n_mag
    for start in range(n_mag):
        if colors[start] != 0:
            continue
        colors[start] = 1
        queue = [start]
        while queue:
            u = queue.pop(0)
            for v in adj[u]:
                if colors[v] == 0:
                    colors[v] = -colors[u]
                    queue.append(v)
    return [1 if c >= 0 else -1 for c in colors]


def _fallback_symmetry_enumerate(
    structure: Structure,
    ion_map: dict[str, IonPreset],
    max_orderings: int,
    no_supercell: bool,
) -> list[MagneticOrdering]:
    """Pure-Python space-group symmetry magnetic enumerator when enumlib is unavailable."""
    magnetic_elements = {el for el, preset in ion_map.items() if preset.true_unpaired > 0}
    results: list[MagneticOrdering] = [build_fm_ordering(structure, ion_map, name="FM")]
    if max_orderings <= 1:
        return results[:max_orderings]

    mag_indices = [i for i, s in enumerate(structure) if s.specie.symbol in magnetic_elements]
    work_struct = structure
    supercell_used = False

    if len(mag_indices) == 1:
        if no_supercell:
            results[0].metadata["enumerator_note"] = (
                "Only 1 magnetic site in cell and --no-supercell is set; only FM is possible."
            )
            return results
        # Expand along shortest lattice vector to form minimal 2-magnetic-site AFM cell
        lengths = structure.lattice.abc
        short_axis = int(np.argmin(lengths))
        scaling = [1, 1, 1]
        scaling[short_axis] = 2
        work_struct = structure.copy()
        work_struct.make_supercell(scaling)
        mag_indices = [i for i, s in enumerate(work_struct) if s.specie.symbol in magnetic_elements]
        supercell_used = True

    n_mag = len(mag_indices)
    perms = _symmetry_permutations(work_struct, mag_indices)

    candidates: list[tuple[int, ...]] = []
    # 1. Exact exhaustive balanced AFM search when tractable per species or total sites <= 14
    if n_mag <= 14 and n_mag >= 2:
        if n_mag % 2 == 0:
            for up_rest in itertools.combinations(range(1, n_mag), n_mag // 2 - 1):
                vec = [-1] * n_mag
                vec[0] = 1
                for k in up_rest:
                    vec[k] = 1
                candidates.append(tuple(vec))
        # Also include species-level ferrimagnetic flips if multiple magnetic species exist
        elem_groups: dict[str, list[int]] = {}
        for local_i, site_i in enumerate(mag_indices):
            elem_groups.setdefault(work_struct[site_i].specie.symbol, []).append(local_i)
        if len(elem_groups) > 1:
            keys = sorted(elem_groups)
            for signs in itertools.product((1, -1), repeat=len(keys)):
                if all(s == signs[0] for s in signs):
                    continue
                vec = [1] * n_mag
                for k, sgn in zip(keys, signs, strict=True):
                    for local_i in elem_groups[k]:
                        vec[local_i] = sgn
                candidates.append(tuple(vec))
    else:
        # 2. Orbit-level, axis-layer, and nearest-neighbor bipartite heuristics for large cells
        sga = SpacegroupAnalyzer(work_struct)
        orbits = [
            [mag_indices.index(i) for i in group if i in mag_indices]
            for group in sga.get_symmetrized_structure().equivalent_indices
        ]
        orbits = [orb for orb in orbits if orb]
        if 2 <= len(orbits) <= 10:
            for signs in itertools.product((1, -1), repeat=len(orbits)):
                if all(s == signs[0] for s in signs):
                    continue
                vec = [1] * n_mag
                for orb, sgn in zip(orbits, signs, strict=True):
                    for local_i in orb:
                        vec[local_i] = sgn
                candidates.append(tuple(vec))

        for axis in ("a", "b", "c"):
            for pat in ("+-", "++--"):
                try:
                    ord_layer = build_axis_layers_ordering(
                        work_struct, ion_map, axis=axis, pattern=pat  # type: ignore[arg-type]
                    )
                    candidates.append(tuple(ord_layer.sites[i].direction for i in mag_indices))
                except ValueError:
                    pass

        candidates.append(tuple(_bipartite_2coloring(work_struct, mag_indices)))

    # Deduplicate using exact space-group + time-reversal canonicalization and rank by symmetry
    unique: dict[tuple[int, ...], tuple[int, int, tuple[int, ...]]] = {}
    for vec in candidates:
        if all(x == vec[0] for x in vec):
            continue
        stab, canon = _stabilizer_and_canon(vec, perms)
        net_abs = abs(sum(vec))
        # Prefer balanced AFM (net_abs == 0) first, then highest magnetic symmetry stabilizer
        score = (0 if net_abs == 0 else 1, -stab, net_abs)
        if canon not in unique:
            unique[canon] = (score[0], score[1], vec)

    ranked = sorted(unique.values(), key=lambda x: (x[0], x[1]))
    afm_counter = 0
    fim_counter = 0
    for _, _, vec in ranked:
        if len(results) >= max_orderings:
            break
        full_dirs: list[Direction] = [0] * len(work_struct)
        for local_i, site_idx in enumerate(mag_indices):
            full_dirs[site_idx] = 1 if vec[local_i] >= 0 else -1

        ord_name, afm_counter, fim_counter = _classify_ordering_name(
            full_dirs, None, afm_counter, fim_counter
        )
        results.append(
            _assign_aliases_and_build_ordering(
                name=ord_name,
                strategy="enumerate",
                structure=work_struct,
                directions_by_site=full_dirs,
                magnetic_elements=magnetic_elements,
                metadata={
                    "backend": "spin2k-symmetry-fallback",
                    "supercell": supercell_used,
                },
            )
        )

    results[0].metadata["backend"] = "spin2k-symmetry-fallback"
    return results[:max_orderings]


def enumerate_orderings(
    structure: Structure,
    ion_map: dict[str, IonPreset],
    *,
    max_orderings: int = 5,
    no_supercell: bool = False,
) -> list[MagneticOrdering]:
    """Enumerate symmetrically distinct collinear FM/AFM magnetic orderings.

    Uses pymatgen's MagneticStructureEnumerator when enumlib is available, and
    seamlessly falls back to built-in space-group symmetry enumeration when enumlib
    binaries (enum.x / makestr.x) are absent.
    """
    if max_orderings < 1:
        raise ValueError(f"max_orderings must be >= 1, got {max_orderings}.")

    magnetic_elements = {el for el, preset in ion_map.items() if preset.true_unpaired > 0}
    if not magnetic_elements:
        raise ValueError("No magnetic element with true_unpaired > 0 was provided.")

    present_elements = {site.specie.symbol for site in structure}
    missing = magnetic_elements - present_elements
    if missing:
        raise ValueError(
            f"Target magnetic element(s) {sorted(missing)} not found in structure "
            f"(available: {sorted(present_elements)})."
        )

    default_magmoms: dict[str, float] = {
        el: float(preset.true_unpaired)
        for el, preset in ion_map.items()
        if preset.true_unpaired > 0
    }
    transformation_kwargs = {"max_cell_size": 1} if no_supercell else {"max_cell_size": 2}

    try:
        enumerator = MagneticStructureEnumerator(
            structure,
            default_magmoms=default_magmoms,
            max_orderings=max_orderings,
            transformation_kwargs=transformation_kwargs,
        )
    except RuntimeError as exc:
        if "EnumlibAdaptor" in str(exc) or "enum.x" in str(exc):
            return _fallback_symmetry_enumerate(structure, ion_map, max_orderings, no_supercell)
        raise

    ordered_structs: list[Structure] = list(getattr(enumerator, "ordered_structures", []))
    origins: list[str] | None = getattr(enumerator, "ordered_structure_origins", None)
    if not ordered_structs:
        return [build_fm_ordering(structure, ion_map, name="FM")]

    orderings: list[MagneticOrdering] = []
    afm_counter = 0
    fim_counter = 0
    for idx, ord_struct in enumerate(ordered_structs[:max_orderings]):
        site_magmoms = ord_struct.site_properties.get("magmom")
        directions: list[Direction] = []
        for s_idx, site in enumerate(ord_struct):
            el = site.specie.symbol
            if el not in magnetic_elements:
                directions.append(0)
                continue
            raw_m = (
                site_magmoms[s_idx]
                if site_magmoms is not None
                else site.properties.get("magmom", 0.0)
            )
            scalar = _extract_scalar_magmom(raw_m)
            if scalar > 1e-6:
                directions.append(1)
            elif scalar < -1e-6:
                directions.append(-1)
            else:
                directions.append(0)

        origin = origins[idx] if origins and idx < len(origins) else None
        ord_name, afm_counter, fim_counter = _classify_ordering_name(
            directions, origin, afm_counter, fim_counter
        )
        orderings.append(
            _assign_aliases_and_build_ordering(
                name=ord_name,
                strategy="enumerate",
                structure=ord_struct,
                directions_by_site=directions,
                magnetic_elements=magnetic_elements,
                metadata={
                    "backend": "pymatgen-enumlib",
                    "origin": origin,
                },
            )
        )

    return orderings
