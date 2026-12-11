"""Automatic spin arrangements: all up, plus symmetry-distinct up/down candidates.

Small cells (<= MAX_ENUMERATE magnetic atoms): every half-up/half-down arrangement is
generated, arrangements related by a crystal symmetry operation (or by flipping all spins)
are merged, and the most symmetric ones are kept. Larger cells: alternating layers
along a, b, c and the (110)/(111)-type planes.
"""

from __future__ import annotations

from itertools import combinations, islice

import numpy as np

MAX_ENUMERATE = 16
LAYER_TOL = 0.05  # fractional coordinate gap that separates two layers
# Layer families checked for layered arrangements: (name, plane index h, k, l)
LAYER_FAMILIES = [
    ("along a", (1, 0, 0)),
    ("along b", (0, 1, 0)),
    ("along c", (0, 0, 1)),
    ("(110)", (1, 1, 0)),
    ("(101)", (1, 0, 1)),
    ("(011)", (0, 1, 1)),
    ("(111)", (1, 1, 1)),
]


def cluster_layers(coords: np.ndarray, tol: float = LAYER_TOL) -> np.ndarray:
    """Layer index (0, 1, ...) of each fractional coordinate, with periodic wrap-around."""
    c = np.mod(coords, 1.0)
    order = np.argsort(c)
    ids = np.zeros(len(c), dtype=int)
    current = 0
    for k in range(1, len(c)):
        if c[order[k]] - c[order[k - 1]] > tol:
            current += 1
        ids[order[k]] = current
    if current > 0 and c[order[0]] + 1.0 - c[order[-1]] <= tol:
        ids[ids == current] = 0
    return ids


def _layer_ids(frac: np.ndarray, hkl: tuple[int, int, int]) -> np.ndarray:
    return cluster_layers(frac @ np.array(hkl, dtype=float))


def describe(frac: np.ndarray, spins: np.ndarray) -> str:
    """Plain description of an arrangement, e.g. 'layers along c: + - + -'."""
    if np.all(spins > 0):
        return "all up (ferromagnetic)"
    for name, hkl in LAYER_FAMILIES:
        ids = _layer_ids(frac, hkl)
        n_layers = ids.max() + 1
        layer_spins = [np.unique(spins[ids == layer]) for layer in range(n_layers)]
        if n_layers >= 2 and all(len(s) == 1 for s in layer_spins):
            seq = " ".join("+" if s[0] > 0 else "-" for s in layer_spins)
            label = f"layers {name}" if name.startswith("along") else f"{name} layers"
            return f"{label}: {seq}"
    return "up and down mixed within layers"


def _site_permutations(structure, frac: np.ndarray) -> np.ndarray:
    """How each symmetry operation of the structure permutes the magnetic sites."""
    from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

    ops = SpacegroupAnalyzer(structure, symprec=0.1).get_symmetry_operations(cartesian=False)
    perms = []
    for op in ops:
        diff = op.operate_multi(frac)[:, None, :] - frac[None, :, :]
        diff -= np.round(diff)
        dist = np.linalg.norm(structure.lattice.get_cartesian_coords(diff), axis=-1)
        target = dist.argmin(axis=1)
        if dist[np.arange(len(frac)), target].max() < 0.3 and len(set(target)) == len(frac):
            perms.append(target)
    return np.array(perms) if perms else np.arange(len(frac))[None, :]


def _enumerate(n: int, perms: np.ndarray, limit: int) -> list[np.ndarray]:
    """Most symmetric distinct arrangements with n//2 atoms down."""
    full = (1 << n) - 1
    weights = 1 << np.arange(n, dtype=np.int64)
    seen: dict[int, tuple[int, np.ndarray]] = {}
    combos = combinations(range(n), n // 2)
    while chunk := list(islice(combos, 2000)):
        pats = np.ones((len(chunk), n), dtype=np.int8)
        pats[np.arange(len(chunk))[:, None], np.array(chunk)] = -1
        codes = ((pats[:, perms] > 0) * weights).sum(axis=-1)
        codes = np.minimum(codes, codes ^ full)  # spin flip gives the same arrangement
        own = ((pats > 0) * weights).sum(axis=-1)
        own = np.minimum(own, own ^ full)
        n_sym = (codes == own[:, None]).sum(axis=1)
        for key, sym, pat in zip(codes.min(axis=1).tolist(), n_sym.tolist(), pats, strict=True):
            seen.setdefault(key, (sym, pat))
    ranked = sorted(seen.items(), key=lambda item: (-item[1][0], item[0]))
    return [pat.astype(int) for _, (_, pat) in ranked[:limit]]


def _layered(frac: np.ndarray) -> list[np.ndarray]:
    """Alternating layers (+ - and + + - -) for each layer family."""
    out: list[np.ndarray] = []
    for _, hkl in LAYER_FAMILIES:
        ids = _layer_ids(frac, hkl)
        n_layers = ids.max() + 1
        if n_layers >= 2 and n_layers % 2 == 0:
            out.append(np.where(ids % 2 == 0, 1, -1))
        if n_layers >= 4 and n_layers % 4 == 0:
            out.append(np.where((ids // 2) % 2 == 0, 1, -1))
    unique: dict[bytes, np.ndarray] = {}
    for pat in out:
        key = min(pat.tobytes(), (-pat).tobytes())
        unique.setdefault(key, pat)
    return list(unique.values())


def _rank_by_symmetry(patterns: list[np.ndarray], perms: np.ndarray) -> list[np.ndarray]:
    """Merge symmetry-equivalent patterns and put the most symmetric first."""
    seen: dict[bytes, tuple[int, np.ndarray]] = {}
    for pat in patterns:
        images = pat[perms]
        keys = [min(img.tobytes(), (-img).tobytes()) for img in images]
        own = min(pat.tobytes(), (-pat).tobytes())
        seen.setdefault(min(keys), (sum(k == own for k in keys), pat))
    ranked = sorted(seen.items(), key=lambda item: (-item[1][0], item[0]))
    return [pat for _, (_, pat) in ranked]


def candidate_orderings(structure, mag_idx: list[int], limit: int = 5) -> list[np.ndarray]:
    """All-up first, then up to `limit` up/down arrangements (+1 / -1 per magnetic atom)."""
    frac = np.array([structure[i - 1].frac_coords for i in mag_idx])
    n = len(mag_idx)
    result = [np.ones(n, dtype=int)]
    if n < 2 or limit <= 0:
        return result
    perms = _site_permutations(structure, frac)
    if n <= MAX_ENUMERATE:
        result += _enumerate(n, perms, limit)
    else:
        result += _rank_by_symmetry(_layered(frac), perms)[:limit]
    # Flipping every spin gives the same state: show layered ones starting with "+",
    # the others with the first magnetic atom up.
    out = []
    for pat in result:
        desc = describe(frac, pat)
        flip = desc.split(": ")[1].startswith("-") if ": " in desc else pat[0] < 0
        out.append(-pat if flip else pat)
    return out


def file_stem(description: str, down_atoms: list[int]) -> str:
    """Self-describing file name: all_up, layers_along_c_+-+-, 111_layers_+-, down_2_5-7."""
    if not down_atoms:
        return "all_up"
    if ":" in description:
        label, seq = description.split(":")
        label = label.strip().replace("(", "").replace(")", "").replace(" ", "_")
        return f"{label}_{seq.replace(' ', '')}"
    parts: list[str] = []
    for i in sorted(down_atoms):
        if parts and parts[-1].split("-")[-1] == str(i - 1):
            parts[-1] = f"{parts[-1].split('-')[0]}-{i}"
        else:
            parts.append(str(i))
    stem = "down_" + "_".join(parts)
    return stem if len(stem) <= 100 else "down_custom"
