"""Automatic spin arrangements."""

from __future__ import annotations

import numpy as np
from pymatgen.core import Lattice, Structure

from spin2k.orderings import MAX_ENUMERATE, candidate_orderings, cluster_layers, describe


def _coo2_222() -> Structure:
    s = Structure.from_spacegroup(
        "P-3m1", Lattice.hexagonal(2.82, 4.29), ["Co", "O"], [[0, 0, 0], [1 / 3, 2 / 3, 0.23]]
    )
    s.make_supercell([2, 2, 2])
    return s.get_sorted_structure()


def test_cluster_layers_wraps_around() -> None:
    ids = cluster_layers(np.array([0.01, 0.98, 0.5, 0.52]))
    assert ids[0] == ids[1] and ids[2] == ids[3] and ids[0] != ids[2]


def test_coo2_first_candidate_is_interlayer_afm() -> None:
    s = _coo2_222()
    mag = [i for i, site in enumerate(s, start=1) if site.specie.symbol == "Co"]
    cands = candidate_orderings(s, mag, limit=5)
    frac = np.array([s[i - 1].frac_coords for i in mag])
    assert describe(frac, cands[0]) == "all up (ferromagnetic)"
    assert describe(frac, cands[1]).startswith("layers along c")
    assert all(c.sum() == 0 for c in cands[1:])  # half up, half down
    assert len({min(c.tobytes(), (-c).tobytes()) for c in cands}) == len(cands)


def test_large_cell_uses_layers() -> None:
    s = _coo2_222()
    s.make_supercell([3, 1, 1])  # 24 Co > MAX_ENUMERATE
    mag = [i for i, site in enumerate(s, start=1) if site.specie.symbol == "Co"]
    assert len(mag) > MAX_ENUMERATE
    cands = candidate_orderings(s, mag, limit=5)
    frac = np.array([s[i - 1].frac_coords for i in mag])
    assert len(cands) > 1
    assert all(":" in describe(frac, c) for c in cands[1:])  # all layered
    assert all(describe(frac, c).split(": ")[-1].startswith("+") for c in cands[1:])
