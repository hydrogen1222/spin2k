"""Tests for sublattice partitioning, index parsing, axis layering, and enumeration."""

from __future__ import annotations

from unittest.mock import patch

import pytest
from pymatgen.core import Lattice, Structure
from pymatgen.electronic_structure.core import Magmom

from spin2k.ions import get_ion_preset
from spin2k.sublattice import (
    build_axis_layers_ordering,
    build_fm_ordering,
    build_indices_ordering,
    enumerate_orderings,
    parse_indices,
)


def _make_hematite_structure() -> Structure:
    """Create standard alpha-Fe2O3 conventional hexagonal cell (12 Fe, 18 O)."""
    lat = Lattice.hexagonal(5.035, 13.747)
    return Structure.from_spacegroup(
        "R-3c",
        lat,
        ["Fe", "O"],
        [[0.0, 0.0, 0.3553], [0.3059, 0.0, 0.25]],
    )


def test_indices_parser_validation() -> None:
    """Golden Test Case 7: index parsing, overlap rejection, and non-target element error."""
    assert parse_indices("1,3,5,28-30", one_based=True) == [1, 3, 5, 28, 29, 30]
    assert parse_indices("0,2-4", one_based=False) == [0, 2, 3, 4]

    with pytest.raises(ValueError, match="1-based atom indices must be >= 1"):
        parse_indices("0,1-2", one_based=True)

    with pytest.raises(ValueError, match="Reversed index range"):
        parse_indices("30-28", one_based=True)

    struct = _make_hematite_structure()
    fe_indices = [i + 1 for i, s in enumerate(struct) if s.specie.symbol == "Fe"]
    o_indices = [i + 1 for i, s in enumerate(struct) if s.specie.symbol == "O"]
    ion_map = {"Fe": get_ion_preset("Fe3+_HS")}

    # Valid split
    up_str = ",".join(str(x) for x in fe_indices[:6])
    dn_str = ",".join(str(x) for x in fe_indices[6:])
    ordering = build_indices_ordering(struct, ion_map, up_str, dn_str, one_based=True)
    assert ordering.up_count == 6
    assert ordering.down_count == 6
    assert {s.alias for s in ordering.sites} == {"Fe_A", "Fe_B", "O"}

    # Overlapping indices must raise ValueError
    with pytest.raises(ValueError, match="Overlapping atom indices"):
        build_indices_ordering(
            struct,
            ion_map,
            f"{fe_indices[0]},{fe_indices[1]}",
            f"{fe_indices[1]},{fe_indices[2]}",
        )

    # Selecting non-target element (O) must raise ValueError
    with pytest.raises(ValueError, match="not among target magnetic elements"):
        build_indices_ordering(
            struct,
            ion_map,
            f"{fe_indices[0]}",
            f"{o_indices[0]}",
        )


def test_axis_layers_pbc_wrap_merge() -> None:
    """Verify periodic boundary wrap-around merging of head/tail half-layers along c-axis."""
    lat = Lattice.orthorhombic(4.0, 4.0, 12.0)
    # 4 Fe atoms: z=0.02 and z=0.98 wrap as 1 boundary layer; z=0.49 and z=0.51 form layer 2
    struct = Structure(
        lat,
        ["Fe", "Fe", "Fe", "Fe", "O", "O"],
        [
            [0.0, 0.0, 0.02],
            [0.5, 0.5, 0.98],
            [0.0, 0.5, 0.49],
            [0.5, 0.0, 0.51],
            [0.0, 0.0, 0.25],
            [0.5, 0.5, 0.75],
        ],
    )
    ion_map = {"Fe": get_ion_preset("Fe3+_HS")}
    ordering = build_axis_layers_ordering(struct, ion_map, axis="c", layer_tol=0.06, pattern="+-")

    assert ordering.metadata["layer_count"] == 2
    assert ordering.metadata["pbc_commensurate"] is True
    # Boundary pair (idx 0, 1) share the same spin, middle pair (idx 2, 3) have opposite spin
    assert ordering.sites[0].direction == ordering.sites[1].direction
    assert ordering.sites[2].direction == ordering.sites[3].direction
    assert ordering.sites[0].direction == -ordering.sites[2].direction


def test_fm_strategy_keeps_uniform_element_alias() -> None:
    """Verify FM strategy assigns +1 to all magnetic sites and keeps original element name."""
    struct = _make_hematite_structure()
    ion_map = {"Fe": get_ion_preset("Fe3+_HS")}
    fm = build_fm_ordering(struct, ion_map)
    assert fm.up_count == 12
    assert fm.down_count == 0
    assert {s.alias for s in fm.sites} == {"Fe", "O"}


def test_enumerate_hematite_with_fallback() -> None:
    """Verify enumerate strategy discovers FM + AFM orderings and respects max_orderings."""
    struct = _make_hematite_structure()
    ion_map = {"Fe": get_ion_preset("Fe3+_HS")}
    orderings = enumerate_orderings(struct, ion_map, max_orderings=4, no_supercell=True)

    assert len(orderings) == 4
    assert orderings[0].name == "FM"
    assert orderings[0].up_count == 12
    for afm in orderings[1:]:
        assert afm.name.startswith("AFM_")
        assert afm.up_count == 6
        assert afm.down_count == 6


def test_enumerate_pymatgen_mocked_compat() -> None:
    """Verify compatibility with pymatgen MagneticStructureEnumerator Magmom outputs."""
    lat = Lattice.cubic(4.2)
    fm_struct = Structure(
        lat,
        ["Fe", "Fe", "O", "O"],
        [[0, 0, 0], [0.5, 0.5, 0.5], [0.5, 0, 0], [0, 0.5, 0.5]],
        site_properties={"magmom": [Magmom([0, 0, 5.0]), Magmom(5.0), 0.0, 0.0]},
    )
    afm_struct = Structure(
        lat,
        ["Fe", "Fe", "O", "O"],
        [[0, 0, 0], [0.5, 0.5, 0.5], [0.5, 0, 0], [0, 0.5, 0.5]],
        site_properties={"magmom": [Magmom([0, 0, 5.0]), Magmom([0, 0, -5.0]), 0.0, 0.0]},
    )

    class FakeEnumerator:
        def __init__(self, *args, **kwargs) -> None:
            self.kwargs = kwargs
            self.ordered_structures = [fm_struct, afm_struct]
            self.ordered_structure_origins = ["fm", "afm"]

    ion_map = {"Fe": get_ion_preset("Fe3+_HS")}
    with patch("spin2k.sublattice.MagneticStructureEnumerator", FakeEnumerator):
        orderings = enumerate_orderings(fm_struct, ion_map, max_orderings=5, no_supercell=True)

    assert len(orderings) == 2
    assert orderings[0].name == "FM"
    assert orderings[1].name == "AFM_1"
    assert orderings[1].up_count == 1
    assert orderings[1].down_count == 1
    assert orderings[1].metadata["backend"] == "pymatgen-enumlib"
