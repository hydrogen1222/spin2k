"""NEL values and &BS rendering (golden cases from SPEC.md)."""

from __future__ import annotations

import pytest

from spin2k.bs import bs_shells, multiplicity, render_bs
from spin2k.ions import ION_PRESETS, get_ion_preset, parse_custom_bs


def _nel(name: str, spin: int = 1) -> tuple[list[int], list[int]]:
    shells = bs_shells(get_ion_preset(name), spin)
    return [s.nel_alpha for s in shells], [s.nel_beta for s in shells]


def test_o2_minus() -> None:
    assert _nel("O2-") == ([2], [2])


def test_fe3_hs_up_and_down() -> None:
    assert _nel("Fe3+_HS", 1) == ([4, -2], [-6, -2])
    assert _nel("Fe3+_HS", -1) == ([-6, -2], [4, -2])


def test_odd_and_anomalous_neutral_shells() -> None:
    assert _nel("Mn2+_HS") == ([5, -2], [-5, -2])  # neutral 3d5 4s2
    assert _nel("Cr3+") == ([1, -1], [-5, -1])  # neutral 3d5 4s1


def test_render_fe3_hs_block() -> None:
    assert render_bs(get_ion_preset("Fe3+_HS")) == [
        "&BS",
        "  &ALPHA",
        "    NEL +4 -2",
        "    L 2 0",
        "    N 3 4",
        "  &END ALPHA",
        "  &BETA",
        "    NEL -6 -2",
        "    L 2 0",
        "    N 3 4",
        "  &END BETA",
        "&END BS",
    ]


def test_every_preset_places_target_electrons() -> None:
    for name, preset in ION_PRESETS.items():
        for spin in (1, -1):
            for s in bs_shells(preset, spin):
                assert (s.neutral + s.nel_alpha) / 2 == s.alpha, name
                assert (s.neutral + s.nel_beta) / 2 == s.beta, name


def test_multiplicity() -> None:
    fe3 = get_ion_preset("Fe3+_HS")
    assert multiplicity([(fe3, 1)] * 12) == 61
    assert multiplicity([(fe3, 1)] * 6 + [(fe3, -1)] * 6) == 1


def test_custom_occupations() -> None:
    mn = parse_custom_bs("Mn:3d=5/0,4s=0/0")
    assert mn.formal_charge == 2 and mn.true_unpaired == 5
    shells = bs_shells(mn)
    assert [s.nel_alpha for s in shells] == [5, -2]
    with pytest.raises(ValueError, match="orbital capacity"):
        parse_custom_bs("Fe:3d=6/0,4s=0/0")
