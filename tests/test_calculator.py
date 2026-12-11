"""Core numerical tests for ions.py and calculator.py (Golden Test Cases 1-4)."""

from __future__ import annotations

import pytest

from spin2k.calculator import (
    BSResult,
    calculate_bs,
    calculate_magnetization,
    calculate_multiplicity,
    magnetization_shell,
    requires_uks,
)
from spin2k.ions import ION_PRESETS, get_ion_preset, parse_custom_bs


def test_bs_o2_minus() -> None:
    """Golden Test Case 1: O2- (neutral 2p4 -> target 3 alpha, 3 beta)."""
    preset = get_ion_preset("O2-")
    res = calculate_bs(preset, direction=1)

    assert res.alpha_nel == (2,)
    assert res.alpha_l == (1,)
    assert res.alpha_n == (2,)
    assert res.beta_nel == (2,)
    assert res.beta_l == (1,)
    assert res.beta_n == (2,)
    assert BSResult.format_nel_list(res.alpha_nel) == "+2"
    assert res.shells[0].verified_alpha == 3.0
    assert res.shells[0].verified_beta == 3.0


def test_bs_fe3_hs_up_and_down() -> None:
    """Golden Test Case 2: Fe3+_HS (neutral 3d6 4s2 -> 3d: 5/0, 4s: 0/0) for up & down."""
    preset = get_ion_preset("Fe3+_HS")

    fe_a = calculate_bs(preset, direction=1)
    assert fe_a.alpha_nel == (4, -2)
    assert fe_a.alpha_l == (2, 0)
    assert fe_a.alpha_n == (3, 4)
    assert fe_a.beta_nel == (-6, -2)
    assert fe_a.beta_l == (2, 0)
    assert fe_a.beta_n == (3, 4)
    assert BSResult.format_nel_list(fe_a.alpha_nel) == "+4 -2"
    assert BSResult.format_nel_list(fe_a.beta_nel) == "-6 -2"

    assert fe_a.render_bs_lines() == [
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

    fe_b = calculate_bs(preset, direction=-1)
    assert fe_b.alpha_nel == (-6, -2)
    assert fe_b.alpha_l == (2, 0)
    assert fe_b.alpha_n == (3, 4)
    assert fe_b.beta_nel == (4, -2)
    assert fe_b.beta_l == (2, 0)
    assert fe_b.beta_n == (3, 4)


def test_bs_odd_neutral_shell_mn2_hs() -> None:
    """Golden Test Case 3: Mn2+_HS (odd neutral 3d5 4s2 -> exact integers +5 -2 / -5 -2)."""
    preset = get_ion_preset("Mn2+_HS")
    res = calculate_bs(preset, direction=1)

    assert res.alpha_nel == (5, -2)
    assert res.beta_nel == (-5, -2)
    assert all(isinstance(v, int) for v in res.alpha_nel + res.beta_nel)
    assert BSResult.format_nel_list(res.alpha_nel) == "+5 -2"
    assert BSResult.format_nel_list(res.beta_nel) == "-5 -2"


def test_bs_anomalous_neutral_cr3() -> None:
    """Golden Test Case 4: Cr3+ (anomalous neutral 3d5 4s1 -> +1 -1 / -5 -1)."""
    preset = get_ion_preset("Cr3+")
    res = calculate_bs(preset, direction=1)

    assert res.alpha_nel == (1, -1)
    assert res.alpha_l == (2, 0)
    assert res.alpha_n == (3, 4)
    assert res.beta_nel == (-5, -1)
    assert BSResult.format_nel_list(res.alpha_nel) == "+1 -1"
    assert BSResult.format_nel_list(res.beta_nel) == "-5 -1"


def test_magnetization_and_multiplicity_values() -> None:
    """MAGNETIZATION follows the selected ion spin; multiplicity uses the signed spin sum."""
    fe3 = get_ion_preset("Fe3+_HS")
    fe_up = calculate_magnetization(fe3, direction=1)
    fe_dn = calculate_magnetization(fe3, direction=-1)
    assert fe_up.value == 5
    assert fe_dn.value == -5
    assert calculate_magnetization(fe3, direction=0).value == 0

    co3 = get_ion_preset("Co3+_HS")
    co_up = calculate_magnetization(co3, direction=1)
    co_dn = calculate_magnetization(co3, direction=-1)
    assert co_up.value == 4
    assert co_dn.value == -4

    o2 = get_ion_preset("O2-")
    fm_sites = [(fe3, 1)] * 12 + [(o2, 0)] * 18
    assert calculate_multiplicity(fm_sites) == 61
    assert requires_uks(fm_sites) is True

    afm_sites = [(fe3, 1)] * 6 + [(fe3, -1)] * 6 + [(o2, 0)] * 18
    assert calculate_multiplicity(afm_sites) == 1
    assert requires_uks(afm_sites) is True


def test_all_builtin_presets_self_check() -> None:
    """Verify every built-in preset computes valid &BS (up/down) and MAGNETIZATION."""
    for name, preset in ION_PRESETS.items():
        up = calculate_bs(preset, direction=1)
        dn = calculate_bs(preset, direction=-1)
        assert up.alpha_nel == dn.beta_nel, name
        assert up.beta_nel == dn.alpha_nel, name
        mag = calculate_magnetization(preset, direction=1)
        assert mag.value == preset.true_unpaired


def test_custom_bs_parser() -> None:
    """Verify custom &BS string parsing and physical validation."""
    mn = parse_custom_bs("Mn:3d=5/0,4s=0/0")
    assert mn.element == "Mn"
    assert mn.formal_charge == 2
    assert mn.true_unpaired == 5
    res = calculate_bs(mn, direction=1)
    assert res.alpha_nel == (5, -2)
    assert res.beta_nel == (-5, -2)

    o_custom = parse_custom_bs("o:2p=3/3")
    assert o_custom.element == "O"
    assert o_custom.formal_charge == -2
    assert calculate_bs(o_custom, direction=1).alpha_nel == (2,)

    with pytest.raises(ValueError, match="orbital capacity"):
        parse_custom_bs("Fe:3d=6/0,4s=0/0")

    with pytest.raises(ValueError, match="Physically invalid subshell"):
        parse_custom_bs("Fe:2d=5/0")


def test_magnetization_shell_follows_cp2k_rule() -> None:
    """CP2K fills the first open shell (s before d) that can take +-M/2."""
    assert magnetization_shell(get_ion_preset("Fe3+_HS")) == (3, 2)
    assert magnetization_shell(get_ion_preset("Cr3+")) == (3, 2)
    assert magnetization_shell(get_ion_preset("Cu2+")) == (4, 0)
    assert magnetization_shell(get_ion_preset("Mo5+")) == (5, 0)
