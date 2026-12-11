"""Tests for CP2K writer rendering, mutual exclusivity, multiplicity, and templates."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from pymatgen.core import Lattice, Structure

from spin2k.ions import get_ion_preset
from spin2k.sublattice import build_fm_ordering, build_indices_ordering
from spin2k.writer import (
    KindSpec,
    render_ordering,
    template_scf_guess_notices,
    validate_cp2k_text,
    write_rendered_orderings,
)


def _make_hematite_structure() -> Structure:
    lat = Lattice.hexagonal(5.035, 13.747)
    return Structure.from_spacegroup(
        "R-3c",
        lat,
        ["Fe", "O"],
        [[0.0, 0.0, 0.3553], [0.3059, 0.0, 0.25]],
    )


def test_magnetization_and_multiplicity_in_rendered_output(tmp_path: Path) -> None:
    """12 Fe3+_HS + 18 O cell: FM=61, AFM=1, initial MAGNETIZATION is +-5."""
    struct = _make_hematite_structure()
    ion_map = {"Fe": get_ion_preset("Fe3+_HS")}

    # FM case in mag and bs modes -> MULTIPLICITY 61
    fm_ord = build_fm_ordering(struct, ion_map)
    fm_mag = render_ordering(fm_ord, ion_map, mode="mag")
    fm_bs = render_ordering(fm_ord, ion_map, mode="bs")

    assert fm_mag.multiplicity == 61
    assert fm_bs.multiplicity == 61
    assert "UKS .TRUE." in fm_mag.dft_spin_inc
    assert "MULTIPLICITY 61" in fm_mag.dft_spin_inc
    assert "MAGNETIZATION +5" in fm_mag.subsys_spin_inc
    assert fm_mag.summary_data["kinds"][0]["magnetization"]["value"] == 5

    # AFM case (6 up, 6 down) -> MULTIPLICITY 1 with UKS .TRUE.
    fe_idx = [i + 1 for i, s in enumerate(struct) if s.specie.symbol == "Fe"]
    afm_ord = build_indices_ordering(
        struct,
        ion_map,
        ",".join(str(i) for i in fe_idx[:6]),
        ",".join(str(i) for i in fe_idx[6:]),
    )
    afm_mag = render_ordering(afm_ord, ion_map, mode="mag")
    assert afm_mag.multiplicity == 1
    assert afm_mag.uks is True
    assert "UKS .TRUE." in afm_mag.dft_spin_inc
    assert "MULTIPLICITY 1" in afm_mag.dft_spin_inc
    assert "MAGNETIZATION +5" in afm_mag.subsys_spin_inc
    assert "MAGNETIZATION -5" in afm_mag.subsys_spin_inc

    # Write files and verify directory structure
    dirs = write_rendered_orderings([fm_mag, afm_mag], tmp_path)
    assert (dirs[0] / "dft_spin.inc").exists()
    assert (dirs[0] / "subsys_spin.inc").exists()
    summary = json.loads((dirs[1] / "summary.json").read_text(encoding="utf-8"))
    assert summary["multiplicity"] == 1
    assert summary["uks"] is True


def test_mutual_exclusivity_and_element_tag(tmp_path: Path) -> None:
    """Golden Test Case 6: &KIND mutual exclusivity, ELEMENT tag, and &COORD coverage."""
    struct = _make_hematite_structure()
    ion_map = {"Fe": get_ion_preset("Fe3+_HS")}
    ligand_map = {"O": get_ion_preset("O2-")}
    fe_idx = [i + 1 for i, s in enumerate(struct) if s.specie.symbol == "Fe"]
    afm_ord = build_indices_ordering(
        struct,
        ion_map,
        ",".join(str(i) for i in fe_idx[:6]),
        ",".join(str(i) for i in fe_idx[6:]),
    )

    for mode in ("mag", "bs"):
        rendered = render_ordering(afm_ord, ion_map, ligand_map, mode=mode)  # type: ignore[arg-type]
        validate_cp2k_text(rendered.subsys_spin_inc, rendered.dft_spin_inc, expect_uks=True)
        assert "&KIND Fe_A" in rendered.subsys_spin_inc
        assert "&KIND Fe_B" in rendered.subsys_spin_inc
        assert "ELEMENT Fe" in rendered.subsys_spin_inc

        if mode == "mag":
            assert "MAGNETIZATION" in rendered.subsys_spin_inc
            assert "&BS" not in rendered.subsys_spin_inc
        else:
            assert "&BS" in rendered.subsys_spin_inc
            assert "MAGNETIZATION" not in rendered.subsys_spin_inc
            # Ligand O2- &BS included when ligand_map is passed in bs mode
            assert "NEL +2" in rendered.subsys_spin_inc

    # Direct validator checks against malformed CP2K text
    bad_both = """
    UKS .TRUE.
    &COORD
      Fe_A 0.0 0.0 0.0
    &END COORD
    &KIND Fe_A
      ELEMENT Fe
      MAGNETIZATION +4
      &BS
        &ALPHA
          NEL +4 -2
          L 2 0
          N 3 4
        &END ALPHA
      &END BS
    &END KIND
    """
    with pytest.raises(AssertionError, match="mutual exclusivity"):
        validate_cp2k_text(bad_both)

    bad_missing_element = """
    UKS .TRUE.
    &COORD
      Fe_A 0.0 0.0 0.0
    &END COORD
    &KIND Fe_A
      MAGNETIZATION +4
    &END KIND
    """
    with pytest.raises(AssertionError, match="missing explicit 'ELEMENT"):
        validate_cp2k_text(bad_missing_element)

    bad_missing_kind = """
    UKS .TRUE.
    &COORD
      Fe_A 0.0 0.0 0.0
      Fe_B 1.0 1.0 1.0
    &END COORD
    &KIND Fe_A
      ELEMENT Fe
      MAGNETIZATION +4
    &END KIND
    """
    with pytest.raises(AssertionError, match="without matching &KIND"):
        validate_cp2k_text(bad_missing_kind)

    # CP2K aborts on "&END BS" while &BETA is still open
    bad_unclosed_beta = """
    UKS .TRUE.
    &KIND Fe_A
      ELEMENT Fe
      &BS
        &ALPHA
          NEL +4 -2
          L 2 0
          N 3 4
        &END ALPHA
        &BETA
          NEL -6 -2
          L 2 0
          N 3 4
      &END BS
    &END KIND
    """
    with pytest.raises(AssertionError, match="closes section &BETA"):
        validate_cp2k_text(bad_unclosed_beta)

    # KindSpec constructor also rejects coexistence
    from spin2k.calculator import calculate_bs, calculate_magnetization

    fe3 = get_ion_preset("Fe3+_HS")
    with pytest.raises(AssertionError, match="mutual exclusivity"):
        KindSpec(
            alias="Fe_A",
            element="Fe",
            preset=fe3,
            direction=1,
            magnetization=calculate_magnetization(fe3, 1),
            bs_result=calculate_bs(fe3, 1),
        )


def test_template_injection_with_basis_and_potential(tmp_path: Path) -> None:
    """Verify {{UKS}}, {{MULTIPLICITY}}, {{CELL}}, {{COORD}}, {{KINDS}} template substitution."""
    struct = _make_hematite_structure()
    ion_map = {"Fe": get_ion_preset("Fe3+_HS")}
    fe_idx = [i + 1 for i, s in enumerate(struct) if s.specie.symbol == "Fe"]
    afm_ord = build_indices_ordering(
        struct,
        ion_map,
        ",".join(str(i) for i in fe_idx[:6]),
        ",".join(str(i) for i in fe_idx[6:]),
    )

    template = """&FORCE_EVAL
  &DFT
    {{UKS}}
    {{MULTIPLICITY}}
  &END DFT
  &SUBSYS
    {{CELL}}
    {{COORD}}
    {{KINDS}}
  &END SUBSYS
&END FORCE_EVAL
"""
    rendered = render_ordering(
        afm_ord,
        ion_map,
        mode="bs",
        basis_map={"Fe": "DZVP-MOLOPT-SR-GTH", "O": "DZVP-MOLOPT-SR-GTH"},
        potential_map={"Fe": "GTH-PBE-q16", "O": "GTH-PBE-q6"},
        template_text=template,
    )
    assert rendered.template_inp is not None
    assert "    UKS .TRUE." in rendered.template_inp
    assert "    MULTIPLICITY 1" in rendered.template_inp
    assert "    BASIS_SET DZVP-MOLOPT-SR-GTH" in rendered.template_inp
    assert "    POTENTIAL GTH-PBE-q16" in rendered.template_inp
    assert "    POTENTIAL GTH-PBE-q6" in rendered.template_inp

    dirs = write_rendered_orderings([rendered], tmp_path)
    assert (dirs[0] / "input.inp").exists()
    assert not (dirs[0] / "dft_spin.inc").exists()


def test_template_scf_guess_notices() -> None:
    """Warn when a template bypasses the atomic initial guess used by spin2k."""
    assert template_scf_guess_notices(None) == ()
    assert template_scf_guess_notices(
        "&DFT\n  &SCF\n    SCF_GUESS ATOMIC\n  &END SCF\n&END DFT"
    ) == ()

    core_notice = template_scf_guess_notices(
        "&DFT\n  &SCF\n    SCF_GUESS CORE ! bypass atomic guess\n  &END SCF\n&END DFT"
    )
    assert len(core_notice) == 1
    assert "SCF_GUESS CORE" in core_notice[0]
    assert "will not affect" in core_notice[0]

    restart_notice = template_scf_guess_notices(
        "&DFT\n  &SCF\n    SCF_GUESS RESTART\n  &END SCF\n&END DFT"
    )
    assert len(restart_notice) == 1
    assert "falls back to the atomic initial guess" in restart_notice[0]
