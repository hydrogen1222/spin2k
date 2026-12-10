"""CLI integration tests using Typer's CliRunner."""

from __future__ import annotations

from pathlib import Path

from pymatgen.core import Lattice, Structure
from typer.testing import CliRunner

from spin2k.cli import app

runner = CliRunner()


def test_cli_list_ions_and_calc_bs() -> None:
    res_list = runner.invoke(app, ["list-ions"])
    assert res_list.exit_code == 0
    assert "Fe3+_HS" in res_list.stdout
    assert "O2-" in res_list.stdout
    assert "Cr3+" in res_list.stdout
    assert "Cap" not in res_list.stdout

    res_fe = runner.invoke(app, ["calc-bs", "Fe3+_HS", "--both"])
    assert res_fe.exit_code == 0
    assert "NEL +4 -2" in res_fe.stdout
    assert "NEL -6 -2" in res_fe.stdout
    assert "N 3 4" in res_fe.stdout

    res_custom = runner.invoke(app, ["calc-bs", "--custom", "Mn:3d=5/0,4s=0/0"])
    assert res_custom.exit_code == 0
    assert "NEL +5 -2" in res_custom.stdout
    assert "NEL -5 -2" in res_custom.stdout


def test_cli_inspect_and_generate(tmp_path: Path) -> None:
    lat = Lattice.hexagonal(5.035, 13.747)
    struct = Structure.from_spacegroup(
        "R-3c",
        lat,
        ["Fe", "O"],
        [[0.0, 0.0, 0.3553], [0.3059, 0.0, 0.25]],
    )
    cif_path = tmp_path / "Fe2O3.cif"
    struct.to(filename=str(cif_path))

    res_inspect = runner.invoke(
        app, ["inspect", str(cif_path), "--element", "Fe", "--sort-axis", "c"]
    )
    assert res_inspect.exit_code == 0
    assert "Fe" in res_inspect.stdout
    assert "Layer (c)" in res_inspect.stdout

    out_dir = tmp_path / "runs_mag"
    res_gen = runner.invoke(
        app,
        [
            "generate",
            str(cif_path),
            "--ion",
            "Fe=Fe3+_HS",
            "--strategy",
            "enumerate",
            "--mode",
            "mag",
            "--max-orderings",
            "3",
            "--out",
            str(out_dir),
        ],
    )
    assert res_gen.exit_code == 0
    assert "FM" in res_gen.stdout
    assert "AFM_1" in res_gen.stdout
    assert (out_dir / "FM" / "dft_spin.inc").exists()
    assert (out_dir / "AFM_1" / "subsys_spin.inc").exists()
    fm_subsys = (out_dir / "FM" / "subsys_spin.inc").read_text(encoding="utf-8")
    assert "MAGNETIZATION +5" in fm_subsys
