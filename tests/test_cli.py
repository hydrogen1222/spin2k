"""End-to-end CLI tests on hematite (12 Fe, 18 O)."""

from __future__ import annotations

from pathlib import Path

import pytest
from pymatgen.core import Lattice, Structure
from typer.testing import CliRunner

from spin2k.cli import app, parse_indices

runner = CliRunner()


@pytest.fixture()
def hematite(tmp_path: Path) -> Path:
    struct = Structure.from_spacegroup(
        "R-3c", Lattice.hexagonal(5.035, 13.747), ["Fe", "O"], [[0, 0, 0.3553], [0.3059, 0, 0.25]]
    )
    path = tmp_path / "POSCAR"
    struct.to(filename=str(path), fmt="poscar")
    return path


def _run(*args: str):
    return runner.invoke(app, [str(a) for a in args])


def _balanced(text: str) -> bool:
    stack: list[str] = []
    for line in text.splitlines():
        tokens = line.split("!")[0].upper().split()
        if not tokens or not tokens[0].startswith("&"):
            continue
        if tokens[0] == "&END":
            if not stack or (len(tokens) > 1 and tokens[-1] != stack.pop()):
                return False
        else:
            stack.append(tokens[0][1:])
    return not stack


def test_parse_indices() -> None:
    assert parse_indices("1,3,5,28-30") == [1, 3, 5, 28, 29, 30]
    with pytest.raises(ValueError):
        parse_indices("1,1")


def test_print_blocks_and_list() -> None:
    res = _run("Fe3+_HS")
    assert res.exit_code == 0
    assert res.stdout.count("&END BETA") == 2
    assert "NEL +4 -2" in res.stdout and "NEL -6 -2" in res.stdout
    assert _run("--list").exit_code == 0


def test_unknown_preset_suggests() -> None:
    res = _run("Fe3+")
    assert res.exit_code == 1
    assert "Fe3+_HS" in res.output


def test_default_all_up(hematite: Path, tmp_path: Path, monkeypatch) -> None:
    monkeypatch.chdir(tmp_path)
    res = _run(hematite, "Fe3+_HS", "O2-")
    assert res.exit_code == 0, res.output
    text = (tmp_path / "spin_bs.inc").read_text()
    assert "MULTIPLICITY 61" in text
    assert "! &KIND Fe" in text and "! &KIND O" in text
    assert "NEL +4 -2" in text and "NEL -6 -2" in text
    assert "\n&COORD" not in text  # coordinates stay as they are
    assert _balanced(text)
    assert list(tmp_path.glob("*.inc")) == [tmp_path / "spin_bs.inc"]


def test_manual_down(hematite: Path, tmp_path: Path, monkeypatch) -> None:
    monkeypatch.chdir(tmp_path)
    res = _run(hematite, "Fe3+_HS", "O2-", "--down", "7-12")
    assert res.exit_code == 0, res.output
    text = (tmp_path / "spin_bs.inc").read_text()
    assert "MULTIPLICITY 1" in text
    assert text.count("Fe_up ") == 6 and text.count("Fe_down ") == 6
    assert "&KIND Fe_up" in text and "&KIND Fe_down" in text and "&KIND O" in text
    assert "SCALED .TRUE." in text
    assert _balanced(text)


def test_afm_arrangements(hematite: Path, tmp_path: Path, monkeypatch) -> None:
    monkeypatch.chdir(tmp_path)
    res = _run(hematite, "Fe3+_HS", "--afm")
    assert res.exit_code == 0, res.output
    files = sorted((tmp_path / "spin_bs_afm").glob("*.inc"))
    assert len(files) == 6  # all up + 5 up/down arrangements
    # the known hematite ground state: each Fe layer one spin, alternating along c
    assert "layers along c: + - + - + -" in res.output
    assert all(_balanced(f.read_text()) for f in files)


def test_custom_occupation(hematite: Path, tmp_path: Path, monkeypatch) -> None:
    monkeypatch.chdir(tmp_path)
    res = _run(hematite, "Fe:3d=5/0,4s=0/0")
    assert res.exit_code == 0, res.output
    assert "NEL +4 -2" in (tmp_path / "spin_bs.inc").read_text()


@pytest.mark.parametrize(
    ("args", "message"),
    [
        (["Fe3+_HS", "--down", "13"], "not a magnetic ion"),
        (["Fe3+_HS", "--down", "31"], "does not exist"),
        (["Fe3+_HS", "Fe2+_HS"], "Two presets for Fe"),
        (["O2-"], "Give a magnetic ion"),
        ([], "Give the ion after the structure"),
    ],
)
def test_errors(hematite: Path, tmp_path: Path, monkeypatch, args: list[str], message: str) -> None:
    monkeypatch.chdir(tmp_path)
    res = _run(hematite, *args)
    assert res.exit_code == 1
    assert message in " ".join(res.output.split())


def test_down_needs_structure() -> None:
    res = _run("Fe3+_HS", "--down", "1")
    assert res.exit_code == 1
    assert "need a structure file" in res.output
