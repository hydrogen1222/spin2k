"""spin2k: CP2K &BS initial-guess blocks.

spin2k POSCAR Fe3+_HS              spin_bs.inc: &BS block + MULTIPLICITY, all spins up
spin2k Fe3+_HS                     just print the &BS block
spin2k POSCAR Fe3+_HS --afm        spin_bs_afm/: also antiferromagnetic arrangements
spin2k --list                      show all ion presets
"""

from __future__ import annotations

import re
import warnings
from pathlib import Path
from typing import Annotated

import numpy as np
import typer
from rich.console import Console
from rich.table import Table

from spin2k.bs import bs_shells, format_nel, multiplicity, render_bs
from spin2k.ions import (
    ION_PRESETS,
    IonPreset,
    format_neutral_config,
    format_subshell,
    get_ion_preset,
    parse_custom_bs,
)
from spin2k.orderings import candidate_orderings, describe, file_stem

app = typer.Typer(add_completion=False, no_args_is_help=True)
console = Console()

_RANGE_RE = re.compile(r"^(\d+)(?:-(\d+))?$")


def parse_indices(spec: str) -> list[int]:
    """'1,3,5-8' -> [1, 3, 5, 6, 7, 8] (1-based atom numbers)."""
    out: list[int] = []
    for tok in spec.replace(" ", "").split(","):
        if not tok:
            continue
        match = _RANGE_RE.match(tok)
        if not match:
            raise ValueError(f"Bad atom number '{tok}'; use e.g. '7-12' or '2,5,9'.")
        start, end = int(match.group(1)), int(match.group(2) or match.group(1))
        if start < 1 or end < start:
            raise ValueError(f"Bad atom range '{tok}'.")
        out.extend(range(start, end + 1))
    if len(out) != len(set(out)):
        raise ValueError(f"Atom number repeated in '{spec}'.")
    return out


def parse_ion(token: str) -> IonPreset:
    """'Fe3+_HS' (built-in preset) or 'Fe:3d=5/0,4s=0/0' (custom spin-up occupations)."""
    return parse_custom_bs(token) if ":" in token else get_ion_preset(token)


def build_bs_input(
    structure,  # pymatgen Structure
    presets: dict[str, IonPreset],
    spins: dict[int, int],
    source: str,
) -> tuple[str, int]:
    """Return the &COORD + &KIND text and the MULTIPLICITY for a spin assignment."""
    labels: list[str] = []
    for idx, site in enumerate(structure, start=1):
        element = site.specie.symbol
        if idx in spins:
            labels.append(f"{element}_{'up' if spins[idx] > 0 else 'down'}")
        else:
            labels.append(element)

    mult = multiplicity(
        (presets[structure[idx - 1].specie.symbol], spin) for idx, spin in spins.items()
    )
    lines = [
        f"! spin2k: &BS initial guess for {source}",
        f"! In &DFT set:  UKS .TRUE.   MULTIPLICITY {mult}   (keep SCF_GUESS ATOMIC)",
        f"! &COORD is fractional: &CELL must be the cell of {source}.",
        "! Replace your own &KIND of these elements with the ones below,",
        "! adding BASIS_SET and POTENTIAL to each.",
        "",
        "&COORD",
        "  SCALED .TRUE.",
    ]
    for idx, (label, site) in enumerate(zip(labels, structure, strict=True), start=1):
        x, y, z = site.frac_coords
        lines.append(f"  {label:<8s} {x:12.8f} {y:12.8f} {z:12.8f}   ! {idx}")
    lines.append("&END COORD")

    for label in dict.fromkeys(labels):
        element = label.split("_")[0]
        if element not in presets:
            continue
        spin = -1 if label.endswith("_down") else 1
        block = render_bs(presets[element], spin, indent="  ")
        lines += ["", f"&KIND {label}", f"  ELEMENT {element}", *block, "&END KIND"]
    return "\n".join(lines) + "\n", mult


def print_presets() -> None:
    """Table of all built-in presets."""
    table = Table("Preset", "Unpaired", "Neutral", "Spin-up target (α/β)", "NEL α", "NEL β")
    for preset in ION_PRESETS.values():
        shells = bs_shells(preset, 1)
        targets = sorted(preset.target_up_shells.items())
        table.add_row(
            preset.name,
            str(preset.true_unpaired),
            format_neutral_config(preset.neutral_shells),
            " ".join(f"{format_subshell(sh)}={a}/{b}" for sh, (a, b) in targets),
            format_nel(s.nel_alpha for s in shells),
            format_nel(s.nel_beta for s in shells),
        )
    console.print(table)


def print_blocks(presets: list[IonPreset]) -> None:
    """Print the spin-up and spin-down &BS blocks of each preset."""
    for preset in presets:
        neutral = format_neutral_config(preset.neutral_shells)
        typer.echo(f"! {preset.name}: neutral {neutral}, {preset.true_unpaired} unpaired")
        spins = [(1, "spin up"), (-1, "spin down")] if preset.true_unpaired else [(1, "")]
        for spin, title in spins:
            if title:
                typer.echo(f"! {title}")
            typer.echo("\n".join(render_bs(preset, spin)))


def _ferromagnetic_text(structure_file: Path, by_element: dict[str, IonPreset], elements) -> str:
    """Default output: every magnetic atom spin up; only &BS blocks and MULTIPLICITY."""
    spins = [(p, 1) for el in elements if (p := by_element.get(el)) and p.true_unpaired]
    counts = ", ".join(
        f"{elements.count(el)} {el}" for el, p in by_element.items() if p.true_unpaired
    )
    lines = [
        f"! spin2k: {structure_file.name}, all magnetic atoms spin up ({counts})",
        f"! In &DFT set:  UKS .TRUE.   MULTIPLICITY {multiplicity(spins)}"
        "   (keep SCF_GUESS ATOMIC)",
        "! Put each &BS block inside your own &KIND of that element. &COORD is unchanged.",
    ]
    for element, preset in by_element.items():
        lines += ["", f"! &KIND {element}  ({preset.name})", *render_bs(preset, 1)]
    return "\n".join(lines) + "\n"


def write_structure(structure_file: Path, presets: list[IonPreset], down: str, afm: bool) -> None:
    """Default: one spin_bs.inc with all spins up. --afm / --down: up/down arrangements."""
    from pymatgen.core import Structure

    by_element: dict[str, IonPreset] = {}
    for preset in presets:
        if preset.element in by_element:
            raise ValueError(f"Two presets for {preset.element}; give one per element.")
        by_element[preset.element] = preset
    magnetic = {el for el, p in by_element.items() if p.true_unpaired > 0}
    if not magnetic:
        raise ValueError("Give a magnetic ion, e.g. spin2k POSCAR Fe3+_HS")

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # pymatgen CIF rounding notices
        structure = Structure.from_file(structure_file)
    elements = [site.specie.symbol for site in structure]
    absent = magnetic - set(elements)
    if absent:
        raise ValueError(f"{', '.join(sorted(absent))} not found in {structure_file}.")
    mag_idx = [i for i, el in enumerate(elements, start=1) if el in magnetic]

    if not down and not afm:
        text = _ferromagnetic_text(structure_file, by_element, elements)
        Path("spin_bs.inc").write_text(text, encoding="utf-8")
        typer.echo(text + "\nWrote spin_bs.inc")
        return

    if down:
        down_idx = parse_indices(down)
        for i in down_idx:
            if not 1 <= i <= len(structure):
                raise ValueError(f"Atom {i} does not exist (structure has {len(structure)} atoms).")
            if elements[i - 1] not in magnetic:
                raise ValueError(f"Atom {i} is {elements[i - 1]}, not a magnetic ion.")
        arrangements = [np.array([-1 if i in down_idx else 1 for i in mag_idx])]
        out_dir = Path(".")
    else:
        arrangements = candidate_orderings(structure, mag_idx, limit=5)
        out_dir = Path("spin_bs_afm")
        out_dir.mkdir(exist_ok=True)

    frac = np.array([structure[i - 1].frac_coords for i in mag_idx])
    rows = []
    for pattern in arrangements:
        spins = dict(zip(mag_idx, pattern.tolist(), strict=True))
        down_atoms = [i for i, s in spins.items() if s < 0]
        description = describe(frac, pattern)
        name = "spin_bs.inc" if down else file_stem(description, down_atoms) + ".inc"
        text, mult = build_bs_input(structure, by_element, spins, structure_file.name)
        (out_dir / name).write_text(text, encoding="utf-8")
        rows.append((str(out_dir / name), f"MULTIPLICITY {mult}", description))
    width = max(len(r[0]) for r in rows)
    for path, mult, text in rows:
        typer.echo(f"{path:<{width}}   {mult:<16} {text}")
    typer.echo("Spin-up / spin-down atoms are renamed in &COORD (e.g. Co_up / Co_down).")


@app.command()
def main(
    args: Annotated[
        list[str] | None,
        typer.Argument(
            metavar="[STRUCTURE] ION...",
            help="Optional structure file, then ion presets such as Fe3+_HS or O2-.",
            show_default=False,
        ),
    ] = None,
    afm: Annotated[
        bool,
        typer.Option("--afm", help="Also write antiferromagnetic arrangements to spin_bs_afm/."),
    ] = False,
    down: Annotated[
        str, typer.Option("--down", help="One chosen arrangement: these atoms down, e.g. '7-12'.")
    ] = "",
    show_list: Annotated[bool, typer.Option("--list", help="Show all ion presets.")] = False,
) -> None:
    """CP2K &BS initial guess.

    spin2k POSCAR Fe3+_HS: write spin_bs.inc (&BS block + MULTIPLICITY, all spins up).
    spin2k Fe3+_HS: just print the &BS block.
    """
    if show_list:
        print_presets()
        return
    args = args or []
    try:
        if args and Path(args[0]).is_file():
            if len(args) < 2:
                raise ValueError("Give the ion after the structure, e.g. spin2k POSCAR Fe3+_HS")
            write_structure(Path(args[0]), [parse_ion(t) for t in args[1:]], down, afm)
        elif args:
            if down or afm:
                raise ValueError(f"--down/--afm need a structure file; '{args[0]}' is not a file.")
            print_blocks([parse_ion(t) for t in args])
        else:
            raise ValueError("Nothing to do. Try: spin2k Fe3+_HS   or   spin2k --list")
    except (OSError, ValueError) as exc:
        typer.echo(f"Error: {exc}", err=True)
        raise typer.Exit(code=1) from exc
    except KeyError as exc:
        typer.echo(f"Error: {exc.args[0]}", err=True)
        raise typer.Exit(code=1) from exc


def run() -> None:
    """Console-script entrypoint."""
    app()


if __name__ == "__main__":
    run()
