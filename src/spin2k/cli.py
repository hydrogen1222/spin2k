"""spin2k command line: CP2K &BS initial-guess blocks."""

from __future__ import annotations

import re
import warnings
from pathlib import Path
from typing import Annotated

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

app = typer.Typer(
    name="spin2k",
    help="Generate CP2K &BS initial-guess blocks for spin-polarized (UKS) calculations.",
    no_args_is_help=True,
    add_completion=False,
)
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
            raise ValueError(f"Bad atom index '{tok}'; use e.g. '1,3,5-8'.")
        start, end = int(match.group(1)), int(match.group(2) or match.group(1))
        if start < 1 or end < start:
            raise ValueError(f"Bad atom index range '{tok}' (1-based, start <= end).")
        out.extend(range(start, end + 1))
    if len(out) != len(set(out)):
        raise ValueError(f"Duplicate atom index in '{spec}'.")
    return out


def parse_ion(entry: str) -> IonPreset:
    """'Fe=Fe3+_HS' (built-in preset) or 'Fe=3d=5/0,4s=0/0' (custom spin-up occupations)."""
    if "=" not in entry:
        raise ValueError(f"Bad --ion '{entry}'; use e.g. Fe=Fe3+_HS or 'Fe=3d=5/0,4s=0/0'.")
    element, value = (part.strip() for part in entry.split("=", 1))
    preset = parse_custom_bs(f"{element}:{value}") if "=" in value else get_ion_preset(value)
    if preset.element.lower() != element.lower():
        raise ValueError(f"--ion {entry}: preset '{preset.name}' is for {preset.element}.")
    return preset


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


@app.command("list-ions")
def list_ions(
    element: Annotated[
        str | None, typer.Option("--element", "-e", help="Only this element, e.g. Fe.")
    ] = None,
) -> None:
    """List built-in presets: neutral reference, spin-up target and NEL."""
    table = Table("Preset", "Unpaired", "Neutral", "Spin-up target (α/β)", "NEL α", "NEL β")
    for preset in ION_PRESETS.values():
        if element and preset.element.lower() != element.lower():
            continue
        shells = bs_shells(preset, 1)
        targets = sorted(preset.target_up_shells.items())
        target = " ".join(f"{format_subshell(sh)}={a}/{b}" for sh, (a, b) in targets)
        table.add_row(
            preset.name,
            str(preset.true_unpaired),
            format_neutral_config(preset.neutral_shells),
            target,
            format_nel(s.nel_alpha for s in shells),
            format_nel(s.nel_beta for s in shells),
        )
    console.print(table)


@app.command("bs")
def bs_cmd(
    ion: Annotated[
        str, typer.Argument(help="Preset, e.g. Fe3+_HS, or custom 'Fe:3d=5/0,4s=0/0'.")
    ],
) -> None:
    """Print the &BS block for a spin-up and a spin-down atom (no structure needed)."""
    try:
        preset = parse_custom_bs(ion) if ":" in ion else get_ion_preset(ion)
    except (KeyError, ValueError) as exc:
        typer.echo(f"Error: {exc}", err=True)
        raise typer.Exit(code=1) from exc

    neutral = format_neutral_config(preset.neutral_shells)
    typer.echo(f"! {preset.name}: neutral {neutral}, {preset.true_unpaired} unpaired")
    spins = [(1, "spin up"), (-1, "spin down")] if preset.true_unpaired else [(1, "closed shell")]
    for spin, title in spins:
        typer.echo(f"! {title}")
        typer.echo("\n".join(render_bs(preset, spin)))


@app.command("generate")
def generate(
    structure_file: Annotated[Path, typer.Argument(help="CIF, POSCAR/CONTCAR, ...")],
    ion: Annotated[
        list[str] | None,
        typer.Option("--ion", help="Element=preset, e.g. Fe=Fe3+_HS (repeat for more elements)."),
    ] = None,
    up: Annotated[str, typer.Option("--up", help="Spin-up atom numbers, e.g. '1-6'.")] = "",
    down: Annotated[str, typer.Option("--down", help="Spin-down atom numbers.")] = "",
    out: Annotated[Path, typer.Option("--out", "-o", help="Output file.")] = Path("spin_bs.inc"),
) -> None:
    """Write &COORD and &KIND/&BS blocks. Atom numbers are 1-based, in file order.

    Without --up/--down all magnetic atoms are spin up (ferromagnetic).
    """
    from pymatgen.core import Structure

    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")  # pymatgen CIF rounding notices
            structure = Structure.from_file(structure_file)
        presets: dict[str, IonPreset] = {}
        for entry in ion or []:
            preset = parse_ion(entry)
            if preset.element in presets:
                raise ValueError(f"--ion given twice for {preset.element}.")
            presets[preset.element] = preset
        magnetic = {el for el, p in presets.items() if p.true_unpaired > 0}
        if not magnetic:
            raise ValueError("Give at least one magnetic ion, e.g. --ion Fe=Fe3+_HS.")

        elements = [site.specie.symbol for site in structure]
        absent = magnetic - set(elements)
        if absent:
            raise ValueError(f"{', '.join(sorted(absent))} not found in {structure_file}.")
        mag_idx = [i for i, el in enumerate(elements, start=1) if el in magnetic]

        up_idx, down_idx = parse_indices(up), parse_indices(down)
        if not up_idx and not down_idx:
            up_idx = mag_idx
        both = sorted(set(up_idx) & set(down_idx))
        if both:
            raise ValueError(f"Atoms {both} are in both --up and --down.")
        for i in up_idx + down_idx:
            if not 1 <= i <= len(structure):
                raise ValueError(f"Atom {i} is out of range (1-{len(structure)}).")
            if elements[i - 1] not in magnetic:
                raise ValueError(f"Atom {i} is {elements[i - 1]}, not a magnetic ion.")
        missing = sorted(set(mag_idx) - set(up_idx) - set(down_idx))
        if missing:
            raise ValueError(f"Magnetic atoms {missing} are in neither --up nor --down.")

        spins = {i: 1 for i in up_idx} | {i: -1 for i in down_idx}
        text, mult = build_bs_input(structure, presets, spins, structure_file.name)
        out.write_text(text, encoding="utf-8")
    except (OSError, KeyError, ValueError) as exc:
        typer.echo(f"Error: {exc}", err=True)
        raise typer.Exit(code=1) from exc

    table = Table("Atom", "Kind", "Fractional coords")
    for i in mag_idx:
        label = f"{elements[i - 1]}_{'up' if spins[i] > 0 else 'down'}"
        frac = "  ".join(f"{v:.4f}" for v in structure[i - 1].frac_coords)
        table.add_row(str(i), label, frac)
    console.print(table)
    n_up = sum(1 for s in spins.values() if s > 0)
    console.print(
        f"{n_up} up / {len(spins) - n_up} down, MULTIPLICITY {mult}. Wrote {out}",
        highlight=False,
    )


def main() -> None:
    """CLI entrypoint."""
    app()


if __name__ == "__main__":
    main()
