"""Typer + Rich command-line interface for spin2k."""

from __future__ import annotations

from enum import Enum
from pathlib import Path
from typing import Annotated

import typer
from pymatgen.core import Structure
from rich import box
from rich.console import Console
from rich.panel import Panel
from rich.table import Table

from spin2k import __version__
from spin2k.calculator import BSResult, calculate_bs, magnetization_shell
from spin2k.ions import (
    ION_PRESETS,
    IonPreset,
    format_neutral_config,
    format_subshell,
    get_ion_preset,
    parse_custom_bs,
)
from spin2k.sublattice import (
    MagneticOrdering,
    build_axis_layers_ordering,
    build_fm_ordering,
    build_indices_ordering,
    enumerate_orderings,
    inspect_structure,
    load_structure,
)
from spin2k.writer import (
    parse_element_kv_args,
    render_ordering,
    template_scf_guess_notices,
    write_rendered_orderings,
)

app = typer.Typer(
    name="spin2k",
    help="Automated CP2K spin-polarized (UKS) initial magnetization & &BS guess generator.",
    no_args_is_help=True,
    rich_markup_mode="rich",
)
console = Console()
err_console = Console(stderr=True)


class StrategyChoice(str, Enum):
    enumerate = "enumerate"
    fm = "fm"
    axis_layers = "axis-layers"
    indices = "indices"


class ModeChoice(str, Enum):
    mag = "mag"
    bs = "bs"


class AxisChoice(str, Enum):
    a = "a"
    b = "b"
    c = "c"


class TolUnitChoice(str, Enum):
    frac = "frac"
    ang = "ang"


def _version_callback(value: bool) -> None:
    if value:
        console.print(f"spin2k {__version__}")
        raise typer.Exit()


@app.callback()
def _main_callback(
    version: Annotated[
        bool | None,
        typer.Option(
            "--version",
            "-V",
            callback=_version_callback,
            is_eager=True,
            help="Show version and exit.",
        ),
    ] = None,
) -> None:
    """spin2k: Generate CP2K UKS MAGNETIZATION and &BS spin configurations."""


def _parse_ion_assignments(
    entries: list[str] | None,
    flag_name: str,
) -> dict[str, IonPreset]:
    kv = parse_element_kv_args(entries, flag_name)
    resolved: dict[str, IonPreset] = {}
    for element, preset_name in kv.items():
        preset = get_ion_preset(preset_name)
        if preset.element != element:
            raise ValueError(
                f"{flag_name} mismatch: element '{element}' cannot use preset "
                f"'{preset.name}' (which belongs to '{preset.element}')."
            )
        resolved[element] = preset
    return resolved


def _format_target_summary(preset: IonPreset) -> str:
    parts = [
        f"{format_subshell(sh)}:{alpha}/{beta}"
        for sh, (alpha, beta) in sorted(preset.target_up_shells.items(), key=lambda kv: kv[0])
    ]
    return ", ".join(parts)


@app.command("list-ions")
def list_ions(
    element: Annotated[
        str | None,
        typer.Option("--element", "-e", help="Filter presets by element symbol (e.g. Fe)."),
    ] = None,
    ligands_only: Annotated[
        bool,
        typer.Option("--ligands-only", help="Show only closed-shell ligand presets."),
    ] = False,
    metals_only: Annotated[
        bool,
        typer.Option("--metals-only", help="Show only transition-metal ion presets."),
    ] = False,
) -> None:
    """List built-in ion/ligand presets, reference configurations, and &BS NEL."""
    if ligands_only and metals_only:
        err_console.print("[red]Error:[/red] --ligands-only and --metals-only cannot both be set.")
        raise typer.Exit(code=1)

    el_filter = element[0].upper() + element[1:].lower() if element else None

    presets = list(ION_PRESETS.values())
    if el_filter:
        presets = [p for p in presets if p.element == el_filter]
    if ligands_only:
        presets = [p for p in presets if p.is_ligand]
    if metals_only:
        presets = [p for p in presets if not p.is_ligand]

    if not presets:
        err_console.print(f"[yellow]No presets matched element filter '{element}'.[/yellow]")
        raise typer.Exit(code=1)

    table = Table(
        title="spin2k Built-in Ion & Ligand Presets",
        box=box.ROUNDED,
        header_style="bold cyan",
        show_lines=False,
    )
    table.add_column("Preset", style="bold white", no_wrap=True, overflow="fold")
    table.add_column("State", overflow="fold")
    table.add_column("M", justify="right", no_wrap=True)
    table.add_column("Neutral", overflow="fold")
    table.add_column("Target (α/β)", overflow="fold")
    table.add_column("α NEL", justify="right", no_wrap=True)
    table.add_column("β NEL", justify="right", no_wrap=True)

    for preset in presets:
        bs_up = calculate_bs(preset, direction=1)
        table.add_row(
            preset.name,
            preset.spin_state or "-",
            str(preset.true_unpaired),
            format_neutral_config(preset.neutral_shells),
            _format_target_summary(preset),
            BSResult.format_nel_list(bs_up.alpha_nel),
            BSResult.format_nel_list(bs_up.beta_nel),
        )

    console.print(table)


def _print_bs_table_and_block(bs_res: BSResult, title_label: str) -> None:
    preset = bs_res.preset
    table = Table(
        title=f"{title_label}: {preset.name} (El: {preset.element}, M_true={preset.true_unpaired})",
        box=box.ROUNDED,
        header_style="bold cyan",
    )
    table.add_column("Shell (N, L)", justify="center", style="bold")
    table.add_column("N_neutral", justify="right")
    table.add_column("Target α / β", justify="center")
    table.add_column("NEL α / β", justify="center", style="bold green")
    table.add_column("Self-Check: (N_neutral + NEL)/2")

    for sh in bs_res.shells:
        check_txt = (
            f"α: ({sh.neutral_electrons}{sh.nel_alpha:+d})/2={sh.verified_alpha:g}  |  "
            f"β: ({sh.neutral_electrons}{sh.nel_beta:+d})/2={sh.verified_beta:g}"
        )
        table.add_row(
            f"{sh.shell_label} (N={sh.n}, L={sh.l})",
            str(sh.neutral_electrons),
            f"{sh.target_alpha} / {sh.target_beta}",
            f"{sh.nel_alpha:+d} / {sh.nel_beta:+d}",
            check_txt,
        )

    console.print(table)
    block_text = "\n".join(bs_res.render_bs_lines())
    console.print(
        Panel(block_text, title=f"CP2K &BS Snippet ({title_label})", border_style="green")
    )


@app.command("calc-bs")
def calc_bs(
    preset_name: Annotated[
        str | None,
        typer.Argument(help="Built-in ion/ligand preset name (e.g. Fe3+_HS, O2-)."),
    ] = None,
    custom: Annotated[
        str | None,
        typer.Option("--custom", "-c", help="Custom orbital occupancy, e.g. 'Mn:3d=5/0,4s=0/0'."),
    ] = None,
    both: Annotated[
        bool,
        typer.Option("--both/--up-only", help="Print both spin-up and spin-down &BS blocks."),
    ] = True,
    down_only: Annotated[
        bool,
        typer.Option("--down-only", help="Print only spin-down (&BETA majority) &BS block."),
    ] = False,
) -> None:
    """Calculate CP2K &BS NEL blocks and mathematical verification without a structure file."""
    if bool(preset_name) == bool(custom):
        err_console.print(
            "[red]Error:[/red] Provide either a preset name OR --custom 'El:3d=...,4s=...', "
            "not both/neither."
        )
        raise typer.Exit(code=1)

    try:
        preset = parse_custom_bs(custom) if custom else get_ion_preset(preset_name or "")
    except (KeyError, ValueError) as exc:
        err_console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=1) from exc

    if down_only:
        _print_bs_table_and_block(calculate_bs(preset, direction=-1), "Spin-Down")
        return

    up_res = calculate_bs(preset, direction=1)
    if preset.true_unpaired == 0:
        _print_bs_table_and_block(up_res, "Closed-Shell")
        return

    _print_bs_table_and_block(up_res, "Spin-Up (+1)")
    if both:
        down_res = calculate_bs(preset, direction=-1)
        _print_bs_table_and_block(down_res, "Spin-Down (-1)")


@app.command("inspect")
def inspect_cmd(
    structure_file: Annotated[
        Path,
        typer.Argument(help="Structure file (.cif, POSCAR/CONTCAR, .xyz)."),
    ],
    element: Annotated[
        list[str] | None,
        typer.Option("--element", "-e", help="Filter element(s), e.g. --element Fe or -e Fe,Mn."),
    ] = None,
    sort_axis: Annotated[
        AxisChoice | None,
        typer.Option("--sort-axis", "-a", help="Sort and cluster atoms into layers along a/b/c."),
    ] = None,
    layer_tol: Annotated[
        float,
        typer.Option("--layer-tol", help="Layer clustering tolerance along --sort-axis."),
    ] = 0.05,
    tol_unit: Annotated[
        TolUnitChoice,
        typer.Option("--tol-unit", help="Tolerance unit: 'frac' (default) or 'ang'."),
    ] = TolUnitChoice.frac,
    zero_based: Annotated[
        bool,
        typer.Option("--zero-based", help="Display 0-based indices instead of 1-based."),
    ] = False,
) -> None:
    """Inspect atomic indices (1-based by default), coordinates, and axis layers."""
    elements_flat: list[str] | None = None
    if element:
        elements_flat = [tok.strip() for raw in element for tok in raw.split(",") if tok.strip()]

    try:
        obj, sites = inspect_structure(
            structure_file,
            elements=elements_flat,
            sort_axis=sort_axis.value if sort_axis else None,
            layer_tol=layer_tol,
            tol_unit=tol_unit.value,
        )
    except Exception as exc:
        err_console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=1) from exc

    if isinstance(obj, Structure):
        a, b, c = obj.lattice.abc
        al, be, ga = obj.lattice.angles
        console.print(
            f"[bold cyan]Structure:[/bold cyan] {obj.composition.reduced_formula} "
            f"({len(obj)} atoms) | "
            f"a={a:.4f}, b={b:.4f}, c={c:.4f} Å | α={al:.2f}°, β={be:.2f}°, γ={ga:.2f}°"
        )
    else:
        console.print(
            f"[bold cyan]Molecule:[/bold cyan] {obj.composition.reduced_formula} "
            f"({len(obj)} atoms)"
        )

    table = Table(box=box.ROUNDED, header_style="bold cyan")
    idx_header = "0-based" if zero_based else "1-based"
    table.add_column(idx_header, justify="right", style="bold white")
    table.add_column("El", justify="center")
    if sort_axis is not None:
        table.add_column(f"Layer ({sort_axis.value})", justify="center", style="yellow")
    frac_hdr = "Frac (a, b, c)" if isinstance(obj, Structure) else "Periodic"
    table.add_column(frac_hdr, justify="right")
    table.add_column("Cart (x, y, z) [Å]", justify="right")

    for site in sites:
        idx_val = site.index_0based if zero_based else site.index_1based
        frac_str = (
            f"({site.frac_coords[0]:.5f}, {site.frac_coords[1]:.5f}, {site.frac_coords[2]:.5f})"
            if site.frac_coords is not None
            else "-"
        )
        cart_str = (
            f"({site.cart_coords[0]:.4f}, {site.cart_coords[1]:.4f}, {site.cart_coords[2]:.4f})"
        )
        row = [str(idx_val), site.element]
        if sort_axis is not None:
            row.append(str(site.layer_index or "-"))
        row.extend([frac_str, cart_str])
        table.add_row(*row)

    console.print(table)
    console.print(f"[dim]Displayed {len(sites)} of {len(obj)} total sites.[/dim]")


def _magnetization_shell_notices(ion_map: dict[str, IonPreset]) -> list[str]:
    """Warn when CP2K would place MAGNETIZATION outside the preset's spin-carrying shells."""
    notices: list[str] = []
    for preset in ion_map.values():
        if preset.true_unpaired == 0:
            continue
        spin_shells = {s for s, (a, b) in preset.target_up_shells.items() if a != b}
        target = magnetization_shell(preset)
        neutral = format_neutral_config(preset.neutral_shells)
        if target is None:
            notices.append(
                f"{preset.name}: CP2K cannot impose MAGNETIZATION {preset.true_unpaired} on a "
                f"neutral {neutral} atom and will abort. Use --mode bs."
            )
        elif target not in spin_shells:
            wanted = ", ".join(format_subshell(s) for s in sorted(spin_shells))
            notices.append(
                f"{preset.name}: with a neutral {neutral} reference, CP2K puts MAGNETIZATION "
                f"into {format_subshell(target)}, not {wanted}. Consider --mode bs."
            )
    return notices


@app.command("generate")
def generate(
    structure_file: Annotated[
        Path,
        typer.Argument(
            help="Periodic crystal structure file (.cif, POSCAR/CONTCAR, extended .xyz)."
        ),
    ],
    ion: Annotated[
        list[str] | None,
        typer.Option("--ion", help="Magnetic ion assignment, e.g. --ion Fe=Fe3+_HS."),
    ] = None,
    ligand: Annotated[
        list[str] | None,
        typer.Option(
            "--ligand", help="Optional closed-shell ligand preset for &BS mode, e.g. O=O2-."
        ),
    ] = None,
    custom_bs: Annotated[
        list[str] | None,
        typer.Option("--custom-bs", help="Custom &BS definition, e.g. 'Fe:3d=5/0,4s=0/0'."),
    ] = None,
    strategy: Annotated[
        StrategyChoice,
        typer.Option("--strategy", "-s", help="Magnetic sublattice partitioning strategy."),
    ] = StrategyChoice.enumerate,
    mode: Annotated[
        ModeChoice,
        typer.Option(
            "--mode", "-m", help="CP2K spin guess mode: 'mag' (MAGNETIZATION) or 'bs' (&BS)."
        ),
    ] = ModeChoice.mag,
    out: Annotated[
        Path,
        typer.Option("--out", "-o", help="Output directory for generated CP2K files."),
    ] = Path("spin2k_out"),
    template: Annotated[
        Path | None,
        typer.Option(
            "--template", "-t", help="Optional CP2K input template with {{...}} placeholders."
        ),
    ] = None,
    basis: Annotated[
        list[str] | None,
        typer.Option(
            "--basis", help="Basis sets, e.g. 'Fe=DZVP-MOLOPT-SR-GTH,O=DZVP-MOLOPT-SR-GTH'."
        ),
    ] = None,
    potential: Annotated[
        list[str] | None,
        typer.Option("--potential", help="GTH potentials, e.g. 'Fe=GTH-PBE-q16,O=GTH-PBE-q6'."),
    ] = None,
    max_orderings: Annotated[
        int,
        typer.Option(
            "--max-orderings", help="Maximum number of orderings to generate in enumerate mode."
        ),
    ] = 5,
    no_supercell: Annotated[
        bool,
        typer.Option("--no-supercell", help="Disallow supercell expansion during enumeration."),
    ] = False,
    axis: Annotated[
        AxisChoice,
        typer.Option("--axis", help="Crystal axis for 'axis-layers' strategy (a/b/c)."),
    ] = AxisChoice.c,
    layer_tol: Annotated[
        float,
        typer.Option("--layer-tol", help="Layer clustering tolerance for 'axis-layers'."),
    ] = 0.05,
    tol_unit: Annotated[
        TolUnitChoice,
        typer.Option("--tol-unit", help="Layer tolerance unit: 'frac' or 'ang'."),
    ] = TolUnitChoice.frac,
    pattern: Annotated[
        str,
        typer.Option(
            "--pattern",
            help="Alternating spin sign pattern for 'axis-layers', e.g. '+-' or '++--'.",
        ),
    ] = "+-",
    up: Annotated[
        str,
        typer.Option(
            "--up", help="Spin-up atom indices for 'indices' strategy, e.g. '1,3,5,28-30'."
        ),
    ] = "",
    down: Annotated[
        str,
        typer.Option("--down", help="Spin-down atom indices for 'indices' strategy, e.g. '2,4,6'."),
    ] = "",
    zero_based: Annotated[
        bool,
        typer.Option(
            "--zero-based", help="Interpret --up / --down indices as 0-based instead of 1-based."
        ),
    ] = False,
) -> None:
    """Generate CP2K UKS MAGNETIZATION or &BS configurations for a crystal structure."""
    try:
        structure = load_structure(structure_file)
        ion_map = _parse_ion_assignments(ion, "--ion")
        ligand_map = _parse_ion_assignments(ligand, "--ligand")

        if custom_bs:
            for spec in custom_bs:
                custom_preset = parse_custom_bs(spec)
                if custom_preset.is_ligand and custom_preset.element not in ion_map:
                    ligand_map[custom_preset.element] = custom_preset
                else:
                    ion_map[custom_preset.element] = custom_preset

        if not any(p.true_unpaired > 0 for p in ion_map.values()):
            raise ValueError(
                "Please provide at least one magnetic ion via --ion (e.g. --ion Fe=Fe3+_HS) "
                "or --custom-bs."
            )

        basis_map = parse_element_kv_args(basis, "--basis")
        potential_map = parse_element_kv_args(potential, "--potential")

        template_text: str | None = None
        if template is not None:
            if not template.exists():
                raise FileNotFoundError(f"Template file not found: {template}")
            template_text = template.read_text(encoding="utf-8")

        if mode == ModeChoice.mag and ligand_map:
            console.print(
                "[cyan]INFO:[/cyan] --ligand settings are ignored in 'mag' mode "
                "(closed-shell ligands need no MAGNETIZATION keyword)."
            )

        orderings: list[MagneticOrdering]
        if strategy == StrategyChoice.fm:
            orderings = [build_fm_ordering(structure, ion_map)]
        elif strategy == StrategyChoice.enumerate:
            orderings = enumerate_orderings(
                structure,
                ion_map,
                max_orderings=max_orderings,
                no_supercell=no_supercell,
            )
            if orderings and orderings[0].metadata.get("backend") == "spin2k-symmetry-fallback":
                console.print(
                    "[cyan]INFO:[/cyan] enumlib (enum.x) not found in PATH; "
                    "used built-in space-group symmetry enumerator."
                )
        elif strategy == StrategyChoice.axis_layers:
            orderings = [
                build_axis_layers_ordering(
                    structure,
                    ion_map,
                    axis=axis.value,  # type: ignore[arg-type]
                    layer_tol=layer_tol,
                    tol_unit=tol_unit.value,  # type: ignore[arg-type]
                    pattern=pattern,
                )
            ]
        elif strategy == StrategyChoice.indices:
            orderings = [
                build_indices_ordering(
                    structure,
                    ion_map,
                    up_spec=up,
                    down_spec=down,
                    one_based=not zero_based,
                )
            ]
        else:
            raise ValueError(f"Unknown strategy '{strategy}'.")

        rendered_list = [
            render_ordering(
                ord_obj,
                ion_map,
                ligand_map,
                mode=mode.value,  # type: ignore[arg-type]
                basis_map=basis_map,
                potential_map=potential_map,
                template_text=template_text,
            )
            for ord_obj in orderings
        ]
        for notice in template_scf_guess_notices(template_text):
            console.print(f"[yellow]WARNING:[/yellow] {notice}")
        if mode == ModeChoice.mag:
            for notice in _magnetization_shell_notices(ion_map):
                console.print(f"[yellow]WARNING:[/yellow] {notice}")

        written_dirs = write_rendered_orderings(rendered_list, out)

    except Exception as exc:
        err_console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=1) from exc

    # Print magnetic-ordering warnings after validation & rendering
    for rendered in rendered_list:
        unassigned = rendered.ordering.metadata.get("unassigned_magnetic_indices")
        if unassigned:
            console.print(
                f"[yellow]WARNING:[/yellow] Magnetic sites {unassigned} were not included in "
                "--up or --down and were assigned direction=0."
            )
        if rendered.ordering.metadata.get("pbc_commensurate") is False:
            n_layers = rendered.ordering.metadata.get("layer_count")
            console.print(
                f"[yellow]WARNING:[/yellow] Detected {n_layers} layers along axis '{axis.value}', "
                f"which is not divisible by pattern '{pattern}' (length {len(pattern)}); "
                "spin frustration occurs across the periodic boundary."
            )
        note = rendered.ordering.metadata.get("enumerator_note")
        if note:
            console.print(f"[cyan]INFO:[/cyan] {note}")

    summary_table = Table(
        title=f"Generated {len(rendered_list)} CP2K Spin Configuration(s)",
        box=box.ROUNDED,
        header_style="bold cyan",
    )
    summary_table.add_column("Ordering", style="bold white")
    summary_table.add_column("Up / Down", justify="center")
    summary_table.add_column("UKS", justify="center")
    summary_table.add_column("MULTIPLICITY", justify="right", style="bold green")
    summary_table.add_column("Kinds")
    summary_table.add_column("Output Directory")

    for rendered, out_dir_path in zip(rendered_list, written_dirs, strict=True):
        kinds_str = ", ".join(k.alias for k in rendered.kinds)
        summary_table.add_row(
            rendered.ordering.name,
            f"{rendered.ordering.up_count} / {rendered.ordering.down_count}",
            ".TRUE." if rendered.uks else ".FALSE.",
            str(rendered.multiplicity),
            kinds_str,
            str(out_dir_path),
        )

    console.print(summary_table)


def main() -> None:
    """CLI entrypoint."""
    app()


if __name__ == "__main__":
    main()
