"""CP2K snippet / template rendering, strict validation, and summary reports."""

from __future__ import annotations

import json
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal

from spin2k.calculator import (
    BSResult,
    Direction,
    MagnetizationResult,
    calculate_bs,
    calculate_magnetization,
    calculate_multiplicity,
    requires_uks,
)
from spin2k.ions import IonPreset, format_neutral_config
from spin2k.sublattice import MagneticOrdering

GuessMode = Literal["mag", "bs"]

_PLACEHOLDER_PATTERNS = ("{{UKS}}", "{{MULTIPLICITY}}", "{{CELL}}", "{{COORD}}", "{{KINDS}}")


@dataclass(frozen=True)
class KindSpec:
    """Resolved CP2K &KIND specification for a single atomic alias."""

    alias: str
    element: str
    preset: IonPreset | None
    direction: Direction
    basis_set: str | None = None
    potential: str | None = None
    magnetization: MagnetizationResult | None = None
    bs_result: BSResult | None = None

    def __post_init__(self) -> None:
        if self.magnetization is not None and self.bs_result is not None:
            raise AssertionError(
                f"CP2K mutual exclusivity violation on &KIND {self.alias}: "
                "MAGNETIZATION and &BS cannot coexist."
            )


@dataclass(frozen=True)
class RenderedOrdering:
    """Complete rendered CP2K fragments / input file and summary metadata for an ordering."""

    ordering: MagneticOrdering
    mode: GuessMode
    multiplicity: int
    uks: bool
    kinds: tuple[KindSpec, ...]
    dft_spin_inc: str
    subsys_spin_inc: str
    template_inp: str | None
    summary_data: dict[str, Any]
    summary_markdown: str


def template_scf_guess_notices(template_text: str | None) -> tuple[str, ...]:
    """Return actionable warnings when a CP2K template bypasses atomic spin guesses."""
    if template_text is None:
        return ()

    values: list[str] = []
    for raw_line in template_text.splitlines():
        line = raw_line.split("!", 1)[0].split("#", 1)[0].strip()
        match = re.match(r"^SCF_GUESS\s+(\S+)", line, re.IGNORECASE)
        if match:
            value = match.group(1).upper()
            if value not in values:
                values.append(value)

    non_atomic = [value for value in values if value != "ATOMIC"]
    if not non_atomic:
        return ()
    if "RESTART" in non_atomic:
        return (
            "Template sets SCF_GUESS RESTART. CP2K uses a restart guess when a restart "
            "file is available; the generated MAGNETIZATION/&BS settings are used only "
            "if CP2K falls back to the atomic initial guess.",
        )
    return (
        f"Template sets SCF_GUESS {', '.join(non_atomic)}. CP2K's generated "
        "MAGNETIZATION/&BS settings apply to SCF_GUESS ATOMIC and will not affect "
        "this initial guess.",
    )


def parse_element_kv_args(entries: list[str] | None, flag_name: str) -> dict[str, str]:
    """Parse ['Fe=DZVP-...,O=DZVP-...'] or repeated ['Fe=...', 'O=...'] into a dict."""
    mapping: dict[str, str] = {}
    if not entries:
        return mapping
    for raw in entries:
        for chunk in raw.split(","):
            item = chunk.strip()
            if not item:
                continue
            if "=" not in item:
                raise ValueError(
                    f"Invalid {flag_name} entry '{item}'. Expected 'Element=Value', e.g. 'Fe=...'."
                )
            el_raw, val_raw = item.split("=", 1)
            el_clean = el_raw.strip()
            val_clean = val_raw.strip()
            if not el_clean or not val_clean:
                raise ValueError(f"Empty element or value in {flag_name} entry '{item}'.")
            element = el_clean[0].upper() + el_clean[1:].lower()
            if element in mapping:
                raise ValueError(
                    f"{flag_name} given twice for element '{element}' "
                    f"('{mapping[element]}' and '{val_clean}'); one value per element."
                )
            mapping[element] = val_clean
    return mapping


def _build_kind_specs(
    ordering: MagneticOrdering,
    ion_map: dict[str, IonPreset],
    ligand_map: dict[str, IonPreset],
    *,
    mode: GuessMode,
    basis_map: dict[str, str],
    potential_map: dict[str, str],
) -> list[KindSpec]:
    """Build ordered unique KIND entries for the selected CP2K guess mode."""
    if mode not in ("mag", "bs"):
        raise ValueError(f"Unsupported mode '{mode}'; expected 'mag' or 'bs'.")

    seen_aliases: dict[str, tuple[str, Direction]] = {}
    ordered_aliases: list[str] = []
    for site in ordering.sites:
        if site.alias not in seen_aliases:
            seen_aliases[site.alias] = (site.element, site.direction)
            ordered_aliases.append(site.alias)

    kinds: list[KindSpec] = []
    for alias in ordered_aliases:
        element, direction = seen_aliases[alias]
        basis_set = basis_map.get(element)
        potential = potential_map.get(element)

        if element in ion_map and ion_map[element].true_unpaired > 0 and direction != 0:
            preset = ion_map[element]
            if mode == "mag":
                kinds.append(
                    KindSpec(
                        alias=alias,
                        element=element,
                        preset=preset,
                        direction=direction,
                        basis_set=basis_set,
                        potential=potential,
                        magnetization=calculate_magnetization(preset, direction=direction),
                        bs_result=None,
                    )
                )
            else:
                kinds.append(
                    KindSpec(
                        alias=alias,
                        element=element,
                        preset=preset,
                        direction=direction,
                        basis_set=basis_set,
                        potential=potential,
                        magnetization=None,
                        bs_result=calculate_bs(preset, direction=1 if direction > 0 else -1),
                    )
                )
        elif mode == "bs" and element in ligand_map:
            lig_preset = ligand_map[element]
            kinds.append(
                KindSpec(
                    alias=alias,
                    element=element,
                    preset=lig_preset,
                    direction=0,
                    basis_set=basis_set,
                    potential=potential,
                    magnetization=None,
                    bs_result=calculate_bs(lig_preset, direction=1),
                )
            )
        else:
            kinds.append(
                KindSpec(
                    alias=alias,
                    element=element,
                    preset=ion_map.get(element) or ligand_map.get(element),
                    direction=direction,
                    basis_set=basis_set,
                    potential=potential,
                    magnetization=None,
                    bs_result=None,
                )
            )

    return kinds


def _render_cell_block(ordering: MagneticOrdering, indent: str = "") -> list[str]:
    mat = ordering.structure.lattice.matrix
    pad = indent + "  "
    return [
        f"{indent}&CELL",
        f"{pad}A  {mat[0, 0]:14.8f} {mat[0, 1]:14.8f} {mat[0, 2]:14.8f}",
        f"{pad}B  {mat[1, 0]:14.8f} {mat[1, 1]:14.8f} {mat[1, 2]:14.8f}",
        f"{pad}C  {mat[2, 0]:14.8f} {mat[2, 1]:14.8f} {mat[2, 2]:14.8f}",
        f"{pad}PERIODIC XYZ",
        f"{indent}&END CELL",
    ]


def _render_coord_block(ordering: MagneticOrdering, indent: str = "") -> list[str]:
    pad = indent + "  "
    lines = [f"{indent}&COORD"]
    for site in ordering.sites:
        x, y, z = site.cart_coords
        lines.append(f"{pad}{site.alias:<8s} {x:15.8f} {y:15.8f} {z:15.8f}")
    lines.append(f"{indent}&END COORD")
    return lines


def _render_kind_block(kind: KindSpec, indent: str = "") -> list[str]:
    if kind.magnetization is not None and kind.bs_result is not None:
        raise AssertionError(
            f"CP2K mutual exclusivity violation on &KIND {kind.alias}: "
            "both MAGNETIZATION and &BS are set."
        )

    pad = indent + "  "
    basis_val = kind.basis_set or f"<BASIS_SET_{kind.element}>"
    pot_val = kind.potential or f"<POTENTIAL_{kind.element}>"

    lines = [
        f"{indent}&KIND {kind.alias}",
        f"{pad}ELEMENT {kind.element}",
        f"{pad}BASIS_SET {basis_val}",
        f"{pad}POTENTIAL {pot_val}",
    ]
    if kind.magnetization is not None and kind.magnetization.value != 0:
        lines.append(f"{pad}MAGNETIZATION {kind.magnetization.value:+d}")
    elif kind.bs_result is not None:
        lines.extend(kind.bs_result.render_bs_lines(indent=pad))

    lines.append(f"{indent}&END KIND")
    return lines


def _render_all_kinds(kinds: list[KindSpec], indent: str = "") -> list[str]:
    lines: list[str] = []
    for idx, kind in enumerate(kinds):
        if idx > 0:
            lines.append("")
        lines.extend(_render_kind_block(kind, indent=indent))
    return lines


def validate_cp2k_text(
    subsys_or_full_text: str,
    dft_text: str | None = None,
    *,
    expect_uks: bool = True,
) -> None:
    """Parse rendered CP2K text and assert all hard syntax & physical consistency constraints."""
    combined = f"{dft_text or ''}\n{subsys_or_full_text}"

    def _strip_comment(line: str) -> str:
        for marker in ("!", "#"):
            if marker in line:
                line = line.split(marker, 1)[0]
        return line.strip()

    lines = [_strip_comment(ln) for ln in combined.splitlines()]
    clean_lines = [ln for ln in lines if ln]

    # Every &SECTION must be closed by a matching &END [SECTION]; CP2K aborts otherwise.
    open_sections: list[str] = []
    for ln in clean_lines:
        if not ln.startswith("&"):
            continue
        tokens = ln.upper().split()
        if tokens[0] == "&END":
            if not open_sections:
                raise AssertionError(f"Unmatched '{ln}' without an open section.")
            current = open_sections.pop()
            if len(tokens) > 1 and tokens[-1] != current:
                raise AssertionError(f"'{ln}' closes section &{current}; CP2K will abort.")
        else:
            open_sections.append(tokens[0][1:])
    if open_sections:
        raise AssertionError(f"Unclosed CP2K section(s): {', '.join(open_sections)}.")

    if expect_uks and not any(re.match(r"^UKS\s+\.TRUE\.$", ln, re.I) for ln in clean_lines):
        raise AssertionError(
            "Rendered CP2K DFT section is missing 'UKS .TRUE.' for magnetic system."
        )

    # Extract &COORD species
    coord_aliases: set[str] = set()
    in_coord = False
    for ln in clean_lines:
        upper = ln.upper()
        if upper.startswith("&COORD"):
            in_coord = True
            continue
        if upper.startswith("&END COORD"):
            in_coord = False
            continue
        if in_coord:
            if upper.startswith(("SCALED", "UNIT")):
                continue
            token = ln.split()[0]
            coord_aliases.add(token)

    # Extract &KIND blocks and inspect contents
    kind_names: set[str] = set()
    in_kind = False
    current_kind: str | None = None
    has_element = False
    has_mag = False
    has_bs = False

    for ln in clean_lines:
        upper = ln.upper()
        if upper.startswith("&KIND "):
            if in_kind:
                raise AssertionError(
                    f"Nested &KIND block encountered before &END KIND for {current_kind}."
                )
            in_kind = True
            current_kind = ln.split(None, 1)[1].strip()
            kind_names.add(current_kind)
            has_element = False
            has_mag = False
            has_bs = False
            continue
        if upper.startswith("&END KIND"):
            if not has_element:
                raise AssertionError(
                    f"&KIND {current_kind} is missing explicit 'ELEMENT <El>' line."
                )
            if has_mag and has_bs:
                raise AssertionError(
                    f"&KIND {current_kind} violates mutual exclusivity: "
                    "contains both MAGNETIZATION and &BS."
                )
            in_kind = False
            current_kind = None
            continue
        if in_kind:
            if re.match(r"^ELEMENT\s+\S+", ln, re.I):
                has_element = True
            elif re.match(r"^MAGNETIZATION\s+\S+", ln, re.I):
                has_mag = True
            elif re.match(r"^&BS(?:\s|$)", ln, re.I):
                has_bs = True

    missing_kinds = coord_aliases - kind_names
    if missing_kinds:
        raise AssertionError(
            f"&COORD references atom aliases {sorted(missing_kinds)} without matching &KIND blocks."
        )


def _substitute_template(
    template_text: str,
    *,
    uks_str: str,
    multiplicity: int,
    ordering: MagneticOrdering,
    kinds: list[KindSpec],
) -> str:
    """Substitute {{UKS}}, {{MULTIPLICITY}}, {{CELL}}, {{COORD}}, {{KINDS}} preserving indent."""
    output_lines: list[str] = []
    for raw_line in template_text.splitlines():
        stripped = raw_line.strip()
        indent = raw_line[: len(raw_line) - len(raw_line.lstrip(" \t"))]

        if stripped == "{{UKS}}":
            output_lines.append(f"{indent}UKS {uks_str}")
        elif "{{UKS}}" in raw_line:
            output_lines.append(raw_line.replace("{{UKS}}", uks_str))
        elif stripped == "{{MULTIPLICITY}}":
            output_lines.append(f"{indent}MULTIPLICITY {multiplicity}")
        elif "{{MULTIPLICITY}}" in raw_line:
            output_lines.append(raw_line.replace("{{MULTIPLICITY}}", str(multiplicity)))
        elif stripped == "{{CELL}}":
            output_lines.extend(_render_cell_block(ordering, indent=indent))
        elif stripped == "{{COORD}}":
            output_lines.extend(_render_coord_block(ordering, indent=indent))
        elif stripped == "{{KINDS}}":
            output_lines.extend(_render_all_kinds(kinds, indent=indent))
        else:
            rendered = raw_line
            for placeholder in _PLACEHOLDER_PATTERNS:
                if placeholder in rendered:
                    raise ValueError(
                        f"Placeholder {placeholder} must appear on its own line when used as a "
                        f"block (got: {raw_line!r})."
                    )
            output_lines.append(rendered)

    return "\n".join(output_lines) + "\n"


def _build_summary(
    ordering: MagneticOrdering,
    mode: GuessMode,
    multiplicity: int,
    uks: bool,
    kinds: list[KindSpec],
) -> tuple[dict[str, Any], str]:
    kind_records: list[dict[str, Any]] = []
    for kind in kinds:
        rec: dict[str, Any] = {
            "alias": kind.alias,
            "element": kind.element,
            "direction": kind.direction,
            "preset": kind.preset.name if kind.preset else None,
            "true_unpaired": kind.preset.true_unpaired if kind.preset else 0,
        }
        if kind.magnetization is not None:
            rec["magnetization"] = {"value": kind.magnetization.value}
        if kind.bs_result is not None:
            rec["bs"] = {
                "alpha": {
                    "NEL": list(kind.bs_result.alpha_nel),
                    "L": list(kind.bs_result.alpha_l),
                    "N": list(kind.bs_result.alpha_n),
                },
                "beta": {
                    "NEL": list(kind.bs_result.beta_nel),
                    "L": list(kind.bs_result.beta_l),
                    "N": list(kind.bs_result.beta_n),
                },
                "verification": [
                    {
                        "shell": sh.shell_label,
                        "neutral": sh.neutral_electrons,
                        "nel_alpha": sh.nel_alpha,
                        "nel_beta": sh.nel_beta,
                        "check_alpha": (
                            f"({sh.neutral_electrons} + {sh.nel_alpha:+d}) / 2 = "
                            f"{sh.verified_alpha:g} == {sh.target_alpha}"
                        ),
                        "check_beta": (
                            f"({sh.neutral_electrons} + {sh.nel_beta:+d}) / 2 = "
                            f"{sh.verified_beta:g} == {sh.target_beta}"
                        ),
                    }
                    for sh in kind.bs_result.shells
                ],
            }
        kind_records.append(rec)

    site_records = [
        {
            "index_1based": s.index_1based,
            "index_0based": s.index_0based,
            "element": s.element,
            "alias": s.alias,
            "direction": s.direction,
            "frac_coords": [round(v, 6) for v in s.frac_coords],
            "cart_coords": [round(v, 6) for v in s.cart_coords],
            **({"layer_index": s.layer_index} if s.layer_index is not None else {}),
        }
        for s in ordering.sites
    ]

    summary_data: dict[str, Any] = {
        "ordering": ordering.name,
        "strategy": ordering.strategy,
        "mode": mode,
        "uks": uks,
        "multiplicity": multiplicity,
        "metadata": ordering.metadata,
        "kinds": kind_records,
        "sites": site_records,
    }

    md_lines = [
        f"# spin2k Summary: `{ordering.name}`",
        "",
        f"- **Strategy**: `{ordering.strategy}`",
        f"- **Mode**: `{mode}`",
        f"- **UKS**: `{'.TRUE.' if uks else '.FALSE.'}`",
        f"- **Global MULTIPLICITY**: `{multiplicity}` (computed from true ion unpaired spins)",
        "",
    ]
    md_lines.append("## `&KIND` Summary")
    md_lines.append("")
    md_lines.append("| Alias | Element | Preset | Direction | True Unpaired | Configuration |")
    md_lines.append("| :--- | :--- | :--- | :---: | :---: | :--- |")
    for kind in kinds:
        dir_str = (
            "+1 (up)" if kind.direction == 1 else ("-1 (down)" if kind.direction == -1 else "0")
        )
        preset_str = kind.preset.name if kind.preset else "-"
        true_u = str(kind.preset.true_unpaired) if kind.preset else "0"
        if kind.magnetization is not None:
            cfg = f"`MAGNETIZATION {kind.magnetization.value:+d}`"
        elif kind.bs_result is not None:
            a_str = BSResult.format_nel_list(kind.bs_result.alpha_nel)
            b_str = BSResult.format_nel_list(kind.bs_result.beta_nel)
            cfg = f"`&BS`: A=[{a_str}], B=[{b_str}]"
        else:
            cfg = "Closed-shell (default)"
        md_lines.append(
            f"| `{kind.alias}` | {kind.element} | {preset_str} | {dir_str} | {true_u} | {cfg} |"
        )
    md_lines.append("")

    bs_kinds = [k for k in kinds if k.bs_result is not None]
    if bs_kinds:
        md_lines.append("## `&BS` Mathematical Verification")
        md_lines.append("")
        for k in bs_kinds:
            assert k.bs_result is not None
            assert k.preset is not None
            neutral_cfg = format_neutral_config(k.preset.neutral_shells)
            md_lines.append(f"### `{k.alias}` (`{k.preset.name}`, neutral: `{neutral_cfg}`)")
            md_lines.append("")
            md_lines.append("| Shell | Neutral | Target (α/β) | NEL (α/β) | Check α | Check β |")
            md_lines.append("| :---: | :---: | :---: | :---: | :--- | :--- |")
            for sh in k.bs_result.shells:
                md_lines.append(
                    f"| `{sh.shell_label}` | {sh.neutral_electrons} | "
                    f"{sh.target_alpha}/{sh.target_beta} | {sh.nel_alpha:+d}/{sh.nel_beta:+d} | "
                    f"`({sh.neutral_electrons}{sh.nel_alpha:+d})/2 = {sh.verified_alpha:g}` | "
                    f"`({sh.neutral_electrons}{sh.nel_beta:+d})/2 = {sh.verified_beta:g}` |"
                )
            md_lines.append("")

    md_lines.append("## Atom Site Mapping")
    md_lines.append("")
    md_lines.append("| 1-based | 0-based | Element | Alias | Spin | Frac Coords |")
    md_lines.append("| :---: | :---: | :---: | :--- | :---: | :--- |")
    for s in ordering.sites:
        frac_s = f"({s.frac_coords[0]:.4f}, {s.frac_coords[1]:.4f}, {s.frac_coords[2]:.4f})"
        md_lines.append(
            f"| {s.index_1based} | {s.index_0based} | {s.element} | `{s.alias}` | "
            f"{s.direction:+d} | {frac_s} |"
        )
    md_lines.append("")

    return summary_data, "\n".join(md_lines)


def render_ordering(
    ordering: MagneticOrdering,
    ion_map: dict[str, IonPreset],
    ligand_map: dict[str, IonPreset] | None = None,
    *,
    mode: GuessMode = "mag",
    basis_map: dict[str, str] | None = None,
    potential_map: dict[str, str] | None = None,
    template_text: str | None = None,
) -> RenderedOrdering:
    """Render CP2K files and validate all hard constraints for a single MagneticOrdering."""
    lig_map = ligand_map or {}
    b_map = basis_map or {}
    p_map = potential_map or {}

    # Compute global MULTIPLICITY and UKS strictly from true ion unpaired electrons
    site_presets_and_dirs: list[tuple[IonPreset, Direction]] = []
    for site in ordering.sites:
        if site.element in ion_map and site.direction != 0:
            site_presets_and_dirs.append((ion_map[site.element], site.direction))
    multiplicity = calculate_multiplicity(site_presets_and_dirs)
    uks = requires_uks(site_presets_and_dirs)
    uks_str = ".TRUE." if uks else ".FALSE."

    kinds = _build_kind_specs(
        ordering,
        ion_map,
        lig_map,
        mode=mode,
        basis_map=b_map,
        potential_map=p_map,
    )

    header_comment = (
        f"! Generated by spin2k | Ordering: {ordering.name} "
        f"| Strategy: {ordering.strategy} | Mode: {mode}"
    )
    dft_lines = [
        header_comment,
        f"UKS {uks_str}",
        f"MULTIPLICITY {multiplicity}",
    ]
    dft_spin_inc = "\n".join(dft_lines) + "\n"

    subsys_lines = [
        header_comment,
        "",
        *_render_cell_block(ordering),
        "",
        *_render_coord_block(ordering),
        "",
        *_render_all_kinds(kinds),
    ]
    subsys_spin_inc = "\n".join(subsys_lines) + "\n"

    validate_cp2k_text(subsys_spin_inc, dft_spin_inc, expect_uks=uks)

    template_inp: str | None = None
    if template_text is not None:
        template_inp = _substitute_template(
            template_text,
            uks_str=uks_str,
            multiplicity=multiplicity,
            ordering=ordering,
            kinds=kinds,
        )
        validate_cp2k_text(template_inp, expect_uks=uks)

    summary_data, summary_markdown = _build_summary(
        ordering, mode, multiplicity, uks, kinds
    )

    return RenderedOrdering(
        ordering=ordering,
        mode=mode,
        multiplicity=multiplicity,
        uks=uks,
        kinds=tuple(kinds),
        dft_spin_inc=dft_spin_inc,
        subsys_spin_inc=subsys_spin_inc,
        template_inp=template_inp,
        summary_data=summary_data,
        summary_markdown=summary_markdown,
    )


def write_rendered_orderings(
    rendered_list: list[RenderedOrdering],
    out_dir: str | Path,
) -> list[Path]:
    """Write rendered CP2K snippets / template input and summaries to <out_dir>/<ordering>/."""
    base = Path(out_dir)
    base.mkdir(parents=True, exist_ok=True)
    written_dirs: list[Path] = []

    for rendered in rendered_list:
        target_dir = base / rendered.ordering.name
        target_dir.mkdir(parents=True, exist_ok=True)

        if rendered.template_inp is not None:
            (target_dir / "input.inp").write_text(rendered.template_inp, encoding="utf-8")
        else:
            (target_dir / "dft_spin.inc").write_text(rendered.dft_spin_inc, encoding="utf-8")
            (target_dir / "subsys_spin.inc").write_text(rendered.subsys_spin_inc, encoding="utf-8")

        (target_dir / "summary.json").write_text(
            json.dumps(rendered.summary_data, indent=2, ensure_ascii=False) + "\n",
            encoding="utf-8",
        )
        (target_dir / "summary.md").write_text(rendered.summary_markdown, encoding="utf-8")
        written_dirs.append(target_dir)

    return written_dirs
