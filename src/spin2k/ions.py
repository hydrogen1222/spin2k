"""Neutral atomic electron configurations and built-in ion/ligand presets.

This module intentionally has zero dependency on pymatgen so that &BS and
MAGNETIZATION calculations work in pure-Python environments.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

Subshell = tuple[int, int]  # (n, l) where l in {0: s, 1: p, 2: d, 3: f}
SpinOccupations = tuple[int, int]  # (alpha, beta)

ORBITAL_L_MAP: dict[str, int] = {"s": 0, "p": 1, "d": 2, "f": 3}
L_ORBITAL_MAP: dict[int, str] = {0: "s", 1: "p", 2: "d", 3: "f"}

# Ground-state valence subshell occupations of neutral atoms (following experimental / NIST
# ground states, including anomalous configurations such as Cr 3d5 4s1, Cu 3d10 4s1, Mo 4d5 5s1).
NEUTRAL_VALENCE_CONFIGS: dict[str, dict[Subshell, int]] = {
    # Main-group elements & common ligands
    "H": {(1, 0): 1},
    "B": {(2, 0): 2, (2, 1): 1},
    "C": {(2, 0): 2, (2, 1): 2},
    "N": {(2, 0): 2, (2, 1): 3},
    "O": {(2, 0): 2, (2, 1): 4},
    "F": {(2, 0): 2, (2, 1): 5},
    "Si": {(3, 0): 2, (3, 1): 2},
    "P": {(3, 0): 2, (3, 1): 3},
    "S": {(3, 0): 2, (3, 1): 4},
    "Cl": {(3, 0): 2, (3, 1): 5},
    "Se": {(4, 0): 2, (4, 1): 4},
    "Br": {(4, 0): 2, (4, 1): 5},
    "Te": {(5, 0): 2, (5, 1): 4},
    "I": {(5, 0): 2, (5, 1): 5},
    # 3d transition metals
    "Sc": {(3, 2): 1, (4, 0): 2},
    "Ti": {(3, 2): 2, (4, 0): 2},
    "V": {(3, 2): 3, (4, 0): 2},
    "Cr": {(3, 2): 5, (4, 0): 1},
    "Mn": {(3, 2): 5, (4, 0): 2},
    "Fe": {(3, 2): 6, (4, 0): 2},
    "Co": {(3, 2): 7, (4, 0): 2},
    "Ni": {(3, 2): 8, (4, 0): 2},
    "Cu": {(3, 2): 10, (4, 0): 1},
    "Zn": {(3, 2): 10, (4, 0): 2},
    # 4d transition metals
    "Y": {(4, 2): 1, (5, 0): 2},
    "Zr": {(4, 2): 2, (5, 0): 2},
    "Nb": {(4, 2): 4, (5, 0): 1},
    "Mo": {(4, 2): 5, (5, 0): 1},
    "Tc": {(4, 2): 5, (5, 0): 2},
    "Ru": {(4, 2): 7, (5, 0): 1},
    "Rh": {(4, 2): 8, (5, 0): 1},
    "Pd": {(4, 2): 10, (5, 0): 0},
    "Ag": {(4, 2): 10, (5, 0): 1},
    "Cd": {(4, 2): 10, (5, 0): 2},
    # 5d transition metals & selected lanthanides
    "La": {(5, 2): 1, (6, 0): 2},
    "Ce": {(4, 3): 1, (5, 2): 1, (6, 0): 2},
    "Eu": {(4, 3): 7, (6, 0): 2},
    "Gd": {(4, 3): 7, (5, 2): 1, (6, 0): 2},
    "Hf": {(5, 2): 2, (6, 0): 2},
    "Ta": {(5, 2): 3, (6, 0): 2},
    "W": {(5, 2): 4, (6, 0): 2},
    "Re": {(5, 2): 5, (6, 0): 2},
    "Os": {(5, 2): 6, (6, 0): 2},
    "Ir": {(5, 2): 7, (6, 0): 2},
    "Pt": {(5, 2): 9, (6, 0): 1},
    "Au": {(5, 2): 10, (6, 0): 1},
}


def _hund_unpaired(shells: dict[Subshell, int]) -> int:
    total = 0
    for (_, l_num), electrons in shells.items():
        max_orb = 2 * l_num + 1
        total += min(electrons, 2 * max_orb - electrons)
    return total


# Max unpaired electrons achievable on the neutral atom ground state (caps MAGNETIZATION).
NEUTRAL_MAX_UNPAIRED: dict[str, int] = {
    el: _hund_unpaired(shells) for el, shells in NEUTRAL_VALENCE_CONFIGS.items()
}


def format_subshell(subshell: Subshell) -> str:
    """Format (n, l) as e.g. '3d' or '4s'."""
    n_num, l_num = subshell
    if l_num not in L_ORBITAL_MAP:
        raise ValueError(f"Unsupported angular quantum number L={l_num}; expected 0..3.")
    return f"{n_num}{L_ORBITAL_MAP[l_num]}"


def format_neutral_config(shells: dict[Subshell, int]) -> str:
    """Format a neutral valence shell dict as e.g. '3d6 4s2'."""
    return " ".join(
        f"{format_subshell(sh)}{occ}"
        for sh, occ in sorted(shells.items(), key=lambda kv: kv[0])
    )


@dataclass(frozen=True)
class IonPreset:
    """Electronic configuration preset for an oxidation/spin state of an element."""

    name: str
    element: str
    formal_charge: int
    true_unpaired: int
    neutral_shells: dict[Subshell, int]
    target_up_shells: dict[Subshell, SpinOccupations]
    spin_state: str = ""
    is_ligand: bool = False
    notes: str = ""

    def __post_init__(self) -> None:
        if self.element not in NEUTRAL_VALENCE_CONFIGS:
            raise ValueError(f"Unknown element '{self.element}' in IonPreset '{self.name}'.")
        if self.true_unpaired < 0:
            raise ValueError(f"true_unpaired must be non-negative for '{self.name}'.")
        for subshell, (alpha, beta) in self.target_up_shells.items():
            n_num, l_num = subshell
            if l_num not in L_ORBITAL_MAP or l_num >= n_num:
                raise ValueError(f"Invalid subshell {subshell} in IonPreset '{self.name}'.")
            max_per_spin = 2 * l_num + 1
            if not (0 <= alpha <= max_per_spin and 0 <= beta <= max_per_spin):
                raise ValueError(
                    f"Invalid spin occupation ({alpha}, {beta}) for subshell "
                    f"{format_subshell(subshell)} (max {max_per_spin} per channel)."
                )
            if subshell not in self.neutral_shells:
                raise ValueError(
                    f"Subshell {format_subshell(subshell)} missing from neutral_shells "
                    f"for '{self.name}'."
                )

        expected_charge = sum(self.neutral_shells[s] for s in self.target_up_shells) - sum(
            a + b for a, b in self.target_up_shells.values()
        )
        if expected_charge != self.formal_charge:
            raise ValueError(
                f"Preset '{self.name}' formal_charge={self.formal_charge} does not match "
                f"shell electron difference {expected_charge}."
            )
        expected_unpaired = abs(sum(a - b for a, b in self.target_up_shells.values()))
        if expected_unpaired != self.true_unpaired:
            raise ValueError(
                f"Preset '{self.name}' true_unpaired={self.true_unpaired} does not match "
                f"alpha-beta difference {expected_unpaired}."
            )


def _tm_3d_preset(
    name: str,
    element: str,
    charge: int,
    d_alpha: int,
    d_beta: int,
    spin_state: str = "",
    notes: str = "",
) -> IonPreset:
    neutral = NEUTRAL_VALENCE_CONFIGS[element]
    target: dict[Subshell, SpinOccupations] = {
        (3, 2): (d_alpha, d_beta),
        (4, 0): (0, 0),
    }
    return IonPreset(
        name=name,
        element=element,
        formal_charge=charge,
        true_unpaired=abs(d_alpha - d_beta),
        neutral_shells=dict(neutral),
        target_up_shells=target,
        spin_state=spin_state,
        is_ligand=False,
        notes=notes,
    )


def _tm_4d_preset(
    name: str,
    element: str,
    charge: int,
    d_alpha: int,
    d_beta: int,
    spin_state: str = "",
    notes: str = "",
) -> IonPreset:
    neutral = NEUTRAL_VALENCE_CONFIGS[element]
    target: dict[Subshell, SpinOccupations] = {
        (4, 2): (d_alpha, d_beta),
        (5, 0): (0, 0),
    }
    return IonPreset(
        name=name,
        element=element,
        formal_charge=charge,
        true_unpaired=abs(d_alpha - d_beta),
        neutral_shells=dict(neutral),
        target_up_shells=target,
        spin_state=spin_state,
        is_ligand=False,
        notes=notes,
    )


def _ligand_p_preset(
    name: str,
    element: str,
    charge: int,
    n_shell: int,
    notes: str = "",
) -> IonPreset:
    p_subshell = (n_shell, 1)
    neutral_p = NEUTRAL_VALENCE_CONFIGS[element][p_subshell]
    return IonPreset(
        name=name,
        element=element,
        formal_charge=charge,
        true_unpaired=0,
        neutral_shells={p_subshell: neutral_p},
        target_up_shells={p_subshell: (3, 3)},
        spin_state="Closed-shell",
        is_ligand=True,
        notes=notes,
    )


_PRESET_LIST: list[IonPreset] = [
    # 3d transition metals
    _tm_3d_preset("Ti3+", "Ti", +3, 1, 0, "d1", "3d1 (S=1/2)"),
    _tm_3d_preset("V3+", "V", +3, 2, 0, "d2", "3d2 (S=1)"),
    _tm_3d_preset("V4+", "V", +4, 1, 0, "d1", "3d1 (S=1/2)"),
    _tm_3d_preset("Cr3+", "Cr", +3, 3, 0, "d3", "3d3 (S=3/2)"),
    _tm_3d_preset("Mn2+_HS", "Mn", +2, 5, 0, "HS d5", "High-spin 3d5 (S=5/2)"),
    _tm_3d_preset("Mn2+_LS", "Mn", +2, 3, 2, "LS d5", "Low-spin 3d5 (S=1/2)"),
    _tm_3d_preset("Mn3+_HS", "Mn", +3, 4, 0, "HS d4", "High-spin 3d4 (S=2)"),
    _tm_3d_preset("Mn3+_LS", "Mn", +3, 3, 1, "LS d4", "Low-spin 3d4 (S=1)"),
    _tm_3d_preset("Mn4+", "Mn", +4, 3, 0, "d3", "3d3 (S=3/2)"),
    _tm_3d_preset("Fe2+_HS", "Fe", +2, 5, 1, "HS d6", "High-spin 3d6 (S=2)"),
    _tm_3d_preset("Fe2+_LS", "Fe", +2, 3, 3, "LS d6", "Low-spin 3d6 (S=0)"),
    _tm_3d_preset("Fe3+_HS", "Fe", +3, 5, 0, "HS d5", "High-spin 3d5 (S=5/2)"),
    _tm_3d_preset("Fe3+_LS", "Fe", +3, 3, 2, "LS d5", "Low-spin 3d5 (S=1/2)"),
    _tm_3d_preset("Co2+_HS", "Co", +2, 5, 2, "HS d7", "High-spin 3d7 (S=3/2)"),
    _tm_3d_preset("Co2+_LS", "Co", +2, 4, 3, "LS d7", "Low-spin 3d7 (S=1/2)"),
    _tm_3d_preset("Co3+_HS", "Co", +3, 5, 1, "HS d6", "High-spin 3d6 (S=2)"),
    _tm_3d_preset("Co3+_LS", "Co", +3, 3, 3, "LS d6", "Low-spin 3d6 (S=0)"),
    _tm_3d_preset("Ni2+", "Ni", +2, 5, 3, "d8", "3d8 (S=1)"),
    _tm_3d_preset("Ni3+_HS", "Ni", +3, 5, 2, "HS d7", "High-spin 3d7 (S=3/2)"),
    _tm_3d_preset("Ni3+_LS", "Ni", +3, 4, 3, "LS d7", "Low-spin 3d7 (S=1/2)"),
    _tm_3d_preset("Cu2+", "Cu", +2, 5, 4, "d9", "3d9 (S=1/2)"),
    _tm_3d_preset("Cu+", "Cu", +1, 5, 5, "d10", "Closed-shell 3d10 (S=0)"),
    # Common 4d transition metals
    _tm_4d_preset("Mo3+", "Mo", +3, 3, 0, "d3", "4d3 (S=3/2)"),
    _tm_4d_preset("Mo5+", "Mo", +5, 1, 0, "d1", "4d1 (S=1/2)"),
    _tm_4d_preset("Ru3+_LS", "Ru", +3, 3, 2, "LS d5", "Low-spin 4d5 (S=1/2)"),
    _tm_4d_preset("Ru4+_LS", "Ru", +4, 3, 1, "LS d4", "Low-spin 4d4 (S=1)"),
    # Common closed-shell ligands for &BS
    _ligand_p_preset("O2-", "O", -2, 2, "Closed-shell 2p6 oxide"),
    _ligand_p_preset("S2-", "S", -2, 3, "Closed-shell 3p6 sulfide"),
    _ligand_p_preset("Se2-", "Se", -2, 4, "Closed-shell 4p6 selenide"),
    _ligand_p_preset("F-", "F", -1, 2, "Closed-shell 2p6 fluoride"),
    _ligand_p_preset("Cl-", "Cl", -1, 3, "Closed-shell 3p6 chloride"),
    _ligand_p_preset("Br-", "Br", -1, 4, "Closed-shell 4p6 bromide"),
    _ligand_p_preset("I-", "I", -1, 5, "Closed-shell 5p6 iodide"),
    _ligand_p_preset("N3-", "N", -3, 2, "Closed-shell 2p6 nitride"),
]

ION_PRESETS: dict[str, IonPreset] = {preset.name: preset for preset in _PRESET_LIST}
_ION_PRESETS_LOWER: dict[str, IonPreset] = {
    preset.name.lower(): preset for preset in _PRESET_LIST
}

_SHELL_ENTRY_RE = re.compile(r"^(\d+)\s*([spdfSPDF])\s*=\s*(\d+)\s*/\s*(\d+)$")


def get_ion_preset(name: str) -> IonPreset:
    """Look up a built-in IonPreset by exact or case-insensitive name."""
    cleaned = name.strip()
    if cleaned in ION_PRESETS:
        return ION_PRESETS[cleaned]
    lowered = cleaned.lower()
    if lowered in _ION_PRESETS_LOWER:
        return _ION_PRESETS_LOWER[lowered]

    # Suggest matching presets for the same element prefix if available
    suggestions = [
        preset_name
        for preset_name in ION_PRESETS
        if preset_name.lower().startswith(lowered.rstrip("+-0123456789_"))
    ]
    hint = f" Did you mean one of: {', '.join(suggestions)}?" if suggestions else ""
    raise KeyError(f"Unknown ion preset '{name}'.{hint} Run 'spin2k list-ions' to inspect presets.")


def parse_custom_bs(spec: str) -> IonPreset:
    """Parse a custom &BS specification string into an IonPreset.

    Format: '<Element>:<n><l>=<alpha>/<beta>[,<n><l>=<alpha>/<beta>...]'
    Example: 'Fe:3d=5/0,4s=0/0'
    """
    if ":" not in spec:
        raise ValueError(
            f"Invalid custom &BS spec '{spec}'. Expected format like 'Fe:3d=5/0,4s=0/0'."
        )
    elem_raw, shells_raw = spec.split(":", 1)
    elem_clean = elem_raw.strip()
    if not elem_clean:
        raise ValueError(f"Missing element symbol in custom &BS spec '{spec}'.")
    element = elem_clean[0].upper() + elem_clean[1:].lower()
    if element not in NEUTRAL_VALENCE_CONFIGS:
        raise ValueError(
            f"Element '{element}' is not in the neutral valence reference table. "
            f"Supported elements: {', '.join(sorted(NEUTRAL_VALENCE_CONFIGS))}."
        )

    neutral_ref = NEUTRAL_VALENCE_CONFIGS[element]
    target_up_shells: dict[Subshell, SpinOccupations] = {}
    neutral_shells: dict[Subshell, int] = dict(neutral_ref)

    entries = [part.strip() for part in shells_raw.split(",") if part.strip()]
    if not entries:
        raise ValueError(f"No subshell specifications found in '{spec}'.")

    for entry in entries:
        match = _SHELL_ENTRY_RE.match(entry)
        if not match:
            raise ValueError(
                f"Invalid subshell entry '{entry}' in '{spec}'. "
                "Expected '<n><s|p|d|f>=<alpha>/<beta>', e.g. '3d=5/0'."
            )
        n_num = int(match.group(1))
        orb_char = match.group(2).lower()
        l_num = ORBITAL_L_MAP[orb_char]
        alpha = int(match.group(3))
        beta = int(match.group(4))

        if n_num <= 0 or l_num >= n_num:
            raise ValueError(f"Physically invalid subshell '{n_num}{orb_char}' in '{spec}'.")

        subshell = (n_num, l_num)
        if subshell in target_up_shells:
            raise ValueError(f"Duplicate subshell '{n_num}{orb_char}' in '{spec}'.")

        max_per_spin = 2 * l_num + 1
        if alpha > max_per_spin or beta > max_per_spin:
            raise ValueError(
                f"Channel occupation {alpha}/{beta} exceeds orbital capacity "
                f"{max_per_spin} for {n_num}{orb_char}."
            )

        if subshell not in neutral_shells:
            min_valence_n = min(sh[0] for sh in neutral_ref)
            if n_num < min_valence_n:
                raise ValueError(
                    f"Subshell '{n_num}{orb_char}' is a core shell of {element} "
                    f"(neutral valence shells: {format_neutral_config(neutral_ref)})."
                )
            neutral_shells[subshell] = 0

        target_up_shells[subshell] = (alpha, beta)

    formal_charge = sum(neutral_shells[s] for s in target_up_shells) - sum(
        a + b for a, b in target_up_shells.values()
    )
    true_unpaired = abs(sum(a - b for a, b in target_up_shells.values()))
    charge_suffix = (
        f"{abs(formal_charge)}+"
        if formal_charge > 0
        else (f"{abs(formal_charge)}-" if formal_charge < 0 else "0")
    )
    return IonPreset(
        name=f"{element}{charge_suffix}_custom",
        element=element,
        formal_charge=formal_charge,
        true_unpaired=true_unpaired,
        neutral_shells=neutral_shells,
        target_up_shells=target_up_shells,
        spin_state="Custom",
        is_ligand=formal_charge < 0 and true_unpaired == 0,
        notes=f"Custom &BS ({shells_raw.strip()})",
    )
