"""CP2K &BS (broken-symmetry) initial-guess blocks.

For each subshell CP2K builds the spin-alpha (and spin-beta) atomic guess from
(N_neutral + NEL) / 2 electrons, where N_neutral is the neutral-atom occupation.
So to place N_target electrons in one spin channel: NEL = 2 * N_target - N_neutral.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass

from spin2k.ions import IonPreset, format_subshell


@dataclass(frozen=True)
class BSShell:
    """One subshell of a &BS block: neutral occupation and target alpha/beta electrons."""

    n: int
    l: int  # noqa: E741
    neutral: int
    alpha: int
    beta: int

    @property
    def label(self) -> str:
        return format_subshell((self.n, self.l))

    @property
    def nel_alpha(self) -> int:
        return 2 * self.alpha - self.neutral

    @property
    def nel_beta(self) -> int:
        return 2 * self.beta - self.neutral


def bs_shells(preset: IonPreset, spin: int = 1) -> list[BSShell]:
    """Subshells that need a NEL entry. spin=-1 swaps alpha and beta (spin-down atom)."""
    if spin not in (1, -1):
        raise ValueError(f"spin must be +1 or -1, got {spin}.")
    shells = []
    for (n, l_num), (up_a, up_b) in sorted(preset.target_up_shells.items()):
        alpha, beta = (up_a, up_b) if spin == 1 else (up_b, up_a)
        shell = BSShell(n, l_num, preset.neutral_shells[(n, l_num)], alpha, beta)
        if shell.nel_alpha or shell.nel_beta:
            shells.append(shell)
    return shells


def format_nel(values: Iterable[int]) -> str:
    """[4, -2, 0] -> '+4 -2 0'."""
    return " ".join(f"{v:+d}" if v else "0" for v in values)


def render_bs(preset: IonPreset, spin: int = 1, indent: str = "") -> list[str]:
    """Render the &BS ... &END BS section for one atom kind."""
    shells = bs_shells(preset, spin)
    if not shells:
        return []
    l_str = " ".join(str(s.l) for s in shells)
    n_str = " ".join(str(s.n) for s in shells)
    lines = [f"{indent}&BS"]
    for channel in ("ALPHA", "BETA"):
        nel = [s.nel_alpha if channel == "ALPHA" else s.nel_beta for s in shells]
        lines += [
            f"{indent}  &{channel}",
            f"{indent}    NEL {format_nel(nel)}",
            f"{indent}    L {l_str}",
            f"{indent}    N {n_str}",
            f"{indent}  &END {channel}",
        ]
    lines.append(f"{indent}&END BS")
    return lines


def multiplicity(spins: Iterable[tuple[IonPreset, int]]) -> int:
    """MULTIPLICITY = |sum of signed unpaired electrons| + 1."""
    return abs(sum(spin * preset.true_unpaired for preset, spin in spins)) + 1
