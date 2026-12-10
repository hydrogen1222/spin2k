"""Pure-Python CP2K spin calculation engine (&BS NEL, MAGNETIZATION capping, MULTIPLICITY)."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Literal

from spin2k.ions import NEUTRAL_MAX_UNPAIRED, IonPreset, format_subshell

Direction = Literal[1, -1, 0]
SpinDirection = Literal[1, -1]


@dataclass(frozen=True)
class ShellBSResult:
    """Calculated &BS NEL entry for a single (N, L) subshell."""

    n: int
    l: int  # noqa: E741
    shell_label: str
    neutral_electrons: int
    target_alpha: int
    target_beta: int
    nel_alpha: int
    nel_beta: int
    verified_alpha: float
    verified_beta: float


@dataclass(frozen=True)
class BSResult:
    """Complete &BS block calculation and verification data for an IonPreset."""

    preset: IonPreset
    direction: SpinDirection
    shells: tuple[ShellBSResult, ...]
    alpha_nel: tuple[int, ...]
    alpha_l: tuple[int, ...]
    alpha_n: tuple[int, ...]
    beta_nel: tuple[int, ...]
    beta_l: tuple[int, ...]
    beta_n: tuple[int, ...]

    @staticmethod
    def format_nel_list(values: Sequence[int]) -> str:
        """Format NEL integer values with explicit '+' signs on positive entries."""
        if not values:
            return "0"
        return " ".join(f"{val:+d}" if val != 0 else "0" for val in values)

    def render_bs_lines(self, indent: str = "") -> list[str]:
        """Render CP2K &BS ... &END BS lines."""
        pad1 = indent + "  "
        pad2 = indent + "    "
        if not self.shells:
            return [
                f"{indent}&BS",
                f"{pad1}&ALPHA",
                f"{pad2}NEL 0",
                f"{pad2}L 0",
                f"{pad2}N 1",
                f"{pad1}&END ALPHA",
                f"{pad1}&BETA",
                f"{pad2}NEL 0",
                f"{pad2}L 0",
                f"{pad2}N 1",
                f"{pad1}&END BETA",
                f"{indent}&END BS",
            ]

        l_str = " ".join(str(x) for x in self.alpha_l)
        n_str = " ".join(str(x) for x in self.alpha_n)
        return [
            f"{indent}&BS",
            f"{pad1}&ALPHA",
            f"{pad2}NEL {self.format_nel_list(self.alpha_nel)}",
            f"{pad2}L {l_str}",
            f"{pad2}N {n_str}",
            f"{pad1}&END ALPHA",
            f"{pad1}&BETA",
            f"{pad2}NEL {self.format_nel_list(self.beta_nel)}",
            f"{pad2}L {l_str}",
            f"{pad2}N {n_str}",
            f"{indent}&END BS",
        ]


@dataclass(frozen=True)
class MagnetizationResult:
    """Calculated MAGNETIZATION value with neutral-atom cap tracking."""

    preset: IonPreset
    direction: Direction
    true_unpaired: int
    neutral_max_unpaired: int
    raw_magnetization: int
    applied_magnetization: int
    was_capped: bool
    no_cap: bool


def calculate_bs(preset: IonPreset, direction: SpinDirection = 1) -> BSResult:
    """Compute CP2K &BS NEL parameters with exact self-check verification.

    CP2K initializes &ALPHA and &BETA using closed-shell neutral reference occupations
    and halves (N_neutral + NEL) for each spin channel:
        NEL_alpha = 2 * N_target_alpha - N_neutral
        NEL_beta  = 2 * N_target_beta  - N_neutral

    For spin-down (direction = -1), target alpha and beta occupations are swapped.
    """
    if direction not in (1, -1):
        raise ValueError(f"direction for &BS must be +1 or -1, got {direction}.")

    shell_results: list[ShellBSResult] = []
    for subshell in sorted(preset.target_up_shells.keys(), key=lambda s: (s[0], s[1])):
        n_num, l_num = subshell
        neutral_e = preset.neutral_shells[subshell]
        up_alpha, up_beta = preset.target_up_shells[subshell]

        if direction == 1:
            target_alpha, target_beta = up_alpha, up_beta
        else:
            target_alpha, target_beta = up_beta, up_alpha

        nel_alpha = 2 * target_alpha - neutral_e
        nel_beta = 2 * target_beta - neutral_e

        # Built-in mathematical self-check required by CP2K &BS specification
        verified_alpha = (neutral_e + nel_alpha) / 2
        verified_beta = (neutral_e + nel_beta) / 2
        if verified_alpha != target_alpha or verified_beta != target_beta:
            raise AssertionError(
                f"&BS self-check failed for {preset.name} {format_subshell(subshell)}: "
                f"({neutral_e} + {nel_alpha})/2={verified_alpha} != {target_alpha}, "
                f"({neutral_e} + {nel_beta})/2={verified_beta} != {target_beta}"
            )

        if nel_alpha == 0 and nel_beta == 0:
            continue

        shell_results.append(
            ShellBSResult(
                n=n_num,
                l=l_num,
                shell_label=format_subshell(subshell),
                neutral_electrons=neutral_e,
                target_alpha=target_alpha,
                target_beta=target_beta,
                nel_alpha=nel_alpha,
                nel_beta=nel_beta,
                verified_alpha=verified_alpha,
                verified_beta=verified_beta,
            )
        )

    return BSResult(
        preset=preset,
        direction=direction,
        shells=tuple(shell_results),
        alpha_nel=tuple(s.nel_alpha for s in shell_results),
        alpha_l=tuple(s.l for s in shell_results),
        alpha_n=tuple(s.n for s in shell_results),
        beta_nel=tuple(s.nel_beta for s in shell_results),
        beta_l=tuple(s.l for s in shell_results),
        beta_n=tuple(s.n for s in shell_results),
    )


def calculate_magnetization(
    preset: IonPreset,
    direction: Direction = 1,
    no_cap: bool = False,
) -> MagnetizationResult:
    """Compute CP2K MAGNETIZATION value, capped by neutral atomic max unpaired electrons."""
    if direction not in (1, -1, 0):
        raise ValueError(f"direction must be +1, -1, or 0, got {direction}.")

    neutral_max = NEUTRAL_MAX_UNPAIRED.get(preset.element)
    if neutral_max is None:
        raise ValueError(
            f"Missing neutral max unpaired electrons entry for element '{preset.element}'."
        )

    true_unpaired = preset.true_unpaired
    if direction == 0 or true_unpaired == 0:
        return MagnetizationResult(
            preset=preset,
            direction=direction,
            true_unpaired=true_unpaired,
            neutral_max_unpaired=neutral_max,
            raw_magnetization=0,
            applied_magnetization=0,
            was_capped=False,
            no_cap=no_cap,
        )

    raw_mag = direction * true_unpaired
    if not no_cap and true_unpaired > neutral_max:
        applied_mag = direction * neutral_max
        was_capped = True
    else:
        applied_mag = raw_mag
        was_capped = False

    return MagnetizationResult(
        preset=preset,
        direction=direction,
        true_unpaired=true_unpaired,
        neutral_max_unpaired=neutral_max,
        raw_magnetization=raw_mag,
        applied_magnetization=applied_mag,
        was_capped=was_capped,
        no_cap=no_cap,
    )


def calculate_multiplicity(sites: Sequence[tuple[IonPreset, Direction]]) -> int:
    """Compute global CP2K MULTIPLICITY using true ion unpaired electrons.

    MULTIPLICITY = | sum_i (direction_i * M_true_i) | + 1
    Always uses true_unpaired regardless of MAGNETIZATION neutral capping.
    """
    net_spin = 0
    for preset, direction in sites:
        if direction not in (1, -1, 0):
            raise ValueError(f"Invalid site direction {direction}; expected +1, -1, or 0.")
        net_spin += direction * preset.true_unpaired
    return abs(net_spin) + 1


def requires_uks(sites: Sequence[tuple[IonPreset, Direction]]) -> bool:
    """Return True if the system contains magnetic atoms (requires UKS .TRUE. even if M=1)."""
    return any(preset.true_unpaired > 0 and direction != 0 for preset, direction in sites)
