# spin2k

**spin2k** is a lightweight Python CLI tool for generating initial magnetization (`MAGNETIZATION`) and broken-symmetry (`&BS`) guesses for spin-polarized (`UKS`) calculations in **CP2K**.

It replaces manual periodic-table electron counting, ferromagnetic/antiferromagnetic sublattice splitting, atom-index lookup across CIF/POSCAR files, and error-prone `&BS` `NEL` arithmetic.

## Features

- **Automatic Magnetic Sublattice Splitting** (`enumerate`, `fm`, `axis-layers`, `indices`)
  - Uses `pymatgen.analysis.magnetism.MagneticStructureEnumerator` when available; otherwise uses a built-in symmetry-aware candidate generator. Generated orderings are starting guesses, not an exhaustive list or a prediction of the magnetic ground state.
  - Periodic boundary wrap-around layer clustering along `a`/`b`/`c` (`axis-layers`).
  - 1-based (GaussView/VESTA/Multiwfn-aligned) or 0-based explicit atom index selection with range syntax (`1,3,5,28-30`).
- **Dual CP2K Guess Modes**
  - `MAGNETIZATION` mode (`--mode mag`, default): uses the signed spin-only value from the selected ion preset (e.g., high-spin $\text{Fe}^{3+}$ gives $\pm 5$) as CP2K's atomic initial-guess polarization. No neutral-atom cap is applied.
  - `&BS` mode (`--mode bs`): exact integer `NEL` calculation from ground-state neutral reference configurations (including anomalous ground states like $\text{Cr}$ $3d^5 4s^1$ and $\text{Cu}$ $3d^{10} 4s^1$), built-in self-check identity $(N_{\text{neutral}} + \text{NEL})/2 = N_{\text{target}}$, plus optional closed-shell ligand `&BS` blocks (`O2-`, `S2-`, `F-`, `Cl-`, `N3-`, etc.).
- **Physics & Syntax Guardrails**
  - Enforces strict mutual exclusivity between `MAGNETIZATION` and `&BS` within every `&KIND`.
  - Computes global `MULTIPLICITY` from the signed spin assignments in the selected ion presets.
  - Always emits `UKS .TRUE.` when magnetic atoms are present, including antiferromagnetic open-shell singlets (`MULTIPLICITY 1`).
  - Always emits `ELEMENT <El>` inside every renamed `&KIND` block and checks consistency with `&COORD`.
- **Modular Output**: `@INCLUDE`-ready CP2K fragments (`dft_spin.inc` / `subsys_spin.inc`), template injection (`--template`), and detailed `summary.json` / `summary.md` reports.

## CP2K initial-guess behavior

Both `MAGNETIZATION` and `&BS` configure CP2K's **atomic initial guess**. They do not constrain the converged local magnetic moments. The generated settings therefore require `SCF_GUESS ATOMIC` (the CP2K default). If a template selects another guess, spin2k prints a warning; with `SCF_GUESS RESTART`, the atomic guess is used only when no restart guess is available.

CP2K defines `MAGNETIZATION M` as adding `M/2` alpha electrons and removing `M/2` beta electrons from the atomic guess. Built-in presets use `direction × true_unpaired` as a convenient spin-only starting value. The value is not capped by a neutral-atom Hund-rule maximum.

For `&BS`, spin2k calculates the `NEL` changes from the neutral valence-shell reference configuration shown in `list-ions` and the generated summary. Check that this reference is consistent with the atomic configuration used by the selected CP2K pseudopotential / `ELEC_CONF`.

## Installation

Using [`uv`](https://docs.astral.sh/uv/):

```bash
git clone https://github.com/hydrogen1222/spin2k.git
cd spin2k
uv sync
```

Run directly via `uv run spin2k ...`, or install globally as a CLI tool:

```bash
uv tool install .
spin2k --help
```

## Quick Start

### 1. List Built-in Ion & Ligand Presets

```bash
uv run spin2k list-ions
uv run spin2k list-ions --element Fe
```

### 2. Terminal `&BS` Calculator (No Structure File Needed)

```bash
# Built-in high-spin Fe3+ (both spin-up and spin-down)
uv run spin2k calc-bs Fe3+_HS --both

# Closed-shell oxide ligand
uv run spin2k calc-bs O2-

# Custom orbital occupation
uv run spin2k calc-bs --custom "Mn:3d=5/0,4s=0/0"
```

### 3. Inspect Atomic Indices & Layering

```bash
uv run spin2k inspect Fe2O3_Hematite.cif --element Fe --sort-axis c
```

### 4. Generate CP2K Inputs

```bash
# 1. Enumerate FM / AFM orderings using MAGNETIZATION mode (recommended default)
uv run spin2k generate Fe2O3.cif \
  --ion Fe=Fe3+_HS \
  --strategy enumerate \
  --mode mag \
  --out ./runs_mag

# 2. Broken Symmetry (&BS) mode with ligand O2- &BS and template injection
uv run spin2k generate Fe2O3.cif \
  --ion Fe=Fe3+_HS \
  --ligand O=O2- \
  --strategy enumerate \
  --mode bs \
  --template my_pbe.inp \
  --basis Fe=DZVP-MOLOPT-SR-GTH,O=DZVP-MOLOPT-SR-GTH \
  --potential Fe=GTH-PBE-q16,O=GTH-PBE-q6 \
  --out ./runs_bs

# 3. Layered antiferromagnet along c-axis (with PBC wrap-around merge)
uv run spin2k generate Fe2O3.cif \
  --ion Fe=Fe3+_HS \
  --strategy axis-layers \
  --axis c \
  --pattern "+-" \
  --mode mag

# 4. Manual 1-based atom index selection
uv run spin2k generate Fe2O3.cif \
  --ion Fe=Fe3+_HS \
  --strategy indices \
  --up "1,3,5,7,9,11" \
  --down "2,4,6,8,10,12" \
  --mode bs \
  --out ./afm_manual
```

### Template Placeholders

When `--template my_pbe.inp` is passed, `spin2k` substitutes the following placeholders (preserving indentation):

- `{{UKS}}` -> `UKS .TRUE.`
- `{{MULTIPLICITY}}` -> `MULTIPLICITY <val>`
- `{{CELL}}` -> `&CELL ... &END CELL`
- `{{COORD}}` -> `&COORD ... &END COORD`
- `{{KINDS}}` -> all `&KIND ... &END KIND` blocks

## Development & Testing

```bash
uv run pytest -v
uv run ruff check src tests
```

## License

MIT License
