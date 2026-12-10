# spin2k

**spin2k** is a lightweight Python CLI tool for generating initial magnetization (`MAGNETIZATION`) and broken-symmetry (`&BS`) guesses for spin-polarized (`UKS`) calculations in **CP2K**.

It replaces manual periodic-table electron counting, ferromagnetic/antiferromagnetic sublattice splitting, atom-index lookup across CIF/POSCAR files, and error-prone `&BS` `NEL` arithmetic.

## Features

- **Automatic Magnetic Sublattice Splitting** (`enumerate`, `fm`, `axis-layers`, `indices`)
  - Uses `pymatgen.analysis.magnetism.MagneticStructureEnumerator` when `enumlib` is available, with a built-in exact space-group symmetry fallback enumerator when `enum.x` is not installed.
  - Periodic boundary wrap-around layer clustering along `a`/`b`/`c` (`axis-layers`).
  - 1-based (GaussView/VESTA/Multiwfn-aligned) or 0-based explicit atom index selection with range syntax (`1,3,5,28-30`).
- **Dual CP2K Guess Modes**
  - `MAGNETIZATION` mode (`--mode mag`, default): automatically caps initial atomic magnetization at the neutral atom's maximum unpaired electrons (e.g., $\text{Fe}^{3+}$ $5 \to \pm 4$, $\text{Co}^{3+}$ $4 \to \pm 3$) with clear `INFO` notices and optional `--no-cap`.
  - `&BS` mode (`--mode bs`): exact integer `NEL` calculation from ground-state neutral reference configurations (including anomalous ground states like $\text{Cr}$ $3d^5 4s^1$ and $\text{Cu}$ $3d^{10} 4s^1$), built-in self-check identity $(N_{\text{neutral}} + \text{NEL})/2 = N_{\text{target}}$, plus optional closed-shell ligand `&BS` blocks (`O2-`, `S2-`, `F-`, `Cl-`, `N3-`, etc.).
- **Physics & Syntax Guardrails**
  - Enforces strict mutual exclusivity between `MAGNETIZATION` and `&BS` within every `&KIND`.
  - Always computes global `MULTIPLICITY` from the **true** unpaired ion spins (not capped neutral `MAGNETIZATION`).
  - Always emits `UKS .TRUE.` when magnetic atoms are present, including antiferromagnetic open-shell singlets (`MULTIPLICITY 1`).
  - Always emits `ELEMENT <El>` inside every renamed `&KIND` block and verifies 100% consistency with `&COORD`.
- **Modular Output**: `@INCLUDE`-ready CP2K fragments (`dft_spin.inc` / `subsys_spin.inc`), template injection (`--template`), and detailed `summary.json` / `summary.md` reports.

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
