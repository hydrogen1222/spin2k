# spin2k

A small CLI that writes the spin part of a CP2K input for magnetic crystals: renamed `&KIND`/`&COORD` (e.g. `Fe_A` up, `Fe_B` down), the per-kind `MAGNETIZATION` or `&BS` initial guess, and `UKS` / `MULTIPLICITY`.

It saves you from looking up atom indices, splitting sublattices by hand, and doing `&BS` `NEL` arithmetic. It does not run CP2K or tell you which ordering is the ground state: compute the candidates and compare their energies.

## Install

```bash
git clone https://github.com/hydrogen1222/spin2k.git
cd spin2k
uv sync                 # then: uv run spin2k ...
uv tool install .       # optional: puts `spin2k` on PATH
```

## Usage

```bash
# 1. Pick a preset (oxidation + spin state)
spin2k list-ions -e Fe

# 2. Check atom numbering and layers (1-based, same as VESTA/GaussView)
spin2k inspect Fe2O3.cif -e Fe -a c

# 3. Generate one directory per magnetic ordering
spin2k generate Fe2O3.cif --ion Fe=Fe3+_HS --strategy enumerate \
  --basis Fe=DZVP-MOLOPT-SR-GTH,O=DZVP-MOLOPT-SR-GTH \
  --potential Fe=GTH-PBE-q16,O=GTH-PBE-q6 \
  --out runs
```

`--strategy` decides how spins are assigned:

| Strategy | What it does |
| :--- | :--- |
| `fm` | All magnetic atoms up. |
| `enumerate` (default) | FM plus symmetry-distinct AFM candidates (`--max-orderings`, default 5). Without enumlib, all half-up/half-down patterns are searched for up to 14 magnetic sites; larger cells use layer/orbit heuristics. |
| `axis-layers` | Groups magnetic atoms into layers along `--axis` and applies `--pattern` (`+-`, `++--`, ...). Check the layers with `inspect -a` first; tune `--layer-tol` if needed. |
| `indices` | You choose: `--up "1,3,5-8" --down "2,4"` (1-based; `--zero-based` to switch). |

`--mode` decides the guess keyword:

- `mag` (default): `MAGNETIZATION ±M`, with `M` the preset's unpaired electrons. Simple and enough for most 3d ions.
- `bs`: `&BS` with exact `NEL` per subshell, so you also fix which shells are emptied (e.g. 4s). Add `--ligand O=O2-` to give anions a closed-shell guess too.

For a quick `&BS` block without a structure: `spin2k calc-bs Fe3+_HS --both`.

## Using the output in CP2K

Each `runs/<ordering>/` holds:

- `dft_spin.inc`: `UKS .TRUE.` and `MULTIPLICITY`
- `subsys_spin.inc`: `&CELL`, `&COORD`, and all `&KIND` blocks
- `summary.md` / `summary.json`: atom index → alias → spin, and the `NEL` checks

Include them in your own input (keep `SCF_GUESS ATOMIC`, the default):

```
&DFT
  @INCLUDE dft_spin.inc
  ...
&END DFT
&SUBSYS
  @INCLUDE subsys_spin.inc      ! do not repeat &CELL / &COORD / &KIND here
&END SUBSYS
```

Or pass `--template my.inp` and spin2k writes a complete `input.inp` per ordering. Put each placeholder on its own line: `{{UKS}}`, `{{MULTIPLICITY}}`, `{{CELL}}`, `{{COORD}}`, `{{KINDS}}`.

Without `--basis` / `--potential`, the `&KIND` blocks contain placeholders such as `<BASIS_SET_Fe>`.

## Things to check

- **These are initial guesses only.** CP2K rescales the guess to the α/β electron counts set by `MULTIPLICITY` and then relaxes the moments freely. `SCF_GUESS RESTART` ignores the guess when a restart file exists (spin2k warns).
- **One preset per element.** Mixed valence on the same element (Fe₃O₄, Ni²⁺/Ni³⁺) cannot be expressed. Repeating `--ion` for one element is an error.
- **`&BS` uses the neutral configuration shown by `list-ions`.** CP2K uses the one in the pseudopotential header. These agree for `GTH_POTENTIALS`, but `POTENTIAL_UZH` uses Cr 3d⁴4s² (q14) and Cu 3d⁹4s² (q11). With those potentials, adjust the Cr/Cu `NEL` by hand.
- **`MAGNETIZATION` goes into the first open shell CP2K finds** (s before d) that can take ±M/2. For Cu²⁺, Mo⁵⁺ and Ru³⁺_LS that is 4s/5s rather than d; spin2k warns and `--mode bs` is the better choice.
- **With `enumerate`, the output structure may be a supercell.** Atom numbers in `summary.md` refer to the written structure, not to the input file.

## Development

```bash
uv run pytest
uv run ruff check src tests
```

## License

MIT
