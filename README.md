# spin2k

A small script that writes CP2K `&BS` initial-guess blocks for magnetic crystals.

You give a structure file, the oxidation/spin state of the magnetic ion, and which atoms are spin up or spin down. spin2k writes the relabelled `&COORD` and one `&KIND` per spin direction with its `&BS` block, and tells you the `MULTIPLICITY`.

## Install

```bash
git clone https://github.com/hydrogen1222/spin2k.git
cd spin2k
uv sync                 # then: uv run spin2k ...
uv tool install .       # optional: puts `spin2k` on PATH
```

## Usage

```bash
# 1. Find the preset for your ion (shows the neutral reference and NEL)
spin2k list-ions -e Fe

# 2. Write the blocks; atom numbers are 1-based, in file order
spin2k generate POSCAR --ion Fe=Fe3+_HS --up 1-6 --down 7-12 -o spin_bs.inc
```

- Without `--up`/`--down`, all magnetic atoms are spin up (ferromagnetic).
- Every atom of the magnetic element must be in `--up` or `--down`.
- Several magnetic elements: repeat `--ion`, e.g. `--ion Ni=Ni2+ --ion Mn=Mn4+`.
- Optional closed-shell anion guess: `--ion O=O2-` (or `S2-`, `Cl-`, ...).
- Occupations not in the presets: `--ion "Fe=3d=5/0,4s=0/0"` (spin-up α/β electrons per subshell).

The terminal prints each magnetic atom with its number, kind and fractional coordinates, so you can check the assignment.

Only the `&BS` block, no structure:

```bash
spin2k bs Fe3+_HS                 # spin-up and spin-down blocks
spin2k bs "Mn:3d=5/0,4s=0/0"
```

## Putting it into CP2K

`spin_bs.inc` contains:

- a header with the `MULTIPLICITY`;
- `&COORD` with `SCALED .TRUE.`, using labels `Fe_up` / `Fe_down`;
- `&KIND Fe_up`, `&KIND Fe_down` (and `&KIND O` if you gave `O=O2-`), each with `ELEMENT` and `&BS`.

In your input:

1. In `&DFT`, set `UKS .TRUE.` and the `MULTIPLICITY` from the header. Keep `SCF_GUESS ATOMIC`, which is the default.
2. Replace your `&COORD` with the one from the file. The coordinates are fractional, so `&CELL` must be the cell of the same structure file.
3. Replace your `&KIND Fe` with the new `&KIND` blocks, and copy your `BASIS_SET` / `POTENTIAL` lines into each of them.

## How NEL is computed

For each subshell, CP2K builds the α (or β) atomic guess from `(N_neutral + NEL) / 2` electrons. To put `N` electrons in that spin channel, spin2k therefore writes `NEL = 2N − N_neutral`. A spin-down atom swaps the α and β values.

## Things to check

- **Atom numbering.** Numbers follow the atom order pymatgen reads from the file. For a CIF with symmetry operations this order can differ from VESTA's, so use a POSCAR or a P1 CIF if you pick numbers in VESTA.
- **Neutral reference.** `N_neutral` comes from the table shown by `list-ions`, but CP2K uses the configuration in the pseudopotential header. These agree for `GTH_POTENTIALS`. In `POTENTIAL_UZH`, Cr q14 is 3d⁴4s² and Cu q11 is 3d⁹4s², so edit those `NEL` values by hand.
- **One preset per element.** Mixed valence on one element, such as Fe₃O₄, is not supported.
- **This is only a starting point.** CP2K rescales the guess to the α/β electron counts given by `MULTIPLICITY`, and the SCF may still change the moments. To find the ground state, compute each spin arrangement and compare energies.

## Development

```bash
uv run pytest
uv run ruff check src tests
```

## License

MIT
