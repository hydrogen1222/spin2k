# spin2k

A small script that writes CP2K `&BS` initial guesses for magnetic crystals.

## Install

```bash
git clone https://github.com/hydrogen1222/spin2k.git
cd spin2k
uv tool install .
```

## Usage

Give the structure and the magnetic ion:

```bash
spin2k POSCAR Co4+_LS
```

spin2k writes one CP2K input fragment per spin arrangement into `spin_bs/`: one with all spins up, and a few with some up and some down. You don't pick atom numbers.

```
spin_bs/all_up.inc              MULTIPLICITY 9   all up (ferromagnetic)
spin_bs/layers_along_c_+-.inc   MULTIPLICITY 1   layers along c: + -
spin_bs/layers_along_a_+-.inc   MULTIPLICITY 1   layers along a: + -
spin_bs/101_layers_+-.inc       MULTIPLICITY 1   (101) layers: + -
...
```

Run a CP2K calculation for each file and compare the energies; the lowest one is the ground state.

Other commands:

```bash
spin2k Fe3+_HS                      # just print the &BS block
spin2k --list                       # all ion presets
spin2k POSCAR Ni2+ Mn4+             # more than one magnetic element
spin2k POSCAR Fe3+_HS O2-           # also give O a closed-shell guess
spin2k POSCAR Fe3+_HS --down 7-12   # one specific arrangement: atoms 7-12 down
spin2k POSCAR Fe3+_HS -n 10         # write 10 up/down arrangements instead of 5
```

Preset names are the ion plus its spin state: `Fe3+_HS` is high-spin Fe³⁺, `Co4+_LS` is low-spin Co⁴⁺. If you type an unknown name such as `spin2k Co4+`, it lists the Co presets.

## How the arrangements are chosen

- **Up to 16 magnetic atoms in the cell.** Every half-up / half-down arrangement is tried. Arrangements that become identical under a symmetry operation of the crystal (or under flipping all spins) are counted once, and the most symmetric ones are kept.
- **More than 16.** Layers of magnetic atoms (along a, b, c and the (110)/(111)-type planes) alternate `+ -` or `+ + - -`.

Only arrangements that fit in the cell you give are possible. Some ground states need a bigger cell: NiO's alternating (111) layers need a 2×2×2 conventional cell.

## Putting a file into CP2K

Each `.inc` file starts with the `MULTIPLICITY`, then has `&COORD` with the magnetic atoms renamed `Co_up` / `Co_down`, and one `&KIND` per name.

1. In `&DFT`, set `UKS .TRUE.` and that `MULTIPLICITY`.
2. Replace your `&COORD` with the one in the file. It uses fractional coordinates, so keep the `&CELL` of the same structure.
3. Replace your `&KIND Co` with `&KIND Co_up` and `&KIND Co_down`, copying your `BASIS_SET` / `POTENTIAL` lines into both.

## How NEL is computed

For each subshell, CP2K builds the α (or β) guess from `(N_neutral + NEL) / 2` electrons. To place `N` electrons there, spin2k writes `NEL = 2N − N_neutral`, using the neutral atom's configuration (Fe: 3d⁶4s²). Spin-down atoms swap α and β.

The neutral configurations match CP2K's `GTH_POTENTIALS`. Two differ in `POTENTIAL_UZH`: Cr q14 is 3d⁴4s² and Cu q11 is 3d⁹4s², so edit those `NEL` values by hand.

## Development

```bash
uv run pytest
uv run ruff check src tests
```

## License

MIT
