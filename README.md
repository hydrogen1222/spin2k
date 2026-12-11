# spin2k

A small script that writes CP2K `&BS` initial-guess blocks.

## Install

```bash
git clone https://github.com/hydrogen1222/spin2k.git
cd spin2k
uv tool install .
```

## Usage

```bash
spin2k Fe3+_HS                          # print the &BS blocks (spin up and spin down)
spin2k POSCAR Fe3+_HS                   # all Fe spin up              -> spin_bs.inc
spin2k POSCAR Fe3+_HS --down 7-12       # Fe 7-12 spin down, other Fe up
spin2k --list                           # all ion presets
```

- Atom numbers start at 1 and follow the atom order in the structure file (as in VESTA).
- If you don't know the preset name, run `spin2k Fe3+`: the error message lists the Fe presets.
- More than one ion: `spin2k POSCAR Ni2+ Mn4+ --down 3,8`.
- To also give the anions a closed-shell guess: `spin2k POSCAR Fe3+_HS O2-`.

## Putting `spin_bs.inc` into CP2K

1. In `&DFT`, set `UKS .TRUE.` and the `MULTIPLICITY` written at the top of the file.
2. Replace your `&COORD` with the one in the file. It uses fractional coordinates, with spin-up Fe labelled `Fe_up` and spin-down Fe labelled `Fe_down`.
3. Replace your `&KIND Fe` with `&KIND Fe_up` and `&KIND Fe_down`, then copy your `BASIS_SET` / `POTENTIAL` lines into both.

## How NEL is computed

For each subshell, CP2K builds the α (or β) guess from `(N_neutral + NEL) / 2` electrons. To place `N` electrons, spin2k uses `NEL = 2N − N_neutral`. Spin-down atoms swap α and β.

## Things to check

- **Neutral configuration.** `N_neutral` comes from the table shown by `spin2k --list`. For `GTH_POTENTIALS` it matches what CP2K uses. In `POTENTIAL_UZH`, Cr q14 is 3d⁴4s² and Cu q11 is 3d⁹4s², so edit those `NEL` values by hand.
- **Atom numbering in CIF files.** A CIF with symmetry operations is expanded by pymatgen, and the resulting atom order may differ from VESTA's. If you pick numbers in VESTA, use a POSCAR or a P1 CIF.
- **This is only a starting guess.** To find the magnetic ground state, compute each spin arrangement and compare energies.

## Development

```bash
uv run pytest
uv run ruff check src tests
```

## License

MIT
