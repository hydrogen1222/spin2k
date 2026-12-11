# spin2k

A small script that writes CP2K `&BS` initial guesses for magnetic crystals.

## Install

```bash
git clone https://github.com/hydrogen1222/spin2k.git
cd spin2k
uv tool install .
```

## Usage

Give the structure and the magnetic ion (its oxidation state, plus `_HS` high spin or `_LS` low spin where both exist):

```bash
spin2k POSCAR Co4+_LS
```

spin2k prints the following and saves it as `spin_bs.inc`:

```
! spin2k: POSCAR, all magnetic atoms spin up (8 Co)
! In &DFT set:  UKS .TRUE.   MULTIPLICITY 9   (keep SCF_GUESS ATOMIC)
! Put each &BS block inside your own &KIND of that element. &COORD is unchanged.

! &KIND Co  (Co4+_LS)
&BS
  &ALPHA
    NEL -1 -2
    L 2 0
    N 3 4
  &END ALPHA
  &BETA
    NEL -3 -2
    L 2 0
    N 3 4
  &END BETA
&END BS
```

To use it in your CP2K input:

1. In `&DFT`, add `UKS .TRUE.` and the `MULTIPLICITY` shown.
2. Paste the `&BS ... &END BS` block into your `&KIND Co`.

That's one calculation; every magnetic atom starts with the same spin direction (ferromagnetic).

Other commands:

```bash
spin2k Fe3+_HS                # just print the &BS block, no structure needed
spin2k --list                 # all ion presets
spin2k POSCAR Ni2+ Mn4+       # more than one magnetic element
spin2k POSCAR Fe3+_HS O2-     # also give O a closed-shell guess
```

If you type an unknown name such as `spin2k Co4+`, it lists the Co presets.

## Antiferromagnetic arrangements (only if you need them)

If you want to compare ferromagnetic with antiferromagnetic orderings, run:

```bash
spin2k POSCAR Co4+_LS --afm
```

This writes `spin_bs_afm/` with the all-up file and up to 5 up/down arrangements. The terminal describes each one, e.g. `layers along c: + -`. Each file renames the atoms in `&COORD` (`Co_up` / `Co_down`) and has one `&KIND` per name, so use its `&COORD` and `&KIND` blocks, adding your `BASIS_SET` / `POTENTIAL` lines. Every arrangement is a separate calculation.

How the arrangements are chosen:

- **Up to 16 magnetic atoms:** spin2k tries every half-up / half-down arrangement, merges those that are equivalent by crystal symmetry, and keeps the most symmetric ones.
- **More than 16:** layers along a, b, c and the (110)/(111)-type planes alternate `+ -` or `+ + - -`.

Only arrangements that fit in your cell can be generated. For example, NiO's ground state needs a 2×2×2 conventional cell.

If you already know the ordering, `--down 7-12` writes that single arrangement, with atoms 7–12 spin down.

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
