# Chemical-equilibrium (IC) tables

The tables in `IC_g/` and `IC_cond/` give equilibrium volume mixing ratios (VMRs)
and mean molecular weights on a T–P grid. `interp_ce_table` (in each
`src_mini_chem_*/mini_ch_ce_interp.f90`) reads them. They are mainly used for
initial conditions (`CE_IC = .True.` in `mini_chem.nml`), but they also work as a
chemical-equilibrium fallback in a GCM.

## Contents

| Directory | Chemistry |
|---|---|
| `IC_g/` | Gas-phase equilibrium only. |
| `IC_cond/` | Local equilibrium condensation, without rainout. VMRs are relative to the gas; condensed material is removed. |

Each directory has two table sets, at seven metallicities (`01x`, `1x`, `3x`, `5x`,
`10x`, `100x`, `500x`, times solar):

| File | Species (column order) | Use with |
|---|---|---|
| `mini_chem_IC_FastChem_<met>.txt` | OH H2 H2O H CO CO2 O CH4 C2H2 NH3 N2 HCN He | NCHO, CHO and HO networks |
| `mini_chem_IC_ion_FastChem_<met>.txt` | H2 H e H_m He | H_ion network |

### Composition

- **Abundances:** Lodders (2019) present-day solar system (arXiv:1912.00844,
  Table 8). This is the same composition as the mini-chem net-reaction tables:
  C/H = 2.95e-4, N/H = 7.08e-5, O/H = 5.37e-4, He/H = 0.0839.
- **Metallicity scaling:** every element except H and He is scaled by the
  metallicity factor.
- **Solver:** the tables were computed with [FastChem](https://github.com/NewStrangeWorlds/FastChem).

### Grid

- **T:** 100 to 6000 K in 25 K steps (237 points).
- **P:** 1e-8 to 1000 bar (34 points, three per decade).

## File format

The file is plain text:

```
nT nP nT*nP n_species
<species names>
<nT temperatures [K]>
<nP pressures [bar]>
mu VMR_1 ... VMR_n        <- one row per grid point, nT*nP rows
```

- **Row order:** T is the outer loop and P the inner loop. Rows run through all
  pressures at the first temperature, then all pressures at the second, and so on.
- **First column:** the mean molecular weight [g mol-1] of the full equilibrium
  gas, all FastChem species included.
- **Remaining columns:** VMRs relative to the total gas number density.
- **Rows don't sum to 1,** because the tables list only the mini-chem species.
  The missing fraction is other species. For the neutral tables it's below
  6e-4 at solar metallicity, but up to 23% (gas) or 46% (cond) at 500x. For the
  ion tables it's mostly H+ and other ions at high T. The box-model `main.f90`
  renormalises the initial VMRs to sum to 1.

## How the tables are interpolated

`interp_ce_table(n_sp, T_in, P_in, VMR, mu, IC_file, names)`:

- **Inputs:** `T_in` in K and `P_in` in Pa. The code converts P to bar.
- **Clamping:** T and P are clamped to the grid edges; there is no extrapolation.
- **Method:** monotone PCHIP (Fritsch–Butland) in log10 T and log10 P, on log10
  VMR. Before taking the log, VMRs are floored at 1e-99. The interpolation runs
  along log P at each of the up to four nearest T nodes, then along log T.
  `mu` is interpolated the same way, but linearly in value (no log).
- **Species matching:** pass `names` (for example `g_sp(:)%c`) and each species
  is taken from the table column with the same name. The code stops if a name
  is missing. Without `names`, the first `n_sp` table columns are used in
  order. So CHO and HO must pass `names` when using the NCHO tables.
- **Loading:** the table is read on the first call and kept in memory. Only the
  dlsode version reloads it when a different file name is passed.

## Checks on the shipped tables

- **Values:** every entry is finite and positive.
- **Element ratios:** at 1500 K and 1 bar, up to 100x, the tabulated species
  reproduce C/H = 2.95e-4 × metallicity and He/H = 0.0839 to within 1%. At
  500x they're 5% high, because H is then partly locked in species that aren't
  tabulated.
  - The O/H from these species is about 6% below the input at 1x in `IC_g`
    (17% below in `IC_cond`). The rest of the O is in species that aren't
    tabulated, or (for `IC_cond`) in condensates.
- **Mean molecular weight:** at 1500 K and 1 bar it rises from 2.30 (0.1x) to
  13.4 (500x, gas).

## Regenerating the tables

The neutral tables come from `make_IC_FastChem.py`. Run it from the
repository root:

```
python chem_data/make_IC_FastChem.py /path/to/FastChem g     # -> chem_data/IC_g
python chem_data/make_IC_FastChem.py /path/to/FastChem cond  # -> chem_data/IC_cond
python chem_data/make_IC_FastChem.py /path/to/FastChem g 1x 10x   # selected metallicities
```

- **FastChem install:** the FastChem directory must contain the built
  `python/pyfastchem*.so` and the `input/logK/` species data.
- **Output directory:** set `MINI_CHEM_IC_OUT` to write somewhere other than
  `chem_data/IC_<mode>`.
- **Failures:** the script reports any grid point where FastChem didn't converge
  or didn't conserve elements, and exits non-zero if there are any.

The script doesn't produce the `_ion` tables. It uses FastChem's ion-free
species data (`logK_wo_ions.dat`). The ion tables were generated separately with
FastChem's ion-enabled species data.
