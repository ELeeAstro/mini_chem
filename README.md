# mini-chem

mini-chem is a thermochemical kinetics network for gas giant atmospheres, pared down from large chemical networks with 'net forward reaction tables'. The NCHO network has only 13 species and 10 forward reactions (20 with the reverse reactions), so it is cheap to couple to 3D GCMs and other 1D or 2D kinetic models.

The code is under active development, please report bugs or improvements you find.

Dev note: the code can give errors for T < 300 K, limit T to 300.1 K as a quick fix. We are working on a solution.

Papers describing the mini-chem method:

- Tsai et al. (2022), A Mini-Chemical Scheme with Net Reactions for 3D GCMs I.: Thermochemical Kinetics, A&A 664, A82, arXiv:2204.04201
- Lee et al. (2023), A Mini-Chemical Scheme with Net Reactions for 3D GCMs II.: 3D thermochemical modelling of WASP-39b and HD 189733b, A&A 672, A110, arXiv:2302.09525

[AGENTS.md](AGENTS.md) is a guide for LLM coding agents, with the theory, numerics, coding style and known problems in one place.

## Solvers

| Directory | ODE solver | Status |
|---|---|---|
| `src_mini_chem_dlsode` | DLSODE, BDF | recommended, usually fastest, the only one with the H_ion network |
| `src_mini_chem_dvode` | DVODE, BDF | alternative |
| `src_mini_chem_seulex` | SEULEX, extrapolation | alternative |
| `src_mini_chem_dlsodes` | DLSODES, sparse BDF | experimental, NCHO only |
| `src_mini_chem_radau5` | RADAU5, implicit Runge-Kutta | experimental, rtol = 1e-6 (1e-3 in the others), as with 1e-3 it does not conserve oxygen over very long time steps |
| `src_mini_chem_rodas` | RODAS, Rosenbrock | experimental |
| `src_mini_chem_ros4` | ROS4, Rosenbrock | experimental |
| `src_mini_chem_photo` | DLSODE | experimental 1D column with photochemistry and Kzz diffusion |

- Each directory is self-contained and builds on its own, so shared routines are duplicated between them.
- Only dlsode has been checked for thread safety. Use the others in non-OpenMP codes, MPI only codes should be fine.
- seulex is built with `-ffp-contract=off`, as it is rounding sensitive. It does not finish some of the VULCAN benchmark cases (see [AGENTS.md](AGENTS.md)).

## Method

| Item | Treatment |
|---|---|
| Networks | HO, CHO, NCHO and H_ion (dlsode only) |
| Reactions | two body (type 2), three body (type 3), net forward rate tables (type 4), photodissociation (type 5, photo only) |
| Reverse rates | detailed balance, with the equilibrium constant from the NASA polynomials of the `_sp` file |
| Tables | net rate tables and CE tables interpolated with monotone PCHIP (Fritsch & Butland 1984 slopes) in log10 T and log10 p, clamped to the table edges |
| Summation | [Kahan-Babushka-Neumaier](https://en.wikipedia.org/wiki/Kahan_summation_algorithm) compensated sum of the rates of each species |
| He | passive, not integrated |

- The PCHIP interpolant and its slope are continuous, it does not overshoot the table values, and it reproduces the table nodes exactly.
- The compensated sum is slower than [pairwise summation](https://en.wikipedia.org/wiki/Pairwise_summation) (used in previous versions) for short time steps, but more accurate, and faster for long time steps. The [FRECKLL](https://ui.adsabs.harvard.edu/abs/2022arXiv220911203A/abstract) kinetic code sees the same, and uses 'distillation' to reduce the condition number. Naive summation usually gives the wrong answer.

## Requirements

- gfortran and make. Other compilers are not yet tested.
- Python 3 with numpy and matplotlib for the plotting scripts

## Running the test case

From the repository root:

```
cd src_mini_chem_dlsode
make
cd ..
./mini_chem_dlsode
```

- Run from the repository root, as the paths in `mini_chem.nml` are relative to it.
- `make` builds with release flags, `make debug` does a clean build with bounds checks and floating point traps, `make release` a clean release build and `make clean` removes the build.
- The makefiles do not list module dependencies, so run `make clean` after changing the source, and do not use `make -j`.
- Each box-model executable writes `outputs_<solver>/<solver>.txt`, one row per step: step, time [s], VMR of each species. The output files are not tracked by git.
- The H_ion example is `mini_chem_H_ion.nml`, copy it to `mini_chem.nml` to run it.

## mini_chem.nml

`&mini_chem`, the simulation set up:

| Name | Meaning |
|---|---|
| `network` | 'HO', 'CHO', 'NCHO' or 'H_ion' (dlsode only). dlsodes supports NCHO only |
| `T_in`, `P_in` | temperature [K], pressure [Pa] |
| `t_step`, `n_step` | time step [s], number of steps |
| `n_sp` | number of species, He included (NCHO = 13, CHO = 10, HO = 6, H_ion = 5). The code stops if it does not match the `_sp` file |
| `data_file`, `sp_file` | the `_data` and `_sp` files of the network |
| `net_dir`, `met` | directory and metallicity label of the net rate tables (e.g. 'chem_data/1x/', '1x') |

`&mini_chem_VMR`, the initial conditions:

| Name | Meaning |
|---|---|
| `CE_IC` | .True.: interpolate the CE table `IC_file` to T_in and P_in |
| `IC_file` | CE table, usually in `chem_data/IC_g` or `chem_data/IC_cond` |
| `VMR_IC` | initial VMRs in the order of the `_sp` file, used when `CE_IC` is .False. They are renormalised to sum to 1 |

`&mini_chem_photo` is read by `src_mini_chem_photo` (below).

## Photochemistry (src_mini_chem_photo)

An experimental 1D column: DLSODE chemistry with photodissociation (NCHO_photo network), direct beam actinic flux and implicit Kzz diffusion, Strang split in each time step.

- Build with `make` in the directory and run `./mini_chem_dlsode_photo` from the repository root.
- It reads `&mini_chem_photo` in `mini_chem.nml`: nlay, t_step, n_step, n_sp, data_file, sp_file, net_dir, met, IC_file, stellar_file, Rs (stellar radius [R_sun]) and sm_ax (semi-major axis [au]).
- The initial condition is always chemical equilibrium from IC_file.
- Hardcoded in `main.f90`: the T-p-Kzz profile (`T_p_Kzz_profiles/atm_HD189_Kzz.txt`), gravity (21.4 m s-2), the zenith angle cosine (0.67) and the 0.1-300 nm wavelength grid.
- Cross sections and branching ratios are read from `chem_data/ph_xsecs`, the stellar spectrum from `chem_data/stellar`.
- Rayleigh scattering is treated as extinction only, there is no scattered radiation field.

## Other directories

| Directory | Content |
|---|---|
| `outputs_*` | output and plotting scripts of each solver |
| `chem_data` | network and species files, net rate tables, CE tables, cross sections and stellar spectra |
| `vulcan_benchmark_data` | VULCAN 0D NCHO benchmark runs |
| `T_p_Kzz_profiles` | T, p and Kzz profiles for the 1D photochemistry model (currently HD 189733b) |
| `jacobian_conversion` | workspace for converting VULCAN Jacobians to Fortran, usually done by hand. E-mail if a new Jacobian is needed |
| `netrate_contour_plots` | contour plots of the net rate tables |
| `netrate_originals` | net rate tables in VULCAN format for different metallicities and C/O, with the script to reformat them |

`outputs_*`:

- `plot_outputs.py` plots the time evolution, `comp_to_vulcan.py` compares it with a VULCAN 0D case from `vulcan_benchmark_data` (edit the file name and `ivmr` in the script).
- `outputs_photo` holds the 1D output (`dlsode.txt`, `T_p_Kzz.txt`) and VULCAN HD 189733b runs with and without photochemistry (`HD189_photo.vul`, `HD189_nphoto.vul`). Run `make_mix_table.py` to write `HD189_photo.txt`, then `comp_to_vulcan_photo.py` to compare the final profile with VULCAN.
- Run the scripts from inside the outputs directory.

`chem_data`:

- `_sp`: species data (molecular weight, photodissociation threshold, NASA polynomials). `_data`: the reaction network, its header documents the reaction types. `1x`, `10x` etc.: net rate tables for that metallicity.
- `IC_g` (gas only) and `IC_cond` (local equilibrium condensation without rainout): FastChem CE tables with Lodders (2019) abundances, NCHO and H_ion tables at seven metallicities, used for initial conditions. See [chem_data/IC_README.md](chem_data/IC_README.md) for the composition, format, checks and how to make them again.
- `ph_xsecs`, `stellar`: cross sections, branching ratios and stellar spectra for `src_mini_chem_photo`.

`vulcan_benchmark_data`: VULCAN 0D NCHO runs (solar metallicity, no He) at T = 1000, 1500 and 2000 K and log10 p = 3-8 (p in dyne cm-2), as VULCAN pickle (.vul) files. They start from H2, H2O, CH4 and NH3 and run to about 1e18 s.

## Coupling to a host model

`main.f90` in each directory shows the interface. Copy the `mini_ch_*.f90` and solver files into the host model (`main.f90` is not needed) and call three routines:

```fortran
use mini_ch_class, only : g_sp
use mini_ch_read_reac_list, only : read_react_list
use mini_ch_ce_interp, only : interp_ce_table
use mini_ch_i_dlsode, only : mini_ch_dlsode

!! Once, before the first call
call read_react_list(data_file, sp_file, net_dir, met)

!! CE VMRs and mean molecular weight [g mol-1], e.g. for initial conditions
call interp_ce_table(n_sp, T_in, P_in, VMR(:), mu, IC_file, g_sp(:)%c)

!! Each cell, each chemical time step
do i
  do j
    do k
      call mini_ch_dlsode(T(i,j,k), P(i,j,k), t_step, q(i,j,k,:), network)
    end do
  end do
end do
```

- `read_react_list` reads the network, species and net rate tables. Call it once.
- `interp_ce_table` is useful for initial conditions, a CE scheme, or to fall back to CE where mini-chem fails. The optional last argument gives the network species names (`g_sp(:)%c`, set by `read_react_list`): each VMR is then taken from the table column with the same name, and the code stops if a species is missing. Pass it whenever the network species are not the first `n_sp` table columns in order (e.g. CHO or HO with the NCHO tables). Without it the columns are used in order.
- `interp_ce_table` reads its table on the first call and keeps it, it reads it again if a different file name is passed.
- The file name arguments of both are `character(len=200)`, pass `character(len=200)` variables.
- `mini_ch_dlsode` takes T [K], p [Pa], the chemical time step [s], the VMRs and the network name. It is usually not called every dynamical time step: if it is called every second step, t_step = 2*t_hydro.
- The last dimension of `q` has size `n_sp` (13 for NCHO).

**The GCM tracers must be in the order of the `_sp` file**, i.e. OH first and He last for NCHO.

- He is passive: it is passed in but not integrated. Always pass the full VMR array of size `n_sp`, He included.
- All solvers renormalise the VMRs to sum to 1 and floor them at 1e-30 on entry and exit, and integrate the first `n_sp - 1` species.
- If the solver fails, the routine prints a message and returns the VMRs at the time it reached (less than t_step), so check for these messages.

For H_ion, `mini_ch_dlsode` takes two optional arguments, `vmr_e_eq` and `vmr_hm_eq`, the equilibrium electron and H- VMRs. With them the electron VMR relaxes towards `vmr_e_eq + vmr_hm_eq - VMR(H-)` on a time scale `tau_e` (1000 s, set in `mini_ch_i_dlsode.f90`):

```fortran
call mini_ch_dlsode(T_in, P_in, t_step, VMR(:), network, vmr_e_eq, vmr_hm_eq)
```

## Future updates

- Mini-photochemistry, in development in `src_mini_chem_photo`.
- Better detection of equilibrium.
