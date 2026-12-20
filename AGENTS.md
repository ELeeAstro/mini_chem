# AGENTS.md: guide to mini-chem for LLMs

> It's clear modern science is changing in operation, therefore this md file has been generated to help LLMs operate and alter this code with human guidance. I (Elsie) asked Claude to write this md file to help agents with correct operation and expectations

Read this before running or changing the code. [README.md](README.md) covers building, the namelist, coupling and citations. Where a document and the source disagree, the source is right: say so and fix the document.

## 1. What the code does

mini-chem is a small kinetic chemistry network for gas giant atmospheres. Net forward reaction tables replace most of the reactions of a full network, so NCHO needs only 13 species and 10 forward reactions, cheap enough for a GCM.

Each call is a box model: one cell, one time step, constant T and p. The host model (or `main.f90`) does the transport.

| Directory | Use |
|---|---|
| `src_mini_chem_dlsode` | recommended version, the only one with the H_ion network |
| `src_mini_chem_dvode`, `src_mini_chem_seulex` | alternative solvers |
| `src_mini_chem_dlsodes`, `_radau5`, `_rodas`, `_ros4` | experimental solvers |
| `src_mini_chem_photo` | experimental 1D column with photochemistry and Kzz diffusion |
| `chem_data` | networks (`_data`), species (`_sp`), net rate tables (`1x/` etc.), CE tables (`IC_g`, `IC_cond`), cross sections, stellar spectra |
| `outputs_*` | output and plotting scripts of each solver |
| `vulcan_benchmark_data` | VULCAN 0D NCHO runs used as the benchmark |
| `netrate_originals`, `netrate_contour_plots` | net rate tables in VULCAN format, plotting |
| `jacobian_conversion` | workspace for converting VULCAN Jacobians to Fortran |
| `T_p_Kzz_profiles` | input profile of the 1D photochemistry model |

"The 7 solvers" means the box-model directories, not photo.

Files in each solver directory:

| File | Content |
|---|---|
| `mini_ch_precision.f90` | `sp`, `dp` |
| `mini_ch_class.f90` | reaction and species types, constants, `locate`, `pchip_stencil`, `pchip_interp` |
| `mini_ch_read_reac_list.f90` | `read_react_list`: reads the network, species and net rate tables |
| `mini_ch_chem.f90` | `reaction_rates`, `reverse_reactions` (Keq from the NASA polynomials) |
| `mini_ch_ce_interp.f90` | `interp_ce_table`: CE VMRs and mean molecular weight from a table, standalone |
| `mini_ch_i_<solver>.f90` | main routine `mini_ch_<solver>`, `RHS_update`, analytic Jacobians |
| `main.f90` | box-model test program |
| `*.f` | the ODE solver, do not change |

Photo has `mini_ch_init.f90` in place of the reader, plus `mini_ch_actinic_flux.f90` and `vert_diff_*_mod.f90`.

## 2. Build and run

```
cd src_mini_chem_dlsode
make            # or: make debug
cd ..
./mini_chem_dlsode
```

- Run from the repository root. Paths in `mini_chem.nml` are relative to it, and the output goes to `outputs_<solver>/<solver>.txt`.
- **A run overwrites the output in `outputs_*/`.** The output files are not tracked by git. For tests, copy the repository to a temporary folder and run there.
- `make debug` is a clean build with bounds checks and floating point traps. `make release` is a clean release build. The makefiles have no module dependencies, so do not use `make -j`.
- The default case is 100000 steps of 60 s at 1500 K and 1e6 Pa, about 1 s.
- Every step is printed: cap the output (`| head -c`) or it stops when the terminal or pipe closes.
- The H_ion example is `mini_chem_H_ion.nml`. Copy it to `mini_chem.nml` to run it.
- Photo: `cd src_mini_chem_photo; make; cd ..; ./mini_chem_dlsode_photo`. The default 10000 steps take about 2 minutes and write about 380 MB.

## 3. Variables and units

cgs inside the modules, SI at the interface for T and p.

| Name | Meaning | Units |
|---|---|---|
| `T_in`, `P_in` | temperature, pressure at the interface | K, Pa |
| `t_end`, `t_step` | chemical time step | s |
| `VMR` | volume mixing ratio of each species, in the order of the `_sp` file, He last | - |
| `nd_atm` | gas number density, `P_in*10/(kb*T_in)` | cm-3 |
| `y` | VMR of the integrated species, `n_eq = n_sp - 1` (no He) | - |
| `re_f`, `re_r` | forward, reverse rate coefficients | cm3 s-1 (two body), cm6 s-1 (three body, low pressure) |
| `Keq` | equilibrium constant from the NASA polynomials | - |
| `dmu` | products - reactants | - |
| `P0` | standard state pressure, 1 bar | dyne cm-2 |
| `mu` | mean molecular weight from the CE table | g mol-1 |

| Network | `n_sp` | Species |
|---|---|---|
| HO | 6 | `chem_data/mini_chem_sp_HO.txt` |
| CHO | 10 | `chem_data/mini_chem_sp_CHO.txt` |
| NCHO | 13 | OH H2 H2O H CO CO2 O CH4 C2H2 NH3 N2 HCN He |
| H_ion | 5 | H2 H e H_m He (dlsode only) |

**The GCM tracers must be in the order of the `_sp` file.** The code stops if `n_sp` in the namelist does not match the file.

## 4. Theory

### Reactions

| Type | Rate | Data line |
|---|---|---|
| 2 | k = A T^B exp(-C/T) | `n_re, n_pr, A, B, C` |
| 3 | k = k0/(1 + k0 n/kinf), k0 and kinf in the type 2 form | `n_re, n_pr, A0, B0, C0, Ainf, Binf, Cinf` |
| 4 | net forward rate from a table in T and p | `n_re, n_pr, 'table file'` |
| 5 | photodissociation (photo only) | `n_re, n_pr, branch index` |

- The reverse rate is k_r = k_f/Keq (kb T/P0)^dmu, with Keq = exp(-(dH - T dS)/(R T)) from the NASA polynomials of the `_sp` file (low T below 1000 K).
- The rate equations count each listed species once. A coefficient of 2 is written as the species twice (`CH4, CH4`) with stoichiometric factors of 1. The reader stops on any other factor.
- Net rates are summed with the Kahan-Babushka-Neumaier compensated sum (`add_neumaier`).

### Tables

- Net rate tables (type 4) and the CE tables are interpolated with monotone PCHIP (Fritsch & Butland 1984 slopes), in log10 T and log10 p, on log10 of the rate or VMR. Along log p at each T node of the stencil first, then along log T.
- T and p are clamped to the table edges.
- The interpolant reproduces the table nodes exactly. Tests at table nodes do not see a change in the interpolation.
- The CE tables are described in [chem_data/IC_README.md](chem_data/IC_README.md). `interp_ce_table` matches the species by name when the names are passed, which is needed for HO and CHO with the NCHO tables.

### He and normalisation

All 7 solvers: on entry and exit `VMR = max(VMR/sum(VMR), 1e-30)`. Only the first `n_sp - 1` species are integrated, He is passive.

## 5. Numerics

| Solver | Method | rtol | atol | Jacobian |
|---|---|---|---|---|
| dlsode | BDF, `mf = 21` | 1e-3 | 1e-30 | analytic, full |
| dlsodes | BDF, sparse, `mf = 121` | 1e-3 | 1e-30 | analytic, column-wise, NCHO only |
| dvode | BDF, `mf = 21` | 1e-3 | 1e-30 | analytic, full |
| radau5 | implicit Runge-Kutta, order 5 | **1e-6** | 1e-30 | analytic, full |
| rodas | Rosenbrock 4(3) | 1e-3 | 1e-30 | analytic, full |
| ros4 | Rosenbrock 4 | 1e-3 | 1e-30 | analytic, full |
| seulex | extrapolation, linearly implicit Euler | 1e-3 | 1e-30 | analytic, full |
| photo | dlsode, `mf = 22` | 1e-3 | 1e-30 | finite difference |

| Item | Setting |
|---|---|
| Failed calls, LSODE family | continue at the step limit (`istate = -1`), restart every 50 calls (10 in dvode), stop on `istate < -1` or after 200 calls |
| Failed calls, radau5, rodas, ros4, seulex | retry from where the solver stopped, stop if a retry makes no progress or after 50 failures |
| On failure | a message, and the VMRs at the time reached (less than `t_end`) are returned |
| seulex | built with `-ffp-contract=off` (no fused multiply-add), as it is rounding sensitive |
| radau5 | rtol 1e-6. With 1e-3 O/H drifts over very long steps (2000 K, 1e6-1e7 Pa) |
| Photo splitting | half diffusion, chemistry with photolysis, half diffusion |
| Photo diffusion | `vert_diff_imp`, Crank-Nicolson, zero flux at the top, fixed CE VMR at the bottom |

Rules:

1. **Do not change `y` inside `RHS_update` or the Jacobians for good.** They scale `y` by `nd_atm` and back. Any other change alters the solver state.
2. **Keep the species order** of the `_sp` file in the Jacobians. The analytic Jacobians are written for HO, CHO and NCHO: a new network needs a new Jacobian, or `mf = 22`.
3. **Pass the full VMR array** (size `n_sp`, He included) to the solvers.
4. **Work arrays** follow the formulas in the solver headers (`LRW`, `LIW`, `LWORK`, `LIWORK`). Check them when the number of equations changes.
5. **Thread safety** has not been checked except in dlsode. `interp_ce_table` loads its table on the first call without a lock.

## 6. Coding style

Follow the code that is already there.

- Fortran 2008, free form, two space indent, `implicit none`, `real(dp)` and `_dp` on every constant.
- Short comments that label the next step, with units and the reference where useful:

```fortran
!! Find the number density of the atmosphere
P_cgs = P_in * 10.0_dp   ! Convert pascal to dyne cm-2

!! Reverse rate from detailed balance
re_r(i) = re_f(i)/Keq(i) * ((kb * T)/P0)**(re(i)%dmu)
```

- `!!` labels a routine or a step. `!` gives units, a reference or a short note at the end of a line. No banners (`! ====`, `! ----`).
- Do not put explanations, derivations, test results, dates or the history of a change in the source.
- Leave the author's own notes as they are. Keep commented-out alternatives (precision kinds, `check_con` calls).
- British spelling. No one-off helper routines or extra layers of abstraction.
- **Each directory stands alone.** There is no shared module. If a file or routine appears in several directories, make the same change in all of them and keep the copies identical.
- Every physical constant and fit needs a source. Do not add values from memory: ask, or give the reference.

Identical files, check with `md5`:

| File | Same in |
|---|---|
| `mini_ch_precision.f90`, `mini_ch_ce_interp.f90` | all 8 |
| `mini_ch_class.f90`, `mini_ch_chem.f90`, `mini_ch_read_reac_list.f90` | the 7 solvers (photo has its own) |
| `decsol.f`, `dc_decsol.f` | radau5, rodas, ros4, seulex |
| `dlsode.f` | dlsode, photo |
| `main.f90` | the 7 solvers, apart from the solver name and the method comment |

`RHS_update` and the analytic Jacobians have the same body in every solver. Only the argument lists differ, as each solver needs, and dlsode adds the H_ion electron relaxation.

## 7. How to change the code

1. Say what you plan to change and why. **Physics changes need approval from the user first.**
2. Try it in a copy, starting with dlsode.
3. Make the same change in every directory it applies to.
4. Test (below) and report what changed in numbers, including what got worse.
5. Update `README.md` and this file if an interface, process or limit changed.
6. Commit only when asked. Do not push unless asked.

### Tests

| Check | Expect |
|---|---|
| `make debug` in every directory, about 200 steps of the default case | no traps |
| Default case, all 7 solvers | no failure messages, VMR sum 1, solvers agree within about 2e-4 dex |
| Change meant to have no effect | byte-identical `outputs_*/*.txt` |
| VULCAN benchmark (18 cases in `vulcan_benchmark_data`, start from H2, H2O, CH4, NH3, step to the VULCAN output times) | final state within about 0.006 dex for the 8 main species |
| Element ratios C/H, O/H, N/H | conserved |

The VULCAN cases are at table nodes (1000, 1500, 2000 K, whole decades of p). Test the interpolation off the nodes as well.

## 8. Known limits and open problems

Tell the user if their question depends on one of these.

| Where | Problem |
|---|---|
| Low T | errors below about 300 K, limit T to 300.1 K |
| seulex | does not finish 5 of the 18 VULCAN cases (1000 K 1e6 and 1e8, 1500 K 1e8, 2000 K 1e3 and 1e6 dyne cm-2), with or without `-ffp-contract=off`. It stalls with no failure message |
| radau5 | needs rtol 1e-6, slower than the others |
| dlsodes | NCHO only (no sparse Jacobian for HO, CHO) |
| H_ion | dlsode only. `tau_e` (1000 s) is illustrative, not calibrated |
| Photo vs VULCAN (HD 189733b) | CH4 and NH3 5-6 dex off above 1e-3 bar. Direct beam only (Rayleigh as extinction, no scattering), fixed `mu_z` = 0.67, Rayleigh fits used down to 0.1 nm |
| Photo | T-p-Kzz file, gravity, `mu_z` and wavelength grid are hardcoded in `main.f90`. `vert_diff_exp` is not conservative and is not used |
| `chem_data/mini_chem_sp_H_ion.txt` | cites `H_ion_sources.md`, which is not in the repository |
| `_ion` CE tables | not made by `make_IC_FastChem.py` |
| Threads | only dlsode has been made threadsafe |

## 9. Working with the user

- The user is the scientist and makes the physics decisions. Give a recommendation with the reason and the size of the effect.
- Separate what was measured in a run, what was derived, and what is a guess.
- Do not invent references, constants or test results. If a run failed or was not done, say so.
- Keep answers short and in plain language, with units.
