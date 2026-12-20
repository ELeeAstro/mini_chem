# Mini-chem

NOTE: This code is in active development and aims to have continual improvements to stability and speed, please report bugs or improvements you find.

Dev note: Code can produce errors for low T < 300 K, recommend limiting T to 300.1 K as a quick fix. We are working on a solution.

## Thermochemical miniature kinetics chemistry module

Mini-chem is a kinetic chemistry network solver primarily for gas giant atmospheric modelling, pared down from the large chemical networks.
This makes use of 'net forward reaction tables', which reduce the number of reactions and species required to be evolved in the ODE solvers significantly.
Mini-chem's NCHO network currently consists of only 13 species with 10 forward reactions (for 20 total including reversed reactions), making it a lightweight and easy to couple network to large scale 3D GCM models, or other models of interest (such as 1D or 2D kinetic modelling efforts).

These are the papers describing mini-chem methods so far: \
Tsai et al. (2022) - A Mini-Chemical Scheme with Net Reactions for 3D GCMs I.: Thermochemical Kinetics - A&A Volume 664, id.A82, 16 pp. - arXiv:2204.04201 \
Lee et al. (2023) - A Mini-Chemical Scheme with Net Reactions for 3D GCMs II.: 3D thermochemical modelling of WASP-39b and HD 189733b - A&A Volume 672, id.A110, 13 pp. - arXiv: arXiv:2302.09525

This repository contains the standalone version of mini-chem, containing the source code and testing modules for users to use for their own purposes.

The src_mini_chem_dlsode is the recommended version (and typically fastest) for most purposes, and the only one that supports the H_ion network.
The src_mini_chem_seulex and src_mini_chem_dvode contain seulex and dvode solver standalone variants as an alternative. 
These haven't been checked for threadsafe yet, so only use for non-OpenMP applications, MPI only codes should be ok.

Other directories are currently experimental. Each src_mini_chem_* directory is self-contained and builds on its own, so shared routines are duplicated between them.

Rate tables (net forward reactions, type 4) and the chemical-equilibrium tables are interpolated with monotone piecewise cubic Hermite interpolation (PCHIP, Fritsch & Butland slopes) in log10 T and log10 P.
The interpolant and its slope are continuous, it does not overshoot the table values, and it reproduces the table nodes exactly.
Outside the table range T and P are clamped to the table edges.

All codes use the [Kahan-Babushka-Neumaier](https://en.wikipedia.org/wiki/Kahan_summation_algorithm) compensated sum algorithm to calculate the sum of the forward and backward rates of each species.
This is generally slower than the (in previous versions) [Pairwise Summation](https://en.wikipedia.org/wiki/Pairwise_summation) method for small timesteps, but is more accurate and actually faster when longer timesteps are considered.
This behavior is also seen in the [FRECKLL](https://ui.adsabs.harvard.edu/abs/2022arXiv220911203A/abstract) kinetic code, which uses a 'distillation' technique to reduce the condition number.
Naive summation typically produces the wrong answer, showing the importance of considering more accurate summation methods.

All source code has been tested with the gcc (gfortran), other compilers are under testing.

## mini_chem.nml

### mini_chem

The namelist that describes the simulation set up:

1. network - 'HO', 'CHO', 'NCHO' or 'H_ion' (dlsode only; see mini_chem_H_ion.nml). dlsodes supports NCHO only.
2. T_in - input temperature [K]
3. P_in - input pressure [Pa]
4. t_step - timestep [s]
5. n_step - number of steps
6. n_sp - number of species, including He (NCHO = 13, CHO = 10, HO = 6, H_ion = 5). It must match the _sp file; the code stops if it doesn't.
7. data_file - path to _data file
8. sp_file - path to _sp file
9. net_dir - path to net reaction files (e.g. 'chem_data/1x/')
10. met - metallicity label of the net reaction tables (e.g. '1x')

### mini_chem_VMR

1. CE_IC - True or False, interpolate T_in and P_in to CE table in IC file for each mini-chem species.
2. IC_file - Location of initial condition CE file (typically in chem_data/IC_g or chem_data/IC_cond).
3. VMR_IC - initial VMR of each species (in the species order of the _sp file), used when CE_IC is False. The initial VMRs are renormalised to sum to 1.

## Directories

### src_mini_chem_dlsode

Contains a standalone version using the dlsode ODE solver (recommended).

### src_mini_chem_dvode

Contains a standalone version using the dvode ODE solver (alternative).

### src_mini_chem_dlsodes

Contains a standalone version using the dlsodes ODE solver (experimental).

### src_mini_chem_seulex

Contains a standalone version using the seulex ODE solver (alternative).

### src_mini_chem_radau5

Contains a standalone version using the radau5 ODE solver (experimental). It uses rtol = 1e-6 (1e-3 in the other solvers), since with 1e-3 it does not conserve oxygen over very long time steps.

### src_mini_chem_rodas

Contains a standalone version using the rodas ODE solver (experimental).

### src_mini_chem_ros4

Contains a standalone version using the ros4 ODE solver (experimental).

### src_mini_chem_photo

An experimental 1D column model: DLSODE chemistry with photodissociation (NCHO_photo network), direct-beam actinic flux, and implicit Kzz vertical diffusion, Strang split each time step.
Build with make in the directory and run ./mini_chem_dlsode_photo from the repository root. It reads the &mini_chem_photo namelist in mini_chem.nml:
nlay, t_step, n_step, n_sp, data_file, sp_file, net_dir, met, IC_file, stellar_file, Rs (stellar radius [R_sun]) and sm_ax (semi-major axis [au]).
The initial condition is always chemical equilibrium from IC_file.
Some inputs are currently hardcoded in main.f90: the T-p-Kzz profile (T_p_Kzz_profiles/atm_HD189_Kzz.txt), gravity (21.4 m s-2), the zenith-angle cosine (0.67) and the 0.1-300 nm wavelength grid.
Photolysis cross sections and branching ratios are read from chem_data/ph_xsecs and the stellar spectrum from chem_data/stellar.
Rayleigh scattering is treated as extinction only (no scattered radiation field).

### outputs_*

Contains the outputs and plotting scripts for the 0D test code. Each box-model executable writes outputs_<solver>/<solver>.txt (one row per step: step, time [s], VMR of each species).
plot_outputs.py plots the time evolution, and comp_to_vulcan.py compares it with a VULCAN 0D case from vulcan_benchmark_data (edit the file name and ivmr in the script).
The output .txt files are not tracked by git.

outputs_photo holds the 1D photochemistry output (dlsode.txt, T_p_Kzz.txt) and VULCAN HD 189733b runs with and without photochemistry (HD189_photo.vul, HD189_nphoto.vul).
Run make_mix_table.py first to write HD189_photo.txt, then comp_to_vulcan_photo.py to compare the final mini-chem profile with VULCAN.
Run the scripts from inside the outputs directory.

### chem_data

Mini-chem formatted data files for each network: _sp contains the species data (molecular weight, photodissociation threshold, NASA polynomials), _data contains the reaction network (its header documents the reaction types), and the 1x, 10x etc. directories contain the net rate tables in mini-chem format for that metallicity.
ph_xsecs contains the photodissociation cross sections and branching ratios, and stellar the stellar spectra used by src_mini_chem_photo.
Chemical equilibrium tables calculated using FastChem for use in the ce interpolation routine, typically used for initial conditions in the GCM, are in `chem_data/IC_g` (gas only)
and `chem_data/IC_cond` (local equilibrium condensation without rainout).
Both use Lodders (2019) abundances and include ion-free NCHO and ion-enabled
H_ion tables at seven metallicities; see [the IC table guide](chem_data/IC_README.md)
for composition, format, validation and reproduction.

### jacobian_conversion

A workspace for converting the Jacobian from VULCAN python to the fortran format - typically is required to be done manually. Feel free to e-mail if new Jacobians are required.

### netrate_contour_plots

Contains python code to produce contour plots of the net forward reaction rate tables.

### netrate_originals

Original VULCAN formatted data for each kinetic network net reaction tables for different metallicity and C/O ratio - typically reformatted using the provided python script.

### vulcan_benchmark_data
 
VULCAN 0D NCHO benchmark runs (solar metallicity, no He) at T = 1000, 1500 and 2000 K and log10 P = 3-8 (P in dyne cm-2), stored as VULCAN pickle (.vul) files.
They start from H2, H2O, CH4 and NH3 and run to about 1e18 s.

### T_p_Kzz_profiles

Temperature, pressure and Kzz profiles for the 1D photochemistry model (currently HD 189733b).

## Future updates

Mini-photochemistry: in development in src_mini_chem_photo (experimental). \
Improve equilibrium condition detection.

## Compiling

The fortran code can be compiled by altering the makefiles in each src_ directory. 
'make' builds with release flags, 'make debug' does a clean build with debug and runtime-check flags, and 'make release' does a clean release build.
The executable is then in the main directory (e.g. ./mini_chem_dlsode) and must be run from there, since paths in mini_chem.nml are relative to it.
Compiled code can be removed by entering 'make clean'.
The makefiles don't list module dependencies, so clean and recompile if any changes to the source code are made, and don't use make -j.


## Coupling guide to GCM and other models

The main.f90 file in each src directory gives an idea of how to interface with mini-chem. Copy the mini_*.f90 and integrator source files into your GCM compilation systems (main.f90 is not needed), then use the mini_ch_ce_interp, mini_ch_i_* and mini_ch_read_reac_list modules in your GCM physics routine (see main.f90 for example of this).
Typically, three main subroutines are called for mini-chem operation.

call interp_ce_table(n_sp, T_in, P_in, VMR_IC(:), mu, IC_file, g_sp(:)%c)

This takes in a table file and interpolates the T and P to find the VMR and molecular weight [g mol-1] at that temperature and pressure. This is useful for initial conditions, or running a CE scheme or forcing ce if mini-chem fails at certain points.
The optional last argument gives the network species names (g_sp(:)%c, available after read_react_list); each VMR is then taken from the table column of the same name, and the code stops if a species is missing from the table. Pass it whenever the network species are not exactly the first n_sp table columns in order (e.g. CHO or HO with the NCHO IC tables). Without it, the table columns are used in order.

call read_react_list(data_file, sp_file, net_dir, met)

Reads the reaction list network (see namelist file for examples) - basically set these file paths inside the GCM and call this routine (only) once before the first mini-chem call.
The file-name arguments of read_react_list and interp_ce_table are declared character(len=200), so pass character(len=200) variables.
interp_ce_table reads its table on the first call and keeps it; only the dlsode version reloads it if a different file name is passed.

call mini_ch_dlsode(T_in, P_in, t_step, VMR(:), network)

Is the main mini-chem call, takes in a temperature [K], pressure [Pa], time step and current VMR values and network (e.g. 'NCHO'). Call this routine for each GCM cell to perform the kinetic chemistry for that cell. This is usually not called every timestep, but every X times (e.g. 1 hour timesteps or whatever is best for your simulation). The time-step passed to the routine is then the `chemical time-step' for the simulation. For example, if mini-chem is called every second hydrodynamical timestep, then t_step = t_hydro*2.

NOTE: GCM tracers must be in the same order as the _sp file!! i.e. OH must be the first tracer (or passed into mini-chem in VMR index 1 and He the last tracer.)
Helium is assumed to be a passive tracer, so is passed to the routine but is not integrated. Always pass the full VMR array of size n_sp (He included).
All solvers handle the species the same way: they renormalise the VMRs to sum to 1 and floor them at 1e-30 on entry and exit, and integrate the first n_sp - 1 species, keeping He fixed.
If the solver fails, the routine prints a message and returns the VMRs at the time it reached (less than t_step), so check for such messages.

So you would call mini-chem for a 3D structure like: 

do i \
  do j \
    do k \
      call mini_ch_dlsode(T(i,j,k), P(i,j,k), t_step, q(i,j,k,:), network) \
    end do \
  end do \
end do 

where the last dimension of q is size 13 and is the GCM tracer representing the chemical species VMR in mini-chem.

For the H_ion network, mini_ch_dlsode takes two optional arguments, vmr_e_eq and vmr_hm_eq: equilibrium electron and H- VMRs. With them, the electron VMR relaxes towards vmr_e_eq + vmr_hm_eq - VMR(H-) on a time scale tau_e (1000 s, set in mini_ch_i_dlsode.f90), e.g. call mini_ch_dlsode(T_in, P_in, t_step, VMR(:), network, vmr_e_eq, vmr_hm_eq).
