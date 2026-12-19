"""Generate the chemical-equilibrium IC tables in chem_data/IC_g and IC_cond.

All elements take the Lodders (2019) present-day solar-system abundances
(Lodders 2019, arXiv:1912.00844, Table 8, "Solar System Present,
log(X/H)+12"), the composition used for the mini-chem net-reaction tables
(C/H = 2.95e-4, N/H = 7.08e-5, O/H = 5.37e-4, He/H = 0.0839). Every element
except H and He is scaled by the metallicity factor.

  g    : gas phase only                       -> chem_data/IC_g
  cond : local equilibrium condensation       -> chem_data/IC_cond
         (VMRs are relative to the gas, condensed material removed)

Usage (from the repository root):
    python chem_data/make_IC_FastChem.py /path/to/FastChem g|cond [met ...]

The FastChem directory must contain python/pyfastchem*.so and the LOGK_FILE
and LOGK_COND_FILE species data. Without met arguments all metallicities in
MET are generated. Set MINI_CHEM_IC_OUT to write to another directory.
Output: <dir>/mini_chem_IC_FastChem_<met>.txt
"""
import os
import sys
import tempfile

import numpy as np

# log10 abundances (H = 12): Lodders (2019) Table 8, present-day solar system
LODDERS2019 = {
    'H': 12.0, 'He': 10.924, 'Li': 3.27, 'Be': 1.31, 'B': 2.77, 'C': 8.47,
    'N': 7.85, 'O': 8.73, 'F': 4.61, 'Ne': 8.15, 'Na': 6.27, 'Mg': 7.52,
    'Al': 6.42, 'Si': 7.51, 'P': 5.43, 'S': 7.15, 'Cl': 5.23, 'Ar': 6.5,
    'K': 5.07, 'Ca': 6.27, 'Sc': 3.04, 'Ti': 4.9, 'V': 3.95, 'Cr': 5.63,
    'Mn': 5.47, 'Fe': 7.45, 'Co': 4.86, 'Ni': 6.2, 'Cu': 4.24, 'Zn': 4.61,
    'Ga': 3.07, 'Ge': 3.59, 'As': 2.29, 'Se': 3.34, 'Br': 2.6, 'Kr': 3.22,
    'Rb': 2.36, 'Sr': 2.88, 'Y': 2.15, 'Zr': 2.55, 'Nb': 1.4, 'Mo': 1.92,
    'Ru': 1.77, 'Rh': 1.04, 'Pd': 1.65, 'Ag': 1.21, 'Cd': 1.71, 'In': 0.76,
    'Sn': 2.07, 'Sb': 1.06, 'Te': 2.18, 'I': 1.71, 'Xe': 2.25, 'Cs': 1.08,
    'Ba': 2.17, 'La': 1.17, 'Ce': 1.58, 'Pr': 0.75, 'Nd': 1.45, 'Sm': 0.94,
    'Eu': 0.51, 'Gd': 1.05, 'Tb': 0.31, 'Dy': 1.12, 'Ho': 0.46, 'Er': 0.92,
    'Tm': 0.11, 'Yb': 0.91, 'Lu': 0.09, 'Hf': 0.7, 'Ta': -0.16, 'W': 0.67,
    'Re': 0.23, 'Os': 1.33, 'Ir': 1.31, 'Pt': 1.6, 'Au': 0.8, 'Hg': 1.08,
    'Tl': 0.76, 'Pb': 2.03, 'Bi': 0.66, 'Th': 0.04, 'U': -0.54,
}

NOT_SCALED = ('H', 'He')

# FastChem species data (relative to the FastChem input/ directory)
LOGK_FILE = 'logK/logK_wo_ions.dat'
LOGK_COND_FILE = 'logK/logK_condensates.dat'

MET = {'01x': 0.1, '1x': 1.0, '3x': 3.0, '5x': 5.0, '10x': 10.0,
       '100x': 100.0, '500x': 500.0}

# mini-chem species (table column order) -> FastChem species symbol
SPECIES = [('OH', 'H1O1'), ('H2', 'H2'), ('H2O', 'H2O1'), ('H', 'H'),
           ('CO', 'C1O1'), ('CO2', 'C1O2'), ('O', 'O'), ('CH4', 'C1H4'),
           ('C2H2', 'C2H2'), ('NH3', 'H3N1'), ('N2', 'N2'),
           ('HCN', 'C1H1N1_hcn'), ('He', 'He')]

# T-p grid of the tables (T in K, p in bar)
T_GRID = [100 + 25*i for i in range(237)]
P_GRID = ('1e-08 2.1877616239e-08 4.6773514129e-08 1e-07 2.1877616239e-07 '
          '4.6773514129e-07 1e-06 2.1877616239e-06 4.6773514129e-06 1e-05 '
          '2.1877616239e-05 4.6773514129e-05 0.0001 0.00021877616239 '
          '0.00046773514129 0.001 0.0021877616239 0.0046773514129 0.01 '
          '0.021877616239 0.046773514129 0.1 0.21877616239 0.46773514129 1 '
          '2.1379620895 4.5708818961 10 21.379620895 45.708818961 100 '
          '213.79620895 457.08818961 1000').split()

KB = 1.380649e-16  # erg K-1


def make_table(pyfastchem, fc_input, mode, met_label, out_dir):
    met = MET[met_label]
    with tempfile.TemporaryDirectory() as tmp:
        abund_file = os.path.join(tmp, 'abund.dat')
        with open(abund_file, 'w') as f:
            f.write(f'# Lodders (2019) present-day solar system, {met_label} metals\n')
            for el, val in LODDERS2019.items():
                if el not in NOT_SCALED:
                    val += np.log10(met)
                f.write(f'{el} {val:.6f}\n')
        logk = os.path.join(fc_input, LOGK_FILE)
        if mode == 'cond':
            fc = pyfastchem.FastChem(abund_file, logk,
                                     os.path.join(fc_input, LOGK_COND_FILE), 0)
        else:
            fc = pyfastchem.FastChem(abund_file, logk, 0)

    idx = [fc.getGasSpeciesIndex(sym) for _, sym in SPECIES]
    if any(i == pyfastchem.FASTCHEM_UNKNOWN_SPECIES for i in idx):
        raise RuntimeError('FastChem species missing: ' +
                           str([s for (s, _), i in zip(SPECIES, idx)
                                if i == pyfastchem.FASTCHEM_UNKNOWN_SPECIES]))

    p_bar = np.array([float(p) for p in P_GRID])
    T, P = np.meshgrid(np.array(T_GRID, float), p_bar, indexing='ij')  # T outer, p inner
    T, P = T.ravel(), P.ravel()

    fc_in = pyfastchem.FastChemInput()
    fc_out = pyfastchem.FastChemOutput()
    fc_in.temperature = T
    fc_in.pressure = P
    if mode == 'cond':
        fc_in.equilibrium_condensation = True
        fc_in.rainout_condensation = False
    flag = fc.calcDensities(fc_in, fc_out)

    nd = np.array(fc_out.number_densities)
    mu = np.array(fc_out.mean_molecular_weight)
    flags = np.array(fc_out.fastchem_flag)
    conserved = np.array(fc_out.element_conserved)
    bad = (flags != pyfastchem.FASTCHEM_SUCCESS) | (conserved.min(axis=1) != 1)
    if flag != pyfastchem.FASTCHEM_SUCCESS or bad.any():
        for k in np.where(bad)[0][:10]:
            print(f'  {met_label}: T={T[k]:.0f} K p={P[k]:.3g} bar flag='
                  f'{pyfastchem.FASTCHEM_MSG[flags[k]]}')
        print(f'  {met_label}: {bad.sum()} of {bad.size} points not converged/conserved')

    n_tot = P*1e6/(KB*T)
    vmr = nd[:, idx]/n_tot[:, None]

    out = os.path.join(out_dir, f'mini_chem_IC_FastChem_{met_label}.txt')
    with open(out, 'w') as f:
        f.write(f'{len(T_GRID)} {len(P_GRID)} {T.size} {len(SPECIES)}\n')
        f.write(' '.join(s for s, _ in SPECIES) + '\n')
        f.write(' '.join(str(t) for t in T_GRID) + '\n')
        f.write(' '.join(P_GRID) + '\n')
        for k in range(T.size):
            f.write(' '.join(f'{v:.15e}' for v in (mu[k], *vmr[k])) + '\n')
    print(f'wrote {out}  (min sum of mini-chem VMRs {vmr.sum(axis=1).min():.6f})')
    return bad.sum()


def main():
    if len(sys.argv) < 3 or sys.argv[2] not in ('g', 'cond'):
        sys.exit(__doc__)
    fastchem_dir = os.path.abspath(sys.argv[1])
    mode = sys.argv[2]
    mets = sys.argv[3:] or list(MET)
    sys.path.insert(0, os.path.join(fastchem_dir, 'python'))
    import pyfastchem
    fc_input = os.path.join(fastchem_dir, 'input')
    out_dir = os.environ.get('MINI_CHEM_IC_OUT',
                             os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                          'IC_' + mode))
    n_bad = sum(make_table(pyfastchem, fc_input, mode, m, out_dir) for m in mets)
    if n_bad:
        sys.exit(f'{n_bad} grid points failed; tables written but check them')


if __name__ == '__main__':
    main()
