#!/usr/bin/env python3
"""The QL GMRES fallback must return the converged transport coefficients.

Electrons, deuterium and N7+ at nu_* ~ 20 with a strong impurity
(n_N Z_N^2 / n_D = 3) on the synthetic circular fixture. The integral-part
iteration of this case converges, which gives the reference. With niter = 3
the iteration stops early and the GMRES fallback solves the same equations.
Its parallel-momentum mode has an eigenvalue near 0, so a GMRES residual
below epserr_iter alone leaves errors of order 1e-3 in the flows and k_cof.

Usage: test_ql_gmres_momentum.py <neo_2_ql.x> <fixture dir> <mpiexec> <np flag>
"""

import os
import shutil
import subprocess
import sys
import tempfile

import h5py
import numpy as np

N_D = 1.0e14
ALPHA = 3.0
T = 4.8e-10  # 300 eV in erg
N_N = ALPHA * N_D / 49.0
N_E = N_D + 7.0 * N_N

NEO2_IN = f"""&multi_spec
 lsw_multispecies=.true., num_spec=3, species_tag_vec=1,2,3,
 isw_multispecies_init=0, isw_coul_log=1, conl_over_mfp_vec=-1d-3,-1d-3,-1d-3,
 z_vec=-1,1,7, m_vec=9.109d-28,3.344d-24,2.325d-23,
 n_vec={N_E:.6e},{N_D:.6e},{N_N:.6e}, t_vec={T},{T},{T},
 dn_vec_ov_ds={-N_E:.6e},{-N_D:.6e},{-N_N:.6e}, dt_vec_ov_ds=0,0,0,
 isw_calc_er=2, isw_calc_magdrift=0, species_tag_vphi=2,
/
&settings
 epserr_iter=1d-5, niter={{niter}},
 nstep=20, nperiod=2, ndim0=14, mag_magfield=1, eta_part_trapped=8,
 magnetic_device=0, mag_coordinates=1, boozer_s=.5,
 boozer_theta_beg=3.141592653589793d0, boozer_phi_beg=0,
 mag_symmetric=.false., omp_num_threads=1,
/
&collision
 lag=3, leg=2, legmax=2, isw_lorentz=0, isw_integral=1,
 isw_energy=1, isw_axisymm=1, isw_momentum=0,
 collop_base_prj=0, collop_base_exp=0, isw_relativistic=0,
 lsw_read_precom=.false., lsw_write_precom=.false.,
/
&binsplit
 bin_split_mode=0, eta_part=12,
 phi_split_mode=1, phi_place_mode=1, phi_split_min=1, hphi_mult=1, max_solver_try=10,
/
&propagator
 prop_reconstruct=0, prop_write=0,
/
&plotting
/
&ntv_input
 isw_qflux_NA=1, isw_ripple_solver=3, in_file_pert='pert.bc', Om_tE=1d3,
/
"""

COMPARED = ['k_cof', 'D31_AX', 'ParFlow_AX_spec', 'Gamma_AX_spec']
RTOL = 1e-4


def run(binary, fixture, mpiexec, np_flag, workdir, niter):
    os.makedirs(workdir)
    for name in ('background.bc', 'pert.bc', 'neo.in'):
        shutil.copy(os.path.join(fixture, name), workdir)
    with open(os.path.join(workdir, 'neo2.in'), 'w') as f:
        f.write(NEO2_IN.format(niter=niter))
    env = dict(os.environ, OMP_NUM_THREADS='1')
    proc = subprocess.run([mpiexec, np_flag, '3', binary], cwd=workdir, env=env,
                          capture_output=True, text=True, timeout=600)
    with open(os.path.join(workdir, 'out'), 'w') as f:
        f.write(proc.stdout + proc.stderr)
    return proc


def main():
    binary, fixture, mpiexec, np_flag = sys.argv[1:5]
    base = tempfile.mkdtemp(prefix='ql-gmres-momentum-')
    ref = run(binary, fixture, mpiexec, np_flag, os.path.join(base, 'iter'), 100)
    fallback = run(binary, fixture, mpiexec, np_flag, os.path.join(base, 'gmres'), 3)
    failures = []
    if ref.returncode != 0 or fallback.returncode != 0:
        failures.append(f'run failed: {ref.returncode}, {fallback.returncode}')
    elif 'QL GMRES' in ref.stdout or 'QL GMRES' not in fallback.stdout:
        failures.append('the reference must converge by iteration and the '
                        'niter = 3 run must use the GMRES fallback')
    else:
        with h5py.File(os.path.join(base, 'iter', 'neo2_multispecies_out.h5')) as a, \
             h5py.File(os.path.join(base, 'gmres', 'neo2_multispecies_out.h5')) as b:
            for name in COMPARED:
                x, y = np.asarray(a[name][()]), np.asarray(b[name][()])
                err = np.max(np.abs(x - y)) / np.max(np.abs(x))
                print(f'{name}: max relative difference {err:.2e}')
                if not err <= RTOL:
                    failures.append(f'{name} differs by {err:.2e} > {RTOL:.0e}')
    for failure in failures:
        print(f'FAIL {failure}')
    if failures:
        print(f'work dirs kept in {base}')
        sys.exit(1)
    shutil.rmtree(base)
    print('All tests passed!')


if __name__ == '__main__':
    main()
