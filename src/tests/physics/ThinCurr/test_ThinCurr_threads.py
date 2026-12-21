#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# ThinCurr tests: results are bitwise identical for any number of OpenMP threads
import os
import sys
import subprocess
import numpy as np
from thincurr_testing import oft_testing
from test_ThinCurr_junctions import nested_tori
from OpenFUSIONToolkit.ThinCurr.meshing import write_ThinCurr_mesh
from OpenFUSIONToolkit.ThinCurr._homology_cli import compute_homology
from OpenFUSIONToolkit.ThinCurr.coils import ThinCurr_Icoil, ThinCurr_Vcoil
from OpenFUSIONToolkit.ThinCurr.sensor import circular_flux_loop, save_sensors


# Builds the dense and HODLR operators of a model and runs short time-domain and frequency-response calculations
# with both, saving all outputs. Run in a fresh Python process so that the number of OpenBLAS threads can be set
# before the library is loaded. Arguments: mesh file, number of threads, output file.
THREADS_DRIVER = '''
import sys
import numpy as np
import h5py
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit.ThinCurr import ThinCurr
mesh_file, nthreads, out_file = sys.argv[1], int(sys.argv[2]), sys.argv[3]
myOFT = OFT_env(nthreads=nthreads)
out = {}
coil_currs = np.array([[0.0, 1.E6], [4.E-3, 0.0], [1.0, 0.0]])
for use_hodlr in (False, True):
    tag = 'hodlr' if use_hodlr else 'dense'
    tw = ThinCurr(myOFT)
    tw.setup_model(mesh_file=mesh_file)
    basepath = tag + '/'
    tw.setup_io(basepath=basepath)
    if use_hodlr:
        tw.set_hodlr_options(target_size=100, pre_coarse=True)
    out['Mc_' + tag] = tw.compute_Mcoil()
    Msensor, Msc, _ = tw.compute_Msensor('floops.loc')
    out['Msensor_' + tag], out['Msc_' + tag] = Msensor, Msc
    tw.compute_Lmat(use_hodlr=use_hodlr)
    tw.compute_Rmat()
    Bel, Bdr = tw.compute_Bmat()
    out['Bdr_' + tag] = Bdr
    if not use_hodlr:
        out['Lmat'] = tw.Lmat
        out['Bel'] = Bel
        x = np.random.default_rng(3).standard_normal((2, tw.nelems))
        out['Lx_MF'] = tw.cross_eval(tw, x)
    tw.run_td(2.E-4, 4, direct=(not use_hodlr), coil_currs=coil_currs, plot_freq=4, lin_tol=1.E-10,
              lin_rtol=1.E-7)
    with h5py.File(basepath + 'pThinCurr_0004.rst', 'r') as fid:
        out['U_' + tag] = np.array(fid['U'])
    fdriver = np.zeros((2, tw.nelems))
    fdriver[0, :] = out['Mc_' + tag][0, :]
    out['fr_' + tag] = tw.compute_freq_response(fdriver=fdriver, freq=1.E3, direct=(not use_hodlr))
np.savez(out_file, **out)
# Write coverage data in coverage builds (no-op otherwise)
from OpenFUSIONToolkit._interface import oftpy_dump_cov
oftpy_dump_cov()
'''


def test_thread_repeatability(tmp_path):
    '''Operators and dense and HODLR solutions on nested tori joined by ribs (junction holes) with an I-coil, a
    V-coil and flux loops are bitwise identical for 1, 2 and 4 threads'''
    r, lc, reg = nested_tori(True)
    icoil = ThinCurr_Icoil('IC')
    icoil.add_circular_subcoil([1.1, 0.0])
    vcoil = ThinCurr_Vcoil('VC', 1.0E-4, 0.01)
    vcoil.add_circular_subcoil([1.7, 0.3])
    write_ThinCurr_mesh(str(tmp_path / 'tori.h5'), r, lc, reg, eta_surf=1.257E-5*np.ones(reg.max()),
                        coil_sets=[icoil, vcoil])
    compute_homology(str(tmp_path / 'tori.h5'))
    save_sensors([circular_flux_loop(1.6, z, 'FL{0}'.format(i), npts=60) for i, z in enumerate((-0.4, 0.4))],
                 str(tmp_path / 'floops.loc'))
    (tmp_path / 'driver.py').write_text(THREADS_DRIVER)
    import OpenFUSIONToolkit
    # The package location (set up by the test harness through sys.path, not the environment)
    pkg_dir = os.path.dirname(os.path.dirname(os.path.abspath(OpenFUSIONToolkit.__file__)))
    python_path = os.pathsep.join([pkg_dir] + [p for p in os.environ.get('PYTHONPATH', '').split(os.pathsep) if p])
    # Threaded BLAS builds (eg. the Ubuntu OpenBLAS package) and MKL may change their results with the number of
    # threads (see oft_testing.THREAD_REPRO_ENV)
    env = dict(os.environ, PYTHONPATH=python_path, **oft_testing.THREAD_REPRO_ENV)
    timeout = 240*(4 if oft_testing.env_flag('OFT_DEBUG_TEST') else 1)
    results = []
    for nthreads in (1, 2, 4):
        out_file = 'out_{0}.npz'.format(nthreads)
        # Relative file names: OFT rejects long paths
        proc = subprocess.run([sys.executable, 'driver.py', 'tori-homology.h5', str(nthreads), out_file],
                              cwd=tmp_path, env=env, capture_output=True, text=True, timeout=timeout)
        print(proc.stdout[-5000:], proc.stderr[-5000:])
        assert proc.returncode == 0
        results.append(dict(np.load(tmp_path / out_file)))
    assert np.max(np.abs(results[0]['U_dense'])) > 0.0
    for result in results[1:]:
        for key, value in results[0].items():
            assert np.array_equal(result[key], value), 'Mismatch in "{0}"'.format(key)
