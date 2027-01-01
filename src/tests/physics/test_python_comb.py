#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# Combined Python interface test: Marklin, ThinCurr, and TokaMaker in one process and OFT environment
import os
import sys
import traceback
import pytest
test_dir = os.path.abspath(os.path.dirname(__file__))
sys.path.append(os.path.abspath(os.path.join(test_dir, '..')))
from oft_testing import mp_run

# Packages run by run_all(), in order
packages = ('Marklin', 'ThinCurr', 'TokaMaker')


def run_all(dummy,mp_q):
    '''Small Marklin, ThinCurr, and TokaMaker cases sharing one OFT_env'''
    from OpenFUSIONToolkit import OFT_env
    from OpenFUSIONToolkit.Marklin import Marklin
    from OpenFUSIONToolkit.ThinCurr import ThinCurr
    from OpenFUSIONToolkit.TokaMaker import TokaMaker
    from OpenFUSIONToolkit.TokaMaker.meshing import gs_Domain
    myOFT = OFT_env(nthreads=-1)
    # Results from each package, left as None if that package (or an earlier one) fails; the traceback
    # printed below identifies where
    results = [None, None, None]
    try:
        # Run Marklin
        taylor_solver = Marklin(myOFT)
        taylor_solver.setup_model(mesh_file='cyl_Marklin.h5', grid_order=1, order=2, minlev=1)
        taylor_solver.compute_eig(1)
        results[0] = taylor_solver.eig_vals
        # Run ThinCurr
        tw_model = ThinCurr(myOFT)
        tw_model.setup_model(mesh_file="tw_test-plate.h5",xml_filename='oft_in.xml')
        tw_model.setup_io()
        tw_model.compute_Mcoil()
        tw_model.compute_Lmat()
        tw_model.compute_Rmat()
        eig_vals, _ = tw_model.get_eigs(4,direct=True)
        results[1] = eig_vals[0]
        # Run TokaMaker
        gs_mesh = gs_Domain()
        gs_mesh.define_region('plasma',0.05,'plasma')
        gs_mesh.add_rectangle(0.5,0.5,1.0,1.0,'plasma')
        mesh_pts, mesh_lc, _ = gs_mesh.build_mesh()
        mygs = TokaMaker(myOFT)
        mygs.settings.free_boundary = False
        mygs.setup_model(mesh_pts, mesh_lc, order=2)
        mygs.p_scale=0.0
        ffp_prof={
            'type': 'linterp',
            'x': [0.0,1.0],
            'y': [1.0,0.0],
        }
        mygs.set_profiles(ffp_prof=ffp_prof,pp_prof={'type': 'flat'})
        mygs.settings.nl_tol = 1.E-12
        mygs.settings.maxits = 100
        mygs.settings.urf = 0.0
        mygs.update_settings()
        mygs.init_psi()
        mygs.solve()
        # Eigenvalue lambda^2 = ffp_scale/(2*psi_0), with psi_0 the flux on the magnetic axis
        results[2] = mygs.ffp_scale/(2.0*(mygs.psi_bounds[1]-mygs.psi_bounds[0]))
    except Exception:
        traceback.print_exc()
    mp_q.put(results)


def validate_all(results, expected, rtol=1.E-3):
    if results is None:
        print("FAILED: error in run!")
        return False
    if len(results) != 3:
        print("FAILED: Number of results does not match expected")
        return False
    retval = True
    for i, package in enumerate(packages):
        if results[i] is None:
            print("FAILED: No {0} result (failed or not run)!".format(package))
            retval = False
            continue
        if abs((results[i]-expected[i])/expected[i]) > rtol:
            print("FAILED: {0} result outside tolerance!".format(package))
            print("  Expected = {0}".format(expected[i]))
            print("  Actual =   {0}".format(results[i]))
            retval = False
    return retval

@pytest.mark.coverage
def test_packages_serial():
    '''A Marklin Taylor-state eigenvalue, a ThinCurr plate L/R eigenvalue, and a TokaMaker spheromak solve run in
    sequence in one process and OFT environment; each result matches its reference value'''
    with open(os.path.join(test_dir,"oft_in.xml"), "w+") as fid:
        fid.write("""<oft>
  <thincurr>
    <eta>1.256637E-5</eta>
  </thincurr>
</oft>
""")
    # TokaMaker reference is the analytic spheromak eigenvalue chi_{1,1}^2 + pi^2
    expected = [4.95800457, 9.735667E-3, 24.551575043]
    results = mp_run(run_all,(None,),test_dir)
    assert validate_all(results, expected)