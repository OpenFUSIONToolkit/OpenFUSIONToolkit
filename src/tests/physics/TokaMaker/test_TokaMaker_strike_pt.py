import os
import sys
import pytest
import numpy as np
test_dir = os.path.abspath(os.path.dirname(__file__))
sys.path.append(os.path.abspath(os.path.join(test_dir, '..','..','python')))
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit._interface import oftpy_dump_cov
from OpenFUSIONToolkit.TokaMaker import TokaMaker
from OpenFUSIONToolkit.TokaMaker.meshing import load_gs_mesh
from OpenFUSIONToolkit.TokaMaker.util import read_eqdsk
from tokamaker_testing import mp_run

def run_strike_pt_case(mp_q):
    myOFT = OFT_env(nthreads=2)
    mygs = TokaMaker(myOFT)

    mesh_pts,mesh_lc,mesh_reg,coil_dict,cond_dict = load_gs_mesh('DIIID_mesh.h5')
    eqdsk = read_eqdsk('g192185.02440')
    mygs.setup_mesh(mesh_pts, mesh_lc, mesh_reg)
    mygs.setup_regions(cond_dict=cond_dict,coil_dict=coil_dict)
    mygs.setup(order = 2, F0 = eqdsk['rcentr']*eqdsk['bcentr'])

    mygs.set_coil_vsc({'F9A': 1.0, 'F9B': -1.0})
    mygs.set_targets(Ip = eqdsk['ip'], pax=eqdsk['pres'][0])

    isoflux_pts = eqdsk['rzout'].copy()
    mygs.set_isoflux_constraints(isoflux_pts)

    target_currents = {
        'ECOILA': -16030.961914062493,
        'ECOILB': -15782.150390625,
        'F1A': 1999.5169719827586,
        'F2A': 1031.1705953663793,
        'F3A': -530.3450296336207,
        'F4A': -691.5127963362069,
        'F5A': 12.465672986260776,
        'F6A': -2142.877414772727,
        'F7A': 620.4805397727273,
        'F8A': -975.8820716594828,
        'F9A': 4302.279545454546,
        'F1B': 2213.2513469827586,
        'F2B': 1316.7264278017242,
        'F3B': -385.2729660560345,
        'F4B': -2295.533943965517,
        'F5B': 6.891535265692344,
        'F6B': -2792.180113636364,
        'F7B': 754.6947443181818,
        'F8B': -886.030239762931,
        'F9B': 4588.732102272727,
    }

    # Set regularization weights
    regularization_terms = []
    for name, target_current in target_currents.items():
        # Set specific target currents from input equilibrium and different weights depending on the coil set
        if name.startswith('ECOIL'):
            regularization_terms.append(mygs.coil_reg_term({name: 1.0},target=target_current,weight=61.0))
        elif name.startswith('F'):
            if name.startswith('F5'):
                regularization_terms.append(mygs.coil_reg_term({name: 1.0},target=target_current,weight=1.E2))
            else:
                regularization_terms.append(mygs.coil_reg_term({name: 1.0},target=target_current,weight=1.E0))
    # Set zero target current and small weight on virtual VSC to allow up-down adjustment
    regularization_terms.append(mygs.coil_reg_term({'#VSC': 1.0},target=0.0,weight=1.E-2))

    # Pass regularization terms to TokaMaker
    mygs.set_coil_reg(reg_terms=regularization_terms)

    # === TEST SOL ===
    ffprim = eqdsk['ffprim']
    pprime = eqdsk['pprime']
    ffprim -= ffprim[-1]
    ffprim = ffprim / ffprim[0]
    pprime -= pprime[-1]
    pprime = pprime / pprime[0]

    x_ffp = np.linspace(0.0, 1.0, len(ffprim))
    x_pp = np.linspace(0.0, 1.0, len(pprime))

    mygs.set_profiles(ffp_prof={'type': 'linterp', 'y': ffprim, 'x': x_ffp},pp_prof={'type': 'linterp', 'y': pprime, 'x': x_pp})

    R0 = 1.7
    Z0 = 0.0
    a = 0.5
    kappa = 1.3
    delta = -0.4

    mygs.init_psi(R0, Z0, a, kappa, delta)
    try:
        mygs.solve()
    except ValueError:
        print('hello world')
        mp_q.put(None, None)
        return

    strike_pts = mygs.get_strike_points()
    mp_q.put((strike_pts, eqdsk))

@pytest.mark.coverage
def test_strike_pt():
    strike_pts, eqdsk = mp_run(run_strike_pt_case,(),timeout=60)

    all_sp_on_lim = True
    for sp in strike_pts:
        sp_on_lim = False
        for i, rz in enumerate(eqdsk['rzlim'][:-1]):
            area = 0.5 * np.linalg.norm(
                np.cross(
                    np.append(sp, 0) - np.append(rz, 0),
                    np.append(sp, 0) - np.append(eqdsk['rzlim'][i+1], 0)))
            if area > 1e-3:
                sp_on_lim = True
                break
        if not sp_on_lim:
            all_sp_on_lim = False
            break
    assert all_sp_on_lim