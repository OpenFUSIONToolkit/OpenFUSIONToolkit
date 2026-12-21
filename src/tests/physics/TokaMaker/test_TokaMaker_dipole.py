#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: vacuum solves in dipole mode
import pytest
import numpy as np
from tokamaker_testing import mp_run
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit._interface import oftpy_dump_cov
from OpenFUSIONToolkit.TokaMaker import TokaMaker
from OpenFUSIONToolkit.TokaMaker.meshing import gs_Domain


def run_dipole_vacuum_targets(mp_q):
    # Simplified levitated dipole (see the Dipole example): a floating coil in a vacuum cryostat (the inner
    # limiter) inside the plasma region, at coarse resolution
    gs_mesh = gs_Domain()
    gs_mesh.define_region('air',0.2,'boundary')
    gs_mesh.define_region('plasma',0.08,'plasma')
    gs_mesh.define_region('vacuum',0.04,'vacuum',inner_limiter=True)
    gs_mesh.define_region('fcoil',0.02,'coil')
    gs_mesh.add_polygon(np.array([[0.0,-1.5],[2.0,-1.5],[2.0,1.5],[0.0,1.5]]),'air')
    gs_mesh.add_polygon(np.array([[0.1,-1.0],[1.6,-1.0],[1.6,1.0],[0.1,1.0]]),'plasma',parent_name='air')
    theta = np.linspace(0.0,2.0*np.pi,40,endpoint=False)
    gs_mesh.add_polygon(np.vstack((0.15*np.cos(theta)+0.5,0.15*np.sin(theta))).T,'vacuum',parent_name='plasma')
    gs_mesh.add_rectangle(0.5,0.0,0.08,0.08,'fcoil',parent_name='vacuum')
    mesh_pts, mesh_lc, mesh_reg = gs_mesh.build_mesh()
    coil_dict = gs_mesh.get_coils()
    cond_dict = gs_mesh.get_conductors()
    myOFT = OFT_env(nthreads=-1)
    mygs = TokaMaker(myOFT)
    mygs.settings.dipole_mode = True
    mygs.setup_model(mesh_pts,mesh_lc,reg=mesh_reg,cond_dict=cond_dict,coil_dict=coil_dict,order=2)
    mygs.set_coil_currents({'FCOIL': 1.E6})
    results = []
    for targets in ({}, {'pax': 1.E3}):
        mygs.set_targets(**targets)
        try:
            mygs.solve(vacuum=True)
        except ValueError:
            mp_q.put(None)
            return
        results.append([mygs.p_scale, mygs.get_psi(False)])
    mp_q.put([results[1][0]/results[0][0],
              np.linalg.norm(results[1][1]-results[0][1])/np.linalg.norm(results[0][1])])
    oftpy_dump_cov()


@pytest.mark.coverage
def test_dipole_vacuum_targets():
    '''Vacuum solve (`solve(vacuum=True)`) of a simplified levitated dipole in dipole mode, with and without an axis
    pressure target: plasma targets do not apply without plasma, so the pressure scale and the flux must match
    the solve with no target (to the nonlinear tolerance: the second solve starts from the first).'''
    results = mp_run(run_dipole_vacuum_targets,())
    assert results is not None, "FAILED: error in solve!"
    p_scale_ratio, psi_err = results
    assert p_scale_ratio == 1.0
    assert psi_err < 1.E-5
