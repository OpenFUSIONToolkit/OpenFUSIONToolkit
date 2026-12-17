#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: eddy-current response of a conductor touching the geometric axis (R=0)
import pytest
import numpy as np
from tokamaker_testing import mp_run
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit._interface import oftpy_dump_cov
from OpenFUSIONToolkit.TokaMaker import TokaMaker
from OpenFUSIONToolkit.TokaMaker.meshing import gs_Domain


def run_axis_conductor_case(fe_order,mp_q):
    '''Eddy-current (psi_dt) response of a plate that spans R=0, as for the vessel of a dipole device

    Returns the error in the regularity of psi on the plate-axis edges, in the axial field Bz(R=0) and the
    ratio of the eddy-current density on the axis to its maximum elsewhere in the plate.
    '''
    # Coarse mesh: plasma, a coil above the plate and a resistive plate (conductor) that touches R=0
    gs_mesh = gs_Domain(rextent=1.2,zextents=[-0.8,0.8])
    gs_mesh.define_region('air',0.15,'boundary')
    gs_mesh.define_region('plasma',0.1,'plasma')
    gs_mesh.define_region('plate',0.02,'conductor',eta=1.E-5)  # resolution gives >= 2 edges on the axis
    gs_mesh.define_region('coil',0.05,'coil',nTurns=10)
    gs_mesh.add_rectangle(0.5,0.0,0.6,0.4,'plasma')
    gs_mesh.add_rectangle(0.5,0.45,1.0,0.05,'plate')   # R in [0,1.0], Z in [0.425,0.475]; touches R=0
    gs_mesh.add_rectangle(0.9,-0.4,0.1,0.1,'coil')
    mesh_pts, mesh_lc, mesh_reg = gs_mesh.build_mesh()
    coil_dict = gs_mesh.get_coils()
    cond_dict = gs_mesh.get_conductors()
    myOFT = OFT_env(nthreads=-1)
    mygs = TokaMaker(myOFT)
    mygs.settings.axis_regularity = True
    mygs.setup_model(mesh_pts,mesh_lc,reg=mesh_reg,cond_dict=cond_dict,coil_dict=coil_dict,order=fe_order)
    # Vacuum flux change at the plate from the coil
    mygs.set_coil_currents({'COIL': 1.E3})
    eq_vac = mygs.vac_solve()
    fe = eq_vac.get_field_eval('dPSI')
    plate = mygs._cond_dict['PLATE']['reg_id']
    plate_cells = mygs.reg == plate
    # `mygs.r`/`mygs.lc` are the tessellation of the mesh at the FE order, so `r` holds every FE node (vertex, edge and
    # interior) in FE-node order and `lc` is the sub-triangulation connecting all of them; `reg` is per sub-triangle.
    plate_nodes = np.unique(mygs.lc[plate_cells,:])
    dpsi = np.zeros((mygs.r.shape[0],))
    for i in plate_nodes:
        if mygs.r[i,0] > 1.E-6:
            dpsi[i] = fe.eval(mygs.r[i,:2])[1]
    # Eddy currents
    gamma = 100.0
    mygs.set_coil_currents({})
    mygs.set_psi_dt(dpsi*gamma,1.0/gamma)
    eq = mygs.vac_solve()
    psi = eq.get_psi(False)
    # Regularity of psi on edges leaving the axis: psi(mid) = psi(end)/4 (psi ~ R^2) in plate cells touching the axis
    psi_eval = eq.get_field_eval('psi')
    B_eval = eq.get_field_eval('B')
    edge_err = 0.0
    nedge = 0
    seen = set()
    for c in np.where(plate_cells)[0]:
        for a, b in ((0,1),(1,2),(2,0)):
            ia, ib = mygs.lc[c,a], mygs.lc[c,b]
            if (mygs.r[ia,0] < 1.E-9) == (mygs.r[ib,0] < 1.E-9):
                continue
            if mygs.r[ia,0] >= 1.E-9:
                ia, ib = ib, ia
            if (ia,ib) in seen:
                continue
            seen.add((ia,ib))
            mid = 0.5*(mygs.r[ia,:2]+mygs.r[ib,:2])
            nedge += 1
            edge_err = max(edge_err,abs(psi_eval.eval(mid)[0]-psi[ib]/4.0)/max(abs(psi[ib]),1.E-30))
    # Axial field on the axis versus the first off-axis point (must be finite and continuous)
    axis_pts = plate_nodes[mygs.r[plate_nodes,0] < 1.E-9]
    bz_err = 0.0
    for i in axis_pts:
        b0 = B_eval.eval(mygs.r[i,:2])
        b1 = B_eval.eval(mygs.r[i,:2]+np.r_[0.01,0.0])
        bz_err = max(bz_err,abs(b0[2]-b1[2])/max(abs(b1[2]),1.E-30))
    # Eddy current density: the value on the axis must not spike relative to the rest of the plate
    _, jtor = mygs.get_conductor_currents(psi)
    off_axis = plate_nodes[mygs.r[plate_nodes,0] > 1.E-9]
    j_ratio = np.abs(jtor[axis_pts]).max()/np.abs(jtor[off_axis]).max()
    mp_q.put([edge_err,bz_err,j_ratio,nedge,axis_pts.shape[0]])
    oftpy_dump_cov()


@pytest.mark.parametrize("order", (2,3,4))
def test_axis_conductor_eddy(order):
    '''A conductor touching R=0 with a psi_dt source (eddy-current response, as in the dipole vessel): psi must be
    regular (psi ~ R^2) in the plate cells touching the axis, and Bz must be finite and continuous at R=0.'''
    results = mp_run(run_axis_conductor_case,(order,))
    assert results is not None
    edge_err, bz_err, j_ratio, nedge, naxis = results
    assert nedge > 3 and naxis > 3
    # Bz on the axis must be finite and continuous with its value 1 cm away (it is ~1e8 relative error without
    # the axis handling in the eddy-current/conductor operators, as the field limit is taken from a non-regular psi)
    assert bz_err < 5.E-2
    # J = M^-1 Delta* psi must not have a spike at R=0 (the dropped axis boundary term made it 3-6x the rest of the plate)
    assert j_ratio < 1.0
    if order == 2:
        # Quadratic elements: psi ~ R^2 along every edge leaving the axis means psi(mid) = psi(end)/4 exactly
        assert edge_err < 1.E-10
