#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: shaped fixed-boundary equilibrium (LCFS shape and length, profiles at the LCFS)
import pytest
import numpy as np
from tokamaker_testing import mp_run
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit._interface import oftpy_dump_cov
from OpenFUSIONToolkit.TokaMaker import TokaMaker
from OpenFUSIONToolkit.TokaMaker.meshing import gs_Domain
from OpenFUSIONToolkit.TokaMaker.util import create_isoflux, read_eqdsk


def boundary_loop(mesh_pts,mesh_lc):
    '''Ordered vertices of the mesh boundary (the LCFS of a fixed-boundary equilibrium)'''
    edge_count = {}
    for cell in mesh_lc:
        for i in range(3):
            edge = tuple(sorted((cell[i],cell[(i+1)%3])))
            edge_count[edge] = edge_count.get(edge,0) + 1
    neighbors = {}
    for edge, count in edge_count.items():
        if count == 1:
            neighbors.setdefault(edge[0],[]).append(edge[1])
            neighbors.setdefault(edge[1],[]).append(edge[0])
    start = next(iter(neighbors))
    loop = [start, neighbors[start][0]]
    while True:
        a, b = neighbors[loop[-1]]
        nxt = b if a == loop[-2] else a
        if nxt == start:
            break
        loop.append(nxt)
    return mesh_pts[loop,:]


def shape_params(pts):
    '''Elongation, triangularity and perimeter of a closed polygon, as defined in get_stats'''
    rmin, rmax = pts[:,0].min(), pts[:,0].max()
    iz_min, iz_max = pts[:,1].argmin(), pts[:,1].argmax()
    a = (rmax-rmin)/2.0
    R0 = (rmax+rmin)/2.0
    kappa = (pts[iz_max,1]-pts[iz_min,1])/(2.0*a)
    delta = (R0-(pts[iz_max,0]+pts[iz_min,0])/2.0)/a
    length = np.sum(np.linalg.norm(pts-np.roll(pts,1,axis=0),axis=1))
    return kappa, delta, length


def run_fixed_shape_case(fe_order,mp_q):
    LCFS_contour = create_isoflux(80,0.42,0.0,0.15,1.4,0.4)
    gs_mesh = gs_Domain()
    gs_mesh.define_region('plasma',0.015,'plasma')
    gs_mesh.add_polygon(LCFS_contour,'plasma')
    mesh_pts, mesh_lc, _ = gs_mesh.build_mesh()
    myOFT = OFT_env(nthreads=-1)
    mygs = TokaMaker(myOFT)
    mygs.settings.free_boundary = False
    mygs.setup_model(mesh_pts, mesh_lc, order=fe_order, F0=0.10752)
    mygs.set_targets(Ip=120.E3,Ip_ratio=1.0)
    mygs.init_psi()
    try:
        mygs.solve()
    except ValueError:
        mp_q.put(None)
        return
    eq_stats = mygs.get_stats()
    # Default fixed-boundary padding traces psi_hat=0.99 and projects it onto the LCFS
    _, _, _, dl, _, _ = mygs.get_q(np.r_[0.99,0.95,0.02],compute_geo=True)
    mp_q.put([eq_stats['kappa'], eq_stats['delta'], dl, shape_params(boundary_loop(mesh_pts,mesh_lc))])
    oftpy_dump_cov()


@pytest.mark.coverage
@pytest.mark.parametrize("order", (2,3))
def test_fixed_boundary_lcfs_shape(order):
    '''Shaped fixed-boundary equilibrium: get_stats elongation and triangularity and the LCFS length from
    get_q(compute_geo=True) must describe the mesh boundary (the LCFS), not the padded surface inside it.'''
    results = mp_run(run_fixed_shape_case,(order,))
    assert results is not None, "FAILED: error in solve!"
    kappa, delta, dl, (kappa_b, delta_b, length_b) = results
    print("kappa = {0:.6F} (boundary {1:.6F}), delta = {2:.6F} (boundary {3:.6F}), dl = {4:.6F} (boundary {5:.6F})".format(
        kappa,kappa_b,delta,delta_b,dl,length_b))
    assert abs(kappa/kappa_b-1.0) < 1.E-3
    assert abs(delta-delta_b) < 5.E-3
    assert abs(dl/length_b-1.0) < 1.E-3


def run_fixed_flat_eqdsk_case(mp_q):
    LCFS_contour = create_isoflux(80,0.42,0.0,0.15,1.4,0.4)
    gs_mesh = gs_Domain()
    gs_mesh.define_region('plasma',0.015,'plasma')
    gs_mesh.add_polygon(LCFS_contour,'plasma')
    mesh_pts, mesh_lc, _ = gs_mesh.build_mesh()
    myOFT = OFT_env(nthreads=-1)
    mygs = TokaMaker(myOFT)
    mygs.settings.free_boundary = False
    mygs.setup_model(mesh_pts, mesh_lc, order=2, F0=0.10752)
    mygs.set_profiles(ffp_prof={'type': 'flat'},pp_prof={'type': 'flat'})
    mygs.set_targets(Ip=120.E3,Ip_ratio=1.0)
    mygs.init_psi()
    try:
        mygs.solve()
    except ValueError:
        mp_q.put(None)
        return
    mygs.save_eqdsk('fixed_flat.eqdsk',nr=33,nz=33,truncate_eq=False)
    eqdsk = read_eqdsk('fixed_flat.eqdsk')
    # psi_hat = 1 is the LCFS in the default tokamak convention
    _, _, fp, _, pp = mygs.get_profiles(psi=np.r_[0.98,0.99,1.0])
    mp_q.put([eqdsk['ffprim'], eqdsk['pprime'], eqdsk['psimag'], eqdsk['psibry'], fp, pp])
    oftpy_dump_cov()


@pytest.mark.coverage
def test_fixed_boundary_flat_eqdsk_lcfs():
    '''Flat FF' and P' profiles are finite up to the LCFS, so the last points of an untruncated g-file and
    get_profiles() at psi_hat=1 must hold the limit from inside the plasma, not 0. The fixed boundary has
    psi_a = 0, so the last g-file point x2-(x2-x1) is psi_a exactly, where flat profiles evaluate to 0.'''
    results = mp_run(run_fixed_flat_eqdsk_case,())
    assert results is not None, "FAILED: error in solve!"
    ffprim, pprime, psimag, psibry, fp, pp = results
    print("psimag = {0:.6E}, psibry = {1:.6E}".format(psimag,psibry))
    print("FF' = {0}".format(ffprim[-3:]))
    print("P'  = {0}".format(pprime[-3:]))
    print("get_profiles: F' = {0}, P' = {1}".format(fp,pp))
    # P' is uniform; FF' = F*F' varies only through F, so compare with the linear extrapolation
    assert pprime[-1] != 0.0
    assert abs(pprime[-1]/pprime[-2]-1.0) < 1.E-8
    ffprim_lin = 2.0*ffprim[-2]-ffprim[-3]
    assert ffprim[-1] != 0.0
    assert abs(ffprim[-1]/ffprim_lin-1.0) < 1.E-4
    # F' = FF'/F varies with F near the edge, so compare with the linear extrapolation as for FF'
    for prof in (fp, pp):
        assert prof[-1] != 0.0
        assert abs(prof[-1]/(2.0*prof[-2]-prof[-3])-1.0) < 1.E-4
