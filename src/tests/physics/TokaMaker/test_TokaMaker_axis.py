#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: regularity of psi and the field evaluation at the geometric axis (R=0)
import os
import sys
import subprocess
from collections import Counter
import pytest
import numpy as np
from scipy.integrate import dblquad
from scipy.spatial import cKDTree
from scipy.special import jv, jn_zeros
from tokamaker_testing import mp_run, validate_errors
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit._interface import oftpy_dump_cov
from OpenFUSIONToolkit.TokaMaker import TokaMaker
from OpenFUSIONToolkit.TokaMaker._core import tokamaker_settings
from OpenFUSIONToolkit.TokaMaker.meshing import gs_Domain

test_dir = os.path.abspath(os.path.dirname(__file__))
MU0 = 4.E-7*np.pi
AXIS_F0_WARNING = 'Plasma region touches the geometric axis (R=0) with nonzero F0'
AXIS_P2_WARNING = 'Plasma region touches the geometric axis (R=0) with order 2 elements'
AXIS_OFF_WARNING = 'axis_regularity is disabled'
AXIS_ORDER1_WARNING = 'Regularity of psi at the geometric axis (R=0) is not enforced for order 1'


def run_in_subprocess(kind,timeout=60):
    '''Run warning case `kind` in a fresh Python process and return its combined stdout and stderr

    OFT warnings are written by Fortran, whose output is block buffered when not on a terminal, so the case is
    run as a child process with unbuffered Fortran output (`GFORTRAN_UNBUFFERED_ALL`) and its pipes are read.
    '''
    env = dict(os.environ)
    env['GFORTRAN_UNBUFFERED_ALL'] = 'y'
    if os.environ.get('OFT_DEBUG_TEST','').strip().lower() in ('1','true','yes','on'):
        timeout *= 4
    proc = subprocess.run([sys.executable,os.path.abspath(__file__),kind],cwd=test_dir,env=env,
                          stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=timeout)
    output = proc.stdout.decode(errors='replace')
    print(output)
    assert proc.returncode == 0
    return output


def build_sph_solver(fe_order,F0=0.0,mesh_resolution=0.05,axis_regularity=True,mode=None,nl_tol=1.E-12):
    # axis_regularity: True/False set explicitly, None leaves the default (off); mode: parallel current formulation (None -> default)
    '''Fixed-boundary force-free spheromak in the unit cylinder (mesh touches R=0), set up as in the spheromak tests'''
    gs_mesh = gs_Domain()
    gs_mesh.define_region('plasma',mesh_resolution,'plasma')
    gs_mesh.add_rectangle(0.5,0.5,1.0,1.0,'plasma')
    mesh_pts, mesh_lc, _ = gs_mesh.build_mesh()
    myOFT = OFT_env(nthreads=-1)
    mygs = TokaMaker(myOFT)
    mygs.settings.free_boundary = False
    if axis_regularity is not None:   # None -> leave the default
        mygs.settings.axis_regularity = axis_regularity
    if mode is not None:
        mygs.settings.mode = mode
    mygs.setup_model(mesh_pts, mesh_lc, order=fe_order, F0=F0)
    mygs.p_scale = 0.0
    mygs.set_profiles(ffp_prof={'type': 'linterp','x': [0.0,1.0],'y': [1.0,0.0]},pp_prof={'type': 'flat'})
    mygs.settings.nl_tol = nl_tol
    mygs.settings.maxits = 100
    mygs.urf = 0.0
    mygs.update_settings()
    mygs.init_psi()
    return mygs, mesh_pts, mesh_lc


def sph_mode(r_grid,z_grid):
    '''Lowest spheromak eigenmode (a=h=1) normalized to unit peak, as in `test_TokaMaker_spheromak`'''
    j11 = jn_zeros(1,1)[0]
    x_01 = jn_zeros(0,1)[0]
    gamma = j11*r_grid
    return gamma*jv(1,gamma)*np.sin(np.pi*z_grid)/(x_01*jv(1,x_01))


SPH_Z = (0.2,0.5,0.8)


def run_sph_axis_field(fe_order,mp_q):
    mygs, _, _ = build_sph_solver(fe_order)
    mygs.solve()
    psi = mygs.get_psi(False)
    psi_eig = sph_mode(mygs.r[:,0],mygs.r[:,1])
    # Amplitude is arbitrary, so project onto the analytic mode; B is linear in psi
    amp = psi.dot(psi_eig)/psi_eig.dot(psi_eig)
    b_eval = mygs.get_field_eval('B')
    # B_Z = (1/R) dpsi/dR -> (j11^2/norm) sin(pi Z) on the axis
    j11 = jn_zeros(1,1)[0]
    x_01 = jn_zeros(0,1)[0]
    bz_pref = j11**2/(x_01*jv(1,x_01))
    out = {}
    for R in (0.0,1.E-6):
        bz_an = bz_pref*np.sin(np.pi*np.array(SPH_Z))
        b_pts = np.array([b_eval.eval([R,z])/amp for z in SPH_Z])
        out[R] = (np.max(np.abs(b_pts[:,2]-bz_an)/bz_an), np.max(np.abs(b_pts[:,0]))/bz_pref, b_pts[:,2], bz_an)
    mp_q.put(out)
    oftpy_dump_cov()


@pytest.mark.coverage
@pytest.mark.parametrize("order", (2,3,4))
def test_axis_spheromak_field(order):
    '''On-axis field of the fixed-boundary spheromak on the coarsest mesh: B_Z at R=0 and R=1e-6 is compared with
    the analytic limit B_Z = (j11^2/norm) sin(pi Z) of the Bessel eigenmode (B_Z = (1/R) dpsi/dR), and B_R must
    vanish. The R=0 and R=1e-6 values must agree for order >= 3 (for order 2 the Hessian is piecewise
    constant, so the R=0 limit is only first-order accurate). Errors must not exceed their recorded values.
    '''
    # Recorded relative B_Z errors at R=0 and R=1e-6, and recorded max |B_R| (normalized by the peak B_Z)
    err_axis = {2: 0.115, 3: 4.6E-3, 4: 1.3E-4}
    err_near = {2: 9.7E-3, 3: 2.9E-3, 4: 1.6E-5}
    br_near = {2: 0.06, 3: 1.0E-3, 4: 8.E-5}
    results = mp_run(run_sph_axis_field,(order,))
    assert results is not None
    err0, br0, bz0, bz_an = results[0.0]
    err1, br1, bz1, _ = results[1.E-6]
    print("order {0}: B_Z(R=0) = {1}, B_Z(R=1e-6) = {2}, analytic = {3}".format(order,bz0,bz1,bz_an))
    print("order {0}: errors {1:.4E} {2:.4E}, |B_R| {3:.4E} {4:.4E}".format(order,err0,err1,br0,br1))
    assert err0 <= err_axis[order]
    assert err1 <= err_near[order]
    # B_R vanishes identically at R=0; just off axis it is a discretization error that converges with order
    assert br0 <= 1.E-12
    assert br1 <= br_near[order]
    if order >= 3:
        assert np.max(np.abs(bz0-bz1)/bz_an) <= {3: 2.E-3, 4: 2.E-4}[order]


def run_sph_axis_bphi(mode,mp_q):
    mygs, _, _ = build_sph_solver(3,mode=mode,nl_tol=1.E-8)
    mygs.solve()
    b_eval = mygs.get_field_eval('B')
    zs = (0.1,0.3,0.5,0.8,0.95)
    b_axis = np.array([b_eval.eval([0.0,z]) for z in zs])
    b_near = np.array([b_eval.eval([1.E-6,z]) for z in zs])
    mp_q.put([b_axis,b_near])
    oftpy_dump_cov()


@pytest.mark.coverage
@pytest.mark.parametrize("mode", (0,1))
def test_axis_bphi_zero_F0(mode):
    '''Toroidal field of a spheromak (F0=0) whose plasma touches R=0, for both profile formulations (mode 0: F'
    defined, mode 1: F*F' defined): the field evaluator at R=0 (B_phi = F/(R+eps), as in the on-axis Hessian limit of
    B_R and B_Z) must give finite components with B_phi = 0 (F vanishes on the axis, so there is no 0/0), and B_phi just
    off the axis must stay small compared to the poloidal field.
    '''
    results = mp_run(run_sph_axis_bphi,(mode,))
    assert results is not None
    b_axis, b_near = results
    print("mode {0}: B(R=0) = {1}".format(mode,b_axis))
    assert np.isfinite(b_axis).all() and np.isfinite(b_near).all()
    bmax = np.max(np.abs(b_axis))
    assert bmax > 1.0
    assert np.max(np.abs(b_axis[:,1])) <= 1.E-12*bmax
    assert np.max(np.abs(b_axis[:,0])) <= 1.E-12*bmax
    assert np.max(np.abs(b_near[:,1])) <= 1.E-4*bmax


def run_axis_constraint(axis_regularity,mp_q):
    mygs, mesh_pts, mesh_lc = build_sph_solver(2,axis_regularity=axis_regularity)
    mygs.solve()
    psi = mygs.get_psi(False)
    # Vertices come first in the node list, edge midpoints follow
    vertex_err = np.max(np.abs(mygs.r[:mesh_pts.shape[0],:2]-mesh_pts))
    edge_count = Counter()
    for cell in mesh_lc:
        for i in range(3):
            edge_count[tuple(sorted((cell[i],cell[(i+1)%3])))] += 1
    node_tree = cKDTree(mygs.r[:,:2])
    nedge = 0
    mid_errs = []
    for (ia,ib), count in edge_count.items():
        # Edges with one endpoint on the axis, excluding domain boundary edges whose midpoint is a boundary DoF
        if count != 1 and ((mesh_pts[ia,0] == 0.0) != (mesh_pts[ib,0] == 0.0)):
            iax, ioff = (ia,ib) if mesh_pts[ia,0] == 0.0 else (ib,ia)
            dist, imid = node_tree.query(0.5*(mesh_pts[iax]+mesh_pts[ioff]))
            assert dist < 1.E-12
            nedge += 1
            mid_errs.append(abs(psi[imid]-psi[ioff]/4.0)/abs(psi[ioff]))
    # np.max propagates NaN (builtin max would silently drop it)
    assert np.isfinite(mid_errs).all()
    mid_err = np.max(mid_errs)
    # Quadratic approach to the axis: psi ~ R^2, so psi(R)/R scales with R
    psi_eval = mygs.get_field_eval('PSI')
    ratio = []
    for z in (0.2,0.5):
        ratio.append(psi_eval.eval([1.E-3,z])[0]/psi_eval.eval([1.E-6,z])[0]/1.E6)
    mp_q.put([vertex_err,nedge,mid_err,ratio])
    oftpy_dump_cov()


def run_sph_noreg_case(axis_regularity,mp_q):
    '''Order 2 spheromak error against the analytic mode with `axis_regularity` False or default (as in `test_TokaMaker_spheromak`)'''
    mygs, _, _ = build_sph_solver(2,axis_regularity=axis_regularity)
    mygs.solve()
    psi = mygs.get_psi(False)
    psi_eig = sph_mode(mygs.r[:,0],mygs.r[:,1])
    psi /= psi.dot(psi_eig)/psi_eig.dot(psi_eig)
    mp_q.put([np.linalg.norm(psi-psi_eig)/np.linalg.norm(psi_eig)])
    oftpy_dump_cov()


@pytest.mark.coverage
def test_axis_constraint_p2():
    '''Gradient constraint on the axis for order 2: after a solve on a mesh touching R=0, the midpoint DoF of every
    interior edge with exactly one axis endpoint must equal psi_B/4 (psi_B = flux at the off-axis endpoint) to
    round-off, and psi evaluated near the axis must scale as R^2 (psi/R -> 0 linearly, as required for regular B).
    '''
    results = mp_run(run_axis_constraint,(True,))
    assert results is not None
    vertex_err, nedge, mid_err, ratio = results
    print("vertex ordering error {0:.3E}, {1} edges, max midpoint error {2:.3E}, ratio {3}".format(vertex_err,nedge,mid_err,ratio))
    assert vertex_err == 0.0
    assert nedge > 20
    assert mid_err <= 1.E-10
    # psi(1e-3)/psi(1e-6) = 1e6 for psi ~ R^2
    assert np.allclose(ratio,1.0,rtol=1.E-3)


def test_axis_regularity_off_p2():
    '''With `axis_regularity=False` the order 2 constraint psi_mid = psi_B/4 is not imposed, and the spheromak flux
    error returns to its value before axis regularity was introduced (recorded 2.04E-5, factor 1.1 tolerance).
    '''
    # False set explicitly, and the default (None); the default must be off
    for setting in (False,None):
        results = mp_run(run_axis_constraint,(setting,))
        assert results is not None
        _, nedge, mid_err, _ = results
        print("{0} edges, max midpoint error {1:.3E}".format(nedge,mid_err))
        assert nedge > 20
        assert mid_err > 1.E-4
        assert validate_errors(mp_run(run_sph_noreg_case,(setting,)),(2.039674417912789e-05,),('psi',))


def test_axis_regularity_default_off():
    '''`axis_regularity` is off by default in the Python settings and in the C settings structure'''
    assert tokamaker_settings().axis_regularity is False


def run_coil_axis_field(fe_order,mp_q):
    px1,py1,pdx,pdy = 0.4,0.4,0.2,0.2
    cx1,cy1,cdx,cdy = 0.8,0.8,0.1,0.1
    # Default boundary region extends to R=0
    gs_mesh = gs_Domain(rextent=1.0,zextents=[0.0,1.0])
    gs_mesh.define_region('air',0.1,'boundary')
    gs_mesh.define_region('plasma',0.1,'plasma')
    gs_mesh.define_region('coil1',0.01,'coil')
    gs_mesh.add_rectangle(px1,py1,pdx,pdy,'plasma')
    gs_mesh.add_rectangle(cx1,cy1,cdx,cdy,'coil1')
    mesh_pts, mesh_lc, mesh_reg = gs_mesh.build_mesh()
    coil_dict = gs_mesh.get_coils()
    cond_dict = gs_mesh.get_conductors()
    myOFT = OFT_env(nthreads=-1)
    mygs = TokaMaker(myOFT)
    mygs.settings.axis_regularity = True
    mygs.setup_model(mesh_pts, mesh_lc, reg=mesh_reg, cond_dict=cond_dict, coil_dict=coil_dict, order=fe_order)
    # Total current equal to the coil area, so the current density is unity
    mygs.set_coil_currents({'COIL1': cdx*cdy})
    vac_Eq = mygs.vac_solve()
    b_eval = vac_Eq.get_field_eval('B')
    def bz_axis(z):
        '''On-axis B_Z of a uniform winding: integral of mu0 a^2 J/(2 (a^2+(z-z')^2)^(3/2)) over the cross-section'''
        val, _ = dblquad(lambda zp,a: MU0*a**2/(2.0*(a**2+(z-zp)**2)**1.5),cx1-cdx/2,cx1+cdx/2,cy1-cdy/2,cy1+cdy/2)
        return val
    zs = (0.2,0.5,0.8)
    bz_an = np.array([bz_axis(z) for z in zs])
    out = {}
    for R in (0.0,1.E-6):
        b_pts = np.array([b_eval.eval([R,z]) for z in zs])
        out[R] = (np.max(np.abs(b_pts[:,2]-bz_an)/bz_an), np.max(np.abs(b_pts[:,0]))/np.max(bz_an))
    # Corners where the exterior boundary meets R=0 ((0,0) and (0,1)): the exterior boundary edges leaving the
    # axis (Z=0 and Z=1) must also have zero slope in R, as for the interior edges, so that the Hessian limit of
    # B at R=0 is valid in the corner cells. Slopes are normalized by B_Z*h (psi ~ B_Z R^2/2 -> psi_R ~ B_Z R).
    h_air = 0.1
    psi_eval = vac_Eq.get_field_eval('psi')
    grad_eval = mygs.get_field_eval('grad',values=vac_Eq.get_psi(False))
    corner = []
    for z0 in (0.0,1.0):
        b_axis = b_eval.eval([0.0,z0])
        b_near = b_eval.eval([1.E-6,z0])
        scale = abs(b_axis[2])*h_air
        slope = (psi_eval.eval([1.E-6,z0])[0]-psi_eval.eval([0.0,z0])[0])/1.E-6
        grad_r = grad_eval.eval([1.E-6,z0])[0]
        corner.append([abs(slope)/scale,abs(grad_r)/scale,abs(b_axis[2]-b_near[2])/abs(b_near[2]),abs(b_axis[0])/abs(b_axis[2]),
                       np.isfinite(b_axis).all() and np.isfinite(b_near).all()])
    out['corner'] = np.array(corner,dtype=float)
    mp_q.put(out)
    oftpy_dump_cov()


@pytest.mark.coverage
@pytest.mark.parametrize("order", (2,3,4))
def test_axis_coil_field(order):
    '''Free-boundary vacuum field of a rectangular coil with uniform current density on a mesh whose boundary
    region extends to R=0: B_Z at R=0 and R=1e-6 for several Z is compared with the analytic on-axis field of the
    winding (integral of the circular-loop field over the cross-section), and B_R must vanish on the axis.
    Errors must not exceed their recorded values.
    '''
    # Recorded relative B_Z errors (R=0 and R=1e-6) and max |B_R| normalized by the peak B_Z
    err_axis = {2: 0.10, 3: 1.9E-3, 4: 1.0E-4}
    err_near = {2: 1.3E-2, 3: 1.65E-3, 4: 1.1E-5}
    br_near = {2: 3.1E-2, 3: 1.9E-4, 4: 7.3E-6}
    # Recorded relative B_Z difference between R=0 and R=1e-6 at the corners (0,0) and (0,1)
    corner_bz = {2: 0.25, 3: 1.5E-2, 4: 7.E-4}
    results = mp_run(run_coil_axis_field,(order,))
    assert results is not None
    for R, err_max in ((0.0,err_axis[order]),(1.E-6,err_near[order])):
        err, br = results[R]
        print("order {0}, R={1}: B_Z error {2:.4E}, |B_R|/B_Z {3:.4E}".format(order,R,err,br))
        assert err <= err_max
        assert br <= (1.E-12 if R == 0.0 else br_near[order])
    # Corner checks on the exterior boundary edges leaving the axis, rows are (Z=0, Z=1) and columns are the
    # psi slope at R=1e-6, the evaluated grad psi_R at R=1e-6 (both normalized by B_Z*h), the relative B_Z
    # difference between R=0 and R=1e-6, |B_R|/B_Z at R=0 and a finiteness flag
    corner = results['corner']
    print("order {0}: corner checks (rows Z=0,1):\n{1}".format(order,corner))
    assert np.all(corner[:,4] == 1.0)
    # Without the constraint on boundary edges (recorded before the fix: slope 5E-8-1E-2, grad 5E-6-1E-2 and a
    # relative B_Z difference of 0.8-1.0 at R=1e-6 for every order) a linear term in R remains; with it only the
    # true psi_RR*R = B_Z*1e-6 remains (5E-6 of the scale for the slope, 1E-5 for the gradient)
    assert np.max(corner[:,0]) <= 2.E-5
    assert np.max(corner[:,1]) <= 3.E-5
    assert np.max(corner[:,2]) <= corner_bz[order]
    assert np.max(corner[:,3]) <= 1.E-12


def run_axis_prescribed_bc(fe_order,mp_q):
    gs_mesh = gs_Domain()
    gs_mesh.define_region('plasma',0.1,'plasma')
    gs_mesh.add_rectangle(0.5,0.5,1.0,1.0,'plasma')
    mesh_pts, mesh_lc, _ = gs_mesh.build_mesh()
    myOFT = OFT_env(nthreads=-1)
    mygs = TokaMaker(myOFT)
    mygs.settings.free_boundary = False
    mygs.settings.axis_regularity = True
    mygs.setup_model(mesh_pts, mesh_lc, order=fe_order)
    # Regular vacuum solution (Delta^* psi = 0) represented exactly by the FE space
    def psi_exact(r,z):
        return 0.5 + r**2*(1.0 + (0.5*z if fe_order > 2 else 0.0))
    psi_in = psi_exact(mygs.r[:,0],mygs.r[:,1])
    vac_eq = mygs.vac_solve(psi=psi_in.copy())
    psi_out = vac_eq.get_psi(False)
    psi_eval = mygs.get_field_eval('eval',values=psi_out)
    out = {'max_err': np.max(np.abs(psi_out-psi_in))/np.max(np.abs(psi_in)), 'corner': []}
    # Exterior boundary edges leaving the axis at the corners (0,0) and (0,1)
    for z0 in (0.0,1.0):
        on_edge = np.where((np.abs(mesh_pts[:,1]-z0) < 1.E-12) & (mesh_pts[:,0] > 1.E-12))[0]
        h = np.min(mesh_pts[on_edge,0])
        mid_err = abs(psi_eval.eval([h/2.0,z0])[0]-psi_exact(h/2.0,z0))/(psi_exact(h,z0)-psi_exact(0.0,z0))
        delta = 1.E-6
        slope = (psi_eval.eval([delta,z0])[0]-psi_eval.eval([0.0,z0])[0])/delta
        exact_slope = (psi_exact(delta,z0)-psi_exact(0.0,z0))/delta
        out['corner'].append([mid_err,abs(slope-exact_slope)/(psi_exact(h,z0)-psi_exact(0.0,z0))*h])
    out['corner'] = np.array(out['corner'])
    mp_q.put(out)
    oftpy_dump_cov()


@pytest.mark.coverage
@pytest.mark.parametrize("order", (2,3,4))
def test_axis_prescribed_bc(order):
    '''Fixed-boundary vacuum solve with prescribed (nonzero) boundary flux on a domain whose boundary meets R=0:
    for a regular vacuum flux in the FE space (0.5+R^2 for order 2, 0.5+R^2(1+Z/2) otherwise) the solution must
    reproduce the prescribed flux, including the midpoints of the exterior boundary edges leaving the axis at the
    corners (whose boundary DoFs are constraint slaves) and the zero slope in R at the corners.
    '''
    results = mp_run(run_axis_prescribed_bc,(order,))
    assert results is not None
    print("order {0}: max error {1:.4E}, corner (midpoint, slope) errors (rows Z=0,1):\n{2}".format(
        order,results['max_err'],results['corner']))
    assert np.isfinite(results['max_err']) and np.isfinite(results['corner']).all()
    assert results['max_err'] < 1.E-10
    assert np.max(results['corner']) < 1.E-8


def run_warning_case(kind):
    '''Build and solve the case `kind` (executed in a child process by `run_in_subprocess`)'''
    if kind in ('sph_F0','sph_noF0','order1','sph_p3','sph_noreg','sph_default'):
        # 'sph_default' leaves the default setting (off); 'sph_noreg' sets it False explicitly
        reg = None if kind == 'sph_default' else (kind != 'sph_noreg')
        mygs, _, _ = build_sph_solver(1 if kind == 'order1' else 3 if kind == 'sph_p3' else 2,
                                      F0=1.0 if kind == 'sph_F0' else 0.0,axis_regularity=reg)
        mygs.solve()
        return
    # Plasma region away from the axis with nonzero F0 (fixed boundary)
    gs_mesh = gs_Domain()
    gs_mesh.define_region('plasma',0.03,'plasma')
    gs_mesh.add_rectangle(1.0,0.0,0.12,0.15,'plasma')
    mesh_pts, mesh_lc, _ = gs_mesh.build_mesh()
    myOFT = OFT_env(nthreads=-1)
    mygs = TokaMaker(myOFT)
    mygs.settings.free_boundary = False
    mygs.setup_model(mesh_pts, mesh_lc, order=2, F0=1.0, full_domain=True)
    mygs.p_scale = 1.2
    mygs.ffp_scale = -2.0
    mygs.set_profiles(ffp_prof={'type': 'flat'},pp_prof={'type': 'flat'})
    mygs.init_psi()
    mygs.solve()


@pytest.mark.coverage
def test_axis_warning_F0():
    '''A fixed-boundary spheromak whose plasma touches R=0 with nonzero F0 (B_t = F/R is singular there) must
    print the geometric-axis F0 warning; the same case with F0=0 must not.
    '''
    assert AXIS_F0_WARNING in run_in_subprocess('sph_F0')
    assert AXIS_F0_WARNING not in run_in_subprocess('sph_noF0')


def test_axis_warning_off_axis_plasma():
    '''A plasma region that does not touch R=0 (Solov'ev-like box at R=1) with nonzero F0 must not print the
    geometric-axis warning.
    '''
    assert AXIS_F0_WARNING not in run_in_subprocess('off_axis')


def test_axis_warning_order2():
    '''The order 2 geometric-axis warning is printed when the plasma touches R=0 (with or without the axis
    regularity constraints), and not for order 3 or for a plasma region away from the axis.
    '''
    assert AXIS_P2_WARNING in run_in_subprocess('sph_noF0')
    out = run_in_subprocess('sph_noreg')
    assert AXIS_P2_WARNING in out
    assert AXIS_OFF_WARNING in out
    assert AXIS_OFF_WARNING not in run_in_subprocess('sph_noF0')
    # Default setting is off, so the disabled warning appears without setting anything
    out = run_in_subprocess('sph_default')
    assert AXIS_P2_WARNING in out
    assert AXIS_OFF_WARNING in out
    assert AXIS_P2_WARNING not in run_in_subprocess('sph_p3')
    assert AXIS_P2_WARNING not in run_in_subprocess('off_axis')


def test_axis_order1_smoke():
    '''An order 1 spheromak solve on an axis-touching mesh still runs, with a warning that the axis regularity
    constraint is not enforced at this order.
    '''
    assert AXIS_ORDER1_WARNING in run_in_subprocess('order1')


if __name__ == '__main__':
    run_warning_case(sys.argv[1])
    oftpy_dump_cov()
