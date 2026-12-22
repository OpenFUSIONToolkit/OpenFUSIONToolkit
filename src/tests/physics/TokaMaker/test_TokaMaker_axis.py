#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: regularity of psi and the field evaluation at the geometric axis (R=0)
import os
import sys
import functools
import subprocess
from collections import Counter
import pytest
import numpy as np
from scipy.integrate import dblquad
from scipy.spatial import cKDTree
from scipy.special import jv, jn_zeros
from tokamaker_testing import mp_run, build_sph_solver, spheromak_psi, first_axis_layer, AXIS_R_TOL
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit._interface import oftpy_dump_cov, mu0
from OpenFUSIONToolkit.TokaMaker import TokaMaker
from OpenFUSIONToolkit.TokaMaker._core import tokamaker_settings
from OpenFUSIONToolkit.TokaMaker.meshing import gs_Domain
from OpenFUSIONToolkit.TokaMaker.reconstruction import reconstruction
from OpenFUSIONToolkit.TokaMaker.util import create_power_flux_fun, eval_poloidal_field

test_dir = os.path.abspath(os.path.dirname(__file__))
AXIS_F0_WARNING = 'Plasma region touches the geometric axis (R=0) with nonzero F0'
AXIS_P2_WARNING = 'Plasma region touches the geometric axis (R=0) with order 2 elements'    # setting off
AXIS_P2_ON_WARNING = 'axis_regularity with order 2 elements reduces the accuracy of B'
AXIS_OFF_WARNING = 'axis_regularity is disabled'
AXIS_FFP_WARNING = "where F or FF' is nonzero"
AXIS_ORDER1_WARNING = 'Regularity of psi at the geometric axis (R=0) is not enforced for order 1'


@functools.lru_cache(maxsize=None)
def run_in_subprocess(kind,timeout=60):
    '''Run warning case `kind` in a fresh Python process and return its combined stdout and stderr (kept for reuse)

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


def sph_mode(r_grid,z_grid):
    '''Spheromak eigenmode of the unit cylinder (`build_sph_solver`)'''
    return spheromak_psi(r_grid,z_grid,1.0,1.0)


def sph_amplitude(mygs,psi):
    '''Amplitude of the eigenmode in `psi` (arbitrary, so found by projection onto the analytic mode)'''
    psi_eig = sph_mode(mygs.r[:,0],mygs.r[:,1])
    return psi.dot(psi_eig)/psi_eig.dot(psi_eig)


def sph_axis_bz(z):
    '''On-axis B_Z = (1/R) dpsi/dR -> (j11^2/norm) sin(pi Z) of the unit-amplitude eigenmode'''
    j11 = jn_zeros(1,1)[0]
    x_01 = jn_zeros(0,1)[0]
    return j11**2/(x_01*jv(1,x_01))*np.sin(np.pi*np.asarray(z))


SPH_Z = (0.2,0.5,0.8)


def run_sph_axis_field(fe_order,mp_q):
    mygs, _, _ = build_sph_solver(fe_order)
    mygs.solve()
    # B is linear in psi
    amp = sph_amplitude(mygs,mygs.get_psi(False))
    b_eval = mygs.get_field_eval('B')
    bz_an = sph_axis_bz(SPH_Z)
    bz_pref = sph_axis_bz(0.5)
    out = {}
    for R in (0.0,1.E-6):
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


def run_sph_axis_vertex(fe_order,mp_q):
    '''B_Z at the mesh vertices on the axis and 1e-5 to either side of them along the axis, for the spheromak'''
    mygs, mesh_pts, _ = build_sph_solver(fe_order)
    mygs.solve()
    amp = sph_amplitude(mygs,mygs.get_psi(False))
    b_eval = mygs.get_field_eval('B')
    bz_peak = sph_axis_bz(0.5)
    z = mesh_pts[(mesh_pts[:,0] == 0.0) & (mesh_pts[:,1] > 1.E-3) & (mesh_pts[:,1] < 1.0-1.E-3),1]
    b_z = np.array([[b_eval.eval([0.0,zi+dz])[2] for zi in z] for dz in (0.0,1.E-5,-1.E-5)])/amp
    errs = np.max(np.abs(b_z-sph_axis_bz(z)),axis=1)/bz_peak
    mp_q.put([errs,np.max(np.abs(b_z[1]-b_z[2]))/bz_peak,np.max(np.abs(b_z[0]-0.5*(b_z[1]+b_z[2])))/bz_peak,z.shape[0]])
    oftpy_dump_cov()


@pytest.mark.coverage
@pytest.mark.parametrize("order", (2,3,4))
def test_axis_vertex_field(order):
    '''The Hessian jumps between cells, so at a mesh vertex on the axis B_Z is the average over the two axis edges
    sharing it: it must equal the mean of the values just above and below the vertex, and for orders 2
    and 4 is more accurate than either.
    '''
    # Recorded errors at the vertices
    err_vertex = {2: 1.7E-2, 3: 4.25E-3, 4: 3.9E-5}
    results = mp_run(run_sph_axis_vertex,(order,))
    assert results is not None
    errs, jump, avg_diff, nvert = results
    print("order {0}: errors at vertex/above/below {1}, jump {2:.3E}, average defect {3:.3E} ({4} vertices)".format(
        order,errs,jump,avg_diff,nvert))
    assert nvert > 10
    assert errs[0] <= 1.1*err_vertex[order]
    if order != 3:   # For order 3 the jump is much smaller than the discretization error
        assert errs[0] < min(errs[1],errs[2])
    assert avg_diff <= 1.E-5
    assert jump >= {2: 0.1, 3: 5.E-4, 4: 5.E-5}[order]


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


@pytest.mark.coverage
@pytest.mark.parametrize("axis_regularity", (True,False))
def test_axis_constraint_p2(axis_regularity):
    '''Gradient constraint on the axis for order 2: after a solve on a mesh touching R=0 with `axis_regularity`,
    the midpoint DoF of every interior edge with exactly one axis endpoint must equal psi_B/4 (psi_B = flux at the
    off-axis endpoint) to round-off, and psi evaluated near the axis must scale as R^2 (psi/R -> 0 linearly, as
    required for regular B). With the setting off the constraint must not be imposed.
    '''
    results = mp_run(run_axis_constraint,(axis_regularity,))
    assert results is not None
    vertex_err, nedge, mid_err, ratio = results
    print("vertex ordering error {0:.3E}, {1} edges, max midpoint error {2:.3E}, ratio {3}".format(
        vertex_err,nedge,mid_err,ratio))
    assert nedge > 20
    if not axis_regularity:
        assert mid_err > 1.E-4
        return
    assert vertex_err == 0.0
    assert mid_err <= 1.E-10
    # psi(1e-3)/psi(1e-6) = 1e6 for psi ~ R^2
    assert np.allclose(ratio,1.0,rtol=1.E-3)


def test_axis_regularity_default_off():
    '''`axis_regularity` is off by default in the Python settings'''
    assert tokamaker_settings().axis_regularity is False


def build_coil_solver(coil_rect,coil_dx,fe_order):
    '''Free-boundary solver with `axis_regularity` for a coil on a mesh whose boundary region extends to R=0'''
    gs_mesh = gs_Domain(rextent=1.0,zextents=[0.0,1.0])
    gs_mesh.define_region('air',0.1,'boundary')
    gs_mesh.define_region('plasma',0.1,'plasma')
    gs_mesh.define_region('coil1',coil_dx,'coil')
    gs_mesh.add_rectangle(0.4,0.4,0.2,0.2,'plasma')
    gs_mesh.add_rectangle(*coil_rect,'coil1')
    mesh_pts, mesh_lc, mesh_reg = gs_mesh.build_mesh()
    myOFT = OFT_env(nthreads=-1)
    mygs = TokaMaker(myOFT)
    mygs.settings.axis_regularity = True
    mygs.setup_model(mesh_pts, mesh_lc, reg=mesh_reg, cond_dict=gs_mesh.get_conductors(),
                     coil_dict=gs_mesh.get_coils(), order=fe_order)
    return mygs


def run_coil_axis_field(fe_order,mp_q):
    cx1,cy1,cdx,cdy = 0.8,0.8,0.1,0.1
    mygs = build_coil_solver((cx1,cy1,cdx,cdy),0.01,fe_order)
    # Total current equal to the coil area, so the current density is unity
    mygs.set_coil_currents({'COIL1': cdx*cdy})
    vac_Eq = mygs.vac_solve()
    b_eval = vac_Eq.get_field_eval('B')
    def bz_axis(z):
        '''On-axis B_Z of a uniform winding: integral of mu0 a^2 J/(2 (a^2+(z-z')^2)^(3/2)) over the cross-section'''
        val, _ = dblquad(lambda zp,a: mu0*a**2/(2.0*(a**2+(z-zp)**2)**1.5),cx1-cdx/2,cx1+cdx/2,cy1-cdy/2,cy1+cdy/2)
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
    # With zero slope on the boundary edges only the true psi_RR*R = B_Z*1e-6 remains (5E-6 of the scale for the
    # slope, 1E-5 for the gradient); a linear term in R would give errors up to ~1E-2 and ~1 in B_Z at R=1e-6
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
    grad_eval = mygs.get_field_eval('grad',values=psi_out)
    out = {'max_err': np.max(np.abs(psi_out-psi_in))/np.max(np.abs(psi_in)), 'corner': []}
    # Exterior boundary edges leaving the axis at the corners (0,0) and (0,1)
    for z0 in (0.0,1.0):
        on_edge = np.where((np.abs(mesh_pts[:,1]-z0) < 1.E-12) & (mesh_pts[:,0] > 1.E-12))[0]
        h = np.min(mesh_pts[on_edge,0])
        mid_err = abs(psi_eval.eval([h/2.0,z0])[0]-psi_exact(h/2.0,z0))/(psi_exact(h,z0)-psi_exact(0.0,z0))
        # Slope in R next to the corner from the gradient evaluator (a finite difference is round-off limited)
        delta = 1.E-6
        slope = grad_eval.eval([delta,z0])[0]
        exact_slope = 2.0*delta*(1.0 + (0.5*z0 if fe_order > 2 else 0.0))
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


def run_sph_axis_curr(fe_order,axis_regularity,mp_q,mesh_resolution=0.05):
    '''Errors of `calc_delstar_curr` for the spheromak against J = lambda^2 psi/(mu0 R) near and on the axis'''
    mygs, _, _ = build_sph_solver(fe_order,axis_regularity=axis_regularity,mesh_resolution=mesh_resolution)
    mygs.solve()
    psi = mygs.get_psi(False)
    r, z = mygs.r[:,0], mygs.r[:,1]
    psi_eig = sph_mode(r,z)
    amp = sph_amplitude(mygs,psi)
    # Delta^* psi = -lambda^2 psi with lambda^2 = j11^2 + pi^2, and J = -Delta^* psi/(mu0 R)
    lam_sq = jn_zeros(1,1)[0]**2 + np.pi**2
    on_axis = r < AXIS_R_TOL
    j_exact = np.zeros(r.shape)
    j_exact[~on_axis] = lam_sq*amp*psi_eig[~on_axis]/(mu0*r[~on_axis])
    j_err = np.abs(mygs.calc_delstar_curr(psi)-j_exact)/np.max(np.abs(j_exact))
    # Stay away from the conducting-wall boundaries, where J includes the wall sheet current
    window = (z > 0.2) & (z < 0.8) & (r < 0.8)
    layer = first_axis_layer(mygs) & window
    mp_q.put([np.max(j_err[layer]),np.max(j_err[window & ~on_axis]),np.max(j_err[window & on_axis]),
              int(np.count_nonzero(layer))])
    oftpy_dump_cov()


# Bounds on the (first layer, interior) spheromak current density errors by (order, axis_regularity), about twice the
# recorded values: first layer 5.2E-4/2.4E-3 (order 2, off/on), 8.2E-5/6.5E-5 (order 3), 2.1E-4/9.6E-5 (order 4)
SPH_CURR_TOL = {(2,False): (1.0E-3,1.0E-2), (2,True): (5.0E-3,1.0E-2), (3,False): (1.7E-4,5.0E-3),
                (3,True): (1.4E-4,5.0E-3), (4,False): (4.2E-4,2.6E-3), (4,True): (2.0E-4,2.6E-3)}


@pytest.mark.coverage
@pytest.mark.parametrize("axis_regularity", (False,True))
@pytest.mark.parametrize("order", (2,3,4))
def test_axis_spheromak_curr(order,axis_regularity):
    '''Current density from `calc_delstar_curr` for the spheromak on a mesh touching R=0, compared with
    J = lambda^2 psi/(mu0 R) in the first node layer off the axis, over the interior and on the axis (where
    J = 0), with and without `axis_regularity`. Errors are relative to max |J|.
    '''
    results = mp_run(run_sph_axis_curr,(order,axis_regularity))
    assert results is not None
    layer_err, int_err, axis_err, nlayer = results
    print("order {0}, axis_regularity={1}: J error first layer {2:.4E}, interior {3:.4E}, on axis {4:.4E} ({5} nodes)".format(
        order,axis_regularity,layer_err,int_err,axis_err,nlayer))
    assert nlayer > 10
    assert layer_err <= SPH_CURR_TOL[(order,axis_regularity)][0]
    assert int_err <= SPH_CURR_TOL[(order,axis_regularity)][1]
    assert axis_err == 0.0


def run_sph_axis_set_psi(mp_q):
    '''B_Z on and next to the axis (R=0 and R=1e-6) of the order 3 spheromak with psi from `init_psi`,
    `set_psi` (interpolated eigenmode) and a solve'''
    mygs, _, _ = build_sph_solver(3)
    b_eval = mygs.get_field_eval('B')
    # Uniform-current initial guess (not the eigenmode): B_Z at R=0 must continue the values next to the axis
    b_init = np.array([[b_eval.eval([R,z])[2] for z in SPH_Z] for R in (0.0,1.E-6)])
    psi_eig = sph_mode(mygs.r[:,0],mygs.r[:,1])
    bz_an = sph_axis_bz(SPH_Z)
    def bz_err():
        amp = sph_amplitude(mygs,mygs.get_psi(False))
        b_eval = mygs.get_field_eval('B')
        b_z = np.array([[b_eval.eval([R,z])[2] for z in SPH_Z] for R in (0.0,1.E-6)])
        return np.max(np.abs(b_z/amp-bz_an)/bz_an)
    out = {'init': np.max(np.abs(b_init[0]/b_init[1]-1.0))}
    mygs.set_psi(psi_eig.copy())
    out['set'] = bz_err()
    mygs.solve()
    out['solve'] = bz_err()
    mp_q.put(out)
    oftpy_dump_cov()


@pytest.mark.coverage
def test_axis_set_psi():
    '''With `axis_regularity` psi set without a solve must satisfy the axis constraints: B_Z on and next to the
    axis of an interpolated exact psi passed to `set_psi` is then about as accurate as after a solve (without the
    constraints B_Z at R=1e-6 picks up the slope error over R). After `init_psi` B_Z at R=0 and R=1e-6 must agree.
    '''
    results = mp_run(run_sph_axis_set_psi,())
    assert results is not None
    print("B_Z(R=0) errors: {0}".format(results))
    assert results['init'] <= 5.E-3
    assert results['set'] <= 6.E-3
    assert results['solve'] <= 4.6E-3


def run_sph_inductance(fe_order,axis_regularity,mp_q):
    '''Plasma self-inductance of the spheromak and its value from the flux and current density at the nodes'''
    mygs, _, _ = build_sph_solver(fe_order,axis_regularity=axis_regularity)
    mygs.solve()
    Lp, Mcoil = mygs._tMaker_equil.calc_inductance()
    psi = mygs.get_psi(False)
    jtor = mygs.calc_jtor_plasma()
    Ip = mygs.compute_area_integral(jtor)
    # L = 2*pi*int(J psi dA)/Ip^2, as the plasma flux is the total flux for a fixed boundary without coils
    mp_q.put([float(Lp),float(2.0*np.pi*mygs.compute_area_integral(jtor*psi)/Ip**2),Mcoil.shape[0]])
    oftpy_dump_cov()


@pytest.mark.coverage
@pytest.mark.parametrize("order", (2,3))
def test_axis_plasma_inductance(order):
    '''Plasma self-inductance (`calc_inductance`) on a mesh touching R=0: it must be finite, agree with and
    without `axis_regularity`, and agree with 2*pi*int(J psi)/Ip^2 (the fixed-boundary flux is the plasma flux).
    '''
    results = {}
    for reg in (False,True):
        results[reg] = mp_run(run_sph_inductance,(order,reg))
        assert results[reg] is not None
        Lp, L_ref, ncoils = results[reg]
        print("order {0}, axis_regularity={1}: L = {2:.8E}, from J and psi {3:.8E}".format(order,reg,Lp,L_ref))
        assert np.isfinite(Lp) and ncoils == 0
        assert abs(Lp/L_ref-1.0) < 5.E-4
    assert abs(results[True][0]/results[False][0]-1.0) < 1.E-4


def run_axis_probe(mp_q):
    'Reconstruction magnetic probes and `eval_poloidal_field` at R=0 for the vacuum field of a coil'
    mygs = build_coil_solver((0.8,0.8,0.1,0.1),0.02,3)
    mygs.set_coil_currents({'COIL1': 1.E4})
    mygs.replace_eq(mygs.vac_solve())
    b_eval = mygs.get_field_eval('B')
    # Probes on and next to the axis, measuring B_Z then B_R
    locs = [(0.0,0.33),(1.E-6,0.33)]   # inside an axis edge, not at a mesh vertex
    recon = reconstruction(mygs)
    for norm in ((0.0,0.0,1.0),(1.0,0.0,0.0)):
        for loc in locs:
            recon.add_Mirnov(loc,norm,0.0,1.0)
    recon.setup_constraints()
    signal = recon.eval_error(vacuum=True)[:,1]
    b_ref = np.array([b_eval.eval(loc) for loc in locs])
    psi = mygs.get_psi(False)
    try:
        eval_poloidal_field(mygs,psi,[[0.0,0.33]])
        raised = False
    except ValueError:
        raised = True
    bz_near = eval_poloidal_field(mygs,psi,[[1.E-6,0.33]])[2][0]
    mp_q.put([signal,b_ref,raised,bz_near])
    oftpy_dump_cov()


@pytest.mark.coverage
def test_axis_field_probes():
    '''On the axis the reconstruction field probes must use the same regular limit as the B evaluator (B_R = 0,
    B_Z = d2psi/dR2), and `eval_poloidal_field` must raise an error instead of dividing by R=0.
    '''
    results = mp_run(run_axis_probe,())
    assert results is not None
    signal, b_ref, raised, bz_near = results
    print("probe signals {0}, evaluator {1}".format(signal,b_ref))
    bz = b_ref[0,2]
    assert np.isfinite(signal).all() and abs(bz) > 0.0
    assert np.allclose(signal[:2],b_ref[:,2],rtol=1.E-8,atol=0.0)
    assert signal[2] == 0.0
    assert abs(signal[3]-b_ref[1,0]) <= 1.E-8*abs(bz)
    assert raised
    assert np.isclose(bz_near,bz,rtol=1.E-3,atol=0.0)


def run_mirror_axis_pressure(mp_q):
    'Sloshing-ion pressure in a small mirror on and next to the axis'
    gs_mesh = gs_Domain(rextent=0.6,zextents=[-1.2,1.2])
    gs_mesh.define_region('air',0.06,'boundary')
    gs_mesh.define_region('plasma',0.03,'plasma')
    gs_mesh.define_region('mup',0.02,'coil')
    gs_mesh.define_region('mlo',0.02,'coil')
    gs_mesh.add_rectangle(0.075,0.0,0.15,1.4,'plasma')   # R in [0,0.15], Z in [-0.7,0.7]
    gs_mesh.add_rectangle(0.25,0.9,0.1,0.1,'mup')
    gs_mesh.add_rectangle(0.25,-0.9,0.1,0.1,'mlo')
    mesh_pts, mesh_lc, mesh_reg = gs_mesh.build_mesh()
    myOFT = OFT_env(nthreads=-1)
    mygs = TokaMaker(myOFT)
    mygs.settings.mirror_mode = True
    mygs.settings.axis_regularity = True
    mygs.setup_model(mesh_pts, mesh_lc, reg=mesh_reg, coil_dict=gs_mesh.get_coils(),
                     cond_dict=gs_mesh.get_conductors(), order=3)
    mygs.set_limiter_points(np.array([[0.12,0.0]]))
    mygs.set_coil_currents({'MUP': -5.E5, 'MLO': -5.E5})
    mygs.set_psi(mygs.vac_solve().get_psi(False))
    mygs.set_profiles(pp_prof=create_power_flux_fun(40,4.0,1.0))
    mygs.set_targets(Ip=1.E-6)
    mygs.init_psi()
    mygs.alam = 0.0
    mygs.settings.nl_tol = 1.E-7
    mygs.update_settings()
    mygs.set_targets(pax=1.E3)
    mygs.solve()
    mygs.set_mirror_slosh(2.0,2.0,0.9)
    mygs.solve()
    p_eval = mygs.get_field_eval('P')
    mp_q.put([[p_eval.eval([R,z])[0] for R in (0.0,1.E-6)] for z in (0.1,0.3)])
    oftpy_dump_cov()


@pytest.mark.coverage
def test_axis_mirror_pressure():
    '''The anisotropic (sloshing-ion) pressure depends on |B|, so on the axis it must use the regular field limit:
    the perpendicular pressure at R=0 must agree with that next to the axis.
    '''
    results = np.array(mp_run(run_mirror_axis_pressure,(),timeout=120))
    print("P_perp at (R=0, R=1e-6):\n{0}".format(results))
    assert np.isfinite(results).all() and np.min(results[:,1]) > 0.0
    assert np.allclose(results[:,0],results[:,1],rtol=1.E-3,atol=0.0)


def run_warning_case(kind):
    '''Build and solve the case `kind` (executed in a child process by `run_in_subprocess`)'''
    if kind in ('sph_F0','sph_noF0','order1','sph_p3','sph_noreg','sph_noreg_p3','sph_default'):
        # 'sph_default' leaves the default setting (off); 'sph_noreg*' set it False explicitly
        reg = None if kind == 'sph_default' else (not kind.startswith('sph_noreg'))
        mygs, _, _ = build_sph_solver(1 if kind == 'order1' else 3 if kind.endswith('p3') else 2,
                                      F0=1.0 if kind == 'sph_F0' else 0.0,axis_regularity=reg)
        mygs.solve()
        return
    if kind.startswith('ffp_'):
        # Spheromak with the plasma reaching the axis: flat or linear FF' (vanishing at the LCFS), optionally with the
        # boundary (and so axis and LCFS) flux offset from zero. 'ffp_flat_copy' solves again after replacing the
        # equilibrium with a copy of itself
        mygs, _, _ = build_sph_solver(2)
        if 'flat' in kind:
            mygs.set_profiles(ffp_prof={'type': 'flat'},pp_prof={'type': 'flat'})
            mygs.settings.nl_tol = 1.E-8
            mygs.update_settings()
        offset = 0.5 if kind.endswith('offset') else 0.0
        if offset != 0.0:
            psi = mygs.get_psi(False)
            mygs.set_psi(psi + offset,update_bounds=True)
        mygs.solve()
        if offset != 0.0:
            print('AXIS_PSI {0:.6f}'.format(mygs.get_field_eval('psi').eval([0.0,0.5])[0]))
        if kind.endswith('copy'):
            mygs.replace_eq(mygs.copy_eq())
            mygs.solve()
        return
    if kind in ('open_F0','open_noF0'):
        # Plasma region extending to R=0 with the plasma limited away from the axis (open flux around the axis)
        gs_mesh = gs_Domain(rextent=1.6,zextents=[-0.8,0.8])
        gs_mesh.define_region('air',0.1,'boundary')
        gs_mesh.define_region('plasma',0.05,'plasma')
        gs_mesh.define_region('vfu',0.05,'coil')
        gs_mesh.define_region('vfl',0.05,'coil')
        gs_mesh.add_rectangle(0.45,0.0,0.9,0.6,'plasma')   # R in [0,0.9]
        gs_mesh.add_rectangle(1.2,0.5,0.1,0.1,'vfu')
        gs_mesh.add_rectangle(1.2,-0.5,0.1,0.1,'vfl')
        mesh_pts, mesh_lc, mesh_reg = gs_mesh.build_mesh()
        myOFT = OFT_env(nthreads=-1)
        mygs = TokaMaker(myOFT)
        mygs.setup_model(mesh_pts, mesh_lc, reg=mesh_reg, coil_dict=gs_mesh.get_coils(),
                         cond_dict=gs_mesh.get_conductors(), order=2, F0=1.0 if kind == 'open_F0' else 0.0)
        mygs.set_profiles(ffp_prof={'type': 'flat'},pp_prof={'type': 'flat'})
        mygs.set_targets(Ip=1.E5,Ip_ratio=1.0)
        mygs.init_psi(0.5,0.0,0.2,1.0,0.0)
        theta = np.linspace(0.0,2.0*np.pi,20,endpoint=False)
        mygs.set_coil_reg(reg_terms=[mygs.coil_reg_term({name: 1.0},weight=1.E-4) for name in mygs.coil_sets])
        mygs.set_isoflux_constraints(np.column_stack((0.5+0.25*np.cos(theta),0.25*np.sin(theta))))
        mygs.solve()
        print('AXIS_PLASMA_BOUNDS {0:.6E} {1:.6E}'.format(*mygs.psi_bounds))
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
    '''Setup warnings for a plasma region touching R=0: with the setting off order 2 gets the order advice (instead of
    the "disabled" message) and order 3 the "disabled" message; with the setting on only order 2 is warned; nothing
    for a plasma region away from the axis.
    '''
    messages = (AXIS_P2_WARNING,AXIS_P2_ON_WARNING,AXIS_OFF_WARNING)
    expected = {'sph_noF0': AXIS_P2_ON_WARNING, 'sph_noreg': AXIS_P2_WARNING, 'sph_default': AXIS_P2_WARNING,
                'sph_noreg_p3': AXIS_OFF_WARNING, 'sph_p3': None, 'off_axis': None}
    for kind, message in expected.items():
        out = run_in_subprocess(kind)
        for other in messages:
            assert out.count(other) == (1 if other == message else 0), (kind,other)


@pytest.mark.coverage
def test_axis_warning_ffp():
    '''The warning for F or FF' nonzero on the axis when the plasma reaches it: printed for flat FF' (also when the
    axis and LCFS flux are offset from zero by the prescribed boundary flux), not for FF' linear in psi.
    '''
    assert AXIS_FFP_WARNING in run_in_subprocess('ffp_flat')
    assert AXIS_FFP_WARNING not in run_in_subprocess('ffp_linear')
    for kind, expected in (('ffp_flat_offset',True),('ffp_linear_offset',False)):
        out = run_in_subprocess(kind)
        assert 'AXIS_PSI 0.500000' in out
        assert (AXIS_FFP_WARNING in out) == expected


def test_axis_warning_open_flux():
    '''Plasma region touching R=0 with open flux around the axis (LCFS flux above the axis value of zero): F = F0 on
    the axis, so nonzero F0 is warned and nothing is warned about F or FF' there (flat FF').
    '''
    for kind, expected in (('open_F0',True),('open_noF0',False)):
        out = run_in_subprocess(kind)
        lcfs, axis = [float(v) for v in out.split('AXIS_PLASMA_BOUNDS')[1].split()[:2]]
        assert lcfs > 0.01*(axis-lcfs) > 0.0
        assert (AXIS_F0_WARNING in out) == expected
        assert AXIS_FFP_WARNING not in out


def test_axis_warning_copy():
    '''Issued warnings are kept when the equilibrium is copied, so a solve from a copy does not repeat them'''
    assert run_in_subprocess('ffp_flat_copy').count(AXIS_FFP_WARNING) == 1


def test_axis_order1_smoke():
    '''An order 1 spheromak solve on an axis-touching mesh still runs, with a warning that the axis regularity
    constraint is not enforced at this order.
    '''
    assert AXIS_ORDER1_WARNING in run_in_subprocess('order1')


if __name__ == '__main__':
    run_warning_case(sys.argv[1])
    oftpy_dump_cov()
