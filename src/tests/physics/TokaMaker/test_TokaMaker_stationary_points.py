#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: the magnetic axis and active X-point are stationary points of psi on coarse meshes, where grad(psi)
# jumps noticeably between elements
import pytest
import numpy as np
from tokamaker_testing import mp_run, create_ITER_mesh, setup_ITER_gs, set_ITER_constraints, ITER_isoflux_pts, ITER_x_point
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit._interface import oftpy_dump_cov
from OpenFUSIONToolkit.TokaMaker import TokaMaker
from OpenFUSIONToolkit.TokaMaker.util import create_power_flux_fun


def slope_sign_changes(mygs,pt,radius=1.E-6):
    '''Number of sign changes of the slope of psi away from `pt`, around `pt`

    This is 0 at an extremum, 4 or more at a saddle, and 2 where psi is not stationary, including on element
    edges and vertices, where |grad(psi)| does not vanish at a stationary point.
    '''
    theta = 2.0*np.pi*(np.arange(2048)+0.5)/2048
    circle = radius*np.column_stack((np.cos(theta),np.sin(theta)))
    grad = mygs.get_field_eval('dPSI').eval(pt[:2]+circle)[:,:2]
    slope_sign = np.sign(np.sum(grad*circle,axis=1))
    return int(np.sum(slope_sign != np.roll(slope_sign,1)))


def create_ring_mesh(nr,ntheta,inner,R0=1.0,a=0.3):
    '''Mesh of a circle from `nr` rings of `ntheta` points around a single vertex, offset from the center by `inner`'''
    pts = [[R0+inner[0],inner[1]]]
    for m in range(1,nr+1):
        theta = 2.0*np.pi*(np.arange(ntheta)+0.5*(m % 2))/ntheta
        for t in theta:
            pts.append([R0+a*m/nr*np.cos(t)+inner[0]*(1.0-m/nr),a*m/nr*np.sin(t)+inner[1]*(1.0-m/nr)])
    def ind(m,i):
        return 1+(m-1)*ntheta+i % ntheta
    cells = [[0,ind(1,i),ind(1,i+1)] for i in range(ntheta)]
    for m in range(1,nr):
        for i in range(ntheta):
            j = i+m % 2
            cells.append([ind(m,i),ind(m+1,j),ind(m,i+1)])
            cells.append([ind(m,i),ind(m+1,j-1),ind(m+1,j)])
    return np.array(pts), np.array(cells)


def run_axis_case(mesh_args,z_shifts,fe_order,mp_q):
    myOFT = OFT_env(nthreads=-1)
    pts, cells = create_ring_mesh(*mesh_args)
    prof = create_power_flux_fun(40,1.5,2.0)
    results = []
    for z_shift in z_shifts:
        mygs = TokaMaker(myOFT)
        mygs.settings.free_boundary = False
        mygs.settings.pm = False
        mygs.setup_model(pts+np.array([[0.0,z_shift]]),cells,order=fe_order,F0=1.0)
        mygs.set_targets(Ip=1.E6,pax=2.E4)
        mygs.set_profiles(ffp_prof=prof,pp_prof=prof)
        mygs.init_psi()
        try:
            mygs.solve()
        except ValueError:
            results.append(None)
            continue
        axis = np.array(mygs.o_point)[:2]
        results.append([axis[0],axis[1]-z_shift,slope_sign_changes(mygs,axis)])
    mp_q.put(results)
    oftpy_dump_cov()


@pytest.mark.coverage
def test_axis_vertical_shift():
    '''The axis of a fixed-boundary equilibrium moves with the mesh when both are shifted vertically

    Only the height of the innermost vertex (5 cm from the axis) relative to Z = 0 changes between the solves.
    '''
    inner = [0.03,-0.05]
    z_vertex = np.array([-0.05,1.E-4,-1.E-4,1.E-3])
    results = mp_run(run_axis_case,((3,8,inner),z_vertex-inner[1],3))
    assert results is not None and None not in results, "FAILED: error in solve!"
    for result in results:
        assert result[2] == 0
        assert np.allclose(result[:2],results[0][:2],rtol=0.0,atol=1.E-6)


@pytest.mark.coverage
@pytest.mark.parametrize("mesh_args,z_shift", (
    ((2,7,[0.06306,-0.04982]),0.08973),
    ((2,5,[-0.04552,-0.04315]),0.00739),
    ((3,8,[0.03147,0.00577]),-0.04462),
))
def test_axis_on_element_edge(mesh_args,z_shift):
    '''The axis is a maximum of psi when no element has a zero of grad(psi) inside it, so that it is on an edge'''
    results = mp_run(run_axis_case,(mesh_args,[z_shift],2))
    assert results is not None and None not in results, "FAILED: error in solve!"
    assert results[0][2] == 0
    # Close to the axis of the same case with fourth order elements
    assert np.allclose(results[0][:2],[1.0171,0.0],rtol=0.0,atol=1.E-2)


def run_xpoint_case(mesh_resolution,fe_order,offsets,mp_q):
    mesh_file = 'ITER_mesh_{0}.h5'.format(mesh_resolution)
    create_ITER_mesh(mesh_resolution,mesh_file)
    mygs = setup_ITER_gs(OFT_env(nthreads=-1),fe_order,mesh_file=mesh_file)
    mygs.settings.pm = False
    mygs.update_settings()
    set_ITER_constraints(mygs)
    # Pedestal profiles with a finite source at the LCFS
    psi_prof = np.array([0.0,0.1,0.3,0.5,0.7,0.85,0.925,0.95,0.975,1.0])
    ffp_prof = np.array([1.0,0.571,0.355,0.233,0.155,0.112,0.071,-0.002,-0.205,-0.615])
    pp_prof = np.array([1.0,1.868,1.758,1.235,0.881,0.75,0.91,1.642,3.084,9.252])
    results = []
    for offset in offsets:
        target = ITER_x_point+np.array([offset])
        mygs.set_isoflux_constraints(np.vstack((ITER_isoflux_pts,target)))
        mygs.set_saddle_constraints(target)
        mygs.set_profiles(ffp_prof={'type': 'linterp', 'x': psi_prof, 'y': ffp_prof},
                          pp_prof={'type': 'linterp', 'x': psi_prof, 'y': pp_prof})
        mygs.init_psi(6.3,0.5,2.0,1.4,0.0)
        try:
            mygs.solve()
        except ValueError:
            results.append(None)
            continue
        results.append([bool(mygs.diverted),slope_sign_changes(mygs,mygs.lim_point),slope_sign_changes(mygs,mygs.o_point)])
    mp_q.put(results)
    oftpy_dump_cov()


@pytest.mark.coverage
@pytest.mark.parametrize("mesh_resolution,fe_order,offsets", (
    (0.7,3,[[-0.045,-0.027],[-0.035,-0.021],[-0.025,-0.015],[-0.02,-0.012]]),
    (0.45,2,[[-0.04,0.05],[0.0,0.1],[0.12,0.0]]),
))
def test_xpoint_is_saddle(mesh_resolution,fe_order,offsets):
    '''The active X-point is a saddle and the axis a maximum of psi for a diverted case with elements over 20 cm wide

    Only the target location of the X-point changes between the solves. The axis is on an element edge for part of
    the second order cases.
    '''
    results = mp_run(run_xpoint_case,(mesh_resolution,fe_order,offsets),timeout=60)
    assert results is not None and None not in results, "FAILED: error in solve!"
    for diverted, xpoint_changes, axis_changes in results:
        assert diverted
        assert xpoint_changes >= 4
        assert axis_changes == 0


def run_uniform_start_case(fe_order,mp_q):
    myOFT = OFT_env(nthreads=-1)
    pts, cells = create_ring_mesh(4,12,[0.0,0.0])
    mygs = TokaMaker(myOFT)
    mygs.settings.free_boundary = False
    mygs.settings.pm = False
    mygs.settings.nl_tol = 1.E-12 # So that the remaining difference does not depend on the initial psi
    mygs.setup_model(pts,cells,order=fe_order,F0=1.0,full_domain=True)
    mygs.p_scale = 1.2
    mygs.ffp_scale = -2.0
    mygs.set_profiles(ffp_prof={'type': 'flat'},pp_prof={'type': 'flat'})
    results = []
    for uniform in (False,True):
        mygs.init_psi()
        if uniform:
            mygs.set_psi(np.zeros((mygs.np,)),update_bounds=True)
        try:
            mygs.solve()
        except ValueError as err:
            results.append(str(err))
            continue
        results.append(mygs.get_psi(False))
    mp_q.put(results)
    oftpy_dump_cov()


@pytest.mark.coverage
@pytest.mark.parametrize("fe_order", (2,3))
def test_uniform_psi_start(fe_order):
    '''A full-domain solve, whose source does not depend on psi, reaches the same solution from psi = 0, which has no
    stationary points, as from the default initial psi'''
    results = mp_run(run_uniform_start_case,(fe_order,))
    assert results is not None, "FAILED: process died!"
    for result in results:
        assert not isinstance(result,str), result
    assert np.abs(results[0]).max() > 0.0
    assert np.allclose(results[1],results[0],rtol=0.0,atol=1.E-6*np.abs(results[0]).max())


def run_uniform_xpoint_case(mp_q):
    mesh_file = 'ITER_mesh_1.0.h5'
    create_ITER_mesh(1.0,mesh_file)
    mygs = setup_ITER_gs(OFT_env(nthreads=-1),2,mesh_file=mesh_file)
    mygs.init_psi(6.3,0.5,2.0,1.4,0.0)
    # A maximum in the plasma region and a stronger one below it, with an X-point between them
    def peak(Z):
        return np.exp(-((mygs.r[:,0]-6.3)**2+(mygs.r[:,1]-Z)**2)/4.0)
    results = []
    for psi in (peak(1.0)+1.3*peak(-3.9), np.zeros((mygs.np,))):
        mygs.set_psi(psi,update_bounds=True)
        x_points, diverted = mygs.get_xpoints()
        results.append([0 if x_points is None else len(x_points), bool(diverted)])
    mp_q.put(results)
    oftpy_dump_cov()


@pytest.mark.coverage
def test_uniform_psi_clears_xpoints():
    '''X-points and the diverted flag of a previous psi do not remain when psi is replaced by a uniform one'''
    results = mp_run(run_uniform_xpoint_case,())
    assert results is not None, "FAILED: process died!"
    assert results[0][0] > 0 and results[0][1]
    assert results[1] == [0, False]


def run_point_types_case(mesh_resolution,fe_order,fields,mp_q):
    mesh_file = 'ITER_mesh_{0}.h5'.format(mesh_resolution)
    create_ITER_mesh(mesh_resolution,mesh_file)
    mygs = setup_ITER_gs(OFT_env(nthreads=-1),fe_order,mesh_file=mesh_file)
    mygs.init_psi(6.3,0.5,2.0,1.4,0.0)
    wall = np.intersect1d(mygs.lc[mygs.reg==1],mygs.lc[mygs.reg!=1])
    inner_wall = wall[mygs.r[wall,0]<5.0]
    results = []
    for peaks in fields:
        psi = np.zeros((mygs.np,))
        for R, Z, width, height in peaks:
            psi += height*np.exp(-((mygs.r[:,0]-R)**2+(mygs.r[:,1]-Z)**2)/(2.0*width**2))
        mygs.set_psi(psi,update_bounds=True)
        x_points, _ = mygs.get_xpoints()
        x_points = [] if x_points is None else x_points
        axis = np.array(mygs.o_point)[:2]
        results.append({
            'axis': axis,
            'axis_changes': slope_sign_changes(mygs,axis),
            'x_changes': [slope_sign_changes(mygs,x_point) for x_point in x_points],
            'bounds': np.array(mygs.psi_bounds),
            'inner_wall_max': psi[inner_wall].max(),
        })
    mp_q.put(results)
    oftpy_dump_cov()


@pytest.mark.coverage
@pytest.mark.parametrize("mesh_resolution,fe_order", ((1.0,2),(1.0,3),(0.7,2)))
def test_point_types(mesh_resolution,fe_order):
    '''Maxima, minima and saddles of a prescribed psi are told apart: the axis is the highest maximum in the plasma
    region, and only saddles are returned as X-points

    The flux is a sum of Gaussian peaks (and dips) inside the plasma region.
    '''
    fields = (
        # Two peaks and a dip: a second maximum and a minimum that are not X-points
        ((5.4,0.0,0.7,1.0),(6.9,1.2,0.6,0.8),(6.4,-1.6,0.6,-0.7)),
        # Two peaks, the higher one found last
        ((6.3,-1.3,0.7,0.7),(6.3,1.6,0.7,1.0)),
        # Only a dip, so that there is no axis
        ((6.3,0.5,0.8,-1.0),),
        # Limited on the inner wall, with a higher flux at the outer wall and no X-point in between, only dips
        ((4.84,0.87,0.59,0.67),(5.54,-0.59,1.32,-0.81),(7.27,-2.04,0.79,0.49),(5.69,3.33,0.94,-0.45)),
        # Limited on the inner wall, with the only X-point beyond a dip
        ((5.811601,-0.707469,0.894655,0.921317),(5.779871,-1.747735,0.904621,0.30151),
         (5.610329,-0.365739,0.535561,-0.687952),(7.123129,3.510685,0.74832,0.759403)),
        # Dips on all sides of the axis, so that every wall point is beyond one of them
        ((6.2,0.5,0.8,1.0),)+tuple((6.2+1.3*np.cos(t),0.5+1.3*np.sin(t),0.4,-0.6) for t in 0.4*np.pi*np.arange(5)),
    )
    results = mp_run(run_point_types_case,(mesh_resolution,fe_order,fields))
    assert results is not None, "FAILED: process died!"
    for result, peak in zip(results[:2],((5.4,0.0),(6.3,1.6))):
        assert result['axis_changes'] == 0
        assert np.allclose(result['axis'],peak,rtol=0.0,atol=0.1)
        assert len(result['x_changes']) > 0
        assert min(result['x_changes']) >= 4, result['x_changes']
    # No plasma: both flux bounds are the largest flux on the mesh
    assert results[2]['x_changes'] == []
    assert results[2]['bounds'][0] == pytest.approx(results[2]['bounds'][1])
    # Neither the flux at the outer wall nor the X-point sets the boundary if they are beyond a dip
    for result in results[3:5]:
        assert result['bounds'][0] == pytest.approx(result['inner_wall_max'],abs=1.E-3)
        assert result['bounds'][0] < result['bounds'][1]
        assert all(changes >= 4 for changes in result['x_changes'])
    # The boundary is still set by the wall or an X-point, where psi is small and positive
    assert 0.0 < results[5]['bounds'][0] < 0.1


def run_smooth_minima_case(fe_order,offsets,mp_q):
    # Triangles with sides along R and Z, and vertices at all stationary points
    nr, nz = 14, 12
    R, Z = np.meshgrid(0.65+0.05*np.arange(nr+1),0.05*(np.arange(nz+1)-nz//2))
    corner = (np.arange(nz)[:,None]*(nr+1)+np.arange(nr)).ravel()
    cells = np.vstack((np.column_stack((corner,corner+1,corner+nr+2)),np.column_stack((corner,corner+nr+2,corner+nr+1))))
    mygs = TokaMaker(OFT_env(nthreads=-1))
    mygs.setup_mesh(np.column_stack((R.ravel(),Z.ravel())),cells)
    mygs.setup_regions()
    mygs.setup(order=fe_order,F0=1.0)
    psi = 50.0*((mygs.r[:,0]-1.0)**2-0.15**2)**2+2.0*mygs.r[:,1]**2
    results = []
    for offset in offsets:
        for sign in (1.0,-1.0):
            mygs.set_psi(sign*psi+offset,update_bounds=True)
            results.append((mygs.psi_bounds[1]-mygs.psi_bounds[0],np.array(mygs.o_point)[:2]))
    mp_q.put(results)
    oftpy_dump_cov()


@pytest.mark.coverage
@pytest.mark.parametrize("fe_order", (2,4))
def test_smooth_minima(fe_order):
    '''A smooth psi with two minima and a saddle at mesh vertices has no axis, and its negative has the axis at one of
    the minima, whatever constant is added to psi

    The gradient is zero to round-off on all sides of these vertices, and round-off grows with the constant.
    '''
    results = mp_run(run_smooth_minima_case,(fe_order,(0.0,1.0,-100.0)))
    assert results is not None, "FAILED: process died!"
    for height, _ in results[::2]:
        assert height == pytest.approx(0.0,abs=1.E-12)
    for height, axis in results[1::2]:
        assert height == pytest.approx(50.0*0.15**4,rel=1.E-2)
        assert np.allclose((abs(axis[0]-1.0),axis[1]),(0.15,0.0),rtol=0.0,atol=5.E-3)
