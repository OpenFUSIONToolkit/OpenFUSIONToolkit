#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: eddy-current response of a conductor touching the geometric axis (R=0)
import pytest
import numpy as np
from scipy.interpolate import CubicSpline
from tokamaker_testing import mp_run, first_axis_layer, AXIS_R_TOL
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit._interface import oftpy_dump_cov
from OpenFUSIONToolkit.TokaMaker import TokaMaker, MUGToksim
from OpenFUSIONToolkit.TokaMaker.meshing import gs_Domain


ETA_PLATE = 1.E-5
# Bounds on the (first layer, interior) plate current density errors by (order, axis_regularity), about twice the
# recorded values: first layer 1.0E-4/6.0E-3 (order 2, off/on), 7.4E-5/6.7E-5 (order 3), 5.2E-5/4.6E-5 (order 4)
PLATE_CURR_TOL = {(2,False): (2.1E-4,1.0E-1), (2,True): (1.2E-2,1.0E-1), (3,False): (1.5E-4,6.0E-2),
                  (3,True): (1.4E-4,6.0E-2), (4,False): (1.1E-4,4.5E-2), (4,True): (1.0E-4,4.5E-2)}


def build_plate_mesh(plate_dx,coil=False):
    '''Coarse mesh with a plasma region and a resistive plate (conductor) that touches R=0, as for the vessel of a
    dipole device, optionally with a coil below the plasma'''
    gs_mesh = gs_Domain(rextent=1.2,zextents=[-0.8,0.8])
    gs_mesh.define_region('air',0.15,'boundary')
    gs_mesh.define_region('plasma',0.1,'plasma')
    gs_mesh.define_region('plate',plate_dx,'conductor',eta=ETA_PLATE)
    if coil:
        gs_mesh.define_region('coil',0.05,'coil',nTurns=10)
    gs_mesh.add_rectangle(0.5,0.0,0.6,0.4,'plasma')
    gs_mesh.add_rectangle(0.5,0.45,1.0,0.05,'plate')   # R in [0,1.0], Z in [0.425,0.475]; touches R=0
    if coil:
        gs_mesh.add_rectangle(0.9,-0.4,0.1,0.1,'coil')
    return gs_mesh


def run_axis_conductor_case(fe_order,axis_regularity,mp_q):
    '''Eddy-current (psi_dt) response of a plate that spans R=0 (`build_plate_mesh`)

    Returns the error in the regularity of psi on the plate-axis edges, in the axial field Bz(R=0) and the
    errors of the eddy-current density against Ohm's law in the plate.
    '''
    gs_mesh = build_plate_mesh(0.01,coil=True)   # resolution gives several edges on the axis
    mesh_pts, mesh_lc, mesh_reg = gs_mesh.build_mesh()
    coil_dict = gs_mesh.get_coils()
    cond_dict = gs_mesh.get_conductors()
    myOFT = OFT_env(nthreads=-1)
    mygs = TokaMaker(myOFT)
    mygs.settings.axis_regularity = axis_regularity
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
    edge_errs = []
    nedge = 0
    seen = set()
    for c in np.where(plate_cells)[0]:
        for a, b in ((0,1),(1,2),(2,0)):
            ia, ib = mygs.lc[c,a], mygs.lc[c,b]
            if (mygs.r[ia,0] < AXIS_R_TOL) == (mygs.r[ib,0] < AXIS_R_TOL):
                continue
            if mygs.r[ia,0] >= AXIS_R_TOL:
                ia, ib = ib, ia
            if (ia,ib) in seen:
                continue
            seen.add((ia,ib))
            mid = 0.5*(mygs.r[ia,:2]+mygs.r[ib,:2])
            nedge += 1
            edge_errs.append(abs(psi_eval.eval(mid)[0]-psi[ib]/4.0)/max(abs(psi[ib]),1.E-30))
    # Axial field on the axis versus the first off-axis point (must be finite and continuous)
    axis_pts = plate_nodes[mygs.r[plate_nodes,0] < AXIS_R_TOL]
    bz_errs = []
    for i in axis_pts:
        b0 = B_eval.eval(mygs.r[i,:2])
        b1 = B_eval.eval(mygs.r[i,:2]+np.r_[0.01,0.0])
        bz_errs.append(abs(b0[2]-b1[2])/max(abs(b1[2]),1.E-30))
    # Reduce with np.max (the builtin max silently drops NaN) after checking everything sampled is finite
    assert len(edge_errs) > 0 and len(bz_errs) > 0
    assert np.isfinite(edge_errs).all() and np.isfinite(bz_errs).all()
    assert np.isfinite(psi).all() and np.isfinite(dpsi).all()
    edge_err = np.max(edge_errs)
    bz_err = np.max(bz_errs)
    # Eddy current density against Ohm's law, J = -(dpsi/dt)/(eta R) (zero on the axis), with dpsi/dt from the
    # reference flux dpsi*gamma and time step 1/gamma set above
    _, jtor = mygs.get_conductor_currents(psi)
    r, z = mygs.r[:,0], mygs.r[:,1]
    on_axis = r < AXIS_R_TOL
    j_ohm = np.zeros(r.shape)
    j_ohm[~on_axis] = -(psi[~on_axis]-dpsi[~on_axis]*gamma)*gamma/(ETA_PLATE*r[~on_axis])
    j_err = np.abs(jtor-j_ohm)/np.max(np.abs(j_ohm[plate_nodes]))
    # Stay away from the plate faces, where the nodal current density averages with the surrounding air
    window = np.zeros(r.shape,dtype=bool)
    window[plate_nodes] = True
    window &= (z > 0.435) & (z < 0.465) & (r < 0.8)
    layer = first_axis_layer(mygs) & window
    j_errs = [np.max(j_err[layer]),np.max(j_err[window & ~on_axis]),np.max(j_err[window & on_axis])]
    mp_q.put([edge_err,bz_err,j_errs,int(np.count_nonzero(layer)),nedge,axis_pts.shape[0]])
    oftpy_dump_cov()


@pytest.mark.parametrize("axis_regularity", (False,True))
@pytest.mark.parametrize("order", (2,3,4))
def test_axis_conductor_eddy(order,axis_regularity):
    '''A conductor touching R=0 with a psi_dt source (eddy-current response, as in the dipole vessel): the current
    density must follow Ohm's law in the plate, including the first node layer off the axis, with and without
    `axis_regularity`. With the setting psi must also be regular (psi ~ R^2) in the plate cells touching the axis,
    and Bz must be finite and continuous at R=0.'''
    results = mp_run(run_axis_conductor_case,(order,axis_regularity))
    assert results is not None
    edge_err, bz_err, j_errs, nlayer, nedge, naxis = results
    print("order {0}, axis_regularity={1}: J error first layer {2:.4E}, interior {3:.4E}, on axis {4:.4E} ({5} nodes)".format(
        order,axis_regularity,*j_errs,nlayer))
    assert nedge > 3 and naxis > 3 and nlayer > 3
    # Current density errors relative to max |J| in the plate
    assert j_errs[0] <= PLATE_CURR_TOL[(order,axis_regularity)][0]
    assert j_errs[1] <= PLATE_CURR_TOL[(order,axis_regularity)][1]
    assert j_errs[2] == 0.0
    if not axis_regularity:
        return
    # Bz on the axis must be finite and continuous with its value 1 cm away, which requires the eddy-current and
    # conductor operators to keep psi regular (the on-axis limit of a non-regular psi is wrong by orders of magnitude)
    assert bz_err < 5.E-2
    if order == 2:
        # Quadratic elements: psi ~ R^2 along every edge leaving the axis means psi(mid) = psi(end)/4 exactly
        assert edge_err < 1.E-10


def build_dipole_td_solver(fe_order,axis_regularity):
    '''Free-boundary dipole equilibrium (Fcoil in a cryostat, resistive vessel touching R=0) on a coarse mesh, as in
    the dipole equilibrium example, set up for time-dependent runs (plasma touches the geometric axis)'''
    plasma_dx, coil_dx, vv_dx, vac_dx, vv_thickness = 0.15, 0.06, 0.05, 0.5, 0.05
    gs_mesh = gs_Domain()
    gs_mesh.define_region('air',vac_dx,'boundary')
    gs_mesh.define_region('plasma1',plasma_dx,'plasma')
    gs_mesh.define_region('plasma2',plasma_dx*0.5,'plasma')
    gs_mesh.define_region('vacuum',plasma_dx,'vacuum',inner_limiter=True)
    gs_mesh.define_region('vv',vv_dx,'conductor',eta=1.E-5)
    gs_mesh.define_region('fcoil',coil_dx,'coil',nTurns=716)
    gs_mesh.define_region('lcoil',coil_dx,'coil',nTurns=2800)
    vv_width = 2.5
    vv_inner_height = 2.4/2.08*2.5
    vv_outer_height = 1.18/2.08*2.5
    lcoil_height = 0.05/2.08*2.5
    lcoil_inner, lcoil_outer, lcoil_z = 0.410/2.0, 1.32/2.0, 1.61
    gs_mesh.add_enclosed([1.7,0.0],'plasma1')
    gs_mesh.add_rectangle(0.75,0.0,1.5,1.0,'plasma2',parent_name='plasma1')
    zb = (lcoil_z+lcoil_height)*1.3
    gs_mesh.add_polygon(np.array([
        [0.0,0.5],[0.0,vv_inner_height/2.0],[0.0,vv_inner_height/2.0+vv_thickness],[0.0,zb],[vv_width*1.3,zb],
        [vv_width*1.3,-zb],[0.0,-zb],[0.0,-(vv_inner_height/2.0+vv_thickness)],[0.0,-vv_inner_height/2.0],[0.0,-0.5]
    ]),'air')
    vv_inner = np.array([
        [0.0,-vv_inner_height/2.0],[lcoil_outer*1.2,-vv_inner_height/2.0],[vv_width,-vv_outer_height/2.0],
        [vv_width,vv_outer_height/2.0],[lcoil_outer*1.2,vv_inner_height/2.0],[0.0,vv_inner_height/2.0]
    ])
    vv_outer = np.array([
        [0.0,vv_inner_height/2.0+vv_thickness],[lcoil_outer*1.2,vv_inner_height/2.0+vv_thickness],
        [vv_width+vv_thickness,vv_outer_height/2.0+vv_thickness],[vv_width+vv_thickness,-(vv_outer_height/2.0+vv_thickness)],
        [lcoil_outer*1.2,-(vv_inner_height/2.0+vv_thickness)],[0.0,-(vv_inner_height/2.0+vv_thickness)]
    ])
    gs_mesh.add_polygon(np.vstack((vv_inner,vv_outer)),'vv',parent_name='air')
    theta = np.linspace(0.0,2.0*np.pi,100,endpoint=False)
    r1, r2 = 0.445/2.0, 1.14/2.0
    gs_mesh.add_polygon(np.vstack(((r2-r1)*np.cos(theta)/2.0+(r2+r1)/2.0,(r2-r1)*np.sin(theta)/2.0)).transpose(),'vacuum',parent_name='plasma2')
    gs_mesh.add_polygon(np.array([
        [0.555/2.0,0.125/2.0],[0.585/2.0,0.125/2.0],[0.585/2.0,0.162/2.0],[0.764/2.0,0.162/2.0],
        [0.764/2.0,-0.162/2.0],[0.585/2.0,-0.162/2.0],[0.585/2.0,-0.125/2.0],[0.555/2.0,-0.125/2.0]
    ]),'fcoil',parent_name='vacuum')
    gs_mesh.add_rectangle((lcoil_inner+lcoil_outer)/2.0,lcoil_z,(lcoil_outer-lcoil_inner),lcoil_height,'lcoil',parent_name='air')
    mesh_pts, mesh_lc, mesh_reg = gs_mesh.build_mesh()
    coil_dict = gs_mesh.get_coils()
    cond_dict = gs_mesh.get_conductors()
    myOFT = OFT_env(nthreads=-1)
    mygs = TokaMaker(myOFT)
    mygs.settings.dipole_mode = True
    mygs.settings.axis_regularity = axis_regularity
    mygs.settings.maxits = 80
    mygs.setup_model(mesh_pts,mesh_lc,reg=mesh_reg,cond_dict=cond_dict,coil_dict=coil_dict,order=fe_order)
    ifcoil = 1.5E6/mygs.coil_sets['FCOIL']['net_turns']
    mygs.set_coil_currents({'FCOIL': ifcoil,'LCOIL': 0.0})
    # Pressure profile peaked around the dipole (as in the dipole equilibrium example)
    g, alpha, psi_Lcoil, psi_Fcoil = 2.5, 4.0, -0.3, 1.1
    x_inner = np.linspace(0.0,0.2,40)
    x_outer = np.linspace(0.3,1.0,40)
    p_fun = CubicSpline(np.concatenate((x_inner,x_outer)),np.concatenate((
        np.power((x_inner-psi_Lcoil)/(0.25-psi_Lcoil),4*g),np.power((x_outer-psi_Fcoil)/(0.25-psi_Fcoil),alpha))))
    x_sample = np.linspace(0.0,1.0,100)
    mygs.set_profiles(pp_prof={'type': 'linterp','x': x_sample,'y': p_fun.derivative()(x_sample)})
    mygs.set_targets(Ip=1.E-1)
    mygs.init_psi()
    mygs.set_targets(pax=1.E3)
    mygs.solve()
    return mygs, ifcoil


def axis_slope_ratio(mygs,values,delta=1.E-6):
    '''Normalized slope in R of `values` ([np], an FE field) at R=0 along the axis: max over axis nodes of
    |f(delta,Z)-f(0,Z)|/delta, relative to max|f| per meter. psi ~ R^2 gives a ratio of ~delta*f_RR/(2 f_max)'''
    f_eval = mygs.get_field_eval('eval',values=values)
    axis_z = np.unique(mygs.r[mygs.r[:,0] < AXIS_R_TOL,1])
    slopes = np.array([(f_eval.eval([delta,z])[0]-f_eval.eval([0.0,z])[0])/delta for z in axis_z])
    assert axis_z.shape[0] > 20
    assert np.isfinite(slopes).all()
    return np.max(np.abs(slopes))/np.max(np.abs(values))


def run_dipole_td_case(fe_order,axis_regularity,mp_q):
    '''Time-dependent evolution (nonlinear operator and its preconditioner, `build_jop`) and linear stability
    (`build_linearized`) of a dipole plasma touching R=0, returns the axis slope ratios of psi after the steps and
    of the computed eigenvectors'''
    mygs, ifcoil = build_dipole_td_solver(fe_order,axis_regularity)
    psi0 = mygs.get_psi(False)
    mygs.setup_td(1.E-3,1.E-10,1.E-8,pre_plasma=True)
    time, dt = 0.0, 1.E-3
    nretry = []
    for i in range(3):
        # Ramp the dipole coil current (induces eddy currents in the vessel, which touches R=0)
        time, dt, _, _, nr = mygs.step_td(time,dt,coil_currents={'FCOIL': ifcoil*(1.0+0.02*(i+1)),'LCOIL': 0.0})
        nretry.append(nr)
    psi = mygs.get_psi(False)
    psi_slope = axis_slope_ratio(mygs,psi)
    dpsi_rel = np.linalg.norm(psi-psi0)/np.linalg.norm(psi0)
    gammas, eigvecs = mygs.compute_linear_stability(1.E3,3,False)
    assert eigvecs.shape[0] == 3
    # Eigenvectors are normalized by their own peak (the axis slope is a property of the shape of the mode)
    eig_slopes = [axis_slope_ratio(mygs,vec) for vec in eigvecs]
    assert np.isfinite(gammas).all() and np.isfinite(eigvecs).all()
    mp_q.put([psi_slope,dpsi_rel,np.max(eig_slopes),nretry,gammas])
    oftpy_dump_cov()


@pytest.mark.coverage
@pytest.mark.parametrize("order", (3,))
def test_axis_dipole_td(order):
    '''Time-dependent dipole equilibrium with a vessel touching R=0 and `axis_regularity=True`: after several
    `step_td` steps (nonlinear operator and preconditioner) and for the eigenvectors of the linearized system
    (`compute_linear_stability`) psi must stay regular at the axis, i.e. its slope in R along R=0 is ~delta*psi_RR
    (the same quantity is ~100x larger with the constraints disabled).'''
    results = {}
    for reg in (True,False):
        results[reg] = mp_run(run_dipole_td_case,(order,reg))
        assert results[reg] is not None
    for reg in (True,False):
        psi_slope, dpsi_rel, eig_slope, nretry, gammas = results[reg]
        print(("order {0}, axis_regularity={1}: psi slope {2:.4E}, eigenvector slope {3:.4E}, "
               "relative psi change {4:.4E}, growth rates {5}").format(order,reg,psi_slope,eig_slope,dpsi_rel,gammas))
        # Every step must succeed without retries (negative counts flag failed steps) and evolve the solution
        assert len(nretry) == 3
        assert all(n == 0 for n in nretry)
        assert dpsi_rel > 1.E-6
    on, off = results[True], results[False]
    # With regularity psi ~ R^2 and the slope ratio is ~1e-6*psi_RR/psi_max; recorded values 6.5E-6 (psi after the steps)
    # and 7.9E-7 (eigenvectors), versus 5.3E-4 and 1.2E-3 without the constraints (82x and 1500x larger)
    assert on[0] < 3.E-5
    assert on[2] < 1.E-5
    assert off[0] > 2.E-4
    assert off[2] > 5.E-4
    assert off[0] > 20.0*on[0]
    assert off[2] > 100.0*on[2]


def run_mugtok_axis_case(mp_q):
    'Coupled MUG/TokaMaker setup with a MHD region touching R=0 and `axis_regularity` enabled'
    gs_mesh = build_plate_mesh(0.05)
    mesh_pts, mesh_lc, mesh_reg = gs_mesh.build_mesh()
    myOFT = OFT_env(nthreads=-1)
    mygs = TokaMaker(myOFT)
    mygs.settings.axis_regularity = True
    mygs.setup_model(mesh_pts,mesh_lc,reg=mesh_reg,cond_dict=gs_mesh.get_conductors(),order=2)
    sim = MUGToksim(mygs)
    try:
        sim.setup(1.E-3,1.E-8,1.E-6,{'PLATE': {'density': 9.4E3, 'viscosity': 1.5E-3}})
        message = ''
    except Exception as e:
        message = str(e)
    del sim
    mp_q.put(message)
    oftpy_dump_cov()


def test_axis_mugtok_error():
    '''A MHD region touching R=0 is not supported with `axis_regularity`: the setup must raise a Python exception
    rather than abort the process.
    '''
    message = mp_run(run_mugtok_axis_case,())
    assert message is not None
    assert 'MHD regions touching the geometric axis' in message
