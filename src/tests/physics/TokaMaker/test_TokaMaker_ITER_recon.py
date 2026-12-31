#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: equilibrium reconstruction of the ITER equilibrium from noisy synthetic diagnostics
import json
import random
import pytest
import numpy as np
from tokamaker_testing import mp_run, validate_dict, ITER_eq_dict, solve_ITER_reference, ITER_isoflux_pts, ITER_x_point
from OpenFUSIONToolkit._interface import oftpy_dump_cov
from OpenFUSIONToolkit.util import mu0
from OpenFUSIONToolkit.TokaMaker.util import create_power_flux_fun


def run_ITER_recon_case(mesh_resolution,fe_order,test_type,mp_q):
    from OpenFUSIONToolkit.TokaMaker.reconstruction import reconstruction
    # The reference equilibrium supplies the synthetic measurements
    mygs, EQ_obj = solve_ITER_reference(mesh_resolution,fe_order)
    if mygs is None:
        mp_q.put(None)
        return
    eq_info = EQ_obj.get_stats(li_normalization='ITER')
    Lmat = mygs.get_coil_Lmat()
    # Every fifth of 100 points spaced evenly along the inner vessel wall
    with open('ITER_geom.json','r') as fid:
        ITER_geom = json.load(fid)
        probe_contour = np.asarray(ITER_geom['inner_vv'][0])
    dl_contour = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(probe_contour,axis=0),axis=1))]
    probe_contour_new = np.zeros((100,2))
    probe_contour_new[:,0] = np.interp(np.linspace(0.0,dl_contour[-1],100),dl_contour,probe_contour[:,0])
    probe_contour_new[:,1] = np.interp(np.linspace(0.0,dl_contour[-1],100),dl_contour,probe_contour[:,1])
    B_locs = []
    for i, pt in enumerate(probe_contour_new):
        if i % 5 == 0:
            B_locs.append(pt)
    B_locs = np.asarray(B_locs)
    # Fixed seed so the 5% Gaussian measurement noise, and the reference values, are reproducible
    random.seed(42)
    myrecon = reconstruction(mygs)
    noise_amp = random.gauss(0.0,1.0)
    Ip_noised = eq_info['Ip']*(1.0+noise_amp*0.05)
    myrecon.set_Ip(Ip_noised, err=0.05*eq_info['Ip'])
    flux_vals = []
    field_eval = mygs.get_field_eval('PSI')
    for i in range(B_locs.shape[0]):
        B_tmp = field_eval.eval(B_locs[i,:])
        noise_amp = random.gauss(0.0,1.0)
        flux_vals.append(B_tmp[0])
        psi_val = B_tmp[0]*2.0*np.pi
        myrecon.add_flux_loop(B_locs[i,:], psi_val*(1.0 + noise_amp*0.05), err=abs(psi_val*0.05))
    field_eval = mygs.get_field_eval('B')
    for i in range(B_locs.shape[0]):
        B_tmp = field_eval.eval(B_locs[i,:])
        noise_amp = random.gauss(0.0,1.0)
        myrecon.add_Mirnov(B_locs[i,:], np.r_[1.0,0.0,0.0], B_tmp[0] + noise_amp*abs(B_tmp[0]*0.05), err=abs(B_tmp[0]*0.05))
        noise_amp = random.gauss(0.0,1.0)
        myrecon.add_Mirnov(B_locs[i,:], np.r_[0.0,0.0,1.0], B_tmp[2] + noise_amp*abs(B_tmp[2]*0.05), err=abs(B_tmp[2]*0.05))
    coil_currents, _ = mygs.get_coil_currents()
    for key in coil_currents:
        noise_amp = random.gauss(0.0,1.0)
        coil_currents[key] *= 1.0+noise_amp*0.05
    # Starting equilibrium from a circular guess, constrained by the noisy flux loops and coil currents instead
    # of the true shape
    mygs.set_isoflux(None)
    mygs.set_saddles(None)
    mygs.set_targets(Ip=Ip_noised,Ip_ratio=2.0)
    if test_type in ('recon', 'recon_lin', 'recon_lin_frozen'):
        mygs.settings.ffp_target_weight=1.0/((0.05*abs(Ip_noised))*mu0)
        mygs.settings.pp_target_weight=1.0
        mygs.update_settings()
    mygs.set_flux(B_locs,np.array(flux_vals))
    regularization_terms = []
    for name in coil_currents:
        regularization_terms.append(mygs.coil_reg_term({name: 1.0},target=coil_currents[name],weight=1.E-1))
    regularization_terms.append(mygs.coil_reg_term({'#VSC': 1.0},target=0.0,weight=1.E2))
    mygs.set_coil_reg(reg_terms=regularization_terms)
    coil_err = {name: 0.05*abs(current) for name, current in coil_currents.items()}
    myrecon.set_coil_currents(coil_currents,coil_err)
    R0 = 6.3
    Z0 = 0.5
    a = 1.0
    kappa = 1.0
    delta = 0.0
    mygs.init_psi(R0, Z0, a, kappa, delta)
    if test_type in ('recon', 'recon_lin', 'recon_lin_frozen'):
        mygs.settings.maxits=300
    elif test_type in ('recon_legacy', 'recon_legacy_lin', 'recon_legacy_lin_frozen'):
        mygs.settings.maxits=100
    mygs.update_settings()
    mygs.solve()
    if test_type in ('recon', 'recon_lin', 'recon_lin_frozen'):
        mygs.settings.pm = False
        mygs.update_settings()
        mygs.set_isoflux(None)
        mygs.set_saddles(None)
        mygs.set_targets(Ip=Ip_noised)
        mygs.settings.ffp_target_weight=1.0/((0.05*abs(Ip_noised))*mu0)
        myrecon.setup_constraints()
        # Fit only the pressure scale (with coil currents) using the Python least-squares driver
        myrecon.settings.fitF = False
        myrecon.settings.fitP = False
        myrecon.settings.fit_Pscale = True
        myrecon.settings.fit_FFPscale = False
        myrecon.settings.fitR0 = False
        myrecon.settings.fitZ0 = False
        myrecon.settings.fixedCentering = False
        myrecon.settings.dx = 1.E-2
        myrecon.settings.linearized_jacobian = {'recon': False, 'recon_lin': True, 'recon_lin_frozen': 'frozen'}[test_type]
        x0_nl, _ = myrecon.setup_get_opt()
        from scipy.optimize import least_squares
        least_squares(myrecon.opt_error, x0_nl, jac=myrecon.opt_error_jacobian, method='lm', ftol=1.E-3, args=(myrecon,False))
        mygs.settings.pm = True
        mygs.update_settings()
    elif test_type in ('recon_legacy', 'recon_legacy_lin', 'recon_legacy_lin_frozen'):
        # Fortran reconstruction driver, fitting the magnetic axis radius and coil currents
        mygs.set_isoflux(None)
        mygs.set_flux(None,None)
        mygs.set_saddles(None)
        mygs.set_targets(R0=mygs.o_point[0],V0=mygs.o_point[1])
        myrecon.settings.fit_Pscale = False
        myrecon.settings.fitR0 = True
        myrecon.settings.fitCoils = True
        myrecon.settings.pm = False
        linearized_fit = {'recon_legacy': False, 'recon_legacy_lin': True, 'recon_legacy_lin_frozen': 'frozen'}[test_type]
        _ = myrecon.reconstruct(linearized_fit=linearized_fit)
    eq_info = mygs.get_stats(li_normalization='ITER')
    eq_info['LCS1'] = Lmat[mygs.coil_sets['CS1U']['id'],mygs.coil_sets['CS1U']['id']]
    eq_info['MCS1_plasma'] = Lmat[mygs.coil_sets['CS1U']['id'],-1]
    eq_info['Lplasma'] = Lmat[-1,-1]
    mygs.save_eqdsk('tokamaker.eqdsk',nr=64,nz=64,lcfs_pad=0.001)
    mygs.save_ifile('tokamaker.ifile',npsi=64,ntheta=64,lcfs_pad=0.001)
    mp_q.put([eq_info])
    oftpy_dump_cov()


def ITER_recon_dict_base():
    '''Global quantities of the ITER reference equilibrium (reconstruction cases do not compute flux-surface averages)'''
    return {key: val for key, val in ITER_eq_dict.items() if not key.startswith('fsa_')}


def ITER_recon_python_dict():
    '''Reference values for the Python least-squares driver cases'''
    ITER_recon_dict = ITER_recon_dict_base()
    ITER_recon_dict['q_0'] = 0.8417344
    ITER_recon_dict['P_ax'] = 6.575446E5
    ITER_recon_dict['W_MHD'] = 2.591990E8
    ITER_recon_dict['beta_pol'] = 46.02736
    ITER_recon_dict['dflux'] = 1.440565
    ITER_recon_dict['l_i'] = 0.8872565
    ITER_recon_dict['beta_tor'] = 1.906180
    ITER_recon_dict['beta_n'] = 1.284312
    return ITER_recon_dict


@pytest.mark.coverage
def test_ITER_recon():
    '''Equilibrium reconstruction of the ITER reference equilibrium from noisy synthetic plasma current, flux loop,
    Mirnov, and coil current measurements with the Python least-squares driver; the reconstructed equilibrium is
    compared to reference values, which stay close to the true equilibrium'''
    results = mp_run(run_ITER_recon_case,(1.0,2,'recon'))
    assert validate_dict(results,ITER_recon_python_dict())


@pytest.mark.coverage
def test_ITER_recon_linearized_jacobian():
    '''Python least-squares reconstruction of test_ITER_recon with `settings.linearized_jacobian=True`. Its soft Ip
    target alone leaves the P' scale without a target, which the Newton linearization refuses, so the Jacobian
    falls back to frozen-source steps (with a warning); the driver reaches the same reconstruction, so the reference
    values of test_ITER_recon apply'''
    results = mp_run(run_ITER_recon_case,(1.0,2,'recon_lin'))
    assert validate_dict(results,ITER_recon_python_dict())


@pytest.mark.coverage
def test_ITER_recon_linearized_jacobian_frozen():
    '''Python least-squares reconstruction of test_ITER_recon with the Jacobian taken from single frozen-source
    steps (`settings.linearized_jacobian = 'frozen'`, using `TokaMaker.lin_solve`); the driver reaches the same
    reconstruction, so the reference values of test_ITER_recon apply'''
    results = mp_run(run_ITER_recon_case,(1.0,2,'recon_lin_frozen'))
    assert validate_dict(results,ITER_recon_python_dict())


def run_ITER_lin_solve(mp_q):
    mygs, _ = solve_ITER_reference(1.0,2)
    if mygs is None:
        mp_q.put(None)
        return
    # Reconverge tightly, so the frozen-source step from it moves the solution only by the remaining residual
    mygs.settings.nl_tol = 1.E-9
    mygs.update_settings()
    mygs.solve()
    psi0 = mygs.get_psi(normalized=False)
    alam0, pnorm0 = mygs.alam, mygs.pnorm
    mygs.lin_solve()
    psi1 = mygs.get_psi(normalized=False)
    step_changes = [np.linalg.norm(psi1-psi0)/np.linalg.norm(psi0), mygs.alam/alam0-1.0, mygs.pnorm/pnorm0-1.0]
    # Reversed plasma current at fixed coil currents (no targets or constraints): the step has no magnetic axis
    mygs.set_isoflux(None)
    mygs.set_saddles(None)
    mygs.set_targets()
    mygs.alam, mygs.pnorm = -mygs.alam, -mygs.pnorm
    try:
        mygs.lin_solve()
        lost_axis_err = None
    except ValueError as err:
        lost_axis_err = str(err)
    mp_q.put(step_changes+[lost_axis_err])
    oftpy_dump_cov()


@pytest.mark.coverage
def test_ITER_lin_solve():
    '''A frozen-source step (`TokaMaker.lin_solve`) from the converged ITER reference equilibrium, with its Ip and
    axis pressure targets and isoflux and X-point constraints, must return the same equilibrium: the step applies
    every target and constraint as one iteration of `solve` does. A step with the plasma current reversed has no
    magnetic axis and must fail (closed flux volume lost) rather than return a state without one.'''
    results = mp_run(run_ITER_lin_solve,())
    assert results is not None, "FAILED: error in solve!"
    dpsi, dalam, dpnorm, lost_axis_err = results
    assert lost_axis_err is not None and 'Closed flux volume lost' in lost_axis_err
    print("|dpsi|/|psi| = {0:.3E}, dalam = {1:.3E}, dpnorm = {2:.3E}".format(dpsi,dalam,dpnorm))
    assert dpsi < 1.E-7
    assert abs(dalam) < 1.E-7
    assert abs(dpnorm) < 1.E-7


def _newton_columns(mygs,perturbations,h=1.E-4,bounded=(),center_hook=None):
    '''Errors of Newton and frozen-source Jacobian columns against symmetric finite differences of full solves

    For each `(setter, value)` input perturbation (or `(setter, value, step)` with an absolute step, otherwise
    relative step `h`), the relative errors of the Newton and frozen-source flux columns
    and of the Newton coil-current column (zero if the currents do not change). Also returns the relative change of
    a Newton step with unchanged inputs (the fixed point) and whether the coils in `bounded` stayed at their
    starting currents (bounds) in every step. `center_hook`, if given, is called after the center solve.'''
    coil_names = sorted(mygs.get_coil_currents()[0])
    bound_ids = [coil_names.index(name) for name in bounded]

    def state():
        currents, _ = mygs.get_coil_currents()
        return mygs.get_psi(normalized=False), np.array([currents[name] for name in coil_names])
    mygs.solve()
    if center_hook is not None:
        center_hook()
    center = mygs.copy_eq()
    psi0, coils0 = state()
    mygs.newton_setup()
    mygs.newton_step()
    fixed_point = np.linalg.norm(state()[0]-psi0)/np.linalg.norm(psi0)
    active_kept = True
    errs = []
    for perturbation in perturbations:
        setter, v0 = perturbation[:2]
        dv = perturbation[2] if len(perturbation) > 2 else h*abs(v0)
        cols = []
        # The full-solve reference is centered (second-order accurate), linearized steps are linear in the input
        for step, symmetric in ((mygs.solve, True), (mygs.newton_step, False), (mygs.lin_solve, False)):
            vals = []
            for v in ((v0+dv, v0-dv) if symmetric else (v0+dv, v0)):
                mygs.replace_eq(center)
                setter(v)
                step()
                vals.append(state())
                active_kept = active_kept and np.allclose(vals[-1][1][bound_ids],coils0[bound_ids],rtol=1.E-10,atol=0.0)
            denom = (2.0 if symmetric else 1.0)*dv
            cols.append([(vals[0][k]-vals[1][k])/denom for k in range(2)])
        mygs.replace_eq(center)
        setter(v0)
        jpsi, jcoil = cols[0]
        coil_norm = np.linalg.norm(jcoil)
        errs.append([np.linalg.norm(cols[1][0]-jpsi)/np.linalg.norm(jpsi),
                     np.linalg.norm(cols[2][0]-jpsi)/np.linalg.norm(jpsi),
                     np.linalg.norm(cols[1][1]-jcoil)/coil_norm if coil_norm > 0.0 else 0.0])
    mygs.newton_clear()
    return fixed_point, active_kept, errs


def run_ITER_newton_jacobian(cases,mp_q):
    mygs, _ = solve_ITER_reference(1.0,2)
    if mygs is None:
        mp_q.put(None)
        return
    mygs.settings.nl_tol = 1.E-11
    mygs.settings.maxits = 400
    mygs.update_settings()
    targets = mygs.get_targets()
    Ip0, pax0 = targets['Ip'], targets['pax']

    def profile_dof_setter(name,ind):
        def setter(val):
            dofs = mygs.get_profile_dofs(name).copy()
            dofs[ind] = val
            mygs.set_profile_dofs(name,dofs)
        return setter, mygs.get_profile_dofs(name)[ind]
    set_pp, pp0 = profile_dof_setter('pp',10)
    set_ffp, ffp0 = profile_dof_setter('ffp',10)
    results = {}
    for case in cases:
        bounded = ()
        center_hook = None
        if case == 'isoflux':
            # Isoflux and X-point targets with hard Ip and P_ax targets (coil currents fit)
            mygs.set_targets(Ip=Ip0,pax=pax0)
            perturbations = [(lambda v: mygs.set_targets(Ip=v,pax=pax0), Ip0), (set_pp, pp0)]
        elif case == 'dflux':
            # Hard Ip and diamagnetic flux targets, where the flux depends on the F*F' scale
            mygs.set_targets(Ip=Ip0,pax=pax0)
            mygs.solve()
            D0 = mygs.get_globals()[4]
            mygs.set_targets(Ip=Ip0,Dflux=D0)
            perturbations = [(lambda v: mygs.set_targets(Ip=Ip0,Dflux=v), D0), (set_pp, pp0)]
        elif case == 'gradwt':
            # Isoflux targets with gradient weighting (limit above one, all relative to the first point, which lies in
            # other cells and so at other local coordinates), with the coil regularization of the reference
            mygs.set_targets(Ip=Ip0,pax=pax0)
            mygs.set_isoflux(np.vstack((ITER_isoflux_pts,ITER_x_point)),grad_wt_lim=10.0)
            perturbations = [(lambda v: mygs.set_targets(Ip=v,pax=pax0), Ip0), (set_pp, pp0)]
        elif case == 'zero_ffp':
            # Pressure-driven equilibrium with a nonzero F*F' profile at zero F*F' scale, held there by a zero
            # diamagnetic flux target (F0 nonzero): perturbing that target gives a nonzero scale, whose F*F' load
            # must enter the step even though it vanishes at the center
            Ip_p = 0.4*Ip0
            mygs.set_targets(Ip=Ip_p,Dflux=0.0)
            mygs.solve()
            assert abs(mygs.ffp_scale) < 1.E-8, mygs.ffp_scale
            # The solve leaves a tiny nonzero scale; linearize at exactly zero, where the FF' load vanishes
            center_hook = lambda: setattr(mygs, 'ffp_scale', 0.0)
            perturbations = [(lambda v: mygs.set_targets(Ip=Ip_p,Dflux=v), 0.0, 1.E-4), (set_pp, pp0)]
        elif case == 'bounded':
            # Two PF coils bounded 5% inside their free currents, so the fit holds them at their bounds
            mygs.set_targets(Ip=Ip0,pax=pax0)
            mygs.solve()
            coils, _ = mygs.get_coil_currents()
            bounded = ('PF3', 'PF4')
            coil_bounds = {}
            for name in bounded:
                bound = coils[name]-0.05*abs(coils[name])*np.sign(coils[name])
                coil_bounds[name] = [bound, 1.E98] if coils[name] < 0.0 else [-1.E98, bound]
            mygs.set_coil_bounds(coil_bounds)
            perturbations = [(lambda v: mygs.set_targets(Ip=v,pax=pax0), Ip0), (set_pp, pp0)]
        elif case == 'soft':
            # Soft Ip and Ip ratio targets (scale factors fit with the coil currents)
            mygs.set_targets(Ip=Ip0,Ip_ratio=2.0)
            mygs.settings.ffp_target_weight = 1.0/((0.05*abs(Ip0))*mu0)
            mygs.settings.pp_target_weight = 1.0
            mygs.update_settings()
            perturbations = [(set_ffp, ffp0), (set_pp, pp0)]
        elif case == 'edge':
            # Fixed coil currents (Ip, stored energy and Z0 targets) with F*F' and P' at the LCFS 0.2 of their axis
            # values, where the motion of the LCFS matters
            ffp_prof, pp_prof = create_power_flux_fun(40,1.5,2.0), create_power_flux_fun(40,4.0,1.0)
            for prof in (ffp_prof, pp_prof):
                prof['y'] = 0.8*prof['y']+0.2
            mygs.set_profiles(ffp_prof=ffp_prof,pp_prof=pp_prof)
            mygs.set_targets(Ip=Ip0,pax=pax0)
            mygs.solve()
            coils, _ = mygs.get_coil_currents()
            W0 = mygs.get_stats()['W_MHD']
            Z0 = mygs.o_point[1]
            mygs.set_isoflux(None)
            mygs.set_saddles(None)
            mygs.set_targets(Ip=Ip0,estore=W0,Z0=Z0)
            name = sorted(coils)[3]

            def set_coil(val,name=name):
                currents, _ = mygs.get_coil_currents()
                currents[name] = val
                mygs.set_coil_currents(currents)
            perturbations = [(set_coil, coils[name]), (lambda v, Z0=Z0: mygs.set_targets(Ip=Ip0,estore=v,Z0=Z0), W0)]
        elif case in ('R0', 'R0Z0'):
            # Hard R0 (and Z0) targets with the X-point saddle targets as the only coil fit targets (isoflux and
            # flux targets would drop a hard Z0 target), with the coils regularized toward their reference currents
            mygs.set_targets(Ip=Ip0,pax=pax0)
            mygs.solve()
            coils, _ = mygs.get_coil_currents()
            R0, Z0 = mygs.o_point
            mygs.set_coil_reg(reg_terms=[mygs.coil_reg_term({name: 1.0},target=coils[name],weight=1.E-2) for name in coils]
                              + [mygs.coil_reg_term({'#VSC': 1.0},target=0.0,weight=1.E-2)])
            mygs.set_isoflux(None)
            pos = {'R0': R0} if case == 'R0' else {'R0': R0, 'Z0': Z0}
            mygs.set_targets(Ip=Ip0,**pos)
            perturbations = [(lambda v, pos=pos: mygs.set_targets(Ip=v,**pos), Ip0),
                             (lambda v, pos=pos: mygs.set_targets(Ip=Ip0,**{**pos, 'R0': v}), R0),
                             (set_pp, pp0)]
        elif case == 'fixed':
            # Fixed coil currents with Ip, stored energy and Z0 targets
            mygs.set_targets(Ip=Ip0,pax=pax0)
            mygs.solve()
            coils, _ = mygs.get_coil_currents()
            W0 = mygs.get_stats()['W_MHD']
            Z0 = mygs.o_point[1]
            mygs.set_isoflux(None)
            mygs.set_saddles(None)
            mygs.set_targets(Ip=Ip0,estore=W0,Z0=Z0)
            name = sorted(coils)[3]

            def set_coil(val,name=name):
                currents, _ = mygs.get_coil_currents()
                currents[name] = val
                mygs.set_coil_currents(currents)
            perturbations = [(set_coil, coils[name]), (lambda v, Z0=Z0: mygs.set_targets(Ip=Ip0,estore=v,Z0=Z0), W0)]
        results[case] = _newton_columns(mygs,perturbations,bounded=bounded,center_hook=center_hook)
        if bounded:
            mygs.set_coil_bounds(None)
        if case == 'gradwt':
            mygs.set_isoflux(np.vstack((ITER_isoflux_pts,ITER_x_point)))
        if case == 'soft':
            mygs.settings.ffp_target_weight = -1.0
            mygs.settings.pp_target_weight = -1.0
            mygs.update_settings()
    mp_q.put(results)
    oftpy_dump_cov()


# Newton tolerances on the flux and coil-current columns (hard targets are exact to first order, soft targets
# neglect the derivative of their test functions)
NEWTON_TOL = {'isoflux': 1.E-4, 'gradwt': 1.E-4, 'zero_ffp': 1.E-4, 'edge': 1.E-3, 'dflux': 1.E-4, 'bounded': 1.E-4, 'soft': 1.E-3, 'fixed': 1.E-3, 'R0': 4.E-3,
              'R0Z0': 2.E-3}


@pytest.mark.coverage
@pytest.mark.parametrize("cases", (('isoflux','dflux','fixed'), ('bounded','soft'), ('R0','R0Z0'),
                                   ('gradwt','zero_ffp','edge')))
def test_ITER_newton_jacobian(cases):
    '''Newton linearization (`TokaMaker.newton_setup` and `TokaMaker.newton_step`) of the ITER reference
    equilibrium: a step with unchanged inputs returns the equilibrium, and Jacobian columns (changes of a step
    under perturbed targets, profiles and coil currents) of the flux and the fit coil currents agree with symmetric
    finite differences of full solves, where frozen-source steps are tens of percent off. Covers isoflux coil fits
    with hard Ip with P_ax or diamagnetic flux targets, with gradient-weighted isoflux targets, with zero F*F'
    scale (held by a zero diamagnetic flux target) and a nonzero F*F' profile, with coils held at active bounds
    (which must stay there), with a finite source at the LCFS,
    with soft Ip and Ip ratio targets, with hard R0 (and Z0) targets and saddle-only coil fits, and fixed coil
    currents with stored energy and Z0 targets.'''
    results = mp_run(run_ITER_newton_jacobian,(cases,),timeout=300)
    assert results is not None, "FAILED: error in solve!"
    for case in cases:
        fixed_point, active_kept, errs = results[case]
        print("{0}: fixed point {1:.3E}".format(case,fixed_point))
        for err_newton, err_frozen, err_coils in errs:
            print("  Newton {0:.3E} (coils {1:.3E}), frozen {2:.3E}".format(err_newton,err_coils,err_frozen))
        assert fixed_point < 1.E-9
        assert active_kept
        for err_newton, err_frozen, err_coils in errs:
            assert err_newton < NEWTON_TOL[case]
            assert err_coils < NEWTON_TOL[case]
            assert err_frozen > 0.05


def run_ITER_newton_failures(mp_q):
    mygs, _ = solve_ITER_reference(1.0,2)
    if mygs is None:
        mp_q.put(None)
        return
    center = mygs.copy_eq()
    errors = []
    # A finite field without an O-point (no closed flux surfaces)
    mygs.set_psi(1.E-2*(mygs.r[:,0]-6.0))
    try:
        mygs.newton_setup()
        errors.append(None)
    except ValueError as err:
        errors.append(str(err))
    # Fixed scale factors and coil currents (no targets); reversing the coils loses the axis in a step
    mygs.replace_eq(center)
    mygs.set_isoflux(None)
    mygs.set_saddles(None)
    mygs.set_targets()
    mygs.solve()
    center = mygs.copy_eq()
    psi0 = mygs.get_psi(normalized=False)
    coils, _ = mygs.get_coil_currents()
    mygs.newton_setup()
    mygs.set_coil_currents({key: -val for key, val in coils.items()})
    mygs.alam, mygs.pnorm = 0.0, 0.0
    try:
        mygs.newton_step()
        errors.append(None)
    except ValueError as err:
        errors.append(str(err))
    # The linearization stays usable after a failed step
    mygs.replace_eq(center)
    mygs.newton_step()
    fixed_point = np.linalg.norm(mygs.get_psi(normalized=False)-psi0)/np.linalg.norm(psi0)
    mygs.newton_clear()
    mp_q.put([errors, fixed_point])
    oftpy_dump_cov()


@pytest.mark.coverage
def test_ITER_newton_failures():
    '''Newton linearization of a state without closed flux surfaces (a finite flux without an O-point, where
    the plasma bounds collapse) and a Newton step that loses the closed flux volume (reversed coil currents) must
    fail rather than return the state, and the linearization must stay usable after the failed step'''
    results = mp_run(run_ITER_newton_failures,(),timeout=120)
    assert results is not None, "FAILED: error in solve!"
    errors, fixed_point = results
    print(errors, fixed_point)
    assert errors[0] is not None and ('Closed flux volume lost' in errors[0])
    assert errors[1] is not None and ('Closed flux volume lost' in errors[1])
    assert fixed_point < 1.E-5


def run_ITER_newton_target_changes(mp_q):
    mygs, _ = solve_ITER_reference(1.0,2)
    if mygs is None:
        mp_q.put(None)
        return
    mygs.settings.nl_tol = 1.E-10
    mygs.settings.maxits = 400
    mygs.update_settings()
    targets = mygs.get_targets()
    Ip0, pax0 = targets['Ip'], targets['pax']
    results = {}
    # Only the cut-cell LCFS rule is supported
    mygs.settings.lcfs_rule = 0
    mygs.update_settings()
    try:
        mygs.newton_setup()
        results['lcfs_rule'] = None
    except ValueError as err:
        results['lcfs_rule'] = str(err)
    mygs.settings.lcfs_rule = 1
    mygs.update_settings()
    # Conflicting targets set after the setup are resolved as in a solve (R0 dropped for a pressure target)
    mygs.set_targets(Ip=Ip0,pax=pax0)
    mygs.solve()
    center = mygs.copy_eq()
    R0 = mygs.o_point[0]
    mygs.newton_setup()
    moves = []
    for step in (mygs.newton_step, mygs.solve):
        mygs.replace_eq(center)
        mygs.set_targets(Ip=Ip0,pax=1.02*pax0,R0=R0-0.03)
        step()
        moves.append([mygs.o_point[0]-R0, mygs.get_stats()['P_ax']/pax0])
    results['conflict'] = moves
    # Switching to soft targets after the setup is refused by the step
    mygs.replace_eq(center)
    mygs.settings.ffp_target_weight = 1.0/((0.05*abs(Ip0))*mu0)
    mygs.settings.pp_target_weight = 1.0
    mygs.update_settings()
    try:
        mygs.newton_step()
        results['soft_switch'] = None
    except ValueError as err:
        results['soft_switch'] = str(err)
    mygs.newton_clear()
    # A soft Ip target alone is refused: the P' scale then has no target of its own
    mygs.replace_eq(center)
    mygs.set_targets(Ip=Ip0)
    try:
        mygs.newton_setup()
        results['soft_ip'] = None
    except ValueError as err:
        results['soft_ip'] = str(err)
    mygs.newton_clear()
    mp_q.put(results)
    oftpy_dump_cov()


@pytest.mark.coverage
def test_ITER_newton_target_changes():
    '''Newton linearization with settings it does not support or that change after the setup: the
    point-test LCFS rule (`lcfs_rule=0`) is refused; conflicting targets set after the setup (an axis pressure and
    an R0 target) are resolved as `solve` resolves them (R0 dropped), so the step and the solve move the axis
    alike; switching to soft targets after the setup makes the step fail; and soft targets that leave a scale
    factor without a target of its own (a soft Ip target alone) are refused'''
    results = mp_run(run_ITER_newton_target_changes,(),timeout=300)
    assert results is not None, "FAILED: error in solve!"
    print(results)
    assert results['lcfs_rule'] is not None and ('lcfs_rule' in results['lcfs_rule'])
    (dR_newton, pax_newton), (dR_solve, pax_solve) = results['conflict']
    assert abs(dR_newton-dR_solve) < 1.E-3
    assert abs(pax_newton-pax_solve) < 1.E-3
    assert results['soft_switch'] is not None and ('changed since the setup' in results['soft_switch'])
    assert results['soft_ip'] is not None and ('second global target' in results['soft_ip'])


def run_ITER_newton_dflux_zero_ffp(mp_q):
    mygs, _ = solve_ITER_reference(1.0,2)
    if mygs is None:
        mp_q.put(None)
        return
    Ip0 = mygs.get_targets()['Ip']
    # No F*F' source (F = F0 everywhere), so the diamagnetic flux is zero and does not depend on the scale factors
    mygs.set_profiles(ffp_prof={'type': 'linterp', 'x': np.array([0.0,1.0]), 'y': np.zeros(2)})
    results = []
    for Ip_target in (None, Ip0):
        mygs.set_targets(Ip=Ip_target,Dflux=0.0)
        mygs.solve()
        psi0 = mygs.get_psi(normalized=False)
        alam0, pnorm0 = mygs.alam, mygs.pnorm
        try:
            mygs.newton_setup()
            mygs.newton_step()
        except ValueError as err:
            results.append(str(err))
            continue
        mygs.newton_clear()
        results.append([np.linalg.norm(mygs.get_psi(normalized=False)-psi0)/np.linalg.norm(psi0),
                        abs(mygs.alam-alam0)/abs(alam0), abs(mygs.pnorm-pnorm0)/abs(pnorm0)])
    mp_q.put(results)
    oftpy_dump_cov()


@pytest.mark.coverage
def test_ITER_newton_dflux_zero_ffp():
    '''Newton step from an equilibrium with a zero F*F' profile and a met (zero) diamagnetic flux target, where the
    flux does not depend on the scale factors: the step must hold the scale factor the Ip row leaves free (p_scale
    without an Ip target, ffp_scale with one), as the nonlinear solve does, rather than fail on a singular system,
    and return the equilibrium with both scale factors unchanged'''
    results = mp_run(run_ITER_newton_dflux_zero_ffp,(),timeout=120)
    assert results is not None, "FAILED: error in solve!"
    print(results)
    for result in results:
        assert not isinstance(result, str), result
        dpsi, dalam, dpnorm = result
        assert dpsi < 1.E-5
        assert dalam < 1.E-12
        assert dpnorm < 1.E-12


def run_ITER_newton_jacobian_fallback(fail_at,mp_q):
    import io
    import contextlib
    from OpenFUSIONToolkit.TokaMaker.reconstruction import reconstruction
    mygs, _ = solve_ITER_reference(1.0,2)
    if mygs is None:
        mp_q.put(None)
        return
    # Fixed coil currents and a free p_scale (supported by the Newton linearization)
    Ip0 = mygs.get_targets()['Ip']
    mygs.set_isoflux(None)
    mygs.set_saddles(None)
    mygs.set_targets(Ip=Ip0)
    mygs.solve()
    myrecon = reconstruction(mygs)
    myrecon.set_Ip(Ip0,0.01*Ip0)
    field_eval = mygs.get_field_eval('PSI')
    for pt in ([4.0,0.0],[8.5,0.0],[6.2,4.0],[6.2,-3.5]):
        psi_val = field_eval.eval(pt)[0]*2.0*np.pi
        myrecon.add_flux_loop(pt,1.01*psi_val,err=0.01*abs(psi_val))
    myrecon.settings.fit_Pscale = True
    myrecon.setup_constraints()
    x0, _ = myrecon.setup_get_opt()
    jac_full = reconstruction.opt_error_jacobian(x0,myrecon,False)
    # Force Newton steps to fail: every one ('center'), or all but the one at the Jacobian center ('columns')
    newton_step = mygs.newton_step
    ncalls = [0]

    def failed_newton_step():
        ncalls[0] += 1
        if (fail_at == 'columns') and (ncalls[0] == 1):
            return newton_step()
        raise ValueError('Forced Newton step failure')
    mygs.newton_step = failed_newton_step
    myrecon.settings.linearized_jacobian = True
    out = io.StringIO()  # oft_warning prints the warning
    with contextlib.redirect_stdout(out):
        jac_lin = reconstruction.opt_error_jacobian(x0,myrecon,False)
    warned = ('Newton step failed at the Jacobian center' if fail_at == 'center'
              else 'Newton step failed for Jacobian column') in out.getvalue()
    mp_q.put([warned, ncalls[0], jac_full.shape[1], abs(jac_lin-jac_full).max()/abs(jac_full).max()])
    oftpy_dump_cov()


@pytest.mark.coverage
@pytest.mark.parametrize("fail_at", ('center','columns'))
def test_ITER_newton_jacobian_fallback(fail_at):
    '''Python reconstruction Jacobian (`opt_error_jacobian`) with Newton steps (`settings.linearized_jacobian`)
    when the step at the Jacobian center fails, or the steps of its columns fail: the Jacobian must restore the
    center, fall back to full solves (with a warning) and match the full-solve Jacobian'''
    results = mp_run(run_ITER_newton_jacobian_fallback,(fail_at,),timeout=180)
    assert results is not None, "FAILED: error in solve!"
    warned, ncalls, ncols, jac_diff = results
    print(warned, ncalls, ncols, jac_diff)
    assert warned
    assert ncalls == (1 if fail_at == 'center' else 1+ncols)
    assert jac_diff < 1.E-8


def test_linearization_mode():
    '''Parsing of `settings.linearized_jacobian` and `reconstruct(linearized_fit=...)`: the strings 'newton' and
    'frozen' select the mode by name, and any other value (eg. 0/1 or NumPy booleans) by its truth value'''
    from OpenFUSIONToolkit.TokaMaker.reconstruction import _linearization_mode
    for setting in (True, 1, np.bool_(True), 'newton'):
        assert _linearization_mode(setting) == 'newton'
    for setting in (False, 0, None, np.bool_(False)):
        assert _linearization_mode(setting) is None
    assert _linearization_mode('frozen') == 'frozen'
    with pytest.raises(ValueError):
        _linearization_mode('exact')


def ITER_recon_legacy_dict():
    '''Reference values for the Fortran reconstruction driver cases'''
    ITER_recon_dict = ITER_recon_dict_base()
    ITER_recon_dict['vol'] = 8.119402E2
    ITER_recon_dict['q_95'] = 2.718779
    ITER_recon_dict['P_ax'] = 6.656184E5
    ITER_recon_dict['W_MHD'] = 2.607023E8
    ITER_recon_dict['beta_pol'] = 45.63260
    ITER_recon_dict['dflux'] = 1.462672
    ITER_recon_dict['tflux'] = 1.201402E2
    ITER_recon_dict['l_i'] = 0.8906732
    ITER_recon_dict['beta_tor'] = 1.934024
    ITER_recon_dict['beta_n'] = 1.294385
    return ITER_recon_dict


@pytest.mark.coverage
def test_ITER_recon_legacy():
    '''Reconstruction of the same synthetic ITER measurements with the Fortran reconstruction driver'''
    results = mp_run(run_ITER_recon_case,(1.0,2,'recon_legacy'))
    assert validate_dict(results,ITER_recon_legacy_dict())


@pytest.mark.coverage
def test_ITER_recon_legacy_linearized():
    '''Reconstruction with the Fortran driver as in test_ITER_recon_legacy, but with the coil-current Jacobian
    columns from Newton steps (`linearized_fit=True`) instead of full solves. The driver stops after its first
    Levenberg-Marquardt step, so the result depends on the Jacobian; with the exact first-order columns it matches
    test_ITER_recon_legacy'''
    results = mp_run(run_ITER_recon_case,(1.0,2,'recon_legacy_lin'))
    assert validate_dict(results,ITER_recon_legacy_dict())


@pytest.mark.coverage
def test_ITER_recon_legacy_linearized_frozen():
    '''Reconstruction with the Fortran driver as in test_ITER_recon_legacy, but with the coil-current Jacobian
    columns from a single frozen-source step of the nonlinear solve (`linearized_fit='frozen'`) instead of a full
    solve. The driver stops after its first Levenberg-Marquardt step in both cases, so the result depends on the
    Jacobian; it stays within 1.5% of test_ITER_recon_legacy'''
    ITER_recon_dict = ITER_recon_dict_base()
    ITER_recon_dict['Ip'] = 1.545350E7
    ITER_recon_dict['Ip_centroid'] = [6.214301, 0.5243786]
    ITER_recon_dict['kappa'] = 1.861145
    ITER_recon_dict['kappaU'] = 1.745845
    ITER_recon_dict['a_geo'] = 1.969590
    ITER_recon_dict['vol'] = 8.059787E2
    ITER_recon_dict['q_0'] = 0.8297267
    ITER_recon_dict['q_95'] = 2.710832
    ITER_recon_dict['P_ax'] = 6.605991E5
    ITER_recon_dict['W_MHD'] = 2.569524E8
    ITER_recon_dict['beta_pol'] = 45.49124
    ITER_recon_dict['dflux'] = 1.443941
    ITER_recon_dict['tflux'] = 1.192198E2
    ITER_recon_dict['l_i'] = 0.8916616
    ITER_recon_dict['beta_tor'] = 1.919691
    ITER_recon_dict['beta_n'] = 1.290635
    results = mp_run(run_ITER_recon_case,(1.0,2,'recon_legacy_lin_frozen'))
    assert validate_dict(results,ITER_recon_dict)
