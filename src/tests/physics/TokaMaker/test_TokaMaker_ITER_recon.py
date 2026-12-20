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
from tokamaker_testing import mp_run, validate_dict, ITER_eq_dict, solve_ITER_reference
from OpenFUSIONToolkit._interface import oftpy_dump_cov
from OpenFUSIONToolkit.util import mu0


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
    '''Python least-squares reconstruction of test_ITER_recon with the Jacobian of `opt_error_jacobian` taken from
    Newton steps (`settings.linearized_jacobian`, using `TokaMaker.newton_setup` and `TokaMaker.newton_step`)
    instead of full nonlinear solves; the driver reaches the same reconstruction, so the reference values of
    test_ITER_recon apply'''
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


def _newton_columns(mygs,perturbations,h=1.E-4):
    '''Relative errors of Newton and frozen-source Jacobian columns against symmetric finite differences of full
    solves, for each `(setter, value)` input perturbation, and the change of a Newton step with unchanged inputs'''
    def state():
        return np.r_[mygs.get_psi(normalized=False), mygs.alam, mygs.pnorm]
    mygs.solve()
    center = mygs.copy_eq()
    s0 = state()
    mygs.newton_setup()
    mygs.newton_step()
    fixed_point = np.linalg.norm(state()-s0)/np.linalg.norm(s0)
    errs = []
    for setter, v0 in perturbations:
        dv = h*abs(v0)
        cols = []
        for step in (mygs.solve, mygs.newton_step, mygs.lin_solve):
            vals = []
            for v in ((v0+dv, v0-dv) if step is mygs.solve else (v0+dv, v0)):
                mygs.replace_eq(center)
                setter(v)
                step()
                vals.append(state())
            cols.append((vals[0]-vals[1])/((2.0 if step is mygs.solve else 1.0)*dv))
        mygs.replace_eq(center)
        setter(v0)
        jfd = cols[0][:-2]
        errs.append([np.linalg.norm(col[:-2]-jfd)/np.linalg.norm(jfd) for col in cols[1:]])
    mygs.newton_clear()
    return fixed_point, errs


def run_ITER_newton_jacobian(mp_q):
    mygs, _ = solve_ITER_reference(1.0,2)
    if mygs is None:
        mp_q.put(None)
        return
    mygs.settings.nl_tol = 1.E-11
    mygs.settings.maxits = 200
    mygs.update_settings()
    targets = mygs.get_targets()
    Ip0, pax0 = targets['Ip'], targets['pax']

    def set_pp_dof(val):
        dofs = mygs.get_profile_dofs('pp').copy()
        dofs[10] = val
        mygs.set_profile_dofs('pp',dofs)
    pp0 = mygs.get_profile_dofs('pp')[10]
    # Isoflux and X-point targets with hard Ip and P_ax targets (coil currents fit)
    fp_iso, errs_iso = _newton_columns(mygs,[
        (lambda v: mygs.set_targets(Ip=v,pax=pax0), Ip0),
        (set_pp_dof, pp0)
    ])
    # Fixed coil currents with Ip, stored energy and Z0 targets
    coils, _ = mygs.get_coil_currents()
    W0 = mygs.get_stats()['W_MHD']
    Z0 = mygs.o_point[1]
    mygs.set_isoflux(None)
    mygs.set_saddles(None)
    mygs.set_targets(Ip=Ip0,estore=W0,Z0=Z0)
    name = sorted(coils)[3]

    def set_coil(val):
        currents, _ = mygs.get_coil_currents()
        currents[name] = val
        mygs.set_coil_currents(currents)
    fp_fixed, errs_fixed = _newton_columns(mygs,[
        (set_coil, coils[name]),
        (lambda v: mygs.set_targets(Ip=Ip0,estore=v,Z0=Z0), W0)
    ])
    mp_q.put([fp_iso, errs_iso, fp_fixed, errs_fixed])
    oftpy_dump_cov()


@pytest.mark.coverage
def test_ITER_newton_jacobian():
    '''Newton linearization (`TokaMaker.newton_setup` and `TokaMaker.newton_step`) of the ITER reference
    equilibrium: a step with unchanged inputs returns the equilibrium, and Jacobian columns (changes of a step
    under perturbed targets, profiles and coil currents) agree with symmetric finite differences of full solves,
    with isoflux coil fits and with fixed coil currents, where frozen-source steps are tens of percent off'''
    results = mp_run(run_ITER_newton_jacobian,(),timeout=120)
    assert results is not None, "FAILED: error in solve!"
    fp_iso, errs_iso, fp_fixed, errs_fixed = results
    print("Fixed point: {0:.3E} (isoflux), {1:.3E} (fixed coils)".format(fp_iso,fp_fixed))
    for label, errs in (('isoflux', errs_iso), ('fixed coils', errs_fixed)):
        for err_newton, err_frozen in errs:
            print("{0}: Newton {1:.3E}, frozen {2:.3E}".format(label,err_newton,err_frozen))
    assert fp_iso < 1.E-9
    assert fp_fixed < 1.E-9
    for err_newton, err_frozen in errs_iso:
        assert err_newton < 2.E-4
        assert err_frozen > 0.1
    for err_newton, err_frozen in errs_fixed:
        assert err_newton < 2.E-3
        assert err_frozen > 0.1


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
