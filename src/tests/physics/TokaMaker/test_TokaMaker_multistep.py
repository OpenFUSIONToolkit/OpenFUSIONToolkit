#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: several equilibria on one mesh (`n_eq`, `eq_idx`) advanced together with `multistep()`
import inspect
import pytest
import numpy as np
from tokamaker_testing import mp_run, create_ITER_mesh, setup_ITER_gs, set_ITER_constraints, ITER_x_point, ITER_isoflux_pts
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit.TokaMaker import TokaMaker
from OpenFUSIONToolkit.TokaMaker.util import create_power_flux_fun

# Global targets of each equilibrium; the last one uses the R0 target, which is ramped over the first iterations
CASES = [{'Ip': 15.6E6, 'pax': 6.2E5}, {'Ip': 12.0E6, 'pax': 6.2E5}, {'Ip': 14.0E6, 'R0': 6.35}]


def setup_case(mygs, targets, eq_idx):
    '''Set constraints, targets and profiles for one equilibrium and initialize its flux'''
    set_ITER_constraints(mygs, eq_idx=eq_idx)
    mygs.set_targets(eq_idx=eq_idx, **targets)
    mygs.set_profiles(ffp_prof=create_power_flux_fun(40,1.5,2.0), pp_prof=create_power_flux_fun(40,4.0,1.0), eq_idx=eq_idx)
    mygs.init_psi(6.3, 0.5, 2.0, 1.4, 0.0, eq_idx=eq_idx)


def setup_all(mygs):
    for i, targets in enumerate(CASES):
        setup_case(mygs, targets, i)


def step_to_convergence(mygs, max_steps=60, **kwargs):
    '''Step until all equilibria converge, returning the number of steps (`None` if not converged)'''
    for i in range(max_steps):
        if mygs.multistep(**kwargs):
            return i+1
    return None


def error_message(func, *args, **kwargs):
    '''Message of the ValueError raised by a call (`None` if it does not raise one)'''
    try:
        func(*args, **kwargs)
    except ValueError as e:
        return str(e)
    return None


def run_multistep_case(mp_q):
    create_ITER_mesh(1.0)
    myOFT = OFT_env(nthreads=-1)
    results = {}
    # Reference: each equilibrium solved on its own
    ref_gs = setup_ITER_gs(myOFT, 2)
    psi_ref, its_ref = [], []
    for targets in CASES:
        setup_case(ref_gs, targets, 0)
        _, nl_its = ref_gs.solve(return_its=True)
        psi_ref.append(ref_gs.get_psi(normalized=False))
        its_ref.append(nl_its)
    results['its_ref'] = its_ref

    mygs = setup_ITER_gs(myOFT, 2, n_eq=len(CASES))

    def psi_errors():
        return [np.max(np.abs(mygs.get_psi(normalized=False, eq_idx=i)-psi))/np.max(np.abs(psi)) for i, psi in enumerate(psi_ref)]

    # All equilibria advanced together
    setup_all(mygs)
    results['its_all'] = step_to_convergence(mygs)
    results['err_all'] = psi_errors()
    results['Ip'] = [mygs.get_stats(eq_idx=i)['Ip'] for i in range(len(CASES))]
    # The same, holding equilibria once converged: each stops where its own solve did
    setup_all(mygs)
    results['its_skip'] = step_to_convergence(mygs, skip_converged=True)
    results['err_skip'] = psi_errors()
    # Without `skip_converged`, inputs changed after convergence are used
    mygs.set_targets(Ip=13.0E6, pax=6.2E5, eq_idx=1)
    results['its_changed'] = step_to_convergence(mygs)
    results['Ip_changed'] = mygs.get_stats(eq_idx=1)['Ip']
    # Calls that release the solver of one equilibrium part way through
    setup_all(mygs)
    mygs.multistep()
    mygs.set_saddle_constraints(ITER_x_point, eq_idx=1)
    mygs.multistep()
    mygs.replace_eq(source_eq=mygs.copy_eq(eq_idx=2), eq_idx=2)
    mygs.solve()
    results['its_mixed'] = step_to_convergence(mygs)
    results['err_mixed'] = psi_errors()
    # Invalid indices are rejected by the Python and Fortran sides, without changing anything
    results['msg_index'] = [error_message(mygs.set_targets, Ip=1.E6, eq_idx=i) for i in (-1, len(CASES))]
    results['msg_index_get'] = error_message(mygs.get_psi, eq_idx=len(CASES))
    mygs._check_eq_idx = lambda eq_idx=0: None
    results['msg_index_f'] = [error_message(mygs.init_psi, eq_idx=i) for i in (-1, len(CASES))]
    del mygs._check_eq_idx
    # A bad starting state is reported, and does not prevent the object from being reused or freed
    psi_bad = mygs.get_psi(normalized=False, eq_idx=1)
    psi_bad[:] = np.nan
    setup_all(mygs)
    mygs.set_psi(psi_bad, eq_idx=1)
    results['msg_nonfinite'] = error_message(mygs.multistep)
    setup_case(mygs, CASES[1], 1)
    results['its_recover'] = step_to_convergence(mygs)
    results['err_recover'] = psi_errors()
    # Free an object with solvers in use
    setup_all(mygs)
    mygs.multistep()
    mygs.reset()
    mp_q.put(results)


def test_multistep():
    '''Three equilibria advanced together with multistep() match separate solves, including after converged
    equilibria are held, inputs are changed, and solvers are released part way through; invalid equilibrium indices
    and a non-finite starting flux raise errors'''
    results = mp_run(run_multistep_case, (), timeout=120)
    assert results is not None
    its_max = max(results['its_ref'])
    # Equilibria that converge first take extra iterations, so only agree to the nonlinear tolerance
    assert results['its_all'] == its_max
    assert max(results['err_all']) < 1.E-5
    assert np.allclose(results['Ip'], [targets['Ip'] for targets in CASES], rtol=1.E-5)
    assert results['its_skip'] == its_max
    assert max(results['err_skip']) < 1.E-10
    assert results['its_changed'] is not None
    assert abs(results['Ip_changed']/13.0E6-1.0) < 1.E-5
    for case in ('mixed', 'recover'):
        assert results['its_'+case] is not None
        assert max(results['err_'+case]) < 1.E-5
    for msg in results['msg_index'] + [results['msg_index_get']] + results['msg_index_f']:
        assert msg is not None and 'out of range' in msg
    assert results['msg_nonfinite'] is not None and 'Non-finite' in results['msg_nonfinite']


def run_multistep_history_case(mp_q):
    create_ITER_mesh(1.0)
    mygs = setup_ITER_gs(OFT_env(nthreads=-1), 2, n_eq=2)
    mygs.set_coil_vsc({'VS': 1.0})
    ffp_prof, pp_prof = create_power_flux_fun(40,1.5,2.0), create_power_flux_fun(40,4.0,1.0)
    eta_prof = {'type': 'linterp', 'x': np.linspace(0.0,1.0,10), 'y': np.full((10,), 1.E-7)}
    reg_terms = [mygs.coil_reg_term({name: 1.0},target=0.0,weight=1.E-2) for name in mygs.coil_sets]
    reg_terms.append(mygs.coil_reg_term({'#VSC': 1.0},target=0.0,weight=1.E2))

    def set_depth(aa_depth):
        mygs.settings.aa_depth = aa_depth
        mygs.update_settings()

    def restart():
        for i in range(2):
            setup_case(mygs, CASES[i], i)
            mygs.set_coil_reg(reg_terms=reg_terms, eq_idx=i)

    def steps(update=None, max_steps=80):
        for i in range(max_steps):
            if update is not None:
                update(i)
            if mygs.multistep():
                return i+1
        return None

    results = {}
    # Setting any input before each step (here to the same values) must give the plain Picard iteration
    updates = {
        'targets': lambda i: mygs.set_targets(eq_idx=1, **CASES[1]),
        'isoflux': lambda i: mygs.set_isoflux_constraints(np.vstack((ITER_isoflux_pts,ITER_x_point)), eq_idx=1),
        'coil_bounds': lambda i: mygs.set_coil_bounds({key: [-50.E6, 50.E6] for key in mygs.coil_sets}),
        'profiles': lambda i: mygs.set_profiles(ffp_prof=ffp_prof, pp_prof=pp_prof, eq_idx=1),
        'coil_reg': lambda i: mygs.set_coil_reg(reg_terms=reg_terms, eq_idx=1),
        'settings': lambda i: mygs.update_settings(),
        'resistivity': lambda i: mygs.set_resistivity(eta_prof, eq_idx=1),
    }
    for aa_depth in (0, 5):
        set_depth(aa_depth)
        restart()
        results['its', aa_depth] = steps()
        for name, update in updates.items():
            restart()
            for i in range(12):
                update(i)
                mygs.multistep()
            results['psi', name, aa_depth] = mygs.get_psi(normalized=False, eq_idx=1)
        restart()
        for _ in range(12):
            mygs.multistep()
        results['psi', aa_depth] = mygs.get_psi(normalized=False, eq_idx=1)
        # Target of the second equilibrium follows the first, with changes that decay slowly
        restart()
        results['coupled', aa_depth] = steps(lambda i: mygs.set_targets(
            Ip=0.8*CASES[0]['Ip']*(1.0+0.1*np.cos(2.0*i)*0.85**i), pax=6.2E5, eq_idx=1))
        results['Ip', aa_depth] = mygs.get_stats(eq_idx=1)['Ip']
    # Settings and targets that change what is accelerated, part way through
    restart()
    for _ in range(5):
        mygs.multistep()
    mygs.settings.urf = 0.3
    set_depth(3)
    mygs.set_targets(Ip=14.0E6, R0=6.35, eq_idx=1)
    results['changed'] = steps()
    results['stats_changed'] = mygs.get_stats(eq_idx=1)
    print({key: val for key, val in results.items() if key[0] != 'psi'})
    mp_q.put(results)


def test_multistep_history():
    '''The acceleration history of an equilibrium is discarded when its inputs are set between steps, so that coupled
    equilibria converge as with the plain Picard iteration, but not when only its resistivity is set'''
    results = mp_run(run_multistep_history_case, (), timeout=180)
    assert results is not None
    # Acceleration is active without changes
    assert results['its', 5] < 0.75*results['its', 0]
    psi_picard, psi_aa = results['psi', 0], results['psi', 5]
    scale = np.max(np.abs(psi_picard))
    assert np.max(np.abs(psi_aa-psi_picard)) > 1.E-6*scale
    for name in ('targets', 'isoflux', 'coil_bounds', 'profiles', 'coil_reg', 'settings'):
        assert np.max(np.abs(results['psi', name, 5]-results['psi', name, 0])) < 1.E-10*scale, name
    assert np.max(np.abs(results['psi', 'resistivity', 5]-psi_aa)) < 1.E-10*scale
    assert results['coupled', 0] is not None
    assert results['coupled', 5] is not None
    assert abs(results['coupled', 5]-results['coupled', 0]) <= 1
    assert results['changed'] is not None
    assert abs(results['stats_changed']['Ip']/14.0E6-1.0) < 1.E-5


def test_eq_idx_arguments():
    '''`eq_idx` is the last argument wherever it is accepted, so that positional arguments keep their meaning'''
    for name, func in inspect.getmembers(TokaMaker, inspect.isfunction):
        args = list(inspect.signature(func).parameters)
        if 'eq_idx' in args:
            assert args[-1] == 'eq_idx', name


def test_n_eq_invalid():
    '''Fewer than one equilibrium raises ValueError'''
    with pytest.raises(ValueError):
        TokaMaker(None, n_eq=0)
