#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: objects and arrays returned by the Python interface stay valid (or raise a clear error) after the
# Fortran memory they came from is changed, replaced or freed
import gc
import pytest
import numpy as np
from tokamaker_testing import mp_run, create_ITER_mesh, setup_ITER_gs, set_ITER_constraints, solve_ITER_eq
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit._interface import oftpy_dump_cov
from OpenFUSIONToolkit.TokaMaker import MUGToksim, _core

# Points inside the plasma
EVAL_PTS = np.array([[6.3,0.5],[7.0,0.2],[5.5,-0.4]])


def setup_case():
    '''Create and solve the coarse ITER case'''
    create_ITER_mesh(1.0)
    mygs = setup_ITER_gs(OFT_env(nthreads=-1),2)
    set_ITER_constraints(mygs)
    solve_ITER_eq(mygs)
    return mygs


def reuse_memory(mygs):
    '''Allocate arrays of several sizes, so that memory that was just freed is likely to be overwritten'''
    gc.collect()
    return [np.full(n,7.0) for n in (2,3,64,mygs.np,mygs.np,3*mygs.np,200000)]


def get_error(fun):
    '''Type and message of the exception raised by `fun`, or `None` if nothing is raised'''
    try:
        fun()
    except Exception as e:
        return type(e).__name__, str(e)
    return None


def run_interpolator_case(mp_q):
    mygs = setup_case()
    results = {}
    for field_type in ('B','PSI','F','P','dPSI','dBr'):
        expected = mygs.get_field_eval(field_type).eval(EVAL_PTS)
        # The only reference to the copy is the one kept by the interpolator
        temporary = mygs.copy_eq().get_field_eval(field_type)
        replaced = mygs.get_field_eval(field_type)
        mygs.replace_eq(source_eq=mygs.copy_eq())
        junk = reuse_memory(mygs)
        results[field_type] = [np.array_equal(field.eval(EVAL_PTS),expected) for field in (temporary,replaced)]
        del junk
    mp_q.put(results)
    oftpy_dump_cov()


@pytest.mark.coverage
def test_interpolator_keeps_equilibrium():
    '''Field interpolators can be used after their equilibrium was replaced or all other references to it are gone'''
    results = mp_run(run_interpolator_case,(),timeout=120)
    assert results is not None, "FAILED: process died!"
    for field_type, unchanged in results.items():
        assert all(unchanged), field_type


def run_reset_case(mp_q):
    mygs = setup_case()
    eq = mygs.copy_eq()
    active_eq = mygs._tMaker_equil
    fields = {
        'field_eval': mygs.get_field_eval('B'),
        'copy_field_eval': eq.get_field_eval('PSI'),
        'values_field_eval': mygs.get_field_eval('eval',values=mygs.get_psi(False)),
        'values_grad_eval': mygs.get_field_eval('grad',values=mygs.get_psi(False)),
    }
    arrays = {'r': mygs.r, 'lc': mygs.lc, 'reg': mygs.reg, 'Lcoils': mygs.Lcoils, 'o_point': eq.o_point}
    copies = {name: array.copy() for name, array in arrays.items()}
    Ip = eq.get_stats()['Ip']
    junk = reuse_memory(mygs)
    mygs.reset()
    calls = {
        'get_stats': eq.get_stats,
        'get_psi': eq.get_psi,
        'get_q': eq.get_q,
        'o_point': lambda: eq.o_point,
        'diverted': lambda: eq.diverted,
        'ffp_scale': lambda: eq.ffp_scale,
        'get_xpoints': eq.get_xpoints,
        'copy': eq.copy,
        'get_field_eval': lambda: eq.get_field_eval('B'),
        'active_get_stats': active_eq.get_stats,
    }
    for name, field in fields.items():
        calls[name] = lambda field=field: field.eval(EVAL_PTS)
    errors = {name: get_error(call) for name, call in calls.items()}
    # The object can be used again and is not affected by freeing objects from the old model
    mygs = setup_ITER_gs(mygs._oft_env,2)
    set_ITER_constraints(mygs)
    solve_ITER_eq(mygs)
    del eq, active_eq, fields, calls, junk
    gc.collect()
    mp_q.put({
        'errors': errors,
        'arrays_kept': {name: np.array_equal(array,copies[name]) for name, array in arrays.items()},
        'arrays_owned': {name: bool(array.flags.owndata) for name, array in arrays.items()},
        'Ip': [Ip, mygs.get_stats()['Ip']]
    })
    oftpy_dump_cov()


@pytest.mark.coverage
def test_reset_invalidates_objects():
    '''After `reset()`, equilibria and interpolators from the old model raise a clear error instead of using memory
    that was freed, and arrays taken from the model are unchanged'''
    results = mp_run(run_reset_case,(),timeout=120)
    assert results is not None, "FAILED: process died!"
    for name, error in results['errors'].items():
        assert error is not None, name
        assert error[0] == 'RuntimeError', (name, error)
        assert 'can no longer be used' in error[1], (name, error)
    for key in ('arrays_kept','arrays_owned'):
        for name, passed in results[key].items():
            assert passed, (key, name)
    assert results['Ip'][1] == pytest.approx(results['Ip'][0],rel=1.E-6)


def run_outlive_case(mp_q):
    # Record calls that free Fortran objects, as freeing one twice does not always crash
    freed = []
    def record_calls(name):
        destroy = getattr(_core,name)
        def wrapper(ptr,error_string):
            freed.append((name,ptr.value))
            destroy(ptr,error_string)
        setattr(_core,name,wrapper)
    for name in ('tokamaker_equil_destroy','tokamaker_destroy'):
        record_calls(name)
    create_ITER_mesh(1.0)
    myOFT = OFT_env(nthreads=-1)
    def psi_eval(mygs):
        return mygs.get_field_eval('PSI')
    # Objects that keep the model, and the number of equilibria in it
    cases = {
        'B': (lambda mygs: mygs.get_field_eval('B'), 1),
        'PSI': (psi_eval, 1),
        'F': (lambda mygs: mygs.get_field_eval('F'), 1),
        'dPSI': (lambda mygs: mygs.get_field_eval('dPSI'), 1),
        'dBr': (lambda mygs: mygs.get_field_eval('dBr'), 1),
        'copy_PSI': (lambda mygs: mygs.copy_eq().get_field_eval('PSI'), 2),
        'both_PSI': (lambda mygs: [psi_eval(mygs), mygs.copy_eq().get_field_eval('PSI')], 2),
        'active_eq': (lambda mygs: mygs._tMaker_equil, 1),
        'copy_eq': (lambda mygs: mygs.copy_eq(), 2),
    }
    def get_values(obj):
        if isinstance(obj,list):
            return [field.eval(EVAL_PTS) for field in obj]
        return obj.eval(EVAL_PTS) if hasattr(obj,'eval') else obj.get_psi()
    results = {}
    for name, (create, nequil) in cases.items():
        mygs = setup_ITER_gs(myOFT,2)
        mygs.init_psi(6.3,0.5,2.0,1.4,0.0)
        obj = create(mygs)
        expected = get_values(obj)
        gc.collect()
        freed.clear()
        del mygs
        gc.collect()
        results[name] = {
            'usable': np.array_equal(get_values(obj),expected),
            'model_kept': 'tokamaker_destroy' not in [call[0] for call in freed],
        }
        del obj
        gc.collect()
        results[name]['freed'] = list(freed)
        results[name]['nequil'] = nequil
    mp_q.put(results)
    oftpy_dump_cov()


@pytest.mark.coverage
def test_objects_outlive_model():
    '''Interpolators and equilibria can be used after the last other reference to their TokaMaker object is gone, and
    deleting them then frees each equilibrium and the model exactly once'''
    results = mp_run(run_outlive_case,(),timeout=120)
    assert results is not None, "FAILED: process died!"
    for name, result in results.items():
        assert result['usable'], name
        assert result['model_kept'], name
        calls = [call[0] for call in result['freed']]
        assert calls == ['tokamaker_equil_destroy']*result['nequil'] + ['tokamaker_destroy'], (name, calls)
        assert len(set(result['freed'])) == len(calls), (name, result['freed'])


def run_accessor_case(mp_q):
    mygs = setup_case()
    def get_values():
        return {
            'o_point': mygs.o_point,
            'lim_point': mygs.lim_point,
            'psi_bounds': mygs.psi_bounds,
            'x_points': mygs.get_xpoints()[0]
        }
    first = get_values()
    copies = {name: value.copy() for name, value in first.items()}
    # Change the plasma: earlier values must not change, but new ones must follow the solution
    mygs.set_targets(Ip=12.E6,pax=3.E5)
    mygs.solve()
    second = get_values()
    results = {name: [np.array_equal(first[name],copies[name]), np.array_equal(second[name],copies[name])]
               for name in first}
    # Arrays from a coupled MUG object must not depend on the object
    mug_sim = MUGToksim(mygs)
    results['mug_owned'] = [bool(array.flags.owndata) for array in
                            (mug_sim.pressure_r, mug_sim.pressure_lc, mug_sim.pressure_reg)]
    mp_q.put(results)
    oftpy_dump_cov()


@pytest.mark.coverage
def test_accessors_return_copies():
    '''Points and flux bounds that were returned earlier do not change with a new solve, while new calls return the
    updated values'''
    results = mp_run(run_accessor_case,(),timeout=120)
    assert results is not None, "FAILED: error in solve!"
    assert all(results.pop('mug_owned'))
    for name, (kept, same) in results.items():
        assert kept, name
        assert not same, name


def run_psi_bounds_case(mp_q):
    mygs = setup_case()
    eq = mygs.copy_eq()
    no_lcfs = [-1.E99,1.E99]
    start = mygs.psi_bounds
    def write_to(name):
        getattr(eq,name)[:] = no_lcfs
    def trace_flag():
        return eq.trace_open_surf(pt=EVAL_PTS[0],direction='forward',maxsteps=200)[2]
    # Writing to a returned array would only change the copy
    results = {'write_errors': {name: get_error(lambda name=name: write_to(name))
                                for name in ('psi_bounds','o_point','lim_point')}}
    results['shape_errors'] = [get_error(lambda value=value: setattr(eq,'psi_bounds',value))
                               for value in (1.0,[1.0],[1.0,2.0,3.0])]
    results['unchanged'] = np.array_equal(eq.psi_bounds,start)
    results['flag_lcfs'] = trace_flag()
    # Setting the property changes the bounds used by Fortran, but not those of other equilibria
    eq.psi_bounds = no_lcfs
    results['set'] = np.array_equal(eq.psi_bounds,no_lcfs)
    results['flag_no_lcfs'] = trace_flag()
    results['others_unchanged'] = np.array_equal(mygs.psi_bounds,start)
    # The same for the active equilibrium, where the next solve updates the bounds
    mygs.psi_bounds = no_lcfs
    results['set_active'] = np.array_equal(mygs.psi_bounds,no_lcfs)
    mygs.solve()
    results['updated'] = [mygs.psi_bounds, start]
    # Equilibria raise the usual error for attributes that never existed
    results['missing'] = get_error(lambda: eq.not_an_attribute)
    mygs.reset()
    results['reset'] = [get_error(lambda: setattr(obj,'psi_bounds',no_lcfs)) for obj in (eq,mygs)]
    mp_q.put(results)
    oftpy_dump_cov()


@pytest.mark.coverage
def test_psi_bounds_setter():
    '''Flux bounds can be changed by setting `psi_bounds` (eg. to remove the LCFS for field line tracing), while
    writing to a returned array raises an error instead of being ignored'''
    results = mp_run(run_psi_bounds_case,(),timeout=120)
    assert results is not None, "FAILED: process died!"
    for name, error in results['write_errors'].items():
        assert error is not None, name
        assert error[0] == 'ValueError' and 'read-only' in error[1], (name, error)
    for error in results['shape_errors']:
        assert error is not None
        assert error[0] == 'ValueError' and 'must have two values' in error[1], error
    for name in ('unchanged','set','others_unchanged','set_active'):
        assert results[name], name
    assert results['flag_lcfs'] == -6 # Starting point is inside the LCFS
    assert results['flag_no_lcfs'] >= 0
    assert results['updated'][0] == pytest.approx(results['updated'][1],rel=1.E-3)
    assert results['missing'][0] == 'AttributeError'
    assert [error[0] for error in results['reset']] == ['RuntimeError','ValueError']


def run_coil_dist_case(mp_q):
    mygs = setup_case()
    name = 'PF1'
    coil_id = mygs.coil_sets[name]['id']
    def coil_flux():
        mygs.set_coil_currents({name: 1.E6})
        return mygs.vac_solve().get_psi(False)
    def diff(array1,array2):
        return abs(array1-array2).max()/abs(array2).max()
    dist = mygs.r[:,0]**4
    L_uniform = mygs.Lcoils
    L_copy = L_uniform.copy()
    psi_uniform = coil_flux()
    mygs.set_coil_current_dist(name,dist)
    L_dist = mygs.Lcoils
    psi_dist = coil_flux()
    stored = mygs.dist_coils[coil_id]
    stored_copy = stored.copy()
    results = {
        'L_kept': np.array_equal(L_uniform,L_copy),
        'L_change': diff(L_dist,L_copy),
        'psi_change': diff(psi_dist,psi_uniform),
        'stored_owned': bool(stored.flags.owndata)
    }
    # A distribution with no net current cannot be normalized, which must not change the existing one
    results['error'] = get_error(lambda: mygs.set_coil_current_dist(name,np.zeros(mygs.np),normalize=True))
    junk = reuse_memory(mygs)
    results['stored_kept'] = coil_id in mygs.dist_coils and np.array_equal(mygs.dist_coils[coil_id],stored_copy)
    results['psi_after_error'] = diff(coil_flux(),psi_dist)
    # Return to a uniform current
    mygs.set_coil_current_dist(name,None)
    results['psi_after_disable'] = diff(coil_flux(),psi_uniform)
    results['L_after_disable'] = diff(mygs.Lcoils,L_copy)
    results['stored_after_disable'] = coil_id in mygs.dist_coils
    # The distribution is not kept for the next model
    mygs.set_coil_current_dist(name,dist)
    mygs.reset()
    results['stored_after_reset'] = len(mygs.dist_coils)
    del junk
    mp_q.put(results)
    oftpy_dump_cov()


@pytest.mark.coverage
def test_coil_current_dist_state():
    '''A coil current distribution that cannot be normalized leaves the existing one in place, and the stored
    distributions are cleared by `reset()`'''
    results = mp_run(run_coil_dist_case,(),timeout=120)
    assert results is not None, "FAILED: error in solve!"
    assert results['L_kept']
    assert results['L_change'] > 1.E-4
    assert results['psi_change'] > 1.E-4
    assert results['stored_owned']
    assert results['error'] is not None and 'Normalization value close to zero' in results['error'][1]
    assert results['stored_kept']
    assert results['psi_after_error'] < 1.E-10
    assert results['psi_after_disable'] < 1.E-10
    assert results['L_after_disable'] < 1.E-10
    assert not results['stored_after_disable']
    assert results['stored_after_reset'] == 0


def run_replace_td_case(mp_q):
    mygs = setup_case()
    eq = mygs.copy_eq()
    dt = 1.E-3
    results = {'not_setup': get_error(lambda: mygs.step_td(0.0,dt))}
    def run_step():
        mygs.setup_td(dt,1.E-12,1.E-10)
        info = mygs.step_td(0.0,dt)
        return info, mygs.get_psi(False)
    info, psi = run_step()
    # The solver was set up from the equilibrium that is replaced here
    mygs.replace_eq(source_eq=eq)
    junk = reuse_memory(mygs)
    psi_start = mygs.get_psi(False)
    results['replaced'] = get_error(lambda: mygs.step_td(info[0],dt))
    results['psi_kept'] = np.array_equal(mygs.get_psi(False),psi_start)
    # The same step from the same equilibrium after a new setup
    new_info, new_psi = run_step()
    results['nretry'] = [info[4], new_info[4]]
    results['step_change'] = abs(psi-psi_start).max()/abs(psi_start).max()
    results['step_diff'] = abs(new_psi-psi).max()/abs(psi_start).max()
    # The solver is also removed with the model
    mygs.reset()
    results['reset'] = get_error(lambda: mygs.step_td(0.0,dt))
    del junk
    mp_q.put(results)
    oftpy_dump_cov()


@pytest.mark.coverage
def test_replace_eq_requires_setup_td():
    '''After `replace_eq()`, `step_td` raises a clear error until `setup_td` is called again, instead of using the
    previous equilibrium'''
    results = mp_run(run_replace_td_case,(),timeout=120)
    assert results is not None, "FAILED: process died!"
    for name in ('not_setup','replaced'):
        assert results[name] is not None, name
        assert 'call "setup_td" first' in results[name][1], (name, results[name])
    assert results['reset'] is not None
    assert results['psi_kept']
    assert min(results['nretry']) >= 0
    assert results['step_change'] > 1.E-8
    assert results['step_diff'] < 1.E-4*results['step_change']


def run_replace_mug_case(mp_q):
    mygs = setup_case()
    dt = 1.E-3
    def get_errors(mug_sim):
        calls = {
            'setup': lambda: mug_sim.setup(dt,1.E-10,1.E-8,{}),
            'step': lambda: mug_sim.step(dt,dt),
            'get_field': lambda: mug_sim.get_field('F'),
            'get_psi': lambda: mug_sim.get_field('psi'),
            'pressure_r': lambda: mug_sim.pressure_r
        }
        return {name: get_error(call) for name, call in calls.items()}
    results = {}
    # Replaced between creating the object and setup
    unused_sim = MUGToksim(mygs)
    mygs.replace_eq(source_eq=mygs.copy_eq())
    junk = reuse_memory(mygs)
    results['replaced_new'] = get_errors(unused_sim)
    # A new object can be used (only one may be set up in each process)
    mug_sim = MUGToksim(mygs)
    psi_start = mygs.get_psi(False)
    mug_sim.setup(dt,1.E-10,1.E-8,{})
    results['nretry'] = mug_sim.step(0.0,dt)[4]
    results['step_change'] = abs(mygs.get_psi(False)-psi_start).max()/abs(psi_start).max()
    # Replaced after a time step
    mygs.replace_eq(source_eq=mygs.copy_eq())
    psi_start = mygs.get_psi(False)
    results['replaced_used'] = get_errors(mug_sim)
    results['psi_kept'] = np.array_equal(mygs.get_psi(False),psi_start)
    # Objects can be deleted after the model is gone
    mygs.reset()
    results['reset'] = get_errors(mug_sim)
    del mug_sim, unused_sim, junk
    gc.collect()
    mp_q.put(results)
    oftpy_dump_cov()


@pytest.mark.coverage
def test_replace_eq_invalidates_mug():
    '''A coupled MUG object raises a clear error if its equilibrium was replaced or its model was reset'''
    results = mp_run(run_replace_mug_case,(),timeout=120)
    assert results is not None, "FAILED: process died!"
    for key, action in (('replaced_new','create a new object'),('replaced_used','start a new process'),
                        ('reset','start a new process')):
        for name, error in results[key].items():
            assert error is not None, (key, name)
            assert error[0] == 'RuntimeError', (key, name, error)
            assert 'MUGToksim object can no longer be used' in error[1], (key, name, error)
            assert action in error[1], (key, name, error)
    assert results['psi_kept']
    assert results['nretry'] >= 0
    assert results['step_change'] > 0.0
