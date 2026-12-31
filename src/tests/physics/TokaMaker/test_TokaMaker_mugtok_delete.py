#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: repeated creation and deletion of coupled TokaMaker+MUG simulations (MUGToksim) on one equilibrium
import ctypes
import gc
import pytest
import numpy as np
from tokamaker_testing import mp_run, create_ITER_mesh, setup_ITER_gs, set_ITER_constraints, solve_ITER_eq
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit._interface import oftpy_dump_cov, oftpy_get_npatterns
from OpenFUSIONToolkit.TokaMaker import MUGToksim

DT = 1.E-2
MAX_GROWTH = 1.E5 # Allowed growth in allocated memory per cycle or step [bytes]
VV1_LIQUID = {'VV1': {'density': 9.8E3, 'viscosity': 1.E-3}}


class mallinfo2_struct(ctypes.Structure):
    '''Allocation statistics returned by `mallinfo2()` in glibc'''
    _fields_ = [(name, ctypes.c_size_t) for name in ('arena', 'ordblks', 'smblks', 'hblks', 'hblkhd', 'usmblks',
                                                     'fsmblks', 'uordblks', 'fordblks', 'keepcost')]


def allocated_bytes():
    '''Bytes presently allocated with malloc, or `None` if not available (needs glibc 2.33 or later)'''
    try:
        mallinfo2 = ctypes.CDLL(None).mallinfo2
    except AttributeError:
        return None
    mallinfo2.restype = mallinfo2_struct
    info = mallinfo2()
    return info.uordblks + info.hblkhd


def get_npatterns():
    npatterns = ctypes.c_int()
    oftpy_get_npatterns(ctypes.byref(npatterns))
    return npatterns.value


def step_tokamaker(mygs,currents):
    '''Take one time step with TokaMaker alone and return the flux'''
    mygs.setup_td(DT,1.E-13,1.E-11)
    _, _, _, _, nretry = mygs.step_td(0.0,DT,coil_currents=currents)
    assert nretry == 0
    return mygs.get_psi(False)


def run_delete_case(ncycles,nsteps,mp_q):
    create_ITER_mesh(1.0)
    myOFT = OFT_env(nthreads=-1)
    mygs = setup_ITER_gs(myOFT,2)
    set_ITER_constraints(mygs)
    eq0, _ = solve_ITER_eq(mygs)
    psi0 = mygs.get_psi(False)
    currents = dict(mygs.get_coil_currents()[0])
    currents['PF1'] *= 1.05
    psi_td = step_tokamaker(mygs,currents)
    mygs.replace_eq(eq0)
    # The first cycle fills caches that belong to TokaMaker, so the baseline is taken after it
    npatterns, mem_used, npatterns_sim = [], [], []
    for i in range(ncycles+1):
        sim = MUGToksim(mygs)
        sim.setup(DT,3.E-8,3.E-6,VV1_LIQUID if i%2 == 0 else {})
        npatterns_sim.append(get_npatterns())
        del sim
        gc.collect()
        npatterns.append(get_npatterns())
        mem_used.append(allocated_bytes())
    psi_err = np.max(np.abs(mygs.get_psi(False)-psi0))
    # A simulation that was never set up must not affect the active one when it is deleted
    sim = MUGToksim(mygs)
    # Tight tolerances, as the comparison to TokaMaker below is limited by the solver error
    sim.setup(DT,3.E-9,3.E-7,{})
    sim_unused = MUGToksim(mygs)
    del sim_unused
    time, _, _, _, nretry = sim.step(0.0,DT,coil_currents=currents)
    assert nretry == 0
    psi_sim = mygs.get_psi(False)
    # Solver storage is allocated in the first step, so the baseline is taken after it
    sim.get_field('current density')
    mem_step = [allocated_bytes()]
    for _ in range(nsteps):
        time, _, _, _, nretry = sim.step(time,DT,coil_currents=currents)
        assert nretry == 0
        sim.get_field('current density')
        gc.collect()
        mem_step.append(allocated_bytes())
    del sim
    gc.collect()
    npatterns.append(get_npatterns())
    # Use the same TokaMaker object after all simulations are deleted
    mygs.replace_eq(eq0)
    psi_td_after = step_tokamaker(mygs,currents)
    mygs.replace_eq(eq0)
    mygs.solve()
    psi_solve = mygs.get_psi(False)
    # Delete a simulation after its TokaMaker object was reset
    sim = MUGToksim(mygs)
    sim.setup(DT,3.E-8,3.E-6,VV1_LIQUID)
    mygs.reset()
    del sim
    dpsi = np.linalg.norm(psi_td-psi0)
    mp_q.put([{
        'npatterns': npatterns,
        'npatterns_sim': npatterns_sim,
        'mem_used': mem_used,
        'mem_step': mem_step,
        'psi_err': psi_err,
        'psi_sim_err': np.linalg.norm(psi_sim-psi_td)/dpsi,
        'psi_td_err': np.linalg.norm(psi_td_after-psi_td)/dpsi,
        'psi_solve_err': np.max(np.abs(psi_solve-psi0))/np.max(np.abs(psi0))
    }])
    oftpy_dump_cov()


@pytest.mark.coverage
def test_mugtok_delete():
    '''MUGToksim created, set up and deleted repeatedly on one ITER equilibrium in a single process

    The number of live native matrix patterns and the allocated memory must return to their values after the first
    cycle, and memory must not grow over repeated time steps. The equilibrium must be unchanged, and a coupled step, a
    TokaMaker step and an equilibrium solve run after the deletions must match results from before them.'''
    ncycles = 4
    nsteps = 4
    result = mp_run(run_delete_case,(ncycles,nsteps),timeout=180)
    assert result is not None
    print(result)
    res = result[0]
    # Each simulation holds at least the preconditioner, the MUG Jacobian and the TokaMaker vacuum operator
    assert min(res['npatterns_sim']) >= res['npatterns'][0] + 3
    assert all(n == res['npatterns'][0] for n in res['npatterns'])
    if res['mem_used'][0] is not None:
        assert (res['mem_used'][-1]-res['mem_used'][0])/ncycles < MAX_GROWTH
        assert (res['mem_step'][-1]-res['mem_step'][0])/nsteps < MAX_GROWTH
    assert res['psi_err'] == 0.0
    # Same tolerance as `test_mugtok_ITER`, relative to the change in flux over the step
    assert res['psi_sim_err'] < 2.E-3
    assert res['psi_td_err'] < 1.E-8
    # Set by the equilibrium solver tolerance, as the solve starts from a converged solution
    assert res['psi_solve_err'] < 1.E-5
