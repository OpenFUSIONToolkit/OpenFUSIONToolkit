#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# MUG tests: linear shear Alfven wave in a triply periodic box (xMHD, H(curl) magnetic field), advanced
# half a wave period and compared with the analytic (inverted) wave; also checks the time steps and
# fields in the plot file
import functools
import math
import pytest
from mug_testing import (
    alfven_setup as _alfven_setup,
    convert_rst_to_v2,
    validate_alfven,
    validate_alfven_auto_vel_scale,
    validate_div_monitor,
)
from OpenFUSIONToolkit.io import histfile

alfven_setup = functools.partial(_alfven_setup, 'hcurl')

#============================================================================
# Nonlinear runs, tetrahedral mesh, quadratic elements
def test_nl_r1_p2(petsc_flag=False):
    '''Nonlinear Alfven wave, quadratic elements on a tetrahedral mesh, serial.'''
    berr_exp = 4.2660712289547556E-002
    verr_exp = 2.124825E-02
    assert alfven_setup(1,1,2,2,petsc=petsc_flag)
    assert validate_alfven(berr_exp,verr_exp)
@pytest.mark.mpi
@pytest.mark.coverage
@pytest.mark.parametrize("mf", (False, True))
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_nl_r1_p2_mpi(mf,petsc_flag):
    '''Nonlinear Alfven wave, quadratic elements on a tetrahedral mesh, on two MPI processes.
    Also covers matrix-free Newton-Krylov and (default variant only) PETSc runs.'''
    if mf and petsc_flag:
        pytest.skip()
    berr_exp = 4.2660712289547556E-002
    verr_exp = 2.124825E-02
    assert alfven_setup(1,2,2,3,mf=mf,petsc=petsc_flag)
    assert validate_alfven(berr_exp,verr_exp)

#============================================================================
# Nonlinear runs, tetrahedral mesh, cubic elements
@pytest.mark.slow
def test_nl_r1_p3(petsc_flag=False):
    '''Nonlinear Alfven wave, cubic elements on a tetrahedral mesh with p-multigrid, serial.'''
    berr_exp = 6.370534E-03
    verr_exp = 2.357204E-03
    assert alfven_setup(1,1,3,2,'0,2,2',petsc=petsc_flag)
    assert validate_alfven(berr_exp,verr_exp)
@pytest.mark.slow
@pytest.mark.mpi
@pytest.mark.parametrize("mf", (False, True))
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_nl_r1_p3_mpi(mf,petsc_flag):
    '''Nonlinear Alfven wave, cubic elements on a tetrahedral mesh with p-multigrid, on two MPI processes.
    Also covers matrix-free Newton-Krylov and (default variant only) PETSc runs.'''
    if mf and petsc_flag:
        pytest.skip()
    berr_exp = 6.370534E-03
    verr_exp = 2.357204E-03
    assert alfven_setup(1,2,3,3,'0,0,2,2',mf=mf,petsc=petsc_flag)
    assert validate_alfven(berr_exp,verr_exp)

#============================================================================
# Nonlinear runs, tetrahedral mesh, quartic elements
@pytest.mark.slow
def test_nl_r1_p4(petsc_flag=False):
    '''Nonlinear Alfven wave, quartic elements on a tetrahedral mesh with p-multigrid, serial.'''
    berr_exp = 4.097590E-04
    verr_exp = 2.147172E-04
    assert alfven_setup(1,1,4,2,'0,10,4,2',petsc=petsc_flag)
    assert validate_alfven(berr_exp,verr_exp)
@pytest.mark.slow
@pytest.mark.mpi
@pytest.mark.parametrize("mf", (False, True))
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_nl_r1_p4_mpi(mf,petsc_flag):
    '''Nonlinear Alfven wave, quartic elements on a tetrahedral mesh with p-multigrid, on two MPI processes.
    Also covers matrix-free Newton-Krylov and (default variant only) PETSc runs.'''
    if mf and petsc_flag:
        pytest.skip()
    berr_exp = 4.097590E-04
    verr_exp = 2.147172E-04
    assert alfven_setup(1,2,4,3,'0,0,10,4,2',mf=mf,petsc=petsc_flag)
    assert validate_alfven(berr_exp,verr_exp)

#============================================================================
# Linearized runs, tetrahedral mesh, quadratic elements
@pytest.mark.linear
def test_lin_r1_p2(petsc_flag=False):
    '''Linearized Alfven wave, quadratic elements on a tetrahedral mesh, serial.'''
    berr_exp = 4.267325E-02
    verr_exp = 2.124325E-02
    assert alfven_setup(1,1,2,2,linear=True,petsc=petsc_flag)
    assert validate_alfven(berr_exp,verr_exp,linear=True)
@pytest.mark.linear
@pytest.mark.mpi
@pytest.mark.coverage
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_lin_r1_p2_mpi(petsc_flag):
    '''Linearized Alfven wave, quadratic elements on a tetrahedral mesh, on two MPI processes.
    Run with native and PETSc linear algebra.'''
    berr_exp = 4.267325E-02
    verr_exp = 2.124325E-02
    assert alfven_setup(1,2,2,3,linear=True,petsc=petsc_flag)
    assert validate_alfven(berr_exp,verr_exp,linear=True)

#============================================================================
# Linearized runs with backward Euler time stepping, tetrahedral mesh, quadratic elements
@pytest.mark.linear
def test_lin_r1_p2_euler(petsc_flag=False):
    '''Linearized Alfven wave with first-order backward Euler steps (`xmhd_lin_bdf2=F`), quadratic elements on a
    tetrahedral mesh, serial.'''
    berr_exp = 5.737182E-02
    verr_exp = 4.360428E-02
    assert alfven_setup(1,1,2,2,linear=True,petsc=petsc_flag,bdf2=False)
    assert validate_alfven(berr_exp,verr_exp,linear=True)
@pytest.mark.linear
@pytest.mark.mpi
@pytest.mark.coverage
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_lin_r1_p2_euler_mpi(petsc_flag):
    '''Linearized Alfven wave with first-order backward Euler steps (`xmhd_lin_bdf2=F`), quadratic elements on a
    tetrahedral mesh, on two MPI processes. Run with native and PETSc linear algebra.'''
    berr_exp = 5.737182E-02
    verr_exp = 4.360428E-02
    assert alfven_setup(1,2,2,3,linear=True,petsc=petsc_flag,bdf2=False)
    assert validate_alfven(berr_exp,verr_exp,linear=True)

#============================================================================
# Linearized runs, tetrahedral mesh, cubic elements
@pytest.mark.linear
@pytest.mark.slow
def test_lin_r1_p3(petsc_flag=False):
    '''Linearized Alfven wave, cubic elements on a tetrahedral mesh with p-multigrid, serial.'''
    berr_exp = 6.422117E-03
    verr_exp = 2.483779E-03
    assert alfven_setup(1,1,3,2,'0,2,2',linear=True,petsc=petsc_flag)
    assert validate_alfven(berr_exp,verr_exp,linear=True)
@pytest.mark.linear
@pytest.mark.slow
@pytest.mark.mpi
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_lin_r1_p3_mpi(petsc_flag):
    '''Linearized Alfven wave, cubic elements on a tetrahedral mesh with p-multigrid, on two MPI processes.
    Run with native and PETSc linear algebra.'''
    berr_exp = 6.422117E-03
    verr_exp = 2.483779E-03
    assert alfven_setup(1,2,3,3,'0,0,2,2',linear=True,petsc=petsc_flag)
    assert validate_alfven(berr_exp,verr_exp,linear=True)

#============================================================================
# Linearized runs, tetrahedral mesh, quartic elements
@pytest.mark.linear
@pytest.mark.slow
def test_lin_r1_p4(petsc_flag=False):
    '''Linearized Alfven wave, quartic elements on a tetrahedral mesh with p-multigrid, serial.'''
    berr_exp = 8.963321E-04
    verr_exp = 8.254841E-04
    assert alfven_setup(1,1,4,2,'0,2,2,2',linear=True,petsc=petsc_flag)
    assert validate_alfven(berr_exp,verr_exp,linear=True)
@pytest.mark.linear
@pytest.mark.slow
@pytest.mark.mpi
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_lin_r1_p4_mpi(petsc_flag):
    '''Linearized Alfven wave, quartic elements on a tetrahedral mesh with p-multigrid, on two MPI processes.
    Run with native and PETSc linear algebra.'''
    berr_exp = 8.963321E-04
    verr_exp = 8.254841E-04
    assert alfven_setup(1,2,4,3,'0,0,2,2,2',linear=True,petsc=petsc_flag)
    assert validate_alfven(berr_exp,verr_exp,linear=True)

#============================================================================
# Runs with geometric multigrid, refined tetrahedral mesh, quadratic elements
def test_nl_r2_p2_gmg():
    '''Nonlinear Alfven wave, quadratic elements on a once-refined tetrahedral mesh, serial, with a multigrid
    preconditioner that includes a linear-element level on the coarse mesh (geometric and p-multigrid). Reference
    errors match a single-level (direct solve) run on the same mesh.'''
    berr_exp = 1.011290E-02
    verr_exp = 4.422328E-03
    assert alfven_setup(2,2,2,1,'2,2,2')
    assert validate_alfven(berr_exp,verr_exp)
@pytest.mark.slow
@pytest.mark.mpi
def test_nl_r2_p2_gmg_mpi():
    '''Nonlinear Alfven wave, quadratic elements on a once-refined tetrahedral mesh, on two MPI processes, with
    geometric multigrid down to the distributed base mesh.'''
    berr_exp = 1.011290E-02
    verr_exp = 4.422328E-03
    assert alfven_setup(1,3,2,2,'0,0,2,2')
    assert validate_alfven(berr_exp,verr_exp)
@pytest.mark.linear
@pytest.mark.slow
def test_lin_r2_p2_gmg():
    '''Linearized Alfven wave, quadratic elements on a once-refined tetrahedral mesh, serial, with geometric and
    p-multigrid.'''
    berr_exp = 1.013647E-02
    verr_exp = 4.472189E-03
    assert alfven_setup(2,2,2,1,'2,2,2',linear=True)
    assert validate_alfven(berr_exp,verr_exp,linear=True)
@pytest.mark.linear
@pytest.mark.slow
@pytest.mark.mpi
def test_lin_r2_p2_gmg_mpi():
    '''Linearized Alfven wave, quadratic elements on a once-refined tetrahedral mesh, on two MPI processes, with
    geometric multigrid down to the distributed base mesh.'''
    berr_exp = 1.013647E-02
    verr_exp = 4.472189E-03
    assert alfven_setup(1,3,2,2,'0,0,2,2',linear=True)
    assert validate_alfven(berr_exp,verr_exp,linear=True)

#============================================================================
# Nonlinear runs, hexahedral mesh, quadratic elements
def test_hex_nl_r1_p2(petsc_flag=False):
    '''Nonlinear Alfven wave, quadratic elements on a hexahedral mesh, serial.'''
    berr_exp = 1.818669E-02
    verr_exp = 1.818676E-02
    assert alfven_setup(1,1,2,2,petsc=petsc_flag,hex_mesh=True)
    assert validate_alfven(berr_exp,verr_exp)
@pytest.mark.mpi
@pytest.mark.coverage
@pytest.mark.parametrize("mf", (False, True))
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_hex_nl_r1_p2_mpi(mf,petsc_flag):
    '''Nonlinear Alfven wave, quadratic elements on a hexahedral mesh, on two MPI processes.
    Also covers matrix-free Newton-Krylov and (default variant only) PETSc runs.'''
    if mf and petsc_flag:
        pytest.skip()
    berr_exp = 1.818669E-02
    verr_exp = 1.818676E-02
    assert alfven_setup(1,2,2,3,mf=mf,petsc=petsc_flag,hex_mesh=True)
    assert validate_alfven(berr_exp,verr_exp)


#============================================================================
# Divergence error monitor (xmhd_monitor_div), which must not change the solution. On the tetrahedral mesh the jump
# error (including faces on periodic and processor boundaries) grows physically over the run (to ~3.3E-5) and is
# checked against its recorded final value, which the MPI run must reproduce, while the
# divergence of the full field (H(Curl) + Grad(H^1) components) stays below ~1E-12. On the hexahedral cube mesh the wave is
# represented exactly, so both errors stay at round-off and are bounded instead; an error in the face mapping or
# geometry would give jump errors of order 1E-2.
def test_nl_r1_p2_monitor_div():
    '''Nonlinear Alfven wave, quadratic elements on a tetrahedral mesh, serial, with the divergence monitor.'''
    berr_exp = 4.2660712289547556E-002
    verr_exp = 2.124825E-02
    result, std_out = alfven_setup(1,1,2,2,monitor_div=True,return_stdout=True)
    assert result
    assert validate_div_monitor(std_out, max_div=1.E-11, exp_jump=3.343547E-05, rtol=1.E-3)
    assert validate_alfven(berr_exp,verr_exp)
@pytest.mark.mpi
def test_nl_r1_p2_monitor_div_mpi():
    '''Nonlinear Alfven wave, quadratic elements on a tetrahedral mesh, on two MPI processes, with the divergence
    monitor. The final mesh matches the serial case, so the jump error, which includes faces on processor
    boundaries, must reproduce the serial value.'''
    berr_exp = 4.2660712289547556E-002
    verr_exp = 2.124825E-02
    result, std_out = alfven_setup(1,2,2,3,monitor_div=True,return_stdout=True)
    assert result
    assert validate_div_monitor(std_out, max_div=1.E-11, exp_jump=3.343547E-05, rtol=1.E-3)
    assert validate_alfven(berr_exp,verr_exp)
@pytest.mark.coverage
def test_hex_nl_r1_p2_monitor_div():
    '''Nonlinear Alfven wave, quadratic elements on a hexahedral mesh, serial, with the divergence monitor
    (previously aborted on hexahedral meshes).'''
    berr_exp = 1.818669E-02
    verr_exp = 1.818676E-02
    result, std_out = alfven_setup(1,1,2,2,hex_mesh=True,monitor_div=True,return_stdout=True)
    assert result
    assert validate_div_monitor(std_out, max_div=1.E-20, max_jump=1.E-10)
    assert validate_alfven(berr_exp,verr_exp)
@pytest.mark.mpi
def test_hex_nl_r1_p2_monitor_div_mpi():
    '''Nonlinear Alfven wave, quadratic elements on a hexahedral mesh, on two MPI processes, with the divergence
    monitor.'''
    berr_exp = 1.818669E-02
    verr_exp = 1.818676E-02
    result, std_out = alfven_setup(1,2,2,3,hex_mesh=True,monitor_div=True,return_stdout=True)
    assert result
    assert validate_div_monitor(std_out, max_div=1.E-20, max_jump=1.E-10)
    assert validate_alfven(berr_exp,verr_exp)

#============================================================================
# Nonlinear runs, hexahedral mesh, cubic elements
@pytest.mark.slow
def test_hex_nl_r1_p3(petsc_flag=False):
    '''Nonlinear Alfven wave, cubic elements on a hexahedral mesh, serial.'''
    berr_exp = 2.282140E-03
    verr_exp = 2.282148E-03
    #assert alfven_setup(1,1,3,2,'0,2,2',petsc=petsc_flag,hex_mesh=True)
    assert alfven_setup(1,1,3,3,petsc=petsc_flag,hex_mesh=True)
    assert validate_alfven(berr_exp,verr_exp)
@pytest.mark.slow
@pytest.mark.mpi
@pytest.mark.parametrize("mf", (False, True))
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_hex_nl_r1_p3_mpi(mf,petsc_flag):
    '''Nonlinear Alfven wave, cubic elements on a hexahedral mesh, on two MPI processes.
    Also covers matrix-free Newton-Krylov and (default variant only) PETSc runs.'''
    if mf and petsc_flag:
        pytest.skip()
    berr_exp = 2.282140E-03
    verr_exp = 2.282148E-03
    #assert alfven_setup(1,2,3,3,'0,0,2,2',mf=mf,petsc=petsc_flag,hex_mesh=True)
    assert alfven_setup(1,2,3,4,mf=mf,petsc=petsc_flag,hex_mesh=True)
    assert validate_alfven(berr_exp,verr_exp)

#============================================================================
# Nonlinear runs, hexahedral mesh, quartic elements
@pytest.mark.slow
def test_hex_nl_r1_p4(petsc_flag=False):
    '''Nonlinear Alfven wave, quartic elements on a hexahedral mesh with p-multigrid, serial.'''
    berr_exp = 2.396858E-04
    verr_exp = 2.393954E-04
    #assert alfven_setup(1,1,4,2,'0,10,4,2',petsc=petsc_flag,hex_mesh=True)
    assert alfven_setup(1,1,4,3,'0,0,0,2',petsc=petsc_flag,hex_mesh=True)
    assert validate_alfven(berr_exp,verr_exp)
@pytest.mark.slow
@pytest.mark.mpi
@pytest.mark.parametrize("mf", (False, True))
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_hex_nl_r1_p4_mpi(mf,petsc_flag):
    '''Nonlinear Alfven wave, quartic elements on a hexahedral mesh with p-multigrid, on two MPI processes.
    Also covers matrix-free Newton-Krylov and (default variant only) PETSc runs.'''
    if mf and petsc_flag:
        pytest.skip()
    berr_exp = 2.396858E-04
    verr_exp = 2.393954E-04
    #assert alfven_setup(1,2,4,3,'0,0,10,4,2',mf=mf,petsc=petsc_flag,hex_mesh=True)
    assert alfven_setup(1,2,4,4,'0,0,0,0,2',mf=mf,petsc=petsc_flag,hex_mesh=True)
    assert validate_alfven(berr_exp,verr_exp)

#============================================================================
# Linearized runs, hexahedral mesh, quadratic elements
@pytest.mark.linear
def test_hex_lin_r1_p2(petsc_flag=False):
    '''Linearized Alfven wave, quadratic elements on a hexahedral mesh, serial.'''
    berr_exp = 1.818575E-02
    verr_exp = 1.818575E-02
    assert alfven_setup(1,1,2,2,linear=True,petsc=petsc_flag,hex_mesh=True)
    assert validate_alfven(berr_exp,verr_exp,linear=True)
@pytest.mark.linear
@pytest.mark.mpi
@pytest.mark.coverage
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_hex_lin_r1_p2_mpi(petsc_flag):
    '''Linearized Alfven wave, quadratic elements on a hexahedral mesh, on two MPI processes.
    Run with native and PETSc linear algebra.'''
    berr_exp = 1.818575E-02
    verr_exp = 1.818575E-02
    assert alfven_setup(1,2,2,3,linear=True,petsc=petsc_flag,hex_mesh=True)
    assert validate_alfven(berr_exp,verr_exp,linear=True)

#============================================================================
# Linearized runs, hexahedral mesh, cubic elements
@pytest.mark.linear
@pytest.mark.slow
def test_hex_lin_r1_p3(petsc_flag=False):
    '''Linearized Alfven wave, cubic elements on a hexahedral mesh, serial.'''
    berr_exp = 2.440052E-03
    verr_exp = 2.440116E-03
    #assert alfven_setup(1,1,3,2,'0,2,2',linear=True,petsc=petsc_flag,hex_mesh=True)
    assert alfven_setup(1,1,3,3,linear=True,petsc=petsc_flag,hex_mesh=True)
    assert validate_alfven(berr_exp,verr_exp,linear=True)
@pytest.mark.linear
@pytest.mark.slow
@pytest.mark.mpi
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_hex_lin_r1_p3_mpi(petsc_flag):
    '''Linearized Alfven wave, cubic elements on a hexahedral mesh, on two MPI processes.
    Run with native and PETSc linear algebra.'''
    berr_exp = 2.440052E-03
    verr_exp = 2.440116E-03
    #assert alfven_setup(1,2,3,3,'0,0,2,2',linear=True,petsc=petsc_flag,hex_mesh=True)
    assert alfven_setup(1,2,3,4,linear=True,petsc=petsc_flag,hex_mesh=True)
    assert validate_alfven(berr_exp,verr_exp,linear=True)

#============================================================================
# Linearized runs, hexahedral mesh, quartic elements
@pytest.mark.linear
@pytest.mark.slow
def test_hex_lin_r1_p4(petsc_flag=False):
    '''Linearized Alfven wave, quartic elements on a hexahedral mesh with p-multigrid, serial.'''
    berr_exp = 8.323704E-04
    verr_exp = 8.323704E-04
    #assert alfven_setup(1,1,4,2,'0,2,2,2',linear=True,petsc=petsc_flag,hex_mesh=True)
    assert alfven_setup(1,1,4,3,'0,0,0,2',linear=True,petsc=petsc_flag,hex_mesh=True)
    assert validate_alfven(berr_exp,verr_exp,linear=True)
@pytest.mark.linear
@pytest.mark.slow
@pytest.mark.mpi
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_hex_lin_r1_p4_mpi(petsc_flag):
    '''Linearized Alfven wave, quartic elements on a hexahedral mesh with p-multigrid, on two MPI processes.
    Run with native and PETSc linear algebra.'''
    berr_exp = 8.323704E-04
    verr_exp = 8.323704E-04
    #assert alfven_setup(1,2,4,3,'0,0,2,2,2',linear=True,petsc=petsc_flag,hex_mesh=True)
    assert alfven_setup(1,2,4,4,'0,0,0,0,2',linear=True,petsc=petsc_flag,hex_mesh=True)
    assert validate_alfven(berr_exp,verr_exp,linear=True)

#============================================================================
# Automatic Alfven/acoustic-balanced scaling (defaults) and explicit override
@pytest.mark.parametrize("mf", (False, True))
def test_nl_r1_p2_auto_vel_scale(mf):
    '''Nonlinear Alfven wave with automatic balanced velocity/temperature scaling (default `-1`), quadratic elements
    on a tetrahedral mesh, serial, covering both analytic and matrix-free (MFNK) Jacobians.'''
    berr_exp = 4.2660712289547556E-002
    verr_exp = 2.124825E-02
    assert alfven_setup(1,1,2,2,mf=mf,vel_scale=-1,temp_scale=-1)
    assert validate_alfven(berr_exp,verr_exp)
    assert validate_alfven_auto_vel_scale(t0=0.5)
@pytest.mark.linear
def test_lin_r1_p2_auto_vel_scale():
    '''Linearized Alfven wave with automatic balanced velocity/temperature scaling (default `-1`), quadratic elements
    on a tetrahedral mesh, serial.'''
    berr_exp = 4.267325E-02
    verr_exp = 2.124325E-02
    assert alfven_setup(1,1,2,2,linear=True,vel_scale=-1,temp_scale=-1)
    assert validate_alfven(berr_exp,verr_exp,linear=True)
    assert validate_alfven_auto_vel_scale(t0=0.5)
def test_nl_r1_p2_explicit_scale():
    '''Nonlinear Alfven wave with explicit positive `vel_scale` and `temp_scale` overrides, verifying backwards
    compatibility with manual scaling.'''
    berr_exp = 4.2660712289547556E-002
    verr_exp = 2.124825E-02
    assert alfven_setup(1,1,2,2,vel_scale=1.E3,temp_scale=1.0)
    assert validate_alfven(berr_exp,verr_exp)
def test_nl_r1_p2_v2_restart():
    '''Restarting a nonlinear Alfven wave from a legacy `xMHD_Version=2` restart file (stored with V scaled by 1e3
    and unscaled T) into a run with automatic balanced scaling rescales V and T accurately.'''
    berr_exp = 4.2660712289547556E-002
    verr_exp = 2.124825E-02
    assert alfven_setup(1,1,2,2,vel_scale=1.E3,temp_scale=1.0,nsteps=25,rst_freq=25)
    convert_rst_to_v2('xMHD_00025.rst')
    assert alfven_setup(1,1,2,2,vel_scale=-1,temp_scale=-1,rst_ind=25,nsteps=100,rst_freq=25,plot_t0='2.9e-5')
    assert validate_alfven(berr_exp,verr_exp,steps_exp=9)


@pytest.mark.linear
def test_lin_r1_p2_escale_extrap():
    '''Linearized damped Alfven wave with energy rescaling (`escale`), `maxextrap=2`, and `nclean=2`.
    Verifies that rescaling keeps extrapolation history vectors on the same post-step rescaled manifold
    so step 2 has no startup amplitude mismatch, `maxextrap=2` improves over `maxextrap=1`, and `nclean=2`
    causes no alternating iteration spikes.'''
    escale = 1.e-4
    mu0 = 4.e-7 * math.pi
    assert alfven_setup(1, 1, 2, 2, linear=True, escale=escale, eta='1.e4', nu_visc='1.e4',
                        nclean=2, maxextrap=1, nsteps=12, rst_freq=12, lin_tol='1.E-11', xml='')
    hist_me1 = histfile('xmhd.hist')
    lits_me1 = [int(it) for it in hist_me1['lits']]
    assert alfven_setup(1, 1, 2, 2, linear=True, escale=escale, eta='1.e4', nu_visc='1.e4',
                        nclean=2, maxextrap=2, nsteps=12, rst_freq=12, lin_tol='1.E-11', xml='')
    hist_me2 = histfile('xmhd.hist')
    lits_me2 = [int(it) for it in hist_me2['lits']]
    assert len(lits_me2) == 12
    assert all(it > 0 for it in lits_me2)
    # Energy after each step remains regulated near escale
    energies = [float(v) + float(m) / mu0 for m, v in zip(hist_me2['men'], hist_me2['ven'])]
    assert all(0.5 * escale < e < 1.5 * escale for e in energies[1:])
    # Step 2 avoids mixing pre-rescaled du_0 with post-step du_1 (allow small solver variance)
    assert lits_me2[1] <= lits_me1[1] + 2
    # Manifold-consistent extrapolation beats maxextrap=1 and avoids nclean=2 alternating spikes
    assert sum(lits_me2[2:]) < 0.85 * sum(lits_me1[2:])
    late_mean = sum(lits_me2[4:]) / len(lits_me2[4:])
    max_diff = max(abs(lits_me2[k] - lits_me2[k - 1]) for k in range(4, len(lits_me2)))
    assert max_diff <= max(4, int(0.25 * late_mean))
