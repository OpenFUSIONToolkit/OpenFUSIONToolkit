#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
import os
import sys
import pytest
test_dir = os.path.abspath(os.path.dirname(__file__))
sys.path.append(os.path.abspath(os.path.join(test_dir, '..')))
from oft_testing import run_OFT

# Basic template for input file
oft_in_template = """
&runtime_options
 ppn=1
 debug=0
 test_run=T
 use_petsc={8}
/

&mesh_options
 meshname='{9}'
 cad_type={10}
 nlevels={1}
 nbase={0}
 grid_order={11}
/

&cube_options
 mesh_type={3}
/

&sphere_options
 mesh_type={3}
/

&hcurl_grad_op_options
{5}/

&test_hcurl_grad_options
 order={2}
 mg_test={4}
 zerob_test={6}
 adjoint_test={7}
 div_test={12}
 mg_minlev={13}
 interp_test={14}
/
"""

# Common setup function and process handling
def hcurl_grad_setup(nbase, nlevels, order, grid_type, mg=False, df='', nu='', petsc=False, zerob=False, adjoint=False,
                     div=False, sphere=False, grid_order=1, mg_minlev=-1, interp=False):
    petsc_flag=('T' if petsc else 'F')
    interp_flag=('T' if interp else 'F')
    mg_flag=('T' if mg else 'F')
    zerob_flag=('T' if zerob else 'F')
    adjoint_flag=('T' if adjoint else 'F')
    div_flag=('T' if div else 'F')
    meshname, cad_type = (('sphere', 91) if sphere else ('cube', 92))
    op_opts = ''
    if df:
        op_opts += ' df_mop={0}\n'.format(df)
    if nu:
        op_opts += ' nu_mop={0}\n'.format(nu)
    nproc = 1
    if nbase != nlevels:
        nproc = 2
    #
    os.chdir(test_dir)
    with open('oft.in', 'w+') as fid:
        fid.write(oft_in_template.format(nbase, nlevels, order, grid_type, mg_flag, op_opts, zerob_flag, adjoint_flag, petsc_flag,
                                         meshname, cad_type, grid_order, div_flag, mg_minlev, interp_flag))
    return run_OFT("./test_hcurl_grad", nproc, 120)

def validate_result(iteration_count,converged_error):
    fid = open('hcurl_grad.results','r')
    its_test = int(fid.readline())
    if iteration_count is not None:
        if abs(iteration_count-its_test) >= max(3,0.05*iteration_count):
            print("FAILED: Iteration count incorrect!")
            print("  Expected = {0}".format(iteration_count))
            print("  Actual =   {0}".format(its_test))
            return False
    error_test = float(fid.readline())
    if abs(converged_error-error_test) > 1.E-6:
        print("FAILED: Residual error incorrect!")
        print("  Expected = {0}".format(converged_error))
        print("  Actual =   {0}".format(error_test))
        return False
    return True

def validate_zerob_result(exp_error):
    with open('hcurl_grad.results','r') as fid:
        its_test = int(fid.readline())
        res_test = float(fid.readline())
        error_test = float(fid.readline())
    if (its_test <= 0) or (not res_test < 1.E-8):
        print("FAILED: Solver did not converge!")
        print("  Iterations = {0}".format(its_test))
        print("  Residual =   {0}".format(res_test))
        return False
    if not abs(error_test-exp_error) < 0.05*exp_error:
        print("FAILED: Projection error incorrect!")
        print("  Expected = {0}".format(exp_error))
        print("  Actual =   {0}".format(error_test))
        return False
    return True

# Mesh levels for single level tests (MPI cases use one more refinement after decomposition)
def single_level_mesh(nlevels,mpi=False):
    if mpi:
        return nlevels-1, nlevels+1
    else:
        return nlevels, nlevels

# 'zerob' mass matrix projection test function
def zerob_projection(nlevels,order,exp_error,grid_type=1,mpi=False,petsc=False):
    nbase, nlev = single_level_mesh(nlevels, mpi)
    assert hcurl_grad_setup(nbase, nlev, order, grid_type, petsc=petsc, zerob=True)
    assert validate_zerob_result(exp_error)

# Single level test function
def single_level(nlevels,order,exp_its,exp_error,grid_type=1,mpi=False,petsc=False):
    nbase, nlev = single_level_mesh(nlevels, mpi)
    assert hcurl_grad_setup(nbase, nlev, order, grid_type, petsc=petsc)
    assert validate_result(exp_its, exp_error)
# Multi-level test function
def multi_level(nlevels,order,exp_its,exp_error,grid_type=1,petsc=False,hmg=False):
    '''Multigrid solve on two MPI ranks; `hmg` adds geometric levels on hexahedral meshes (default is p-MG only)'''
    mg_minlev = -1
    if grid_type == 1:
        df_string='0.0, 0.0, 0.39, 0.36, 0.217, 0.172, 0.142'
        nu_string='0, 0, 80, 16, 8, 4, 2'
    elif hmg:
        df_string='0.0, 0.0, 0.52, 0.41, 0.25, 0.24, 0.21'
        nu_string='0, 0, 80, 16, 8, 4, 2'
        mg_minlev = 3
    else:
        df_string='0.000, 0.000, 0.000, 0.41, 0.25, 0.24, 0.21'
        nu_string='0, 0, 0, 40, 8, 4, 2'
    assert hcurl_grad_setup(2, nlevels+1, order, grid_type, mg=True, df=df_string, nu=nu_string, petsc=petsc,
                            mg_minlev=mg_minlev)
    assert validate_result(exp_its, exp_error)


def mpi_mg_mesh(grid_type):
    '''Mesh levels (nbase, nlevels, mg_minlev) for MPI tests of the top geometric level

    The hex cube base mesh is a single cell, so it is refined once more before being split over two ranks.
    '''
    if grid_type == 2:
        return 2, 4, 3
    return 1, 3, 2

#============================================================================
# Test runners for NP=1
def test_r2_p1(petsc_flag=False):
    single_level(2, 1, 57, 1.0, petsc=petsc_flag)
@pytest.mark.parametrize("mpi", (False, True))
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_r3_p1(mpi, petsc_flag):
    single_level(3, 1, 61, 1.0, mpi=mpi, petsc=petsc_flag)
def test_r3_p1_mg(petsc_flag=False):
    multi_level(3, 1, 9, 1.0, petsc=petsc_flag)

#============================================================================
# Test runners for NP=2
def test_r2_p2(petsc_flag=False):
    single_level(2, 2, 167, 1.0, petsc=petsc_flag)
@pytest.mark.parametrize("mpi", (False, True))
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_r3_p2(mpi, petsc_flag):
    single_level(3, 2, 181, 1.0, mpi=mpi, petsc=petsc_flag)
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_r3_p2_mg(petsc_flag):
    multi_level(3, 2, 29, 1.0, petsc=petsc_flag)

#============================================================================
# Test runners for NP=3
def test_r2_p3(petsc_flag=False):
    single_level(2, 3, 361, 1.0, petsc=petsc_flag)
@pytest.mark.parametrize("mpi", (False, True))
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_r3_p3(mpi, petsc_flag):
    single_level(3, 3, 379, 1.0, mpi=mpi, petsc=petsc_flag)
def test_r3_p3_mg(petsc_flag=False):
    multi_level(3, 3, 64, 1.0, petsc=petsc_flag)

#============================================================================
# Test runners for NP=4
def test_r2_p4(petsc_flag=False):
    single_level(2, 4, 712, 1.0, petsc=petsc_flag)
@pytest.mark.parametrize("mpi", (False, True))
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_r3_p4(mpi, petsc_flag):
    single_level(3, 4, 743, 1.0, mpi=mpi, petsc=petsc_flag)
@pytest.mark.coverage
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_r3_p4_mg(petsc_flag):
    multi_level(3, 4, 156, 1.0, petsc=petsc_flag)

#============================================================================
# Test runners for NP=1
def test_hex_r2_p1(petsc_flag=False):
    single_level(2, 1, 7, 1.0, grid_type=2, petsc=petsc_flag)
@pytest.mark.parametrize("mpi", (False, True))
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_hex_r3_p1(mpi, petsc_flag):
    single_level(3, 1, 7, 1.0, grid_type=2, mpi=mpi, petsc=petsc_flag)
def test_hex_r3_p1_mg(petsc_flag=False):
    '''Order-1 elements on a refined hex cube with geometric MG levels on two MPI ranks; checked against the single-level solution.'''
    multi_level(3, 1, 6, 1.0, grid_type=2, petsc=petsc_flag, hmg=True)

#============================================================================
# Test runners for NP=2
def test_hex_r2_p2(petsc_flag=False):
    single_level(2, 2, 192, 1.0, grid_type=2, petsc=petsc_flag)
@pytest.mark.parametrize("mpi", (False, True))
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_hex_r3_p2(mpi, petsc_flag):
    single_level(3, 2, 278, 1.0, grid_type=2, mpi=mpi, petsc=petsc_flag)
def test_hex_r3_p2_mg(petsc_flag=False):
    multi_level(3, 2, 55, 1.0, grid_type=2, petsc=petsc_flag)

#============================================================================
# Test runners for NP=3
def test_hex_r2_p3(petsc_flag=False):
    single_level(2, 3, 456, 1.0, grid_type=2, petsc=petsc_flag)
@pytest.mark.parametrize("mpi", (False, True))
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_hex_r3_p3(mpi, petsc_flag):
    single_level(3, 3, 580, 1.0, grid_type=2, mpi=mpi, petsc=petsc_flag)
def test_hex_r3_p3_mg(petsc_flag=False):
    multi_level(3, 3, 122, 1.0, grid_type=2, petsc=petsc_flag)

#============================================================================
# Test runners for NP=4
def test_hex_r2_p4(petsc_flag=False):
    single_level(2, 4, 903, 1.0, grid_type=2, petsc=petsc_flag)
@pytest.mark.coverage
@pytest.mark.parametrize("mpi", (False, True))
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_hex_r3_p4(mpi, petsc_flag):
    single_level(3, 4, 1035, 1.0, grid_type=2, mpi=mpi, petsc=petsc_flag)
def test_hex_r3_p4_mg(petsc_flag=False):
    multi_level(3, 4, 248, 1.0, grid_type=2, petsc=petsc_flag)

#============================================================================
# Projection tests using 'zerob' mass matrix
@pytest.mark.parametrize("mpi", (False, True))
@pytest.mark.parametrize("petsc_flag", (True, False))
@pytest.mark.parametrize("order,exp_error", ((1, 2.7564E-2), (2, 2.0973E-3), (3, 1.4600E-4)))
def test_zerob_proj(order, exp_error, mpi, petsc_flag):
    """L2 projection of an analytic field with zero tangential boundary component
    on a tet cube using the 'zerob' mass matrix, checked against reference errors."""
    zerob_projection(3, order, exp_error, mpi=mpi, petsc=petsc_flag)
@pytest.mark.parametrize("mpi", (False, True))
@pytest.mark.parametrize("petsc_flag", (True, False))
@pytest.mark.parametrize("order,exp_error", ((1, 3.6377E-2), (2, 3.6105E-3), (3, 1.1195E-4)))
def test_hex_zerob_proj(order, exp_error, mpi, petsc_flag):
    """Same as test_zerob_proj on a hex cube, exercising the hex vertex/boundary DOF layout."""
    zerob_projection(3, order, exp_error, grid_type=2, mpi=mpi, petsc=petsc_flag)

#============================================================================
# Geometric MG prolongation/restriction adjointness test (<y, P x> == <R y, x>)
@pytest.mark.parametrize("mpi", (False, True))
@pytest.mark.parametrize("petsc_flag", (True, False))
@pytest.mark.parametrize("grid_type", (1, 2))
def test_mg_adjoint(grid_type, mpi, petsc_flag):
    """Verify exact transpose relationship between geometric interp and inject for H(curl)+Grad(H^1)."""
    if mpi:
        nbase, nlev, minlev = mpi_mg_mesh(grid_type)
        assert hcurl_grad_setup(nbase, nlev, 1, grid_type, petsc=petsc_flag, adjoint=True, mg_minlev=minlev)
    else:
        assert hcurl_grad_setup(3, 3, 1, grid_type, petsc=petsc_flag, adjoint=True, mg_minlev=2)
    with open('hcurl_grad.results', 'r') as fid:
        rel_err = float(fid.readline())
    assert rel_err < 1.E-12

#============================================================================
# Geometric MG on hexahedral meshes
def test_hex_r3_p2_hmg(petsc_flag=False):
    '''Geometric plus polynomial MG on a refined hex cube on two MPI ranks; iterations and solution checked against regression values (solution matches p-MG).'''
    multi_level(3, 2, 47, 1.0, grid_type=2, petsc=petsc_flag, hmg=True)
def test_hex_r3_p3_hmg(petsc_flag=False):
    '''Geometric plus polynomial MG on a refined hex cube on two MPI ranks; iterations and solution checked against regression values (solution matches p-MG).'''
    multi_level(3, 3, 118, 1.0, grid_type=2, petsc=petsc_flag, hmg=True)
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_hex_r3_p4_hmg(petsc_flag):
    '''Geometric plus polynomial MG on a refined hex cube on two MPI ranks; iterations and solution checked against regression values (solution matches p-MG).'''
    multi_level(3, 4, 245, 1.0, grid_type=2, petsc=petsc_flag, hmg=True)
def test_hex_r4_p2_hmg_serial(petsc_flag=False):
    '''Serial geometric MG over three refinements (levels 2-4) followed by a polynomial level'''
    assert hcurl_grad_setup(4, 4, 2, 2, mg=True, df='0.0, 0.52, 0.41, 0.37, 0.22', nu='0, 80, 16, 8, 4',
                            petsc=petsc_flag, mg_minlev=2)
    assert validate_result(71, 1.0)

#============================================================================
# Geometric MG interpolation reproduces coarse fields exactly (Grad(H^1) potential and full field)
@pytest.mark.coverage
@pytest.mark.parametrize("mpi", (False, True))
@pytest.mark.parametrize("grid_type", (1, 2))
def test_mg_interp(grid_type, mpi):
    '''Interpolate a coarse field to the next geometric level and check the fine field matches it pointwise in every child cell (tet and hex, serial and MPI).'''
    if mpi:
        nbase, nlev, minlev = mpi_mg_mesh(grid_type)
        assert hcurl_grad_setup(nbase, nlev, 1, grid_type, mg_minlev=minlev, interp=True)
    else:
        assert hcurl_grad_setup(3, 3, 1, grid_type, mg_minlev=1, interp=True)
    with open('hcurl_grad.results', 'r') as fid:
        for _ in range(2):
            err = float(fid.readline())
            assert err < 1.E-12

#============================================================================
# Divergence and face jump error of Grad(phi_h) for a quadratic scalar phi (Laplacian = 12), and of the projection
# of a polynomial vector field onto the full space, as used by the xMHD divergence monitor. Quadratics are reproduced
# exactly on affine tets and on trilinear hexes (cube, and the sphere with grid_order=1), so both errors vanish; for
# the hex sphere this requires the grid curvature correction in the divergence, as its cells are not
# parallelepipeds. With curved cells (sphere with grid_order=2) the errors are finite and converge with refinement,
# which also requires the curvature correction (without it the divergence error stays at ~0.3-0.5). The jump error
# includes faces on processor boundaries, so MPI runs must reproduce the serial values.
def validate_div_result(exp_div, exp_jump, exp_vdiv=None, exp_vjump=None, rtol=0.05):
    """Check results of the divergence test

    Expected values are the relative divergence and jump errors of the gradient field
    (`exp_div`, `exp_jump`) and the projected vector field with a nonzero H(Curl)
    component (`exp_vdiv`, `exp_vjump`), which must match within `rtol` (or be below
    1E-7 if the expected value is). `None` skips the corresponding check. The finite
    difference check of the H(Curl) basis divergence is always performed.
    """
    with open('hcurl_grad.results', 'r') as fid:
        its_test = int(fid.readline())
        div_test = float(fid.readline())
        jump_test = float(fid.readline())
        vits_test = int(fid.readline())
        vdiv_test = float(fid.readline())
        vjump_test = float(fid.readline())
        fd_test = float(fid.readline())
    retval = True
    if its_test <= 0 or vits_test <= 0:
        print("FAILED: Projection solver did not converge!")
        retval = False
    if fd_test > 1.E-9:
        print("FAILED: H(Curl) basis divergence does not match finite difference!")
        print("  Relative error = {0}".format(fd_test))
        retval = False
    for name, val, exp_val in (("Divergence", div_test, exp_div), ("Jump", jump_test, exp_jump),
                               ("Vector divergence", vdiv_test, exp_vdiv), ("Vector jump", vjump_test, exp_vjump)):
        if exp_val is None:
            continue
        # Exact cases only need to be at round-off/solver tolerance level
        if exp_val < 1.E-7:
            ok = val < 1.E-7
        else:
            ok = abs(val-exp_val) < rtol*exp_val
        if not ok:
            print("FAILED: {0} error incorrect!".format(name))
            print("  Expected = {0}".format(exp_val))
            print("  Actual =   {0}".format(val))
            retval = False
    return retval

@pytest.mark.parametrize("mpi", (False, True))
@pytest.mark.parametrize("grid_type", (1, 2))
@pytest.mark.parametrize("order", (1, 2, 3))
def test_div_cube(order, grid_type, mpi):
    """Divergence and jump errors are zero for exactly represented gradient and vector fields on affine tet and hex cells."""
    nbase, nlev = single_level_mesh(2, mpi)
    assert hcurl_grad_setup(nbase, nlev, order, grid_type, div=True)
    assert validate_div_result(0.0, 0.0, 0.0, 0.0)

@pytest.mark.coverage
@pytest.mark.parametrize("nlevels,order,grid_type,grid_order,exp", (
    (2, 1, 1, 2, (1.761940E-01, 1.000715E-01, 1.589763E-01, 6.575774E-02)),  # Curved tets
    (3, 1, 1, 2, (7.244185E-02, 1.884347E-02, 7.137828E-02, 1.331272E-02)),
    (2, 2, 1, 2, (2.898409E-02, 1.361929E-02, 3.663291E-02, 1.096600E-02)),
    (2, 3, 1, 2, (0.0, 0.0, 3.831216E-03, 9.449444E-04)),
    (2, 1, 2, 1, (0.0, 0.0, 4.129868E-02, 8.876291E-03)),                    # Trilinear (non-affine) hexes
    (3, 1, 2, 1, (0.0, 0.0, 2.042931E-02, 3.448993E-03)),
    (2, 2, 2, 1, (0.0, 0.0, 1.459734E-03, 5.450432E-04)),
    (2, 1, 2, 2, (2.897193E-01, 1.761841E-01, 2.598901E-01, 7.972911E-02)),  # Curved hexes
    (3, 1, 2, 2, (8.994717E-02, 2.418230E-02, 9.334404E-02, 1.397107E-02)),
    (2, 2, 2, 2, (4.701865E-02, 2.215544E-02, 4.481352E-02, 1.094415E-02)),
))
def test_div_sphere(nlevels, order, grid_type, grid_order, exp):
    """Divergence and jump errors of approximated gradient and vector fields on curved and non-affine sphere meshes."""
    assert hcurl_grad_setup(nlevels, nlevels, order, grid_type, div=True, sphere=True, grid_order=grid_order)
    assert validate_div_result(*exp)

@pytest.mark.mpi
@pytest.mark.parametrize("grid_type,grid_order,exp", (
    (1, 2, (1.761940E-01, 1.000715E-01, 1.589763E-01, 6.575774E-02)),
    (2, 1, (0.0, 0.0, 4.129868E-02, 8.876291E-03)),
    (2, 2, (2.897193E-01, 1.761841E-01, 2.598901E-01, 7.972911E-02))
))
def test_div_sphere_mpi(grid_type, grid_order, exp):
    """Same as test_div_sphere (linear elements) on two MPI processes, where the final mesh (nbase=1, nlevels=3)
    matches the serial two-level case. The divergence and jump errors (which include faces on processor
    boundaries) must reproduce the serial values."""
    assert hcurl_grad_setup(1, 3, 1, grid_type, div=True, sphere=True, grid_order=grid_order)
    assert validate_div_result(*exp, rtol=1.E-4)
