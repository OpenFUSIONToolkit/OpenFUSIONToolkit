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
 use_petsc={7}
/

&mesh_options
 meshname='cube'
 cad_type=92
 nlevels={1}
 nbase={0}
 grid_order=1
/

&cube_options
 mesh_type={3}
/

&hcurl_op_options
 df_wop={5}
 nu_wop={6}
/

&test_hcurl_options
 order={2}
 mg_test={4}
 mg_minlev={8}
 interp_test={9}
/
"""

# Common setup function and process handling
def hcurl_setup(nbase, nlevels, order, grid_type, mg=False, df='', nu='', petsc=False, mg_minlev=-1, interp=False):
    petsc_flag=('T' if petsc else 'F')
    interp_flag=('T' if interp else 'F')
    mg_flag=('T' if mg else 'F')
    nproc = 1
    if nbase != nlevels:
        nproc = 2
    #
    os.chdir(test_dir)
    with open('oft.in', 'w+') as fid:
        fid.write(oft_in_template.format(nbase, nlevels, order, grid_type, mg_flag, df, nu, petsc_flag, mg_minlev, interp_flag))
    return run_OFT("./test_hcurl", nproc, 120)

def validate_result(iteration_count,converged_error):
    fid = open('hcurl.results','r')
    its_test = int(fid.readline())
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
# Single level test function
def single_level(nlevels,order,exp_its,exp_error,grid_type=1,mpi=False, petsc=False):
    if mpi:
        nbase = nlevels-1
        nlev = nlevels+1
    else:
        nbase = nlevels
        nlev = nlevels
    assert hcurl_setup(nbase, nlev, order, grid_type, petsc=petsc)
    assert validate_result(exp_its, exp_error)
# Multi-level test function
def multi_level(nlevels,order,exp_its,exp_error,grid_type=1,petsc=False,hmg=False):
    '''Multigrid solve on two MPI ranks; `hmg` adds geometric levels on hexahedral meshes (default is p-MG only)'''
    mg_minlev = -1
    if grid_type==1:
        df_string='0.0, 0.0, 0.65, 0.65, 0.37, 0.32, 0.29'
        nu_string='0, 0, 64, 8, 4, 2, 1'
    elif hmg:
        df_string='0.0, 0.0, 0.75, 0.75, 0.56, 0.56, 0.56'
        nu_string='0, 0, 64, 8, 8, 4, 2, 1'
        mg_minlev = 3
    else:
        df_string='0.0, 0.0, 0.0, 0.74, 0.56, 0.56, 0.56'
        nu_string='0, 0 ,0, 32, 8, 4, 2, 1'
    assert hcurl_setup(2, nlevels+1, order, grid_type, mg=True, df=df_string, nu=nu_string, petsc=petsc, mg_minlev=mg_minlev)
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
    single_level(2, 1, 29, 1.97622421429438861E-003, petsc=petsc_flag)
@pytest.mark.parametrize("mpi", (False, True))
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_r3_p1(mpi, petsc_flag):
    single_level(3, 1, 67, -5.63096078009781378E-004, mpi=mpi, petsc=petsc_flag)
def test_r3_p1_mg(petsc_flag=False):
    multi_level(3, 1, 9, -5.63096078009781378E-004, petsc=petsc_flag)

#============================================================================
# Test runners for NP=2
def test_r2_p2(petsc_flag=False):
    single_level(2, 2, 76, 3.66223581984657107E-003, petsc=petsc_flag)
@pytest.mark.parametrize("mpi", (False, True))
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_r3_p2(mpi, petsc_flag):
    single_level(3, 2, 124, -8.90637229607081507E-004, mpi=mpi, petsc=petsc_flag)
def test_r3_p2_mg(petsc_flag=False):
    multi_level(3, 2, 22, -8.90637229607081507E-004, petsc=petsc_flag)

#============================================================================
# Test runners for NP=3
def test_r2_p3(petsc_flag=False):
    single_level(2, 3, 129, 6.23311455636365187E-003, petsc=petsc_flag)
@pytest.mark.parametrize("mpi", (False, True))
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_r3_p3(mpi, petsc_flag):
    single_level(3, 3, 159, 4.63583786151764994E-004, mpi=mpi, petsc=petsc_flag)
def test_r3_p3_mg(petsc_flag=False):
    multi_level(3, 3, 43, 4.63583786151764994E-004, petsc=petsc_flag)

#============================================================================
# Test runners for NP=4
def test_r2_p4(petsc_flag=False):
    single_level(2, 4, 244, 4.65839958594977104E-003, petsc=petsc_flag)
@pytest.mark.parametrize("mpi", (False, True))
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_r3_p4(mpi, petsc_flag):
    single_level(3, 4, 264, -5.54338137661367580E-004, mpi=mpi, petsc=petsc_flag)
@pytest.mark.coverage
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_r3_p4_mg(petsc_flag):
    multi_level(3, 4, 93, -5.54338137661367580E-004, petsc=petsc_flag)

#============================================================================
# Test runners for NP=1
def test_hex_r2_p1(petsc_flag=False):
    single_level(2, 1, 1, -2.6101217871994083E-052, grid_type=2, petsc=petsc_flag)
@pytest.mark.parametrize("mpi", (False, True))
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_hex_r3_p1(mpi, petsc_flag):
    single_level(3, 1, 1, 3.9439369402228879E-036, grid_type=2, mpi=mpi, petsc=petsc_flag)
def test_hex_r3_p1_mg(petsc_flag=False):
    '''Order-1 elements on a refined hex cube with geometric MG levels on two MPI ranks; checked against the single-level solution.'''
    multi_level(3, 1, 1, 0.0, grid_type=2, petsc=petsc_flag, hmg=True)

#============================================================================
# Test runners for NP=2
def test_hex_r2_p2(petsc_flag=False):
    single_level(2, 2, 1, 5.2956909820633636E-035, grid_type=2, petsc=petsc_flag)
@pytest.mark.parametrize("mpi", (False, True))
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_hex_r3_p2(mpi, petsc_flag):
    single_level(3, 2, 72, 2.4107779811264456E-005, grid_type=2, mpi=mpi, petsc=petsc_flag)
def test_hex_r3_p2_mg(petsc_flag=False):
    multi_level(3, 2, 14, 2.4107779811264456E-005, grid_type=2, petsc=petsc_flag)

#============================================================================
# Test runners for NP=3
def test_hex_r2_p3(petsc_flag=False):
    single_level(2, 3, 72, 1.2988112691509165E-004, grid_type=2, petsc=petsc_flag)
@pytest.mark.parametrize("mpi", (False, True))
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_hex_r3_p3(mpi, petsc_flag):
    single_level(3, 3, 111, -1.1574898861854135E-004, grid_type=2, mpi=mpi, petsc=petsc_flag)
def test_hex_r3_p3_mg(petsc_flag=False):
    multi_level(3, 3, 30, -1.1574898861854135E-004, grid_type=2, petsc=petsc_flag)

#============================================================================
# Test runners for NP=4
def test_hex_r2_p4(petsc_flag=False):
    single_level(2, 4, 106, -1.5679728404500014E-004, grid_type=2, petsc=petsc_flag)
@pytest.mark.parametrize("mpi", (False, True))
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_hex_r3_p4(mpi, petsc_flag):
    single_level(3, 4, 185, -1.6139281906695047E-004, grid_type=2, mpi=mpi, petsc=petsc_flag)
@pytest.mark.coverage
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_hex_r3_p4_mg(petsc_flag):
    multi_level(3, 4, 64, -1.6139281906695047E-004, grid_type=2, petsc=petsc_flag)

def validate_interp(resfile, nvals=1, tol=1.E-12):
    '''Check maximum difference between coarse and interpolated fine fields is at round-off'''
    with open(resfile,'r') as fid:
        for _ in range(nvals):
            err = float(fid.readline())
            if not (err <= tol): # Also catches NaN
                print("FAILED: Interpolated field does not match coarse field!")
                print("  Max difference = {0}".format(err))
                return False
    return True

#============================================================================
# Geometric MG on hexahedral meshes
@pytest.mark.coverage
def test_hex_r3_p2_hmg(petsc_flag=False):
    '''Geometric plus polynomial MG on a refined hex cube on two MPI ranks; iterations and solution checked against regression values (solution matches p-MG).'''
    multi_level(3, 2, 14, 2.4107779811264456E-005, grid_type=2, petsc=petsc_flag, hmg=True)
def test_hex_r3_p3_hmg(petsc_flag=False):
    '''Geometric plus polynomial MG on a refined hex cube on two MPI ranks; iterations and solution checked against regression values (solution matches p-MG).'''
    multi_level(3, 3, 30, -1.1574898861854135E-004, grid_type=2, petsc=petsc_flag, hmg=True)
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_hex_r3_p4_hmg(petsc_flag):
    '''Geometric plus polynomial MG on a refined hex cube on two MPI ranks; iterations and solution checked against regression values (solution matches p-MG).'''
    multi_level(3, 4, 64, -1.6139281906695047E-004, grid_type=2, petsc=petsc_flag, hmg=True)
def test_hex_r4_p2_hmg_serial(petsc_flag=False):
    '''Serial geometric MG over three refinements (levels 2-4) followed by a polynomial level'''
    assert hcurl_setup(4, 4, 2, 2, mg=True, df='0.0, 0.75, 0.75, 0.64, 0.49', nu='0, 64, 8, 4, 2',
                       petsc=petsc_flag, mg_minlev=2)
    assert validate_result(37, 4.5793196435825695E-005)

#============================================================================
# Geometric MG interpolation reproduces coarse fields exactly
@pytest.mark.parametrize("mpi", (False, True))
@pytest.mark.parametrize("grid_type", (1, 2))
def test_mg_interp(grid_type, mpi):
    '''Interpolate a coarse field to the next geometric level and check the fine field matches it pointwise in every child cell (tet and hex, serial and MPI).'''
    if mpi:
        nbase, nlev, minlev = mpi_mg_mesh(grid_type)
        assert hcurl_setup(nbase, nlev, 1, grid_type, mg_minlev=minlev, interp=True)
    else:
        assert hcurl_setup(3, 3, 1, grid_type, mg_minlev=1, interp=True)
    assert validate_interp('hcurl.results')
