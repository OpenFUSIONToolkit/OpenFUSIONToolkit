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
 use_petsc={4}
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

&test_hcurl_options
 order={2}
/
"""

# Common setup function and process handling
def hcurl_sop_setup(nbase, nlevels, order, grid_type, petsc):
    petsc_flag=('T' if petsc else 'F')
    nproc = 1
    if nbase != nlevels:
        nproc = 2
    #
    os.chdir(test_dir)
    with open('oft.in', 'w+') as fid:
        fid.write(oft_in_template.format(nbase, nlevels, order, grid_type, petsc_flag))
    return run_OFT("./test_hcurl_sop", nproc, 60)

def validate_result():
    with open('hcurl.results','r') as fid:
        _ = int(fid.readline())
        energy = float(fid.readline())
        bx_int = float(fid.readline())
        fluxes = [float(val) for val in fid.readline().split()]
        cross_err = float(fid.readline())
    # The integral of Bx and the fluxes depend on the direction of the boundary normals (outward).
    # The last check ties the H(Curl) + Grad(H1) term to the H(Curl) term behind the integral of Bx.
    checks = (
        ('Field energy', energy, 1.),
        ('Integral of Bx', bx_int, 1.),
        ('Boundary flux', fluxes[0], 3.),
        ('Projected boundary flux', fluxes[1], 3.),
        ('Difference of H(Curl) + Grad(H1) boundary term', cross_err, 0.)
    )
    result = True
    for (name, actual, expected) in checks:
        if abs(actual-expected) > 1.E-6:
            print("FAILED: {0} incorrect!".format(name))
            print("  Expected = {0}".format(expected))
            print("  Actual =   {0}".format(actual))
            result = False
    return result

# Single level test function
def single_level(nlevels, order, mpi=False, grid_type=1, petsc=False):
    if mpi:
        nbase = nlevels-1
        nlev = nlevels+1
    else:
        nbase = nlevels
        nlev = nlevels
    assert hcurl_sop_setup(nbase, nlev, order, grid_type=grid_type, petsc=petsc)
    assert validate_result()

#============================================================================
# Test runners for NP=1
@pytest.mark.parametrize("grid_type", (1, 2))
def test_r2_p1(grid_type, petsc_flag=False):
    single_level(2, 1, grid_type=grid_type, petsc=petsc_flag)
@pytest.mark.coverage
@pytest.mark.parametrize("grid_type", (1, 2))
@pytest.mark.parametrize("mpi", (False, True))
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_r3_p1(grid_type, mpi, petsc_flag):
    single_level(3, 1, grid_type=grid_type, mpi=mpi, petsc=petsc_flag)

#============================================================================
# Test runners for NP=2
@pytest.mark.parametrize("grid_type", (1, 2))
def test_r2_p2(grid_type, petsc_flag=False):
    single_level(2, 2, grid_type=grid_type, petsc=petsc_flag)
@pytest.mark.coverage
@pytest.mark.parametrize("grid_type", (1, 2))
@pytest.mark.parametrize("mpi", (False, True))
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_r3_p2(grid_type, mpi, petsc_flag):
    single_level(3, 2, grid_type=grid_type, mpi=mpi, petsc=petsc_flag)

#============================================================================
# Test runners for NP=3
@pytest.mark.parametrize("grid_type", (1, 2))
def test_r2_p3(grid_type, petsc_flag=False):
    single_level(2, 3, grid_type=grid_type, petsc=petsc_flag)
@pytest.mark.coverage
@pytest.mark.parametrize("grid_type", (1, 2))
@pytest.mark.parametrize("mpi", (False, True))
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_r3_p3(grid_type, mpi, petsc_flag):
    single_level(3, 3, grid_type=grid_type, mpi=mpi, petsc=petsc_flag)

#============================================================================
# Test runners for NP=4
@pytest.mark.parametrize("grid_type", (1, 2))
def test_r2_p4(grid_type, petsc_flag=False):
    single_level(2, 4, grid_type=grid_type, petsc=petsc_flag)
@pytest.mark.coverage
@pytest.mark.parametrize("grid_type", (1, 2))
@pytest.mark.parametrize("mpi", (False, True))
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_r3_p4(grid_type, mpi, petsc_flag):
    single_level(3, 4, grid_type=grid_type, mpi=mpi, petsc=petsc_flag)