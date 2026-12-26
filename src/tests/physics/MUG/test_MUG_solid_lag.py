#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# MUG tests: solid (resistive wall) regions in xMHD with all fields on Lagrange elements. A unit box is split
# into a plasma region (x < 1/2) and a solid region (x > 1/2, XML <region> with type=2), and a velocity
# perturbation in the plasma is advanced with each velocity boundary condition. The velocity must remain exactly
# zero at nodes in the solid region, and the solve (block-Jacobi/LU preconditioner) must converge, which requires
# the velocity, density, and temperature to be fixed at all nodes in the solid region.
import pytest
from mug_testing import solid_case, validate_solid, validate_solid_collapse

EXE = 'test_MUG_solid_lag'


@pytest.mark.parametrize("vbc,nbc,tbc", (('all', 'd', 'd'), ('norm', 'n', 'n'), ('tang', 'n', 'd'), ('none', 'd', 'n')))
def test_solid(vbc, nbc, tbc):
    '''Velocity perturbation next to a solid region with the given velocity, density, and temperature boundary
    conditions.'''
    assert solid_case(EXE, vbc, nbc, tbc)
    assert validate_solid()


@pytest.mark.mpi
def test_solid_mpi():
    '''Solid-region case with vbc='norm' and Neumann density/temperature BCs distributed over two MPI processes.'''
    assert solid_case(EXE, 'norm', 'n', 'n', nlevels=2, nproc=2)
    assert validate_solid()


@pytest.mark.parametrize("vbc,nbc,tbc", (('all', 'd', 'd'), ('norm', 'n', 'n')))
def test_solid_collapse(vbc, nbc, tbc):
    '''Storing only the diagonal for rows of fixed DOFs in the Jacobian does not change the solution or the number of
    linear iterations when the preconditioner is an exact factorization of the Jacobian.'''
    assert validate_solid_collapse(EXE, vbc, nbc, tbc, 1.E-6)


def test_solid_collapse_petsc():
    '''As `test_solid_collapse`, with the PETSc backend.'''
    assert validate_solid_collapse(EXE, 'norm', 'd', 'd', 1.E-6, petsc=True)


def test_solid_collapse_blocks():
    '''As `test_solid_collapse`, with several blocks from a graph partition of the (non-symmetric) collapsed pattern

    The two patterns are partitioned differently, which changes the iteration count by up to 25% in either direction
    depending on the METIS build and number of blocks.'''
    assert validate_solid_collapse(EXE, 'norm', 'd', 'd', 1.E-4, max_its_ratio=1.5, nlocal=4, tight=True)


@pytest.mark.mpi
def test_solid_collapse_mpi():
    '''As `test_solid_collapse`, distributed over two MPI processes.'''
    assert validate_solid_collapse(EXE, 'norm', 'd', 'd', 1.E-4, max_its_ratio=1.5, tight=True, nlevels=2, nproc=2)


@pytest.mark.mpi
def test_solid_collapse_petsc_mpi():
    '''As `test_solid_collapse_mpi`, with the PETSc backend (distributed `MATMPIAIJ` matrices).'''
    assert validate_solid_collapse(EXE, 'norm', 'd', 'd', 1.E-4, max_its_ratio=1.5, tight=True, nlevels=2, nproc=2,
                                   petsc=True)
