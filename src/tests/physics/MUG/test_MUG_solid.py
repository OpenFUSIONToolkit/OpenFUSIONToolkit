#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# MUG tests: solid (resistive wall) regions in xMHD, as in test_MUG_solid_lag.py. Density and temperature are only fixed
# in the solid region with nbc='d' and tbc='d', so only those are used here.
import pytest
from mug_testing import validate_solid_collapse

EXE = 'test_MUG_solid'


@pytest.mark.parametrize("vbc,nbc,tbc", (('all', 'd', 'd'), ('tang', 'd', 'd')))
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
