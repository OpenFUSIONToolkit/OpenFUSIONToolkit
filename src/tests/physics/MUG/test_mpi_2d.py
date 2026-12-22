#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# MUG tests: consistency of the 2D xMHD solver between different numbers of MPI ranks. The same problem is run
# with each decomposition, and residuals, Jacobian products, and fields are compared with a serial run
import os
import re
import shutil
import sys
import h5py
import numpy as np
import pytest
test_dir = os.path.abspath(os.path.dirname(__file__))
sys.path.append(os.path.abspath(os.path.join(test_dir, '..', '..')))
from oft_testing import run_OFT
from OpenFUSIONToolkit.io import histfile

oft_in_template = """
&runtime_options
 ppn=1
 debug=0
 test_run=T
 use_petsc={petsc}
/

&mesh_options
 meshname='test'
 cad_type={cad_type}
 nlevels={nlevels}
 nbase=1
 grid_order=1
 part_meth={part_meth}
/

&native_mesh_options
 filename='mpi_2d_mesh.h5'
/

&cube_options
 mesh_type=1
 ni=6,6,0
 rscale=1.,1.,0.
 shift=1.,-0.5,0.
 ref_per={periodic}
/

&mpi_2d_options
{options}
/

&xmhd_plot_options
/
"""

SCHWARZ = '<pre type="add_schwarz"><overlap>1</overlap><solver type="lu"></solver></pre>'
BLOCK_JACOBI = '<pre type="block_jacobi"><nlocal>1</nlocal><solver type="lu"></solver></pre>'
RESULTS = ('mpi_2d_ops.rst', 'xmhd2d_00000.rst', 'xmhd2d_00002.rst', 'xmhd_2d.hist')


def write_mesh(filename, n=6):
    '''Triangulate [1,2]x[-0.5,0.5] with the first vertex at the center, where partitions meet

    The default pressure condition for incompressible runs is applied at the first vertex, so it is then shared
    between ranks. Region 2 is the half with x > 1.5.'''
    points = [(i, j) for i in range(n+1) for j in range(n+1)]
    points.remove((n//2, n//2))
    points.insert(0, (n//2, n//2))
    index = {point: i+1 for i, point in enumerate(points)}
    cells = []
    regions = []
    for i in range(n):
        for j in range(n):
            a, b, c, d = index[i, j], index[i+1, j], index[i+1, j+1], index[i, j+1]
            if (i+j) % 2 == 0:
                cells += [[a, b, c], [a, c, d]]
            else:
                cells += [[a, b, d], [b, c, d]]
            regions += [2 if i >= n//2 else 1]*2
    with h5py.File(filename, 'w') as fid:
        fid['mesh/R'] = np.array([[1.0+i/n, -0.5+j/n] for i, j in points])
        fid['mesh/LC'] = np.array(cells, dtype='i4')
        fid['mesh/REG'] = np.array(regions, dtype='i4')


def mpi_2d_run(nproc, part_meth=1, periodic=None, pre=SCHWARZ, petsc=False, **options):
    '''Run the test problem for two steps and return its standard output

    Uses the mesh from `write_mesh()`, or a structured one with periodicity flags `periodic`.'''
    os.chdir(test_dir)
    for filename in RESULTS:
        if os.path.exists(filename):
            os.remove(filename)
    write_mesh('mpi_2d_mesh.h5')
    options = dict({'nsteps': 2}, **options)
    with open('oft.in', 'w+') as fid:
        # The level above nbase is the base mesh distributed over the ranks (a transfer level, not a refinement)
        fid.write(oft_in_template.format(
            petsc=('T' if petsc else 'F'), cad_type=(0 if periodic is None else 92),
            nlevels=(2 if nproc > 1 else 1), part_meth=part_meth, periodic=(periodic or 'F,F,F'),
            options='\n'.join(' {0}={1}'.format(key, val) for key, val in options.items())))
    with open('mpi_2d.xml', 'w+') as fid:
        fid.write('<oft><xmhd2d>{0}</xmhd2d></oft>'.format(pre))
    result, output = run_OFT("./test_mpi_2d oft.in mpi_2d.xml", nproc, 300, return_stdout=True)
    assert result
    return output


def read_results():
    '''Read all fields from the restart files and all values that do not depend on the solver from the history file'''
    fields = {}
    for filename in RESULTS[:3]:
        if not os.path.exists(filename):
            continue
        with h5py.File(filename, 'r') as fid:
            for name, value in fid.items():
                if value.dtype.kind == 'f':
                    fields[filename, name] = np.array(value)
    hist = histfile('xmhd_2d.hist')
    for name in ('time', 'men', 'ven'):
        fields['history', name] = np.array(hist[name], dtype=float)
    return fields


def check_results(ref, test, tol=1.E-9):
    '''Compare all fields between two runs, relative to the maximum of each field'''
    assert set(ref) == set(test)
    for name, value in ref.items():
        # Residuals and Jacobian products do not depend on solver tolerances. History values are single precision
        field_tol = {'mpi_2d_ops.rst': 1.E-12, 'history': 1.E-6}.get(name[0], tol)
        assert value.shape == test[name].shape
        assert np.max(np.abs(value-test[name])) <= field_tol*np.max(np.abs(value)), name


def check_output(output):
    '''Check that copies of each DOF have the same BC flags, and that all ranks can still write errors'''
    mismatch = [int(val) for val in re.findall(r'BC_MISMATCH\s+\d+ =\s+(\d+)', output)]
    assert mismatch == [0]*7
    assert 'STDERR_OPEN = T' in output


def linear_iterations(output):
    return [int(val) for val in re.findall(r'Timestep\s+\d+\s+\S+\s+(\d+)', output)]


#============================================================================
# Same results for any number of ranks
CASES = {
    'nonlinear': {},
    'matrix_free': {'use_mfnk': 'T'},
    'linear': {'linear': 'T'},
    'cylindrical': {'cyl': 'T'},
    'mixed_bc': {'bc_type': "'mixed'"},
    'full_rows': {'bc_type': "'mixed'", 'collapse': 'F'},
    'inactive_region': {'bc_type': "'region'"},
}


@pytest.mark.mpi
@pytest.mark.coverage
@pytest.mark.parametrize("incomp", (False, True), ids=("comp", "incomp"))
@pytest.mark.parametrize("case", tuple(CASES))
def test_ranks(case, incomp):
    '''Fields, residuals, and Jacobian products on two and four MPI processes match a serial run.'''
    options = dict(CASES[case], incomp=('T' if incomp else 'F'))
    check_output(mpi_2d_run(1, **options))
    ref = read_results()
    # Partition along x for two ranks, which leaves one without active cells for the case with an inactive region
    for nproc, part_meth in ((2, 2), (4, 1)):
        check_output(mpi_2d_run(nproc, part_meth=part_meth, **options))
        check_results(ref, read_results())


@pytest.mark.mpi
@pytest.mark.parametrize("incomp", (False, True), ids=("comp", "incomp"))
@pytest.mark.parametrize("periodic", ('T,F,F', 'T,T,F'), ids=("per1", "per2"))
def test_ranks_periodic(periodic, incomp):
    '''Fields, residuals, and Jacobian products on two and four MPI processes match a serial run on periodic meshes.'''
    options = {'incomp': ('T' if incomp else 'F'), 'periodic': periodic}
    check_output(mpi_2d_run(1, **options))
    ref = read_results()
    for nproc in (2, 4):
        check_output(mpi_2d_run(nproc, **options))
        check_results(ref, read_results())


@pytest.mark.mpi
@pytest.mark.parametrize("incomp", (False, True), ids=("comp", "incomp"))
def test_ranks_petsc(incomp):
    '''Fields on two and four MPI processes with the PETSc backend match a serial run with the native backend.'''
    options = {'incomp': ('T' if incomp else 'F')}
    check_output(mpi_2d_run(1, **options))
    ref = read_results()
    for nproc in (2, 4):
        check_output(mpi_2d_run(nproc, petsc=True, **options))
        check_results(ref, read_results())


@pytest.mark.mpi
@pytest.mark.parametrize("nproc_save,nproc_load", ((1, 4), (4, 1), (4, 2)))
def test_restart(nproc_save, nproc_load):
    '''Restart files can be loaded with a different number of MPI processes than they were saved with.'''
    mpi_2d_run(1, incomp='T')
    shutil.copy('xmhd2d_00002.rst', 'mpi_2d_in.rst')
    mpi_2d_run(1, incomp='T', rst_in="'mpi_2d_in.rst'")
    ref = read_results()
    mpi_2d_run(nproc_save, incomp='T')
    shutil.copy('xmhd2d_00002.rst', 'mpi_2d_in.rst')
    mpi_2d_run(nproc_load, incomp='T', rst_in="'mpi_2d_in.rst'")
    check_results(ref, read_results())


#============================================================================
# Block-Jacobi without overlap uses vector slices, which must be in the same order as the rows of each block
@pytest.mark.coverage
@pytest.mark.parametrize("incomp", (False, True), ids=("comp", "incomp"))
def test_block_jacobi_serial(incomp):
    '''A single block with an LU solve is an exact inverse, so each linear step takes one iteration.'''
    output = mpi_2d_run(1, pre=BLOCK_JACOBI, linear='T', incomp=('T' if incomp else 'F'))
    assert linear_iterations(output) == [1, 1]
