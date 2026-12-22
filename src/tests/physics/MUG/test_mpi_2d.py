#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# MUG tests: consistency of the 2D xMHD solver between different numbers of MPI ranks. The same problem is run
# with each decomposition, and residuals, Jacobian products, and fields are compared with a serial run
import os
import re
import sys
import h5py
import numpy as np
import pytest
test_dir = os.path.abspath(os.path.dirname(__file__))
sys.path.append(os.path.abspath(os.path.join(test_dir, '..', '..')))
from oft_testing import run_OFT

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


def linear_iterations(output):
    return [int(val) for val in re.findall(r'Timestep\s+\d+\s+\S+\s+(\d+)', output)]


#============================================================================
# Block-Jacobi without overlap uses vector slices, which must be in the same order as the rows of each block
@pytest.mark.coverage
@pytest.mark.parametrize("incomp", (False, True), ids=("comp", "incomp"))
def test_block_jacobi_serial(incomp):
    '''A single block with an LU solve is an exact inverse, so each linear step takes one iteration.'''
    output = mpi_2d_run(1, pre=BLOCK_JACOBI, linear='T', incomp=('T' if incomp else 'F'))
    assert linear_iterations(output) == [1, 1]
