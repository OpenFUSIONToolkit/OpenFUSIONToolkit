#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# Threaded assembly plan tests: plan validity, operators bitwise identical for any number of OpenMP
# threads, and agreement with a serial assembly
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
 omp_nthreads={3}
 debug=0
 test_run=T
/

&mesh_options
 meshname='cube'
 cad_type=92
 nlevels={1}
 nbase={1}
 grid_order=1
/

&cube_options
 mesh_type={0}
 ni=4,4,4
 ref_per={4},{4},{4}
/

&test_asm_plan_options
 order={2}
/
"""

def run_plan(mesh_type, nlevels, order, nthreads, periodic=False):
    '''Run test case and return (valid flags, plan sizes, operator hashes, team size, mass matrix error)'''
    os.chdir(test_dir)
    with open('oft.in', 'w+') as fid:
        fid.write(oft_in_template.format(mesh_type, nlevels, order, nthreads, 'T' if periodic else 'F'))
    assert run_OFT("./test_asm_plan", 1, 120)
    with open('asm_plan.results', 'r') as fid:
        valid = fid.readline().split()
        sizes = [int(val) for val in fid.readline().split()]
        nteam = int(fid.readline())
        mop_err = float(fid.readline())
        hashes = [fid.readline().strip() for _ in range(31)]
    return valid, sizes, hashes, nteam, mop_err

@pytest.mark.parametrize("mesh_type", (1, 2))
@pytest.mark.parametrize("order", (1, 3))
def test_asm_plan(mesh_type, order):
    '''Plans are valid and assembled operators are bitwise identical for any number of threads'''
    thread_counts = (1, 2, 4, 4)
    results = [run_plan(mesh_type, 2, order, nthreads) for nthreads in thread_counts]
    for nthreads, (valid, sizes, _, nteam, mop_err) in zip(thread_counts, results):
        assert valid == ['T', 'T']
        assert sizes[0] > 1
        assert sizes[1] > sizes[0]
        # The run must actually use the requested threads
        assert nteam == nthreads
        # Agrees with a serial assembly in cell order (summation order differs)
        assert mop_err < 1.E-13
    for result in results[1:]:
        assert result[1] == results[0][1]
        assert result[2] == results[0][2]


@pytest.mark.parametrize("mesh_type", (1, 2))
def test_asm_plan_periodic(mesh_type):
    '''Assembly on a fully periodic cube is bitwise identical for any number of threads'''
    thread_counts = (1, 2, 4, 4)
    results = [run_plan(mesh_type, 2, 2, nthreads, periodic=True) for nthreads in thread_counts]
    for nthreads, (valid, _, _, nteam, _) in zip(thread_counts, results):
        assert valid == ['T', 'T']
        assert nteam == nthreads
    for result in results[1:]:
        assert result[1] == results[0][1]
        assert result[2] == results[0][2]
