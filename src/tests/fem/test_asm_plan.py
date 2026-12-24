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
    '''Run test case and return its results (dictionary)

    Results are the plan validity flags (volume and boundary meshes), the plan sizes (colors and blocks),
    whether the build uses OpenMP, the OpenMP team size, the relative error of the boundary mass matrix
    against a serial assembly, and the operator hashes.
    '''
    os.chdir(test_dir)
    with open('oft.in', 'w+') as fid:
        fid.write(oft_in_template.format(mesh_type, nlevels, order, nthreads, 'T' if periodic else 'F'))
    assert run_OFT("./test_asm_plan", 1, 120)
    with open('asm_plan.results', 'r') as fid:
        result = {'valid': fid.readline().split()}
        result['sizes'] = [int(val) for val in fid.readline().split()]
        omp_flag, nteam = fid.readline().split()
        result['have_omp'] = (omp_flag == 'T')
        result['nteam'] = int(nteam)
        result['mop_err'] = float(fid.readline())
        result['hashes'] = [fid.readline().strip() for _ in range(31)]
    return result


def check_plan(result, periodic=False):
    '''Plans are valid and the boundary mass matrix agrees with a serial assembly in cell order (the
    summation order differs)

    A fully periodic cube has no boundary, so only the plan validity is checked for it.
    '''
    assert result['valid'] == ['T', 'T']
    if periodic:
        return
    assert result['sizes'][0] > 1
    assert result['sizes'][1] > result['sizes'][0]
    assert result['mop_err'] < 1.E-13


def check_threads(mesh_type, order, periodic=False):
    '''Assembled operators are bitwise identical for 1, 2, 4 and 4 (repeated) threads

    Skipped in builds without OpenMP. Otherwise each run must use the requested number of threads.
    '''
    thread_counts = (1, 2, 4, 4)
    results = [run_plan(mesh_type, 2, order, thread_counts[0], periodic=periodic)]
    if not results[0]['have_omp']:
        pytest.skip("Not compiled with OpenMP")
    results += [run_plan(mesh_type, 2, order, nthreads, periodic=periodic) for nthreads in thread_counts[1:]]
    for nthreads, result in zip(thread_counts, results):
        assert result['have_omp']
        # The run must actually use the requested threads
        assert result['nteam'] == nthreads
        check_plan(result, periodic=periodic)
    for result in results[1:]:
        assert result['sizes'] == results[0]['sizes']
        assert result['hashes'] == results[0]['hashes']


@pytest.mark.parametrize("mesh_type", (1, 2))
@pytest.mark.parametrize("order", (1, 3))
def test_asm_plan(mesh_type, order):
    '''Plans are valid and the boundary mass matrix agrees with a serial assembly (any build)'''
    result = run_plan(mesh_type, 2, order, 1)
    assert result['nteam'] == 1
    check_plan(result)


@pytest.mark.parametrize("mesh_type", (1, 2))
@pytest.mark.parametrize("order", (1, 3))
def test_asm_plan_threads(mesh_type, order):
    '''Assembled operators are bitwise identical for any number of threads (OpenMP builds)'''
    check_threads(mesh_type, order)


@pytest.mark.parametrize("mesh_type", (1, 2))
def test_asm_plan_periodic(mesh_type):
    '''Plans on a fully periodic cube are valid (any build)'''
    result = run_plan(mesh_type, 2, 2, 1, periodic=True)
    assert result['nteam'] == 1
    check_plan(result, periodic=True)


@pytest.mark.parametrize("mesh_type", (1, 2))
def test_asm_plan_periodic_threads(mesh_type):
    '''Assembly on a fully periodic cube is bitwise identical for any number of threads (OpenMP builds)'''
    check_threads(mesh_type, 2, periodic=True)
