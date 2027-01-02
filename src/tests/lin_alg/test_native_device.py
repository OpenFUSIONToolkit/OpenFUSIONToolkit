#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# Regression tests for host and device copies of native vectors and matrices
# (test_native_device.F90), on 1 and 2 processes, with and without GPU offload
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
 omp_nthreads={3}
 use_gpu={0}
 gpu_min_vec_size=0
/

&mesh_options
 meshname='cube'
 cad_type=92
 nlevels={1}
 nbase=1
 grid_order=1
/

&cube_options
 mesh_type=1
/

&test_native_device_options
 test_id={2}
/
"""

test_ids = [pytest.param(1, id='vectors'), pytest.param(2, id='matrices'), pytest.param(3, id='dense'),
            pytest.param(8, id='sizes'), pytest.param(9, id='solvers'),
            pytest.param(10, id='lu')]


def run_native_device(test_id, use_gpu, nprocs=1, nthreads=2, expect_abort=None):
    '''Run test_native_device and return `True` if it had no failed checks, or stopped with `expect_abort`'''
    os.chdir(test_dir)
    if os.path.isfile('native_device.results'):
        os.remove('native_device.results')
    # Distributed runs refine once more after decomposing the base mesh
    with open('oft.in', 'w+') as fid:
        fid.write(oft_in_template.format('T' if use_gpu else 'F', 1 if nprocs == 1 else 2, test_id, nthreads))
    if not run_OFT("./test_native_device", nprocs, 120, expect_abort=expect_abort):
        return False
    if expect_abort is not None:
        return True
    with open('native_device.results', 'r') as fid:
        nfail, ncheck = [int(val) for val in fid.readline().split()]
    assert ncheck > 0
    return nfail == 0


@pytest.mark.coverage
@pytest.mark.parametrize('test_id', test_ids)
def test_native_host(test_id):
    '''All operations, and borrowed matrix values, without offload'''
    assert run_native_device(test_id, False)


@pytest.mark.coverage
@pytest.mark.gpu
@pytest.mark.parametrize('test_id', test_ids)
def test_native_device(test_id):
    '''All operations with stale host or device values'''
    assert run_native_device(test_id, True)


@pytest.mark.gpu
@pytest.mark.mpi
@pytest.mark.parametrize('test_id', test_ids[:2] + test_ids[4:])
def test_native_device_mpi2(test_id):
    '''All operations with stale host or device values and values shared between 2 processes'''
    assert run_native_device(test_id, True, nprocs=2)


@pytest.mark.coverage
@pytest.mark.mpi
@pytest.mark.parametrize('use_gpu', [pytest.param(False, id='host'),
                                     pytest.param(True, id='device', marks=pytest.mark.gpu)])
def test_native_single_owner(use_gpu):
    '''Block-Jacobi with one block where one of 2 processes owns all rows'''
    assert run_native_device(11, use_gpu, nprocs=2)


@pytest.mark.gpu
@pytest.mark.parametrize('nthreads', (1, 4, 8))
def test_native_device_threads(nthreads):
    '''Iterative solvers on the device with different numbers of host threads'''
    assert run_native_device(9, True, nthreads=nthreads)


@pytest.mark.coverage
@pytest.mark.parametrize('test_id,message', [pytest.param(4, 'Invalid access mode', id='mode'),
                                             pytest.param(5, 'Full local values are read only', id='write_full'),
                                             pytest.param(6, 'were not borrowed from this matrix', id='not_borrowed'),
                                             pytest.param(7, 'has no device copy', id='no_offload')])
def test_native_misuse(test_id, message):
    '''Incorrect use of borrowed values stops with a clear error'''
    assert run_native_device(test_id, False, expect_abort=message)
