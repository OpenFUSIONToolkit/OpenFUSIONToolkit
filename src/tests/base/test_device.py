#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# Regression tests for device copies of host arrays (test_device.F90): transfers for
# mixed host and device access, copied objects, threads, misuse, and builds or runs
# without GPU offload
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
 omp_nthreads={0}
 use_gpu={1}
 gpu_min_size=100
 gpu_min_vec_size=200
/

&test_device_options
 test_id={2}
/
"""


def run_device(test_id, use_gpu=True, nthreads=2, expect_abort=None):
    '''Run test_device and return `True` if it succeeded without failed checks, or stopped with `expect_abort`'''
    os.chdir(test_dir)
    if os.path.isfile('device.results'):
        os.remove('device.results')
    with open('oft.in', 'w+') as fid:
        fid.write(oft_in_template.format(nthreads, 'T' if use_gpu else 'F', test_id))
    if not run_OFT("./test_device", 1, 60, expect_abort=expect_abort):
        return False
    if expect_abort is not None:
        return True
    with open('device.results', 'r') as fid:
        nfail, ncheck = [int(val) for val in fid.readline().split()]
    assert ncheck > 0
    return nfail == 0


@pytest.mark.coverage
def test_device_disabled():
    '''No device copies are made, in any build, if offload is not requested'''
    assert run_device(1, use_gpu=False)


@pytest.mark.coverage
def test_device_unavailable():
    '''Requesting offload in a build without a GPU backend stops with a clear error'''
    assert run_device(9, expect_abort='Not compiled with GPU offload support')


@pytest.mark.coverage
@pytest.mark.gpu
@pytest.mark.parametrize('nthreads', (1, 2))
def test_device_coherence(nthreads):
    '''Values and transfer counts for mixed host and device access'''
    assert run_device(2, nthreads=nthreads)


@pytest.mark.coverage
@pytest.mark.gpu
@pytest.mark.parametrize('test_id,message', [pytest.param(3, 'was copied without calling', id='copied'),
                                             pytest.param(4, 'already has a device copy', id='created_twice'),
                                             pytest.param(5, 'has no device copy', id='not_created'),
                                             pytest.param(6, 'Host array is not allocated', id='no_host_array'),
                                             pytest.param(7, 'Only copies can be reset', id='reset_original'),
                                             pytest.param(8, 'was copied without calling', id='copied_get')])
def test_device_misuse(test_id, message):
    '''Incorrect use of device arrays stops with a clear error'''
    assert run_device(test_id, expect_abort=message)
