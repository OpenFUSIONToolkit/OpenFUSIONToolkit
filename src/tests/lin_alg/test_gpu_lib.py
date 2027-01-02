#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# Regression tests for dense factorizations with GPU libraries (test_gpu_lib.F90)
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
 omp_nthreads=2
 use_gpu=T
 gpu_min_vec_size=0
/
"""


@pytest.mark.coverage
@pytest.mark.gpu
def test_gpu_factor():
    '''Cholesky and LU factorization, solution and inverse for real and complex matrices'''
    os.chdir(test_dir)
    if os.path.isfile('gpu_lib.results'):
        os.remove('gpu_lib.results')
    with open('oft.in', 'w+') as fid:
        fid.write(oft_in_template)
    assert run_OFT("./test_gpu_lib", 1, 60)
    with open('gpu_lib.results', 'r') as fid:
        nfail, ncheck = [int(val) for val in fid.readline().split()]
    assert ncheck > 0
    assert nfail == 0
