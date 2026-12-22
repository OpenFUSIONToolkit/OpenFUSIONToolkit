#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# Regression tests for Anderson acceleration (oft_anderson, used for the TokaMaker nonlinear iteration) on linear
# fixed-point problems
#
# test_anderson.F90 checks the relaxed update without history, convergence against the relaxed iteration, nearly
# dependent history columns, and the fallback to the relaxed update for a non-finite extrapolation.
import os
import sys

import pytest

test_dir = os.path.abspath(os.path.dirname(__file__))
sys.path.append(os.path.abspath(os.path.join(test_dir, '..')))
from oft_testing import run_OFT

oft_in = """
&runtime_options
 ppn=1
 debug=0
 test_run=T
/
"""


@pytest.mark.coverage
def test_anderson_mixer():
    '''Anderson mixer (oft_anderson): relaxed update without history or after a reset, faster convergence than the
    relaxed iteration to the exact fixed point, finite updates with nearly dependent history columns, and a non-finite
    extrapolation replaced by the relaxed update with the history discarded (then rebuilt)'''
    os.chdir(test_dir)
    with open('oft.in', 'w+') as fid:
        fid.write(oft_in)
    assert run_OFT('./test_anderson', 1, 60)
    with open('anderson.results', 'r') as fid:
        nfail = int(fid.readline())
    assert nfail == 0
