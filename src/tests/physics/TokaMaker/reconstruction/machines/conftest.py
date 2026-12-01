#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# Shared paths of the machine-module tests: this folder (its helper module) and the TokaMaker test folder two levels
# up (the kinetic test helpers and the DIII-D-like test mesh).
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TOKAMAKER_TESTS = os.path.dirname(os.path.dirname(HERE))
for _p in (HERE, TOKAMAKER_TESTS):
    if _p not in sys.path:
        sys.path.insert(0, _p)
if not os.path.isfile(os.path.join(TOKAMAKER_TESTS, "kinetic_fit_testing.py")):
    raise RuntimeError(f"machine-module tests: kinetic_fit_testing.py not found in {TOKAMAKER_TESTS}")


def pytest_configure(config):
    # also registered by the suite's top-level conftest; repeated here for runs started inside this folder
    config.addinivalue_line("markers", "slow: Mark test as too slow for CI testing")
