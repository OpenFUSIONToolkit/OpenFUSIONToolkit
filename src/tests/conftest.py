#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
import pytest

def pytest_configure(config):
    config.addinivalue_line("markers", "slow: Mark test as too slow for CI testing")
    config.addinivalue_line("markers", "coverage: Mark test for use in code coverage")
    config.addinivalue_line("markers", "mpi: Mark test as parallel using MPI")
    config.addinivalue_line("markers", "linear: Mark MHD test as linear")
    config.addinivalue_line("markers", "gpu: Mark test as requiring a build with GPU offload (OFT_GPU_BACKEND) or cuDSS (OFT_USE_CUDSS)")
