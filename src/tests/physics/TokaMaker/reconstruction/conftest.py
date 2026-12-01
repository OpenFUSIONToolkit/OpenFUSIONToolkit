#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker reconstruction tests: make the helpers of the TokaMaker test directory (tokamaker_testing) importable
# from the subdirectories, after checking that the directory holds them and its shared data files
import os
import sys

TOKAMAKER_TEST_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
for _filename in ('tokamaker_testing.py', 'ITER_geom.json'):
    if not os.path.isfile(os.path.join(TOKAMAKER_TEST_DIR, _filename)):
        raise FileNotFoundError('TokaMaker test file {0} not found in {1}'.format(_filename, TOKAMAKER_TEST_DIR))
if TOKAMAKER_TEST_DIR not in sys.path:
    sys.path.insert(0, TOKAMAKER_TEST_DIR)
