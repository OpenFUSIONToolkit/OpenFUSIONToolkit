#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
'''! Helper modules for kinetic equilibrium reconstruction with TokaMaker

The modules take arrays and device data from the caller; nothing device-specific is defined here.
They import only numpy, scipy and the standard library, except ``bootstrap``, which calls the solver's own
bootstrap evaluation (``TokaMaker.eval_bootstrap``) on a ``TokaMaker`` object passed in by the caller, and
``gfile_geometry``, which reads g-files with TokaMaker's own reader (``TokaMaker.eqdsk``).

@authors Daniel Burgess
@date November 2026
@ingroup doxy_oft_python
'''
