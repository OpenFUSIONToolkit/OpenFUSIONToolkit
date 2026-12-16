#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! Prior widths of the two source scale factors of the kinetic reconstruction's fit

The fit multiplies the fast-ion pressure and the driven current it is given by scale factors
``s_pfast`` and ``s_cd`` and adds a prior row ``(s - 1) / sigma`` for each: a NORMAL prior with
mean 1 and the standard deviation below, on the multiplicative factor (not on its logarithm).

* :data:`FAST_ION_PRESSURE_SCALE_SIGMA` = 0.20 (``s_pfast ~ N(1, 0.20^2)``);
* :data:`DRIVEN_CURRENT_SCALE_SIGMA` = 0.25 (``s_cd ~ N(1, 0.25^2)``).

Both are chosen defaults for sources computed by a transport code or by the built-in models,
not values derived from data in this package; a caller sets its own through the fit's prior
overrides.

@authors Daniel Burgess
@date November 2026
@ingroup doxy_oft_python
'''

__all__ = ["FAST_ION_PRESSURE_SCALE_SIGMA", "DRIVEN_CURRENT_SCALE_SIGMA"]

#: Standard deviation of the normal prior (mean 1) of the fast-ion pressure scale ``s_pfast``.
FAST_ION_PRESSURE_SCALE_SIGMA = 0.20
#: Standard deviation of the normal prior (mean 1) of the driven-current scale ``s_cd``.
DRIVEN_CURRENT_SCALE_SIGMA = 0.25
