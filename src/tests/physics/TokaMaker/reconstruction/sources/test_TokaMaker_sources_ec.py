#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: sources module, simple ECCD estimate (synthetic; constants and self-consistency; pure Python)
import dataclasses

import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker.kinetic.geometry import FluxSurfaceGeometry
from OpenFUSIONToolkit.TokaMaker.sources import ECLauncher, SimpleECModel
from OpenFUSIONToolkit.TokaMaker.sources import ec
from OpenFUSIONToolkit.TokaMaker.sources.conventions import toroidal_frames


RHO = np.linspace(0, 1, 201)


def test_eccd_coefficient_from_si_constants():
    assert abs(ec.eccd_efficiency_coefficient() - 3.27) < 0.01


def test_ec_current_integral_and_zeta_models():
    g = FluxSurfaceGeometry.cylinder(0.6, 1.7, 2.0, n=201)
    g = dataclasses.replace(g, avg_b2=np.full(201, 4.0))
    ne, te, z = 4e19 * (1 - 0.5 * RHO ** 2), 3000 * (1 - 0.8 * RHO ** 2) + 50, np.full(201, 2.0)
    L = ECLauncher("g1", 1.0e6, 0.4, 0.05, 1)
    m = SimpleECModel([L], zeta0=0.3, zeta_model="constant")
    s = m.compute(RHO, time=0, ne=ne, te_ev=te, zeff=z, B0=2.0, R0=1.7, dvol_drho=g.dvol_drho, geometry=g)
    I = s.meta["launchers"]["g1"]["I_EC"]
    zeta = 3.27 * I * 1.7 * np.interp(0.4, RHO, ne) / 1e19 / (1e6 * np.interp(0.4, RHO, te) / 1e3)
    assert abs(zeta / 0.3 - 1) < 2e-3                                   # E1 reproduced
    I_int = toroidal_frames(s.jdotb["g1"], RHO, g)["current_enclosed"][-1]
    assert abs(I_int / I - 1) < 1e-3                                    # profile carries I_EC (C7)
    fb = SimpleECModel([L], zeta0=0.3, zeta_model="fisch_boozer")
    assert abs(fb.current(L, 4e19, 2000, 2.0, 1.7) / m.current(L, 4e19, 2000, 2.0, 1.7) - 6 / 7) < 1e-12
    # FUSE formula I = c 0.09 T_keV P / ((5 + Z) R n20)  <=>  fisch_boozer with zeta0 = 0.4905 c
    c = 0.37
    fuse = c * 0.09 * 2.0 * 1e6 / ((5 + 2.0) * 1.7 * 0.4)
    ours = SimpleECModel([L], zeta0=32.7 * 0.09 * c / 6, zeta_model="fisch_boozer").current(L, 4e19, 2000, 2.0, 1.7)
    assert abs(ours / fuse - 1) < 2e-3
    with pytest.raises(ValueError):
        SimpleECModel([L], zeta0=0.3, zeta_model="guess")
