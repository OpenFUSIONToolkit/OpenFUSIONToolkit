#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: sources module, the beam-stopping cross-section fits (eqs. B5-B8 of the beam module) against
# recommended literature values, one family per test.  The bounds catch a transcription error in a fit (a wrong
# coefficient or exponent moves the value by far more); they are not accuracy claims.  The measured ratios of the
# fits to the references are written next to each bound.
#
# References:
# * [V97] G. S. Voronov, At. Data Nucl. Data Tables 65, 1 (1997): H(1s) electron-impact ionization rate coefficient,
#   k = A U^K exp(-U)/(X + U), U = 13.6 eV/T_e, A = 2.91e-8 cm^3/s, X = 0.232, K = 0.39 (stated: within a few
#   percent of the input data); values 5.29e-9, 3.17e-8, 2.19e-8 cm^3/s at T_e = 10, 100, 1000 eV.
# * [JS93] R. K. Janev and J. J. Smith, Atomic and Plasma-Material Interaction Data for Fusion, Vol. 4 (IAEA, Vienna,
#   1993), tabulated recommended cross sections:
#   - reaction 2.2.1, p + H(1s) ionization: 1.43e-16 cm^2 at 50 keV/u, 1.10e-16 cm^2 at 100 keV/u (accuracy 10 %);
#   - reaction 2.3.1, H+ + H(1s) charge exchange: 1.71e-15, 7.75e-16, 9.93e-17 cm^2 at 1, 10, 50 keV/u (5-10 %);
#   - reactions 4.2.3 + 4.3.3, C6+ + H(1s) ionization + charge exchange (the electron loss that attenuates the beam):
#     5.65e-16 + 2.04e-15 = 2.61e-15 cm^2 at 50 keV/u, 1.30e-15 + 7.40e-16 = 2.04e-15 cm^2 at 100 keV/u.
import numpy as np

from OpenFUSIONToolkit.TokaMaker.sources import beam as bm

XS = bm.FreyaCrossSections()
ONE = np.array([1.0])
ZERO = np.array([0.0])


def _electron_rate_cm3(te_ev):
    '''<sigma v>_e [cm^3/s]: lambda^-1 = n_e <sigma v> / v_b with n_e = 1 m^-3, v_b = 1 m/s and no ions.'''
    return XS.inverse_mfp(50e3, 1.0, ONE, np.array([te_ev]), [], [])[0] * 1e6


def _proton_impact_cm2(e_per_amu_ev):
    '''sigma_p [cm^2] of eq. B6 (the fit is in cm^2 against E in keV/u).'''
    return float(np.exp(XS._poly(XS._CFIONP, np.array(np.log(e_per_amu_ev / 1e3)))))


def _hydrogenic_cm2(e_per_amu_ev):
    '''sigma_p + sigma_cx [cm^2]: lambda^-1 with n_e = 0 and one hydrogenic ion species of density 1 m^-3.'''
    return XS.inverse_mfp(e_per_amu_ev, 1.0, ZERO, ONE, [(ONE, 1.0)], [])[0] * 1e4


def _impurity_cm2(e_per_amu_ev, z):
    return XS.inverse_mfp(e_per_amu_ev, 1.0, ZERO, ONE, [], [(ONE, z)])[0] * 1e4


def test_electron_impact_ionization_rate_against_voronov():
    for te, ref in ((10.0, 5.29e-9), (100.0, 3.17e-8), (1000.0, 2.19e-8)):     # measured ratios 1.10, 0.99, 1.05
        assert abs(_electron_rate_cm3(te) / ref - 1) < 0.15, te


def test_proton_impact_ionization_against_janev_smith():
    for e, ref in ((50e3, 1.43e-16), (100e3, 1.10e-16)):                         # measured ratios 1.23, 1.28
        assert abs(_proton_impact_cm2(e) / ref - 1) < 0.35, e


def test_charge_exchange_against_janev_smith():
    for e, ref in ((1e3, 1.71e-15), (10e3, 7.75e-16), (50e3, 9.93e-17)):        # measured ratios 1.16, 1.27, 1.13
        cx = _hydrogenic_cm2(e) - _proton_impact_cm2(e)
        assert abs(cx / ref - 1) < 0.35, e


def test_impurity_electron_loss_against_janev_smith_carbon():
    for e, ref in ((50e3, 2.61e-15), (100e3, 2.04e-15)):                         # measured ratios 0.93, 1.05
        assert abs(_impurity_cm2(e, 6.0) / ref - 1) < 0.25, e
