#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""The profile-model interface of ``OpenFUSIONToolkit.TokaMaker.kinetic.fit`` (``ProfileModel``,
``KineticProfileModel``, ``fit_problem``) on the mocked forward model of ``test_TokaMaker_kinetic_fit_unit.py``
(no OFT): the contract's methods, the one place that builds the fit's parameters, and a fit that reaches the
model only through it."""
import dataclasses

import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker.kinetic import current_model as CM
from OpenFUSIONToolkit.TokaMaker.kinetic import fit as FIT
from test_TokaMaker_kinetic_fit_unit import FakeFM, SAW_FREE, SCALAR_MAX_STEP, _install, _kin, \
    _scalar_spec  # noqa: F401  (the module's autouse fixture: the mocked scalar parameter's specification)

CONTRACT = dict(parameter_names=1, family=1, spec=2, base_params=1, to_params=3, from_params=2, start_value=4,
                prior_rows=3, prior_jac=2, evaluate=4, lagged_evaluate=4, geometry_of=2,
                records=3)


def test_profile_model_contract_is_abstract():
    m = FIT.ProfileModel()
    for name, n in CONTRACT.items():
        with pytest.raises(NotImplementedError):
            getattr(m, name)(*([None] * n))
    assert set(CONTRACT) <= set(dir(FIT.KineticProfileModel))


def test_fit_problem_of_the_kinetic_model():
    """Names (corrections expanded, in the free order), start values (prior means, given amplitudes), bounds and
    caps are those of the kinetic registry and the settings."""
    cfg = CM.CurrentModelSettings(r0=1.0)
    km = FIT.KineticProfileModel(None, None, cfg)
    st = FIT.FitSettings(free=("s_press", "a_corr"), anchor_follow=False, bounds=dict(s_press=(0.9, 1.5)))
    fm = FakeFM()
    prob = FIT.fit_problem(km, fm.ms, st, dict(a_corr=(0.01, -0.02, 0.5)))
    k = CM.N_CORRECTIONS
    assert prob.names == ["s_press"] + [f"a_corr_{i}" for i in range(k)]
    assert prob.ip_note["mode"] == "measured" and prob.groups == ["flux_loop"]
    assert prob.lo[0] == 0.9 and prob.hi[0] == 1.5
    assert prob.theta0[0] == FIT.PARAMETERS["s_press"]["prior"][0]
    hi_corr = FIT.PARAMETERS["a_corr"]["bounds"][1]
    assert list(prob.theta0[1:]) == [0.01, -0.02, min(0.5, hi_corr)][:k]
    assert list(prob.cap) == [st.max_step["s_press"]] + [st.max_step["a_corr"]] * k
    assert km.family("a_corr_2") == "a_corr" and km.family("s_press") == "s_press"
    p = km.to_params(prob.theta0, prob.names, prob.base)
    assert np.array_equal(km.from_params(p, prob.names), prob.theta0)
    rows, lab = km.prior_rows(prob.theta0, prob.names, st)
    assert len(rows) == len(lab) == km.prior_jac(prob.names, st).shape[0] == len(prob.names)


class CountingModel(FIT.KineticProfileModel):
    """The kinetic model with its consistent solves counted."""

    def __init__(self, *a):
        super().__init__(*a)
        self.n_evaluate = 0

    def evaluate(self, *a, **k):
        self.n_evaluate += 1
        return super().evaluate(*a, **k)


def test_fit_through_a_supplied_model_is_the_default_fit(monkeypatch):
    """A fit given the kinetic model explicitly is the default fit, number for number, and every consistent solve
    goes through the model."""
    kin, src = _kin()
    cfg = CM.CurrentModelSettings(r0=1.0)
    st = FIT.FitSettings(free=SAW_FREE, anchor_follow=False)
    st = dataclasses.replace(st, max_step=dict(st.max_step, s_bs=SCALAR_MAX_STEP))
    outs, counts = [], []
    for supplied in (False, True):
        fm = FakeFM()
        calls = _install(monkeypatch, fm)
        model = CountingModel(kin, src, cfg) if supplied else None
        outs.append(FIT._reconstruct(fm, kin, src, cfg, settings=st, params0=dict(s_bs=0.5), profile_model=model))
        counts.append(calls["consistent"])
        if supplied:
            assert model.n_evaluate == calls["consistent"] > 0
    a, b = outs
    assert a.status == b.status and a.free == b.free and counts[0] == counts[1]
    assert np.array_equal(a.theta, b.theta) and np.array_equal(a.covariance, b.covariance)
    assert a.chi2["objective"] == b.chi2["objective"]
