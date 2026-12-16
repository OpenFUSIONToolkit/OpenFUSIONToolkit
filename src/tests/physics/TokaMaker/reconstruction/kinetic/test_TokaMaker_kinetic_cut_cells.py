#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""The solver's cut-cell setting, without a solve.

* :func:`OpenFUSIONToolkit.TokaMaker.kinetic.forward.configure_cut_cells` on stand-ins of TokaMaker's settings object (which, like
  TokaMaker's, refuses a new attribute after construction): detection without assigning on a build that lacks the
  setting, the default (on when provided), the recorded off-switch, ``on`` refused on a build without it, the
  one-time message, and the record;
* :func:`OpenFUSIONToolkit.TokaMaker.kinetic.forward.solver_build` on the OpenFUSIONToolkit build that is installed (patched or not):
  the record and its refusal of a Python package and a library from different builds.
"""
import hashlib
import os
import sys
import warnings

import pytest

from OpenFUSIONToolkit.TokaMaker.kinetic import forward as FW


# ------------------------------------------------------------------ stand-ins
class _Settings:
    """Like TokaMaker's settings: attributes fixed at construction, a new one refused."""

    def __init__(self, with_cut_cells, setting="lcfs_rule"):
        self.nl_tol, self.urf, self.maxits = 1.0e-6, 0.2, 40
        if with_cut_cells:
            # the solver's own default: lcfs_rule = 1 (cut cells); the earlier boolean lcfs_cut_cells = False
            setattr(self, setting, 1 if setting == "lcfs_rule" else False)
        self._initialized = True

    def __setattr__(self, name, value):
        if name not in self.__dict__ and hasattr(self, "_initialized"):
            raise AttributeError(f"Cannot add new attribute '{name}'")
        super().__setattr__(name, value)


class _GS:
    def __init__(self, with_cut_cells, setting="lcfs_rule"):
        self.settings = _Settings(with_cut_cells, setting)
        self.sent = []

    def update_settings(self):
        self.sent.append(dict(vars(self.settings)))


def _build(provides):
    return dict(provides_lcfs_cut_cells=provides, liboftpy_file="liboftpy.so", liboftpy_sha256="0" * 64)


@pytest.fixture
def fresh_notices(monkeypatch):
    monkeypatch.setattr(FW, "_NOTICES", set())


# ------------------------------------------------------------------ cut cells: detection, default, off-switch, record
#: (setting, on value, off value): the integer setting and the boolean one of earlier builds
SETTINGS = [("lcfs_rule", 1, 0), ("lcfs_cut_cells", True, False)]


def _same(a, b):
    """Equal value AND type (1 is not True)."""
    return type(a) is type(b) and a == b


def test_the_settings_and_their_values():
    assert FW.CUT_CELL_SETTINGS == {n: (on, off) for n, on, off in SETTINGS}
    assert FW.cut_cell_setting(["nl_tol", "lcfs_rule"]) == "lcfs_rule"
    assert FW.cut_cell_setting(["lcfs_cut_cells", "urf"]) == "lcfs_cut_cells"
    assert FW.cut_cell_setting(["nl_tol", "urf"]) is None


@pytest.mark.parametrize("setting,on,off", SETTINGS)
def test_cut_cells_on_by_default_when_the_build_provides_them(fresh_notices, setting, on, off):
    assert FW.ForwardSettings().lcfs_cut_cells == "if_available" == FW.LCFS_CUT_CELLS_DEFAULT
    gs = _GS(True, setting)
    with warnings.catch_warnings():
        warnings.simplefilter("error")                   # no message when the cut cells are in effect
        rec = FW.configure_cut_cells(gs, "if_available", _build(True))
    assert _same(getattr(gs.settings, setting), on) and len(gs.sent) == 1 and _same(gs.sent[0][setting], on)
    assert rec["provided"] is True and rec["requested"] is True and rec["in_effect"] is True
    assert rec["setting"] == setting and _same(rec["value"], on)
    assert rec["option"] == "if_available" and rec["liboftpy_sha256"] == "0" * 64 and rec["reason"].startswith("on")
    assert FW.read_cut_cells(gs) is True
    # "on" on such a build is the same
    gs2 = _GS(True, setting)
    assert FW.configure_cut_cells(gs2, "on", _build(True))["in_effect"] is True and len(gs2.sent) == 1


def test_build_without_the_setting_runs_as_before_and_says_so_once(fresh_notices):
    gs = _GS(False)
    with pytest.warns(RuntimeWarning, match="no 'lcfs_rule' or 'lcfs_cut_cells' setting"):
        rec = FW.configure_cut_cells(gs, "if_available", _build(False))
    # nothing was assigned (an assignment would have raised) and nothing was sent
    assert not set(FW.CUT_CELL_SETTINGS) & set(vars(gs.settings)) and gs.sent == []
    assert rec["provided"] is False and rec["requested"] is None and rec["in_effect"] is None
    assert rec["setting"] is None and rec["value"] is None
    assert "point test" in rec["reason"] and FW.read_cut_cells(gs) is None
    with warnings.catch_warnings():
        warnings.simplefilter("error")                   # one message per process, not one per model
        FW.configure_cut_cells(_GS(False), "if_available", _build(False))
    with pytest.raises(RuntimeError, match="has no 'lcfs_rule' or 'lcfs_cut_cells' setting"):
        FW.configure_cut_cells(_GS(False), "on", _build(False))


@pytest.mark.parametrize("setting,on,off", SETTINGS)
def test_off_switch_is_sent_and_recorded(fresh_notices, setting, on, off):
    gs = _GS(True, setting)
    setattr(gs.settings, setting, on)                    # whatever the instance had, "off" sends the off value
    with pytest.warns(RuntimeWarning, match="lcfs_cut_cells='off'"):
        rec = FW.configure_cut_cells(gs, "off", _build(True))
    assert _same(getattr(gs.settings, setting), off) and _same(gs.sent[-1][setting], off)
    assert rec["provided"] is True and rec["requested"] is False and rec["in_effect"] is False
    assert rec["setting"] == setting and _same(rec["value"], off)
    assert rec["option"] == "off" and "turned off" in rec["reason"]
    # off on a build without the setting: nothing to send
    rec2 = FW.configure_cut_cells(_GS(False), "off", _build(False))
    assert rec2["in_effect"] is None and rec2["provided"] is False


def test_cut_cell_option_and_build_record_are_checked(fresh_notices):
    with pytest.raises(ValueError, match="lcfs_cut_cells must be one of"):
        FW.configure_cut_cells(_GS(True), "auto", _build(True))
    with pytest.raises(RuntimeError, match="disagree"):
        FW.configure_cut_cells(_GS(True), "if_available", _build(False))
    with pytest.raises(RuntimeError, match="disagree"):
        FW.configure_cut_cells(_GS(False), "if_available", _build(True))
    s = FW.ForwardSettings(vsc={"A": 1.0}, lcfs_cut_cells="off")
    assert s.as_dict()["lcfs_cut_cells"] == "off"


# ------------------------------------------------------------------ the installed build
def _oft():
    cand = os.environ.get("OFT_PYTHONPATH")
    if cand and os.path.isdir(cand) and cand not in sys.path:
        sys.path.insert(0, cand)
    try:
        from OpenFUSIONToolkit.TokaMaker import _core  # noqa: F401
        return True
    except Exception:  # noqa: BLE001
        return False


def test_solver_build_record_of_the_installed_build(monkeypatch):
    if not _oft():
        pytest.skip("needs OpenFUSIONToolkit")
    from OpenFUSIONToolkit.TokaMaker import _core
    monkeypatch.setattr(FW, "_BUILD_CACHE", {})
    b = FW.solver_build()
    names = set(FW.CUT_CELL_SETTINGS) & set(vars(_core.tokamaker_settings()))
    assert b["provides_lcfs_cut_cells"] == bool(names) and len(names) <= 1
    assert b["cut_cell_setting"] == (names.pop() if names else None)
    from OpenFUSIONToolkit import _interface
    lib = _interface.oftpy_lib._name                     # the loaded library: its name and hash are recorded
    assert b["liboftpy_file"] == os.path.basename(lib)
    with open(lib, "rb") as f:
        assert b["liboftpy_sha256"] == hashlib.sha256(f.read()).hexdigest()
    assert set(b["tokamaker_python_sha256"]) == {"TokaMaker/_core.py", "TokaMaker/_interface.py"}
    # where the build is installed is not in the record: no directory of the package or of the library
    import OpenFUSIONToolkit
    roots = {os.path.dirname(os.path.abspath(OpenFUSIONToolkit.__file__)), os.path.dirname(os.path.abspath(lib)),
             os.path.dirname(os.path.realpath(lib))}
    text = repr(b)
    assert "oft_python" not in b and not any(r in text for r in roots)
    assert FW.solver_build() == b                        # cached, and a copy
    b2 = FW.solver_build()
    b2["tokamaker_python_sha256"].clear()
    assert FW.solver_build()["tokamaker_python_sha256"]


def test_solver_build_refuses_a_python_package_and_library_of_different_builds(monkeypatch):
    if not _oft():
        pytest.skip("needs OpenFUSIONToolkit")
    from OpenFUSIONToolkit.TokaMaker import _core
    has = bool(set(FW.CUT_CELL_SETTINGS) & set(vars(_core.tokamaker_settings())))
    monkeypatch.setattr(FW, "_BUILD_CACHE", {})
    # pretend the library does (unpatched Python package) or does not (patched package) carry the rule
    monkeypatch.setattr(FW, "CUT_CELL_LIBRARY_SYMBOLS", ("oftpy_init",) if not has else ("no_such_symbol_in_liboftpy",))
    with pytest.raises(RuntimeError, match="must come from one build"):
        FW.solver_build()
    monkeypatch.setattr(FW, "_BUILD_CACHE", {})
