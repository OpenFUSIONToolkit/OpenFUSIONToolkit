#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic reconstruction, plots of the files a fit writes (``kinetic.plotting``; no solver).

On a small synthetic gEQDSK file, p-file and record written here: the panels each function returns, that every
plotted curve is the file's own data (as stored, the g-file's pressure in kPa and |q|; nothing rescaled), the labels
that state the pressure factor, the overlay of a second g-file, the residuals and chi2 per channel of the record, the
caller's own axes, and the refusals.  Structure only, no pixels; headless (Agg).
"""
import json

import numpy as np
import pytest

matplotlib = pytest.importorskip("matplotlib")
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from OpenFUSIONToolkit.TokaMaker.eqdsk import write_geqdsk  # noqa: E402
from OpenFUSIONToolkit.TokaMaker.kinetic import pfile as PF  # noqa: E402
from OpenFUSIONToolkit.TokaMaker.kinetic import plotting as PL  # noqa: E402
from OpenFUSIONToolkit.TokaMaker.kinetic.kinetics import EC  # noqa: E402
from OpenFUSIONToolkit.TokaMaker.util import read_eqdsk  # noqa: E402

S_PRESS = 1.0375


@pytest.fixture(autouse=True)
def _close():
    yield
    plt.close("all")


def _write_gfile(path, n=33, scale=1.0, shift=0.0):
    '''A circular, Solov'ev-like gEQDSK file on an n x n grid (synthetic; not a solution of any equation here).'''
    r0, a = 1.7, 0.6
    r = 1.0 + np.linspace(0.0, 1.4, n)
    z = -0.9 + np.linspace(0.0, 1.8, n)
    R, Z = np.meshgrid(r, z)
    psi = -0.5 + 0.5 * ((R - r0 - shift) ** 2 + Z ** 2) / a ** 2          # axis -0.5, boundary 0.0 at radius a
    x = np.linspace(0.0, 1.0, n)
    th = np.linspace(0.0, 2.0 * np.pi, 41)
    g = dict(NW=n, NH=n, RDIM=1.4, ZDIM=1.8, RCENTR=r0, RLEFT=1.0, ZMID=0.0, RMAXIS=r0 + shift, ZMAXIS=0.0,
             SIMAG=-0.5, SIBRY=0.0, BCENTR=-2.0, CURRENT=1.2e6, FPOL=-3.4 * np.ones(n),
             PRES=scale * 8.0e4 * (1.0 - x) ** 2, FFPRIM=scale * 0.3 * (1.0 - x), PPRIME=scale * -1.6e5 * (1.0 - x),
             PSIRZ=psi, QPSI=-(1.0 + 2.5 * x ** 2) * scale, NBBBS=th.size,
             RBBBS=r0 + shift + a * np.cos(th), ZBBBS=a * np.sin(th),
             LIMITR=5, RLIM=np.array([1.05, 2.35, 2.35, 1.05, 1.05]), ZLIM=np.array([-0.85, -0.85, 0.85, 0.85, -0.85]))
    write_geqdsk(g, str(path))
    return str(path)


def _write_pfile(path, n=21):
    x = np.linspace(0.0, 1.0, n)
    prof = dict(ne=4e19 * (1.0 - 0.8 * x ** 2), te=2e3 * (1.0 - 0.9 * x ** 2), ni=3.5e19 * (1.0 - 0.8 * x ** 2),
                ti=1.8e3 * (1.0 - 0.9 * x ** 2), nb=2e18 * (1.0 - x ** 2), nz1=4e17 * (1.0 - 0.5 * x),
                pb=1.5e4 * (1.0 - x) ** 2)
    prof["ptot"] = EC * (prof["ne"] * prof["te"] + (prof["ni"] + prof["nz1"]) * prof["ti"]) + prof["pb"]
    PF.write_pfile(str(path), PF.pfile_blocks(prof, x), [(6, 6, 12), (1, 1, 2), (1, 1, 2)])
    return str(path)


def _record():
    rows = dict(
        flux_loop=[dict(source=f"FL{i}", measured=0.1 * i, measured_error_upper=0.01, reconstructed=0.1 * i + 0.005 * i,
                        weight=1.0, chi_squared=(0.5 * i) ** 2) for i in range(5)],
        mse_polarisation_angle=[dict(source=f"MSE{i}", measured=0.02 * i, measured_error_upper=0.004,
                                     reconstructed=0.02 * i - 0.002, weight=0.5, chi_squared=0.0625)
                                for i in range(3)])
    scored = dict(flux_loop=dict(chi2=7.5, n=5, chi2_per_n=1.5), mse=dict(chi2=0.1875, n=3, chi2_per_n=0.0625),
                  pf_current_free=dict(chi2=0.0, n=0, chi2_per_n=float("nan"), coils=[], note="free coils"),
                  total=dict(chi2=7.6875, n=8, chi2_per_n=7.6875 / 8))
    return dict(status="converged", params=dict(s_press=S_PRESS), q_axis=dict(q0=-0.97),
                chi2=dict(chi2_per_dof=1.1, fit_groups=dict(flux_loop=7.5), scored_all=scored),
                fit_record=dict(constraints=rows))


@pytest.fixture
def files(tmp_path):
    rec = tmp_path / "record.json"
    rec.write_text(json.dumps(_record()))
    return dict(gfile=_write_gfile(tmp_path / "fit.geqdsk"), pfile=_write_pfile(tmp_path / "fit.peqdsk"),
                compare=_write_gfile(tmp_path / "other.geqdsk", scale=1.1, shift=0.02), record=str(rec))


def _line(ax, label):
    hit = [ln for ln in ax.get_lines() if ln.get_label() == label]
    assert len(hit) == 1, (label, [ln.get_label() for ln in ax.get_lines()])
    return hit[0]


def test_gfile_summary_plots_the_file(files):
    '''Every panel is there; the boundary, limiter, |q|, PRES [kPa], P' and FF' are the file's own values'''
    g = read_eqdsk(files["gfile"])
    fig, ax = PL.plot_gfile_summary(files["gfile"], label="fit")
    assert set(ax) == set(PL.GFILE_PANELS) and all(a.figure is fig for a in ax.values())
    x = np.linspace(0.0, 1.0, g["nr"])
    np.testing.assert_array_equal(_line(ax["psi"], "fit: boundary").get_xydata(), g["rzout"])
    np.testing.assert_array_equal(_line(ax["psi"], "limiter").get_xydata(), g["rzlim"])
    for panel, y in (("q", np.abs(g["qpsi"])), ("pres", g["pres"] / 1.0e3), ("pprime", g["pprime"]),
                     ("ffprim", g["ffprim"])):
        ln = _line(ax[panel], "fit")
        np.testing.assert_array_equal(ln.get_xdata(), x)
        np.testing.assert_array_equal(ln.get_ydata(), y)
    assert len(ax["psi"].collections) >= 2           # flux contours inside and outside the boundary
    assert ax["psi"].get_xlabel() == "R [m]" and ax["psi"].get_ylabel() == "Z [m]"
    assert ax["pres"].get_ylabel() == "PRES [kPa]" and "[" in ax["pprime"].get_ylabel()
    assert "[" in ax["ffprim"].get_ylabel()
    assert all(a.get_title() == "" for a in ax.values())


def test_gfile_summary_overlay_and_axis_marker(files):
    '''A second file is drawn dashed under the caller's label, as stored; the record's q_axis['q0'] is a marker at 0'''
    g2 = read_eqdsk(files["compare"])
    fig, ax = PL.plot_gfile_summary(files["gfile"], label="fit", compare=files["compare"], compare_label="other",
                                    record=files["record"])
    ln = _line(ax["pres"], "other")
    assert ln.get_linestyle() == "--"
    np.testing.assert_array_equal(ln.get_ydata(), g2["pres"] / 1.0e3)
    np.testing.assert_array_equal(_line(ax["psi"], "other: boundary").get_xydata(), g2["rzout"])
    m = _line(ax["q"], "on axis (record: q_axis['q0'])")
    assert list(m.get_xdata()) == [0.0] and list(m.get_ydata()) == [0.97]
    # the read dicts give the same figure data as the paths
    fig2, ax2 = PL.plot_gfile_summary(read_eqdsk(files["gfile"]), label="fit")
    np.testing.assert_array_equal(_line(ax2["q"], "fit").get_ydata(), _line(ax["q"], "fit").get_ydata())


def test_pfile_summary_plots_the_file(files):
    '''Every block in the file's own units on its psinorm; thermal = ptot - pb; the g-file's PRES dashed and labeled
    with the pressure factor, not rescaled'''
    b = PF.read_pfile(files["pfile"])["blocks"]
    g = read_eqdsk(files["gfile"])
    fig, ax = PL.plot_pfile_summary(files["pfile"], gfile=files["gfile"], record=files["record"])
    assert set(ax) == set(PL.PFILE_PANELS)
    for panel, label, key in (("density", r"$n_e$ (ne)", "ne"), ("density", r"$n_i$ (ni, thermal main ion)", "ni"),
                              ("temperature", r"$T_e$ (te)", "te"), ("temperature", r"$T_i$ (ti)", "ti"),
                              ("density_minor", "impurity (nz1)", "nz1"), ("density_minor", "fast ions (nb)", "nb"),
                              ("pressure", "p-file ptot (without s_press)", "ptot"),
                              ("pressure", "fast ions (pb)", "pb")):
        ln = _line(ax[panel], label)
        np.testing.assert_array_equal(ln.get_xdata(), b[key]["psinorm"])
        np.testing.assert_array_equal(ln.get_ydata(), b[key]["value"])
    np.testing.assert_array_equal(_line(ax["pressure"], "thermal (ptot - pb)").get_ydata(),
                                  b["ptot"]["value"] - b["pb"]["value"])
    lab = f"g-file PRES (= s_press x ptot, s_press = {S_PRESS:.4f})"
    ln = _line(ax["pressure"], lab)
    assert ln.get_linestyle() == "--"
    np.testing.assert_array_equal(ln.get_ydata(), g["pres"] / 1.0e3)
    assert ax["pressure"].get_ylabel() == "p [kPa]" and ax["temperature"].get_ylabel() == "T [keV]"
    assert "10^{20}" in ax["density"].get_ylabel()
    # without a record the label names the factor without a value; without a g-file there is no such curve
    _, ax2 = PL.plot_pfile_summary(files["pfile"], gfile=files["gfile"])
    _line(ax2["pressure"], "g-file PRES (= s_press x ptot)")
    _, ax3 = PL.plot_pfile_summary(PF.read_pfile(files["pfile"]))
    assert not [ln for ln in ax3["pressure"].get_lines() if "PRES" in ln.get_label()]


def test_pfile_summary_missing_block(tmp_path):
    '''A block the file does not hold is left out, not invented'''
    x = np.linspace(0.0, 1.0, 5)
    f = str(tmp_path / "p.peqdsk")
    PF.write_pfile(f, [("te", x, 2.0 - x, -np.ones(5))])
    _, ax = PL.plot_pfile_summary(f)
    assert [ln.get_label() for ln in ax["temperature"].get_lines()] == [r"$T_e$ (te)"]
    assert not ax["density"].get_lines() and not ax["pressure"].get_lines()


def test_fit_summary_from_the_record(files):
    '''Residuals weight (model - measured) / sigma of each used channel, groups side by side; chi2 / channel bars of
    scored_all with channels (total a line, not a bar); a group not fitted is hatched'''
    rec = _record()
    fig, ax = PL.plot_fit_summary(files["record"])
    assert set(ax) == set(PL.FIT_PANELS)
    fl = _line(ax["residual"], "flux_loop (5)")
    np.testing.assert_array_equal(fl.get_xdata(), np.arange(5))
    np.testing.assert_allclose(fl.get_ydata(), [c["weight"] * (c["reconstructed"] - c["measured"])
                                                / c["measured_error_upper"]
                                                for c in rec["fit_record"]["constraints"]["flux_loop"]])
    ms = _line(ax["residual"], "mse (3)")
    np.testing.assert_array_equal(ms.get_xdata(), 5 + np.arange(3))
    np.testing.assert_allclose(ms.get_ydata(), -0.25)
    np.testing.assert_allclose(ms.get_ydata() ** 2, [c["chi_squared"] for c in
                                                     rec["fit_record"]["constraints"]["mse_polarisation_angle"]])
    fig.canvas.draw()
    bars = ax["chi2"].patches
    names = [t.get_text() for t in ax["chi2"].get_xticklabels()]
    assert names == ["flux_loop", "mse"]
    np.testing.assert_allclose([p.get_height() for p in bars[:2]], [1.5, 0.0625])
    assert bars[0].get_hatch() in (None, "") and bars[1].get_hatch() == "//"
    total = _line(ax["chi2"], "total (n=8)")
    np.testing.assert_allclose(total.get_ydata(), 7.6875 / 8)
    assert sorted(t.get_text() for t in ax["chi2"].texts) == ["n=3", "n=5"]
    res = PL.fit_residuals(files["record"])
    assert list(res) == ["flux_loop", "mse"] and res["mse"][0] == ["MSE0", "MSE1", "MSE2"]


def test_fit_summary_from_the_engine_record(files):
    '''The record of kinetic_reconstruction.run() holds the constraint table at record['constraints'] and the chi2
    table at record['chi2_detail']: the same residuals and bars as the DIII-D front end's record'''
    wrapped = _record()
    rec = dict(status=wrapped["status"], constraints=wrapped["fit_record"]["constraints"], chi2_detail=wrapped["chi2"])
    res, ref = PL.fit_residuals(rec), PL.fit_residuals(files["record"])
    assert list(res) == list(ref) == ["flux_loop", "mse"]
    for g in res:
        assert res[g][0] == ref[g][0]
        np.testing.assert_array_equal(res[g][1], ref[g][1])
    fig, ax = PL.plot_fit_summary(rec)
    fig.canvas.draw()
    assert [t.get_text() for t in ax["chi2"].get_xticklabels()] == ["flux_loop", "mse"]
    np.testing.assert_array_equal(_line(ax["residual"], "mse (3)").get_ydata(), ref["mse"][1])
    np.testing.assert_allclose(_line(ax["chi2"], "total (n=8)").get_ydata(), 7.6875 / 8)


def test_caller_axes_and_save(files, tmp_path):
    '''The caller's axes are drawn on and returned; the figure is saved only with a filename'''
    fig, axs = plt.subplots(1, 2)
    fig_out, ax = PL.plot_fit_summary(files["record"], ax=dict(residual=axs[0], chi2=axs[1]))
    assert fig_out is fig and ax["residual"] is axs[0] and ax["chi2"] is axs[1]
    out = tmp_path / "fit_summary.png"
    assert not out.exists()
    PL.plot_fit_summary(files["record"], filename=str(out))
    assert out.stat().st_size > 0


def test_refusals(files):
    '''Axes without every panel, and a record without a constraint table, are refused'''
    fig, a = plt.subplots()
    with pytest.raises(ValueError, match="missing"):
        PL.plot_fit_summary(files["record"], ax=dict(residual=a))
    rec = _record()
    rec["fit_record"] = None
    rec["status"] = "refused_inputs"
    with pytest.raises(ValueError, match="no constraint table"):
        PL.plot_fit_summary(rec)
