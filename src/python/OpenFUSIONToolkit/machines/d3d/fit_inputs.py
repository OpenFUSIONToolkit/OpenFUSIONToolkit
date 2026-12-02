#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! Channel tables to fit inputs: the kinetic fit's measurement set (:func:`to_measurement_set`), the solver's
reconstruction constraints (:func:`to_constraints`), and a stored transport-code run to current-model sources
(:func:`transport_code_sources`)
'''
import numpy as np

from .tables import TWO_PI

# =====================================================================================================
# Channel tables -> the kinetic fit's measurement set
# =====================================================================================================
_COPY_META = ("sigma_rule", "sigma_model_id", "coils_form", "coils_form_rule", "coils_form_evidence", "FITSIREF",
              "reference_convention", "siref", "NSLREF", "kersil", "bit_source", "coil_roles", "IECURR", "units",
              "current_convention", "not_fitted_by_efit", "unfitted_coils", "er_corrected", "KEECUR", "n_active",
              "no_data_sentinel")


def _weighted(t, ok):
    '''EFIT's fit weight folded into sigma (``sigma / FWT``, as EFIT folds ``FWT`` into ``1/sigma``) on the
    channels that are valid with a positive weight; weight 1 there, 0 elsewhere.'''
    w = np.asarray(t.weight, float)
    sig = np.where(ok, np.asarray(t.sigma, float) / np.where(ok, w, 1.0), np.asarray(t.sigma, float))
    return sig, np.where(ok, 1.0, 0.0)


def discharge_orientation(slice_tables, f0=None):
    '''Directions of the slice's plasma current and toroidal field, and its signed ``F0`` [T m].

    ``F0`` is ``f0`` when given, else the slice's ``meta["F0"]`` (``BTOR x RCENTR`` of a k-file), else ``None``.  The
    current direction is the sign of the first valid, finite sample of the ``ip`` table.  Both signs are read by the
    kinetic fit's ``kinetic.orientation.Orientation.from_values`` (zero and non-finite values are refused there).
    @result ``(orientation, F0)``; ``orientation`` is ``None`` when the slice has no valid Ip sample or no ``F0``
    '''
    from OpenFUSIONToolkit.TokaMaker.kinetic.orientation import Orientation
    f0 = slice_tables.meta.get("F0") if f0 is None else f0
    f0 = None if f0 is None else float(f0)
    t = slice_tables.tables.get("ip")
    if t is None or f0 is None:
        return None, f0
    meas = np.asarray(t.measured, float).reshape(-1)
    ok = np.nonzero(np.asarray(t.valid, bool).reshape(-1) & np.isfinite(meas))[0]
    if ok.size == 0:
        return None, f0
    return Orientation.from_values(meas[ok[0]], f0, source="measured Ip (first valid sample) and F0"), f0


def to_measurement_set(slice_tables, machine="DIII-D", *, probe_n_avg=None, point_probes=False, groups=None,
                       f0=None):
    '''The kinetic fit's ``kinetic.interfaces.MeasurementSet`` from :class:`SliceTables`.

    Per group (units and signs of the fit's ``kinetic.diagnostics``):

    * ``flux_loop`` [Wb, IMAS sign]: ``measured`` in the storage form of the table (``(-2 pi / flux_scale)`` times
      the table's value), with ``meta`` ``coils_form``, ``absolute_offset`` (the absolute flux is ``measured +
      absolute_offset``; the forward model's rows use it) and ``flux_reference`` (the reference loop of relative
      storage with a measured reference: the score then models ``psi_m - psi_ref``); EFIT-fitted reference fluxes
      (``FITSIREF``) carry ``reference_convention = "fitted"`` and ``flux_offset = "fitted"``; an undetermined form
      is refused;
    * ``bpol_probe`` [T]: ``direction = (cos AMP2, sin AMP2)``, ``length = SMP2``; finite-length probes with
      ``probe_n_avg`` (default: the description's ``NSMP2``; refused when neither states it) unless
      ``point_probes``;
    * ``ip`` [A], ``diamagnetic_flux`` [Wb]: as in the tables;
    * ``pf_current`` [A per turn]: ``geometry["coil_names"]`` and ``meta["coil_roles"]`` (``fitted`` / ``held`` /
      ``free``); coils EFIT did not fit keep weight 1 and are scored, not fitted (the fit fits only ``fitted``
      coils);
    * ``mse``: ``quantity = "tan_polarisation_angle"``, IMAS coefficients, ``er_corrected`` as stated.  The fit uses
      MSE as a fit constraint only when it is declared E_r-corrected; the score refuses an E_r supplied with
      E_r-corrected data.  No ``field_orientation`` is set (the fit's default).

    With a known ``F0`` (``f0``, or ``BTOR x RCENTR`` of the k-file; :func:`discharge_orientation`) the set's ``meta``
    carries ``discharge_orientation`` (``ip_sign``, ``bt_sign``) and the signed ``F0``: pass that ``F0`` to the fit,
    which refuses one whose sign disagrees with the declared field direction.  Values keep the file's signs (the fit
    maps a negative current itself).

    Every group's fit weight is folded into sigma (``sigma / FWT``) on its valid, weighted channels, because the
    forward model's in-solve rows use ``1/sigma`` only; channels that are not both get weight 0 and stay invalid.
    '''
    from OpenFUSIONToolkit.TokaMaker.kinetic.interfaces import ConstraintGroup, MeasurementSet
    st = slice_tables
    if not np.isfinite(st.time_window):
        raise ValueError("the slice's time_window is not finite: state it when building the tables")
    names = list(groups) if groups is not None else list(st.tables)
    out = {}
    for g in names:
        if g not in st.tables:
            raise ValueError(f"group {g!r} is not in the slice tables")
        t = st.tables[g]
        ok = np.asarray(t.valid, bool) & (np.asarray(t.weight, float) > 0)
        sig, wt = _weighted(t, ok)
        meas = np.asarray(t.measured, float).copy()
        geo, meta = {}, {k: t.meta[k] for k in _COPY_META if k in t.meta}
        meta["sigma_model"] = t.meta.get("sigma_model_id", "unstated")
        meta["sigma"] = "table sigma / EFIT fit weight"
        if g == "flux_loop":
            form = t.meta.get("coils_form")
            if form not in ("relative", "absolute"):
                raise ValueError(f"flux loops: storage form {form!r}: the absolute flux is not defined (state "
                                 "flux_storage)")
            k = -TWO_PI / float(t.meta["flux_scale"])
            meas, sig = meas * k, sig * abs(k)
            meta["absolute_offset"] = float(t.meta["absolute_offset"]) * k
            if t.meta.get("reference_convention") == "fitted":
                meta["flux_offset"] = "fitted"
            elif form == "relative":
                if not t.meta.get("flux_reference"):
                    raise ValueError("flux loops: relative storage without a named reference loop")
                meta["flux_reference"] = t.meta["flux_reference"]
            geo = {"r": np.asarray(t.geometry["r"], float), "z": np.asarray(t.geometry["z"], float)}
        elif g == "bpol_probe":
            a = np.deg2rad(np.asarray(t.geometry["angle_deg"], float))
            geo = {"r": np.asarray(t.geometry["r"], float), "z": np.asarray(t.geometry["z"], float),
                   "direction_r": np.cos(a), "direction_z": np.sin(a)}
            if point_probes:
                meta["probe_model"] = "point"
            else:
                n_avg = probe_n_avg if probe_n_avg is not None else t.meta.get("probe_n_avg")
                if n_avg is None:
                    raise ValueError("finite-length probes need probe_n_avg: the description states no NSMP2 "
                                     "(pass probe_n_avg=... or point_probes=True)")
                geo["length"] = np.asarray(t.geometry["length"], float)
                meta.update(probe_model="finite_length", probe_n_avg=int(n_avg))
        elif g == "pf_current":
            geo = {"coil_names": list(t.geometry.get("coil_names", t.labels))}
        elif g == "mse":
            if t.meta.get("quantity") != "tan":
                raise ValueError("MSE: the table does not hold tan(gamma)")
            geo = {"r": np.asarray(t.geometry["r"], float), "z": np.asarray(t.geometry["z"], float),
                   "coefficients": np.asarray(t.geometry["coefficients"], float)}
            meta["quantity"] = "tan_polarisation_angle"
            if "tan_gamma_uncorrected" in t.meta:
                meta["tan_gamma_uncorrected"] = np.asarray(t.meta["tan_gamma_uncorrected"], float)
        elif g not in ("ip", "diamagnetic_flux"):
            raise ValueError(f"no measurement-set group for {g!r}")
        out[g] = ConstraintGroup(name=g, labels=list(t.labels), measured=meas, sigma=sig, valid=ok, weight=wt,
                                 geometry=geo, meta=meta)
    meta = {k: v for k, v in st.meta.items() if k in ("source", "file", "SERROR", "VBIT", "sigma_model_id",
                                                        "sigma_model_selection", "device_source")}
    o, F0 = discharge_orientation(st, f0)
    if o is not None:
        meta.update(discharge_orientation={"ip_sign": o.sign_ip, "bt_sign": o.sign_bt}, F0=F0)
    return MeasurementSet(machine=str(machine), time=float(st.time), time_window=float(st.time_window), groups=out,
                          meta=meta)


# =====================================================================================================
# Channel tables -> the solver's reconstruction constraints
# =====================================================================================================
def to_constraints(slice_tables, coil_index=None, *, probe_n_avg=None, point_probes=False, mse_E_R=None,
                   unused="skip", missing_coils="refuse", fit_unfitted_coils=False, fitted_reference=False, f0=None):
    '''Constraint objects of ``TokaMaker.reconstruction`` from :class:`SliceTables`.

    The fit weight is folded into the error (``err = sigma / weight``).  Flux loops become ``fluxLoop_con`` on the
    solver's ``2 pi psi`` [Wb]: the ABSOLUTE flux ``(2 pi / flux_scale) (measured + absolute_offset)``; an
    undetermined storage form is refused, and so is a reference flux that EFIT fitted (``FITSIREF``) unless
    ``fitted_reference=True``.  Probes are ``Mirnov_con`` with normal ``(cos AMP2, 0, sin AMP2)``, finite length
    (``SMP2``, ``n_avg`` = ``probe_n_avg`` or the description's ``NSMP2``) unless ``point_probes``.  Coil currents
    are ``coil_current_con`` [A per turn] on ``coil_index[name]`` (e.g. ``{k: v['id'] for k, v in
    mygs.coil_sets.items()}``); only coils whose role is ``"fitted"`` are active (``use=True``): ``"held"`` and
    ``"free"`` coils are added with ``use=False`` unless ``fit_unfitted_coils=True``; a coil the mesh does not have
    raises unless ``missing_coils="skip"``.  MSE chords are ``MSE_con`` (``quantity='tan'``): E_r-corrected data
    take ``E_R = 0`` and refuse a supplied ``mse_E_R``; uncorrected data need ``mse_E_R`` (one value per chord
    [V/m], zeros allowed and recorded).

    The solver reconstructs with a positive plasma current.  A discharge with ``Ip < 0`` (the sign of the first valid
    Ip sample) is given as its mirror image, with the kinetic fit's maps (``kinetic.orientation``): the plasma current
    as ``|Ip|`` (a sample of the other direction is refused), flux-loop fluxes, probe fields and coil currents times
    ``sign(Ip)``; the diamagnetic flux is signed with the toroidal field and is not changed.  For ``Ip > 0`` every
    value is copied exactly.  MSE constraints of a discharge with ``Ip < 0`` are refused: the solver's MSE constraint
    has no orientation setting, and the mirror of a chord whose coefficients mix poloidal and toroidal field is not a
    sign change of the angle.  The record holds the orientation and the signed ``F0`` (``f0``, or ``BTOR x RCENTR``
    of the k-file) to set the toroidal field of the solve with.

    @param unused ``"skip"`` (default) drops invalid channels; ``"keep"`` adds those with a finite value and
    uncertainty as ``use=False`` constraints
    @result ``{"constraints": {group: [objects]}, "labels": {group: [labels]}, "skipped": {group: [labels]},
    "record": {...}}``
    '''
    from OpenFUSIONToolkit.TokaMaker.reconstruction import (Ip_con, MSE_con, Mirnov_con, coil_current_con,
                                                           dFlux_con, fluxLoop_con)
    if unused not in ("skip", "keep"):
        raise ValueError("unused must be 'skip' or 'keep'")
    if missing_coils not in ("refuse", "skip"):
        raise ValueError("missing_coils must be 'refuse' or 'skip'")
    from OpenFUSIONToolkit.TokaMaker.kinetic import orientation as ori
    cons, labs, skipped = {}, {}, {}
    rec = {"error": "sigma / EFIT fit weight", "probe_model": None, "probe_n_avg": None, "mse_E_R": None,
           "coils_active": "fitted" + (", held and free (fit_unfitted_coils)" if fit_unfitted_coils else " only")}
    o, F0 = discharge_orientation(slice_tables, f0)
    if o is None and "ip" in slice_tables.tables:
        # no F0: the current direction alone sets every map here (the toroidal field's sign is not used)
        t = slice_tables.tables["ip"]
        meas = np.asarray(t.measured, float).reshape(-1)
        ok = np.nonzero(np.asarray(t.valid, bool).reshape(-1) & np.isfinite(meas))[0]
        if ok.size:
            o = ori.Orientation.from_values(meas[ok[0]], 1.0, source="measured Ip (first valid sample); F0 not "
                                                                        "stated: the field direction is not recorded")
    if o is None:
        o = ori.Orientation(1.0, 1.0, source="no valid Ip sample: values as in the file")
    rec["orientation"] = dict(o.record(), F0=F0)
    if F0 is None:
        rec["orientation"]["discharge"]["bt_sign"] = None
        rec["orientation"]["helicity"] = None
    if not o.is_identity and "mse" in slice_tables.tables:
        raise ValueError("MSE constraints of a discharge with Ip < 0: the solver's MSE constraint has no orientation "
                         "setting (build the tables without the 'mse' group, or use the kinetic fit)")
    er = None
    if "mse" in slice_tables.tables:
        t = slice_tables.tables["mse"]
        corrected = t.meta.get("er_corrected")
        if corrected is None:
            raise ValueError("MSE table does not state er_corrected")
        if corrected and mse_E_R is not None:
            raise ValueError("MSE data are E_r-corrected and mse_E_R was supplied: E_r would be counted twice")
        if not corrected:
            if mse_E_R is None:
                raise ValueError("MSE data are not E_r-corrected: supply mse_E_R (one value per chord [V/m]; "
                                 "zeros state E_R = 0)")
            er = np.asarray(mse_E_R, float).ravel()
            if er.size != len(t.labels) or not np.all(np.isfinite(er)):
                raise ValueError(f"mse_E_R needs {len(t.labels)} finite values")
            rec["mse_E_R"] = "caller (data not E_r-corrected)"
        else:
            er = np.zeros(len(t.labels))
            rec["mse_E_R"] = "0 (data E_r-corrected)"
    for g, t in slice_tables.tables.items():
        cons[g], labs[g], skipped[g] = [], [], []
        if g == "flux_loop":
            if t.meta.get("coils_form") not in ("relative", "absolute"):
                raise ValueError(f"flux loops: storage form {t.meta.get('coils_form')!r}: the absolute flux is "
                                 "not defined (state flux_storage)")
            if t.meta.get("reference_convention") == "fitted" and not fitted_reference:
                raise ValueError("flux loops: the reference flux is EFIT's fitted value (FITSIREF); pass "
                                 "fitted_reference=True to use it as measured")
            f = TWO_PI / float(t.meta["flux_scale"])
            val = ori.to_solve_frame(f * (t.measured + float(t.meta["absolute_offset"])), o)
        if g == "bpol_probe":
            if point_probes:
                n_avg = None
            else:
                n_avg = probe_n_avg if probe_n_avg is not None else t.meta.get("probe_n_avg")
                if n_avg is None:
                    raise ValueError("finite-length probes need probe_n_avg: the description states no NSMP2 "
                                     "(pass probe_n_avg=... or point_probes=True)")
            rec.update(probe_model="point" if n_avg is None else "finite length", probe_n_avg=n_avg)
        roles = t.meta.get("coil_roles", {}) if g == "pf_current" else {}
        for i, lab in enumerate(t.labels):
            ok = bool(t.valid[i]) and t.weight[i] > 0
            if g == "pf_current" and roles.get(lab) != "fitted" and not fit_unfitted_coils:
                ok = False
            if not ok and not (np.isfinite(t.measured[i]) and np.isfinite(t.sigma[i]) and t.sigma[i] > 0
                               and (unused == "keep" or (g == "pf_current" and bool(t.valid[i])))):
                skipped[g].append(lab)
                continue
            err = float(t.sigma[i] / t.weight[i]) if t.weight[i] > 0 else float(t.sigma[i])
            if g == "flux_loop":
                c = fluxLoop_con(loc=[t.geometry["r"][i], t.geometry["z"][i]], val=float(val[i]), err=abs(f) * err,
                                 use=ok)
            elif g == "bpol_probe":
                a = np.deg2rad(t.geometry["angle_deg"][i])
                kw = {} if n_avg is None else {"length": float(t.geometry["length"][i]), "n_avg": int(n_avg)}
                c = Mirnov_con(loc=[t.geometry["r"][i], t.geometry["z"][i]], norm=[np.cos(a), 0.0, np.sin(a)],
                               val=ori.to_solve_frame(float(t.measured[i]), o), err=err, use=ok, **kw)
            elif g == "ip":
                c = Ip_con(val=ori.ip_to_solve_frame(float(t.measured[i]), o), err=err, use=ok)
            elif g == "diamagnetic_flux":
                c = dFlux_con(val=float(t.measured[i]), err=err, use=ok)
            elif g == "pf_current":
                if coil_index is None or lab not in coil_index:
                    if missing_coils == "skip":
                        skipped[g].append(lab)
                        continue
                    raise ValueError(f"coil {lab!r} has no index in coil_index (pass missing_coils='skip' to drop it)")
                c = coil_current_con(ind=int(coil_index[lab]), val=ori.to_solve_frame(float(t.measured[i]), o), err=err,
                                     use=ok)
            elif g == "mse":
                c = MSE_con(loc=[float(t.geometry["r"][i]), float(t.geometry["z"][i])],
                            coefs=t.geometry["coefficients"][i], val=float(t.measured[i]), err=err, quantity="tan",
                            E_R=float(er[i]), use=ok)
            else:
                raise ValueError(f"no solver constraint for group {g!r}")
            cons[g].append(c)
            labs[g].append(lab)
    return {"constraints": cons, "labels": labs, "skipped": skipped, "record": rec}


# =====================================================================================================
# Stored transport-code run -> current-model sources
# =====================================================================================================
#: Units accepted for the stored time base (factor to s); anything else is refused.
TC_TIME_UNITS = {"ms": 1e-3, "msec": 1e-3, "s": 1.0, "sec": 1.0}
#: Units accepted per stored point (factor to Pa, A/m^2, m); anything else, or no units, is refused.
TC_DATA_UNITS = {
    "EQU:PRESS_BEAM": {"pa": 1.0, "n/m^2": 1.0, "n/m**2": 1.0, "kpa": 1e3},
    "HCD:J_CD": {"a/m^2": 1.0, "a/m**2": 1.0, "a/cm^2": 1e4, "a/cm**2": 1e4, "ma/m^2": 1e6, "ma/m**2": 1e6},
    "NBI:J_NBCD": {"a/m^2": 1.0, "a/m**2": 1.0, "a/cm^2": 1e4, "a/cm**2": 1e4, "ma/m^2": 1e6, "ma/m**2": 1e6},
    "EQU:RMAJ0": {"m": 1.0, "cm": 1e-2},
}


def transport_code_coverage(times, t, max_gap_s):
    '''Whether a stored transport-code time grid ``times`` [s] covers the slice time ``t`` [s]: a stored time, or the
    two stored times around ``t`` at most ``max_gap_s`` apart (linear in time between them).  No extrapolation.'''
    times = np.asarray(times, float)
    if t < times[0] - 1e-9 or t > times[-1] + 1e-9:
        return {"covered": False, "reason": f"t outside {times[0]:.4f}-{times[-1]:.4f} s"}
    j = np.flatnonzero(np.abs(times - t) < 1e-9)
    if j.size:
        return {"covered": True, "bracket": [int(j[0])] * 2, "weight": 0.0, "gap_s": 0.0, "rule": "stored time"}
    k = int(np.clip(np.searchsorted(times, t) - 1, 0, times.size - 2))
    gap = float(times[k + 1] - times[k])
    if gap > max_gap_s + 1e-12:
        return {"covered": False, "reason": f"stored times {gap:.4f} s apart > {max_gap_s:g} s"}
    return {"covered": True, "bracket": [k, k + 1], "weight": float((t - times[k]) / gap), "gap_s": gap,
            "rule": f"linear between stored times at most {max_gap_s:g} s apart"}


def transport_code_values(pulled, tree, t, max_gap_s, points=("EQU:PRESS_BEAM", "HCD:J_CD", "EQU:RMAJ0")):
    '''Values of stored transport-code points at ``t`` [s] from a :func:`load_pull` dict, in Pa, A/m^2 and m.

    Time is the node's ``dim0`` in its stored units (:data:`TC_TIME_UNITS`) on the LAST axis of its data; the data
    are converted from their stored units (:data:`TC_DATA_UNITS`); missing or unknown units are refused, as is a
    missing point.  Every point must share the first point's time grid; ``max_gap_s`` [s] (no default) is the
    largest spacing of the two stored times around ``t``.'''
    def node(p):
        rec = pulled.get((tree, f"\\{tree}::TOP.{p}"))
        if rec is None or "error" in rec or "data" not in rec or "dim0" not in rec:
            raise ValueError(f"transport-code point {p} not in the pulled data"
                             + (f" ({rec['error']})" if rec and "error" in rec else ""))
        tu = str(rec.get("dim0_units", "")).strip().lower()
        if tu not in TC_TIME_UNITS:
            raise ValueError(f"transport-code point {p}: time units {rec.get('dim0_units')!r} not one of "
                             f"{sorted(TC_TIME_UNITS)}: refused")
        du = str(rec.get("units", "")).strip().lower().replace(" ", "")
        table = TC_DATA_UNITS.get(p)
        if table is None or du not in table:
            raise ValueError(f"transport-code point {p}: units {rec.get('units')!r} not known here: refused")
        d, tp = np.asarray(rec["data"], float) * table[du], np.asarray(rec["dim0"], float) * TC_TIME_UNITS[tu]
        if d.shape[-1] != tp.size:
            raise ValueError(f"transport-code point {p}: last data axis {d.shape} does not match its time axis")
        return d, tp
    d0, t0 = node(points[0])
    cov = transport_code_coverage(t0, t, max_gap_s)
    if not cov["covered"]:
        raise ValueError(f"transport-code run does not cover t = {t} s: {cov['reason']}")
    out = {}
    for p in points:
        d, tp = node(p)
        if tp.shape != t0.shape or not np.allclose(tp, t0, rtol=0.0, atol=1e-9):
            raise ValueError(f"transport-code point {p} is on another time grid than {points[0]}")
        k0, k1 = cov["bracket"]
        w = cov["weight"]
        out[p] = (1 - w) * d[..., k0] + w * d[..., k1]
    return out, cov


def transport_code_sources(pulled, tree, t, rho, max_gap_s, ec_supplied_separately=False):
    '''``kinetic.current_model.SourceProfiles`` from a stored transport-code run at ``t`` [s] on ``rho``.

    ``rho``: the rho_tor,norm grid of the stored profiles (the caller's statement; its length must match).
    Fast-ion pressure ``EQU:PRESS_BEAM`` and the driven current ``HCD:J_CD`` (total), or ``NBI:J_NBCD`` (beam only)
    when an electron-cyclotron current is supplied to the fit separately (the caller's statement, not checked);
    ``EQU:RMAJ0`` is the reference radius.  The stored driven current is taken in the form ``<J_phi R0/R>``: the
    caller confirms that the stored run uses it (not checked here).  A negative pressure is refused.  The profiles
    stay on the transport code's own rho_tor,norm and are placed by the fit's rho_tor,norm in every pass.'''
    from OpenFUSIONToolkit.TokaMaker.kinetic.current_model import SourceProfiles
    cd = "NBI:J_NBCD" if ec_supplied_separately else "HCD:J_CD"
    v, cov = transport_code_values(pulled, tree, t, max_gap_s, points=("EQU:PRESS_BEAM", cd, "EQU:RMAJ0"))
    pb = np.asarray(v["EQU:PRESS_BEAM"], float)
    rho = np.asarray(rho, float)
    if pb.shape != rho.shape or np.asarray(v[cd]).shape != rho.shape:
        raise ValueError(f"rho has {rho.size} points; the stored profiles have {pb.size}")
    if np.any(pb < 0):
        raise ValueError("EQU:PRESS_BEAM < 0: refused (no clipping)")
    sp = SourceProfiles(rho, p_fast=pb, jtor_r0_cd=np.asarray(v[cd], float),
                        r0_cd=float(np.asarray(v["EQU:RMAJ0"]).ravel()[0]), coordinate="rho_tor_norm",
                        convention={"jtor_r0_cd": f"stored transport-code {cd}, taken as <J_phi R0/R>",
                                    "p_fast": "stored transport-code EQU:PRESS_BEAM (isotropic equivalent)"},
                        source=f"stored transport-code run at {t} s ({cov['rule']})")
    return sp, cov
