#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! One-call kinetic reconstruction of one DIII-D slice: fetch, then fit

Three calls on top of the lower-level calls of this package, which they compose and do not change:

* :func:`fetch_kinetic` -- everything a kinetic fit of the validated route takes from the facility, fetched into the
  one discharge file of the discharge (:func:`.fetch.fetch_discharge` with the EFIT run's magnetics, MSE, g-file
  block and averaging window, the beam nodes and the machine description), plus a k-file of the EFIT run at every
  slice time: copied from paths the caller names (``kfiles=``), or generated on the login host from the run's own
  snap namelist (:func:`compose_kfile_generation`);
* :func:`fit_kinetic_slice` -- from the discharge file and a slice time to the fit result, its record and the fit's
  g-file, with the stated defaults of :data:`.kinetic_defaults.KINETIC_DEFAULTS` (every one replaceable by a keyword
  of the same name) and ``setup_only=True`` to stop before the first solve with the assembled inputs;
* :func:`kinetic_case` -- the paths of a case directory (no logic).

What the caller supplies (none has a default): the mesh (``mesh=``; a pedestal-resolving mesh), the IDA-lite profile
file of the discharge (``ida_lite=``) and the IMAS ``nbi`` description of its beam lines (``beam_description=``).

Refusals are named exceptions whose message says what to supply: :class:`KineticInputMissing`,
:class:`KineticOverrideRefused`, :class:`PlasmaCurrentDirectionRefused`, :class:`SolverOutputBuffered` (all
:class:`KineticFitRefused`, a ``ValueError``) and, in the fetch, :class:`KfileGenerationError` (a
:class:`.fetch.FetchError`).  The lower-level refusals (``ZeffSourceRefused``, ``TiCoverageRefused``,
:class:`.profiles.IdaLiteNotCovered`, :class:`.profiles.BeamSplitOutsideWindow`, ...) pass through unchanged; with
``on_refusal="record"`` every ``ValueError`` is returned as the status ``"refused_inputs"`` with its class and
message.

Sign handling.  The plasma current must be positive (along +phi) for now: a slice whose measured plasma current is
negative is refused (:class:`PlasmaCurrentDirectionRefused`), because the EFIT run's g-file is read with the COCOS
index of :data:`.kinetic_defaults.KINETIC_DEFAULTS` (``gfile_cocos = 1``), which is right for a positive current only
(for a negative current the poloidal field of the g-file geometry, used by the MSE E_r step, would have the wrong
sign).  Both directions of the toroidal field are taken.  Everything else that depends on a direction is read from
the discharge's own data: the beams' direction from the measured plasma current, ``F0`` from the EFIT run.
'''
import dataclasses
import hashlib
import json
import os
import posixpath
import re
import shlex
import tempfile
import traceback
import warnings
from dataclasses import dataclass
from typing import Optional

import numpy as np

from . import shot_file as sf
from .fetch import FetchError, FetchPlan, _plain, _ssh, compose_copy, fetch_discharge, run_command, run_fetch
from .kinetic_defaults import KINETIC_DEFAULTS, KINETIC_DEFAULTS_VERSION


# =====================================================================================================
# Refusals
# =====================================================================================================
class KineticFitRefused(ValueError):
    '''A refusal of :func:`fetch_kinetic` or :func:`fit_kinetic_slice`; the message says what to supply.'''


class KineticInputMissing(KineticFitRefused):
    '''An input the kinetic fit needs is not given or not in the discharge file.'''


class KineticOverrideRefused(KineticFitRefused):
    '''An override that is not a key of :data:`.kinetic_defaults.KINETIC_DEFAULTS`, or a value this front end does
    not take.'''


class PlasmaCurrentDirectionRefused(KineticFitRefused):
    '''The slice's measured plasma current is negative: not supported yet (module docstring, "Sign handling").'''


class SolverOutputBuffered(KineticFitRefused):
    '''``GFORTRAN_UNBUFFERED_PRECONNECTED`` was not set before Python started: the fit record would lack the
    vertical stability coil current and the residual history, which are read from the solver's printed output.'''


class KfileGenerationError(FetchError):
    '''The k-file generation on the login host gave no k-file (for example EFIT rejected the stored snap namelist);
    everything else the fetch stored is kept.'''


# =====================================================================================================
# k-file generation on the login host
# =====================================================================================================
#: The EFIT environment of the k-file generation (options of :func:`fetch_kinetic`; the facility's documented
#: values, any of which the caller may replace): the commands that load EFIT, the executable and its grid size.
EFIT_SETUP_DEFAULT = (("module", "purge"), ("module", "load", "efit/gnu_ser"))
EFIT_EXECUTABLE_DEFAULT = "efit"
EFIT_GRID_DEFAULT = 65
#: EFIT's own MSE E_r correction in the generated k-files: ``mse_usecer`` 0 (off, the default) or 1, and the
#: profile tree EFIT then reads E_r from, ``mse_certree`` (0 CERQUICK, 1 CERAUTO, 2 CERFIT, 3 CERNEUR).
MSE_USECER_DEFAULT = 0
MSE_CERTREE_DEFAULT = 1
#: The switches the generation sets in the snap namelist (any line setting one of them is removed first).
SNAP_SWITCHES = ("mse_usecer", "mse_certree", "mse_use_cer330", "mse_use_cer210", "write_kfile")
#: EFIT input mode 5: k-files from the snap namelist, no equilibrium solve.  The two zeros that follow the mode
#: and the time step of a one-time run are those of the facility's own scripted call; with one time the step is
#: not used.
_EFIT_MODE5_STDIN = "5\\n0\\n0\\n%s\\n%s\\n%s\\n%s\\n"
_ONE_TIME_STEP_MS = 20

# The snap edit, run on the login host (and by the tests here): the run's snap namelist with ``write_kfile`` on and
# the MSE E_r switches set, inserted before the namelist's closing '/'.
_SNAP_EDIT = r'''
def edit_snap(s, usecer, certree):
    if "&efitin" not in s.lower():
        raise SystemExit("snap namelist: no &efitin group: %r" % s[:120])
    s = re.sub(r"(?im)^\s*(mse_usecer|mse_certree|mse_use_cer330|mse_use_cer210|write_kfile)\s*=.*\n", "", s)
    add = (" write_kfile = .true.\n mse_usecer = %d\n mse_certree = %d\n mse_use_cer330 = 0\n"
           " mse_use_cer210 = 0\n" % (usecer, certree))
    i = s.rfind("/")
    if i < 0:
        raise SystemExit("snap namelist: no closing '/'")
    return s[:i] + add + s[i:]
'''

# The snap step, run on the login host with the user's Python and MDSplus.  argv: server, tree, discharge, output
# file, mse_usecer, mse_certree.  Reads one node; writes the output file only.
_REMOTE_SNAP = "import re, sys\nimport numpy as np\nimport MDSplus\n" + _SNAP_EDIT + r'''
server, tree, discharge, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
usecer, certree = int(sys.argv[5]), int(sys.argv[6])
conn = MDSplus.Connection(server)
conn.openTree(tree, discharge)
v = conn.get("\\%s::TOP.NAMELIST" % tree).data()
if isinstance(v, np.ndarray) and v.ndim > 0:
    v = "\n".join(x.decode() if isinstance(x, bytes) else str(x) for x in v.ravel())
s = v.decode() if isinstance(v, bytes) else str(v)
with open(out, "w") as fh:
    fh.write(edit_snap(s, usecer, certree))
print("SNAP_DONE")
'''


def edit_snap_namelist(text, mse_usecer=MSE_USECER_DEFAULT, mse_certree=MSE_CERTREE_DEFAULT):
    '''The snap namelist ``text`` of an EFIT run as the k-file generation writes it: every line that sets one of
    :data:`SNAP_SWITCHES` removed, then ``write_kfile = .true.``, ``mse_usecer``, ``mse_certree``,
    ``mse_use_cer330 = 0`` and ``mse_use_cer210 = 0`` inserted before the closing ``/`` (the same code runs on the
    login host).  Refused (``SystemExit``) without an ``&efitin`` group or a closing ``/``.'''
    ns = {"re": re}
    exec(_SNAP_EDIT, ns)
    return ns["edit_snap"](str(text), int(mse_usecer), int(mse_certree))


def kfile_name(discharge, t_ms):
    '''EFIT's name of the k-file of ``discharge`` at ``t_ms`` [ms, whole]: ``k<discharge, 6 digits>.<t, 5 digits>``'''
    return f"k{int(discharge):06d}.{int(t_ms):05d}"


def _whole_ms(times):
    out = []
    for t in times:
        t = float(t)
        ms = int(round(t * 1e3))
        if not np.isfinite(t) or ms < 0 or ms > 99999 or abs(t * 1e3 - ms) > 1e-6:
            raise ValueError(f"k-file generation: slice time {t!r} s is not a whole number of milliseconds in "
                             "0 .. 99999 ms (EFIT names its k-files by whole milliseconds): pass kfiles=[...] for it")
        out.append(ms)
    return out


def compose_kfile_generation(discharge, times, *, efit_tree, host, server, scratch_dir, local_dir, efit_support_dir,
                             control_path=None, setup=(), python="python3", allow_new_login=False,
                             efit_setup=EFIT_SETUP_DEFAULT, efit_executable=EFIT_EXECUTABLE_DEFAULT,
                             efit_grid=EFIT_GRID_DEFAULT, mse_usecer=MSE_USECER_DEFAULT,
                             mse_certree=MSE_CERTREE_DEFAULT, timeout_s=600):
    '''Commands that generate the k-files of ``efit_tree`` at ``times`` [s] on the user's login host and copy them
    back; composed, never run here.

    One remote command ``generate`` (in a new directory of its own under ``scratch_dir``): the run's snap namelist
    ``\\<efit_tree>::TOP.NAMELIST`` read with the user's Python and MDSplus (``setup``, ``python``, ``server``, as the
    pull of :func:`.fetch.fetch_discharge`), edited (:func:`edit_snap_namelist`) and written as ``efit_snap.dat``;
    then, with EFIT's environment (``efit_setup``, ``link_efit = efit_support_dir``), EFIT in input mode 5 (k-files
    from the snap namelist, no solve) once per time, each with its own log; a time for which EFIT wrote no k-file
    stops the command with return code 3 and the end of that log on the standard error.  Then one ``copy`` per
    k-file (:func:`.fetch.compose_copy`) and one ``remove_scratch`` (``rm -rf`` of that directory, and nothing
    else).  Each is preceded by the check of the user's connection unless ``allow_new_login``.

    @param times Slice times [s], whole milliseconds (EFIT names its k-files by whole milliseconds)
    @param efit_support_dir EFIT's machine support directory on the login host (``link_efit``; required, no default)
    @result ``{"generate": FetchPlan, "copies": [FetchPlan], "cleanup": FetchPlan, "remote_dir", "kfiles": {t_ms:
    remote path}, "snap": remote path}``
    '''
    discharge = int(discharge)
    tree = sf._name(efit_tree, "efit_tree")
    t_ms = _whole_ms(times)
    if not t_ms:
        raise ValueError("compose_kfile_generation: no slice time")
    remote, check = _ssh(host, control_path, allow_new_login)
    server, python, scratch_dir = _plain("server", server), _plain("python", python), _plain("scratch_dir", scratch_dir)
    if not scratch_dir.startswith("/") or ".." in scratch_dir.split("/"):
        raise ValueError("compose_kfile_generation: scratch_dir must be an absolute path without '..'")
    support = _plain("efit_support_dir", efit_support_dir)
    exe = _plain("efit_executable", efit_executable)
    if isinstance(setup, str) or any(isinstance(c, str) or not c for c in setup):
        raise ValueError("compose_kfile_generation: setup is a list of argument vectors (lists of words)")
    if isinstance(efit_setup, str) or any(isinstance(c, str) or not c for c in efit_setup):
        raise ValueError("compose_kfile_generation: efit_setup is a list of argument vectors (lists of words)")
    setup = [[_plain("setup word", w) for w in c] for c in setup]
    efit_setup = [[_plain("efit_setup word", w) for w in c] for c in efit_setup]
    if int(mse_usecer) not in (0, 1) or int(mse_certree) not in (0, 1, 2, 3):
        raise ValueError("compose_kfile_generation: mse_usecer must be 0 or 1 and mse_certree 0, 1, 2 or 3")
    grid = int(efit_grid)
    key = hashlib.sha256(json.dumps([discharge, tree, t_ms, int(mse_usecer), int(mse_certree)]).encode()
                         ).hexdigest()[:16]
    rdir = posixpath.join(scratch_dir, f"d3d_kfile_{discharge}_{key}")
    q = shlex.quote
    snap = "efit_snap.dat"
    parts = [shlex.join(["mkdir", "-p", "--", rdir]), shlex.join(["cd", "--", rdir])] + [shlex.join(c) for c in setup]
    parts.append(shlex.join([python, "-c", _REMOTE_SNAP, server, tree, str(discharge), snap, str(int(mse_usecer)),
                             str(int(mse_certree))]))
    efit = [shlex.join(c) + " >/dev/null 2>&1" for c in efit_setup]
    efit.append("export link_efit=" + q(support))
    for ms in t_ms:
        kn, log = kfile_name(discharge, ms), f"efit_mode5_{ms:05d}.log"
        efit.append(f"printf {q(_EFIT_MODE5_STDIN)} {discharge} {ms} {_ONE_TIME_STEP_MS} 1 | OPENBLAS_NUM_THREADS=1 "
                    f"timeout {int(timeout_s)} {q(exe)} {grid} > {q(log)} 2>&1")
        efit.append(f"test -s {q(kn)} || {{ echo {q('EFIT mode 5 wrote no k-file ' + kn + '; end of its log:')} >&2 "
                    f"; tail -n 20 {q(log)} >&2 ; exit 3 ; }}")
    script = " && ".join(parts) + " && ( " + " ; ".join(efit) + " )"
    gen = [("generate", remote(shlex.join(["bash", "-l", "-c", script])), int(timeout_s) * len(t_ms) + 600, None)]
    clean = [("remove_scratch", remote(shlex.join(["rm", "-rf", "--", rdir])), 120, None)]
    if check is not None:
        gen, clean = [check] + gen, [check] + clean
    mode = "may open new connections (allow_new_login=True)" if allow_new_login else "existing connection only"
    kf = {ms: posixpath.join(rdir, kfile_name(discharge, ms)) for ms in t_ms}
    copies = [compose_copy(discharge, p, host=host, local_dir=local_dir, control_path=control_path,
                           allow_new_login=allow_new_login) for p in kf.values()]
    spec = [(tree, f"\\{tree}::TOP.NAMELIST")]
    return {"generate": FetchPlan(discharge=discharge, spec=spec, steps=gen, result=None, remote_file=rdir, mode=mode),
            "copies": copies,
            "cleanup": FetchPlan(discharge=discharge, spec=[], steps=clean, result=None, remote_file=rdir, mode=mode),
            "remote_dir": rdir, "kfiles": kf, "snap": posixpath.join(rdir, snap)}


# =====================================================================================================
# The fetch
# =====================================================================================================
#: Options :func:`fetch_kinetic` sets itself (not passed through to :func:`.fetch.fetch_discharge`).
_FETCH_SET = ("efit_tree", "mse", "equilibrium", "beam_tree", "kfiles", "kfile_source", "device", "times",
              "refetch", "dry_run", "execute")


def device_for_discharge(omas_root, discharge, probe_n_avg=None):
    '''The public OMAS machine description of the period a discharge belongs to: the numbered period directories of
    ``<omas_root>/machine_mappings/support_files/d3d`` (``omas_root``: the ``omas`` package directory), the largest
    period number not above the discharge, its ``mhdin_ods.json`` (:func:`.device.device_from_omas`).  The probe
    averaging count, which the description does not state, is ``probe_n_avg`` (default: the kinetic fit's
    ``diagnostics.PROBE_N_AVG_DEFAULT``).  ``(Device, record)``.'''
    from OpenFUSIONToolkit.TokaMaker.kinetic.diagnostics import PROBE_N_AVG_DEFAULT
    from .device import device_from_omas
    base = os.path.join(str(omas_root), "machine_mappings", "support_files", "d3d")
    if not os.path.isdir(base):
        raise KineticInputMissing(f"omas_root: {base} is not a directory: pass the omas package directory (the one "
                                  "holding machine_mappings), or device=")
    periods = sorted(int(d) for d in os.listdir(base) if d.isdigit() and os.path.isdir(os.path.join(base, d)))
    below = [p for p in periods if p <= int(discharge)]
    if not below:
        raise KineticInputMissing(f"omas_root: no period directory of {base} starts at or before discharge "
                                  f"{int(discharge)} (periods {periods}): pass device=")
    path = os.path.join(base, str(below[-1]), "mhdin_ods.json")
    if not os.path.isfile(path):
        raise KineticInputMissing(f"omas_root: {path} not found: pass device=")
    n = PROBE_N_AVG_DEFAULT if probe_n_avg is None else int(probe_n_avg)
    return device_from_omas(path, probe_n_avg=n), {"path": path, "period": below[-1], "probe_n_avg": n}


def _held_kfiles(path, discharge, source):
    '''``{name: time_s}`` of the k-files of ``source`` the discharge file holds'''
    if not os.path.isfile(path):
        return {}
    with sf._h5py().File(path, "r") as h5:
        sf.check_meta(h5, path, discharge)
        g = h5.get(f"efit/{source}/kfiles")
        if g is None:
            return {}
        return {k: float(v.attrs.get("time_s", np.nan)) for k, v in g.items() if v.attrs.get("kind") == "node"}


def _has_device(path, discharge):
    if not os.path.isfile(path):
        return False
    with sf._h5py().File(path, "r") as h5:
        sf.check_meta(h5, path, discharge)
        return "device" in h5


def fetch_kinetic(discharge, path, connection, *, times=None, beam_tree, efit_tree=None, device=None,
                  omas_root=None, kfiles=(), generate_kfile=True, efit_support_dir=None,
                  efit_setup=EFIT_SETUP_DEFAULT, efit_executable=EFIT_EXECUTABLE_DEFAULT, efit_grid=EFIT_GRID_DEFAULT,
                  mse_usecer=MSE_USECER_DEFAULT, mse_certree=MSE_CERTREE_DEFAULT, kfile_scratch_dir=None,
                  kfile_timeout_s=600, refetch=False, dry_run=False, execute=run_command, **more):
    '''Fetch everything a kinetic fit of one or more slices takes from the facility into the discharge file
    ``path`` (created when absent, added to when present; what it already holds is not fetched again).

    One call of :func:`.fetch.fetch_discharge` with the EFIT run's magnetics (with its averaging window ``TAVEM``
    and reference flux), MSE (``mse=True``) and g-file block (``equilibrium=True``), the beam nodes of
    ``beam_tree``, the machine description and any further option in ``more`` (``extra=``, ``profile_tree=``, ...).
    Then a k-file of the EFIT run at every slice time, by one of two routes:

    * ``kfiles=[absolute paths on the login host]``: copied (they take precedence: nothing is generated);
    * otherwise, with ``generate_kfile=True`` (default): generated on the login host from the run's own snap
      namelist (:func:`compose_kfile_generation`: EFIT input mode 5, k-files only, no solve; EFIT's own MSE E_r
      correction ``mse_usecer`` off by default), copied into the file (``/efit/<efit_tree>/kfiles/<name>``) and the
      generation's directory removed.  A time whose k-file the file already holds is not generated again.  A
      generation that gives no k-file (EFIT rejected the stored snap namelist, for example a switch this EFIT build
      does not know) raises :class:`KfileGenerationError` after recording it, with the end of EFIT's log; the
      directory is then kept for inspection and named in the message.

    @param discharge Discharge number
    @param path The discharge file
    @param connection :class:`.fetch.Connection` (the user's open connection; its ``setup``, ``python`` and
    ``server`` also serve the snap step of the generation, and its ``scratch_dir`` holds the generation's directory
    unless ``kfile_scratch_dir``)
    @param times Slice times [s]: checked against the fetched time bases, and the times of the generated k-files
    (required to generate)
    @param beam_tree The beam tree (required)
    @param efit_tree EFIT tree (default ``KINETIC_DEFAULTS["efit_tree"]``)
    @param device Machine description (:class:`.device.Device` or the path of an ``mhdin.dat``), or ``omas_root``
    (the ``omas`` package directory: the public description of the discharge's period, :func:`device_for_discharge`);
    refused when neither is given and the file holds none
    @param kfiles Absolute paths of k-files on the login host (take precedence over the generation)
    @param generate_kfile Generate the k-files when ``kfiles`` is empty (default True)
    @param efit_support_dir EFIT's machine support directory on the login host (``link_efit``); required to generate
    @param efit_setup, efit_executable, efit_grid EFIT's environment, executable and grid size on the login host
    (:data:`EFIT_SETUP_DEFAULT`, :data:`EFIT_EXECUTABLE_DEFAULT`, :data:`EFIT_GRID_DEFAULT`)
    @param mse_usecer, mse_certree EFIT's own MSE E_r switches in the generated k-files (default off,
    :data:`MSE_USECER_DEFAULT`)
    @param kfile_scratch_dir Absolute directory on the login host for the generation (default: the connection's)
    @param kfile_timeout_s Timeout of one EFIT run [s]
    @param dry_run Return every command; run nothing, write nothing
    @param execute As :func:`.fetch.fetch_discharge`
    @result The report of :func:`.fetch.fetch_discharge` with ``"kfile_route"`` (``"supplied"``, ``"generated"``,
    ``"in file"``) and, when generating, ``"kfile_generation"`` (the commands and the k-files stored)
    '''
    from .fetch import Connection
    discharge = int(discharge)
    path = str(path)
    if not isinstance(connection, Connection):
        raise ValueError("connection must be a Connection(host=..., server=..., scratch_dir=..., control_path=...)")
    bad = sorted(set(more) & set(_FETCH_SET))
    if bad:
        raise KineticOverrideRefused(f"fetch_kinetic sets {bad} itself; pass them by their own keyword")
    tree = sf._name(efit_tree or KINETIC_DEFAULTS["efit_tree"]["value"], "efit_tree")
    sf._name(beam_tree, "beam_tree")
    kfiles = [str(k) for k in kfiles]
    dev_rec = None
    if device is None and omas_root is not None:
        device, dev_rec = device_for_discharge(omas_root, discharge)
    elif device is not None and omas_root is not None:
        raise KineticOverrideRefused("give device= or omas_root=, not both")
    if device is None and not _has_device(path, discharge):
        raise KineticInputMissing("no machine description: pass device= (a Device or an mhdin.dat path) or "
                                  "omas_root= (the omas package directory: the public description of the period)")
    gen_ms = []
    if not kfiles:
        held = _held_kfiles(path, discharge, tree)
        if generate_kfile:
            if not times:
                raise KineticInputMissing("k-file generation needs the slice times: pass times=[...] [s] (or "
                                          "kfiles=[...], the k-files' paths on the login host)")
            if efit_support_dir is None:
                raise KineticInputMissing(
                    "k-file generation needs EFIT's machine support directory on the login host: pass "
                    "efit_support_dir='<directory>' (EFIT's link_efit), or kfiles=[...] (the k-files' paths on the "
                    "login host), or generate_kfile=False with ip_sigma / e_coil_sigma stated in the fit")
            all_ms = _whole_ms(times)
            have = {round(ts * 1e3) for ts in held.values() if np.isfinite(ts)}
            gen_ms = [ms for ms in all_ms if refetch or ms not in have]
        elif not held:
            raise KineticInputMissing(
                "no k-file: the fit's default uncertainty rules (ip_sigma='kfile', e_coil_sigma='kfile') take the "
                "constants of a k-file of the discharge: pass kfiles=[...] (paths on the login host) or "
                "generate_kfile=True with efit_support_dir=..., or use fetch_discharge directly")
    report = fetch_discharge(discharge, path, connection, efit_tree=tree, mse=True, equilibrium=True,
                             beam_tree=beam_tree, kfiles=kfiles, device=device, times=times, refetch=refetch,
                             dry_run=dry_run, execute=execute, **more)
    if dev_rec is not None:
        report["device_from_omas"] = dev_rec
    report["kfile_route"] = "supplied" if kfiles else ("generated" if gen_ms else "in file")
    if not gen_ms:
        return report
    kw = connection.compose_kwargs()
    local_dir = path + ".transfer"
    plans = compose_kfile_generation(
        discharge, [ms * 1e-3 for ms in gen_ms], efit_tree=tree, host=kw["host"], server=kw["server"],
        scratch_dir=kfile_scratch_dir or kw["scratch_dir"], local_dir=local_dir, efit_support_dir=efit_support_dir,
        control_path=kw["control_path"], setup=kw["setup"], python=kw["python"],
        allow_new_login=kw["allow_new_login"], efit_setup=efit_setup, efit_executable=efit_executable,
        efit_grid=efit_grid, mse_usecer=mse_usecer, mse_certree=mse_certree, timeout_s=kfile_timeout_s)
    steps = [plans["generate"]] + plans["copies"] + [plans["cleanup"]]
    commands = [s[1] for p in steps for s in p.steps]
    gen = {"times_ms": gen_ms, "remote_dir": plans["remote_dir"], "commands": commands,
           "options": dict(efit_tree=tree, mse_usecer=int(mse_usecer), mse_certree=int(mse_certree),
                           efit_setup=[list(c) for c in efit_setup], efit_executable=efit_executable,
                           efit_grid=int(efit_grid), efit_support_dir=efit_support_dir,
                           snap_node=f"\\{tree}::TOP.NAMELIST")}
    report["kfile_generation"] = gen
    report["commands"] = list(report["commands"]) + commands
    if dry_run:
        report["items"]["kfiles"] = {"source": tree, "status": "would generate",
                                     "fetch": [kfile_name(discharge, ms) for ms in gen_ms]}
        return report
    request = {"discharge": discharge, "options": dict(gen["options"], times_ms=gen_ms, kfile_route="generated"),
               "connection": dict(kw, mode=connection.mode), "commands": commands, "started_utc": sf._now(),
               "items": {"kfiles": {"source": tree, "generate": [kfile_name(discharge, ms) for ms in gen_ms]}}}
    with sf.writing(path, discharge) as h5:
        req = sf.append_request(h5, request)
    stored = {}
    try:
        try:
            run_fetch(plans["generate"], execute)
        except FetchError as e:
            if e.returncode in (None, 255) or e.step != "generate":
                raise
            rejected = "Invalid line in namelist" in str(e)
            why = (f"EFIT (input mode 5) gave no k-file from the stored snap namelist of {tree}"
                   + (" (the namelist holds a line this EFIT build rejects: 'Invalid line in namelist')"
                      if rejected else "") + f": {e}")
            with sf.writing(path, discharge) as h5:
                sf.set_status(h5, "kfiles", tree, status="not available", reason=why, request=req,
                              missing_optional=[kfile_name(discharge, ms) for ms in gen_ms])
                sf.update_request(h5, req, outcome="k-file generation failed", finished_utc=sf._now())
            report["items"]["kfiles"] = {"source": tree, "status": "not available", "reason": why}
            raise KfileGenerationError(
                f"{why} -- the generation's directory {plans['remote_dir']} is kept on the login host for "
                "inspection (remove it yourself); everything else is stored in the discharge file. Pass "
                "kfiles=[<path of a k-file of this run on the login host>], or fetch again with "
                "generate_kfile=False and state ip_sigma / e_coil_sigma in the fit",
                step=e.step, returncode=e.returncode) from None
        for ms, plan in zip(gen_ms, plans["copies"]):
            local = run_fetch(plan, execute)
            try:
                stored[ms] = sf.add_kfile(path, discharge, local, source=tree, origin=plan.spec[0][1], request=req)
            finally:
                os.remove(local)
        run_fetch(plans["cleanup"], execute)
    finally:
        if os.path.isdir(local_dir) and not os.listdir(local_dir):
            os.rmdir(local_dir)
    with sf.writing(path, discharge) as h5:
        sf.set_status(h5, "kfiles", tree, status="fetched", reason="", request=req, missing_optional=[],
                      route="generated")
        sf.update_request(h5, req, outcome="done", finished_utc=sf._now())
    gen["stored"] = {str(ms): p for ms, p in stored.items()}
    report["items"]["kfiles"] = {"source": tree, "status": "fetched", "generated": sorted(
        posixpath.basename(p) for p in stored.values()), "in_file": len(_held_kfiles(path, discharge, tree))}
    return report


# =====================================================================================================
# Case directory
# =====================================================================================================
@dataclass(frozen=True)
class KineticCase:
    '''Paths of one discharge's case directory (:func:`kinetic_case`)'''
    root: str
    discharge: int

    @property
    def directory(self):
        return os.path.join(self.root, str(self.discharge))

    @property
    def discharge_file(self):
        return os.path.join(self.directory, "discharge.h5")

    def slice_dir(self, t):
        '''The directory of the slice at ``t`` [s]: ``t<ms, 5 digits>`` (created)'''
        d = os.path.join(self.directory, f"t{int(round(float(t) * 1e3)):05d}")
        os.makedirs(d, exist_ok=True)
        return d


def kinetic_case(root, discharge):
    '''A case directory ``<root>/<discharge>/`` (created): ``discharge.h5`` (the discharge file) and per slice
    ``t<ms>/`` with ``record.json``, ``fit.geqdsk`` (the fit's g-file) and ``efit.geqdsk`` (the EFIT run's g-file,
    the anchor).  Paths only.'''
    case = KineticCase(str(root), int(discharge))
    os.makedirs(case.directory, exist_ok=True)
    return case


# =====================================================================================================
# The fit
# =====================================================================================================
@dataclass
class KineticSliceFit:
    '''Result of :func:`fit_kinetic_slice`.

    ``status``: the fit's status, ``"setup_only"`` or ``"refused_inputs"``; ``record``: JSON-ready record;
    ``result``: the ``kinetic_slice_result`` (None when no fit ran); ``inputs``: everything assembled
    (``"kinetic_inputs"`` -- the output of :func:`.fit_inputs.kinetic_inputs` --, ``"kinetics"``, ``"sources"``,
    ``"beams"``, ``"slice_data"`` -- the ``kinetic_slice_data`` --, ``"machine"``, ``"reconstruction"`` -- the
    ``kinetic_reconstruction`` --, ...); ``gfile``: the fit's g-file or None; ``paths``: files written;
    ``mesh_check``: the record of the mesh check.'''
    status: str
    record: dict
    result: object = None
    inputs: dict = dataclasses.field(default_factory=dict)
    gfile: Optional[str] = None
    paths: dict = dataclasses.field(default_factory=dict)
    mesh_check: dict = dataclasses.field(default_factory=dict)


ON_REFUSAL = ("raise", "record")
WRITE_GFILE = ("converged", "always")
#: The beam model's ion species: the main ion deuterium (A 2, Z 1) and the impurity carbon (A 12, Z 6).
BEAM_MODEL_IONS = (("D", 2.0, 1.0), ("C", 12.0, 6.0))
#: The IDA-lite file's variables a kinetic fit reads.
_IDA_NODES = ("EDENSFIT", "ETEMPFIT", "ITEMPFIT", "ZDENSFIT")
_IDA_QUANTITIES = ("zeff", "q", "midplane_radius", "e_r", "dpsin_dr")
_IDA_RAW = ("ZDENSFIT", "ITEMPFIT")
_MERGED = ("zeff_thresholds", "beam_model")


def _sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def jsonable(o):
    '''``o`` with numpy values, dataclasses and tuples made JSON-ready (non-finite floats as None / "inf"; anything
    else not representable as its ``repr``)'''
    if isinstance(o, dict):
        return {str(k): jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return jsonable(o.tolist())
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        o = float(o)
    if isinstance(o, float) and not np.isfinite(o):
        return None if np.isnan(o) else ("inf" if o > 0 else "-inf")
    if dataclasses.is_dataclass(o) and not isinstance(o, type):
        try:
            return jsonable(dataclasses.asdict(o))
        except Exception:  # noqa: BLE001 -- not representable: its repr
            return repr(o)[:300]
    if isinstance(o, (str, int, float, bool)) or o is None:
        return o
    return repr(o)[:300]


def resolve_settings(overrides):
    '''The values of :data:`.kinetic_defaults.KINETIC_DEFAULTS` with ``overrides`` (keys of the defaults only;
    ``zeff_thresholds`` and ``beam_model`` are updated key by key, every other value replaced).  ``(values, record)``
    with the record of every override.'''
    unknown = sorted(set(overrides) - set(KINETIC_DEFAULTS))
    if unknown:
        raise KineticOverrideRefused(f"unknown override(s) {unknown}: an override names a key of KINETIC_DEFAULTS "
                                     f"({sorted(KINETIC_DEFAULTS)})")
    vals = {k: (dict(v["value"]) if isinstance(v["value"], dict) else v["value"]) for k, v in KINETIC_DEFAULTS.items()}
    for k, v in overrides.items():
        if k in _MERGED:
            if not isinstance(v, dict):
                raise KineticOverrideRefused(f"{k}: give a dict of the entries to replace")
            bad = sorted(set(v) - set(vals[k]))
            if bad:
                raise KineticOverrideRefused(f"{k}: unknown entries {bad} (known: {sorted(vals[k])})")
            vals[k].update(v)
        else:
            vals[k] = v
    return vals, {"defaults_version": KINETIC_DEFAULTS_VERSION, "overrides": jsonable(dict(overrides))}


def _mesh_resolution_check(mesh, anchor_boundary):
    '''STAGE 3 HOOK: the check that the mesh resolves the pedestal (element count across the edge band of the
    anchor equilibrium; refusing with a named exception) is not implemented yet.  It returns a record that says so;
    the record keeps the mesh file's SHA-256.  Not a statement that the mesh resolves the pedestal.'''
    return {"checked": False, "reason": "the pedestal-resolution check of the mesh is not implemented yet",
            "mesh_sha256": _sha256(mesh), "n_anchor_points": int(np.asarray(anchor_boundary).shape[0])}


def _efit_tree(data, tree):
    have = sorted((data.get("efit") or {}).keys())
    if tree not in have:
        raise KineticInputMissing(f"the discharge file has no EFIT run {tree!r} (it has {have}): fetch it with "
                                  "fetch_kinetic, or name the run with efit_tree=")
    return data["efit"][tree]


def _flux_storage(data, run, t, rule):
    '''``(storage, PSIREF or None, record)`` by the stated rule: absolute when the run's PSIREF at the slice is
    exactly 0, else relative; or the caller's ``"absolute"`` / ``"relative"``.'''
    from .fit_inputs import _psiref_at
    if rule in ("absolute", "relative"):
        return rule, None, {"rule": "stated by the caller", "storage": rule}
    if rule != KINETIC_DEFAULTS["flux_storage_rule"]["value"]:
        raise KineticOverrideRefused("flux_storage_rule: 'absolute', 'relative', or the default rule")
    node = (run.get("aeqdsk") or {}).get("PSIREF")
    if not node or node.get("status") != "fetched":
        raise KineticInputMissing("the flux storage rule reads the EFIT run's PSIREF at the slice, which the "
                                  "discharge file does not hold: state flux_storage_rule='absolute' or 'relative'")
    row, rec = _psiref_at(node, data, t)
    psiref = float(np.ravel(row)[0])
    storage = "absolute" if psiref == 0.0 else "relative"
    return storage, psiref, dict(rec, rule=KINETIC_DEFAULTS["flux_storage_rule"]["value"], psiref=psiref,
                                 storage=storage)


def _time_window(data, t, tree, rule):
    from .fit_inputs import efit_averaging_window
    if rule == KINETIC_DEFAULTS["time_window_rule"]["value"]:
        try:
            return efit_averaging_window(data, t, source=tree)
        except ValueError as e:
            raise KineticInputMissing(f"{e} (or state the full window with time_window_rule=<seconds>)") from None
    try:
        w = float(rule)
    except (TypeError, ValueError):
        raise KineticOverrideRefused("time_window_rule: the default rule, or the full window in seconds") from None
    if not (np.isfinite(w) and w > 0):
        raise KineticOverrideRefused("time_window_rule: a full window in seconds must be finite and > 0")
    return w, {"rule": "stated by the caller", "time_window_s": w}


def _ip_weight_stored(run):
    return ((run.get("measurements") or {}).get("FWTPASMA") or {}).get("status") == "fetched"


def _refuse_negative_ip(ki):
    '''The one place of the temporary refusal of a negative plasma current (module docstring)'''
    o = ki.get("orientation") or {}
    if o.get("ip_sign") is not None and float(o["ip_sign"]) < 0:
        raise PlasmaCurrentDirectionRefused(
            "the slice's measured plasma current is negative: not supported yet. The EFIT run's g-file is read with "
            "COCOS index 1, which is right only for a positive plasma current; for a negative one the poloidal field "
            "of its geometry (used by the MSE E_r correction) would have the wrong sign. Nothing was fitted.")


def fit_kinetic_slice(discharge_file, t, *, mesh, ida_lite, beam_description, out_dir=None, setup_only=False,
                      on_refusal="raise", write_gfile="converged", fit_settings=None, beam_tree=None,
                      beam_time_axis=None, ida_lite_time_unit="ms", label=None, **overrides):
    '''Kinetic reconstruction of the slice ``t`` of a discharge file, with the stated defaults
    :data:`.kinetic_defaults.KINETIC_DEFAULTS` (any of them replaced by a keyword of the same name).

    The route (every value a default of KINETIC_DEFAULTS unless named here): the EFIT run's measurements at ``t``
    over its own averaging window (2 x TAVEM) with the flux storage read from its PSIREF, the Ip uncertainty by the
    k-file bit rule when the run stores no Ip weight, the E-coils fitted with the k-file bit rule; MSE corrected for
    E_r with the IDA-lite file's E_r and d psi_N/dR (:func:`.profiles.ida_lite_mse_er`); the EFIT run's g-file at ``t``
    as the anchor, the starting flux and current; the IDA-lite profiles on a psi_N grid with the checked-source
    Z_eff rule (:func:`.profiles.ida_lite_zeff_inputs`), carbon as the impurity and T_i coverage from the raw carbon
    temperature points; the beams from the discharge file's power nodes and the IMAS ``nbi`` description
    (:func:`.profiles.beams_from_nbi_ids`, :func:`.profiles.beam_optics_from_nbi_ids`) through the sources module's
    beam model on the g-file geometry, its fast-ion density in a second assembly of the profiles, its fast-ion
    pressure and driven current as the sources (the driven current is flagged not validated by the model and is
    used with that acknowledged); the first solve's pressure the kinetic thermal plus fast-ion pressure; one thread.

    @param discharge_file The discharge file, or a :class:`KineticCase` (its file; ``out_dir`` then defaults to the
    slice's directory)
    @param t Slice time [s] (a stored EFIT time)
    @param mesh TokaMaker mesh file (required, no default: a mesh that resolves the pedestal)
    @param ida_lite The discharge's IDA-lite profile file (required)
    @param beam_description The IMAS ``nbi`` description of the discharge's beam lines (HDF5, OMAS layout; required)
    @param out_dir Directory for ``record.json``, ``efit.geqdsk`` (the anchor) and ``fit.geqdsk`` (None: nothing is
    written, the anchor goes to a temporary directory)
    @param setup_only Stop before the first solve: return the assembled inputs (status ``"setup_only"``)
    @param on_refusal ``"raise"`` (default): a refused input raises; ``"record"``: it is returned as the status
    ``"refused_inputs"`` (and written to ``record.json`` with ``out_dir``)
    @param write_gfile ``"converged"`` (default): the fit's g-file only for a converged status; ``"always"``: also
    ``fit.<status>.geqdsk`` for any other status that has a fitted equilibrium
    @param fit_settings ``kinetic.fit.FitSettings`` (None: its defaults)
    @param beam_tree Beam tree of the discharge file (None: the only one)
    @param beam_time_axis Unit of the beam power nodes' time dimension when the file states none (e.g. ``"ms"``)
    @param ida_lite_time_unit Unit of the IDA-lite file's time (the files state none; ``"ms"``)
    @param label Label of the fit (default ``"<discharge>@<ms>"``)
    @param overrides Keys of KINETIC_DEFAULTS; anything else is refused (:class:`KineticOverrideRefused`)
    @result :class:`KineticSliceFit`
    '''
    if on_refusal not in ON_REFUSAL:
        raise KineticOverrideRefused(f"on_refusal must be one of {ON_REFUSAL}")
    if write_gfile not in WRITE_GFILE:
        raise KineticOverrideRefused(f"write_gfile must be one of {WRITE_GFILE}")
    if isinstance(discharge_file, KineticCase):
        if out_dir is None:
            out_dir = discharge_file.slice_dir(t)
        discharge_file = discharge_file.discharge_file
    vals, fe_rec = resolve_settings(overrides)
    if not os.path.isfile(str(discharge_file)):
        raise KineticInputMissing(f"discharge file {discharge_file!r} not found: fetch it with fetch_kinetic")
    for what, p in (("mesh", mesh), ("ida_lite", ida_lite), ("beam_description", beam_description)):
        if p is None or not os.path.isfile(str(p)):
            raise KineticInputMissing(f"{what}: {p!r} is not a file: pass {what}=<path> (required, no default)")
    if not setup_only and not os.environ.get("GFORTRAN_UNBUFFERED_PRECONNECTED"):
        raise SolverOutputBuffered("set GFORTRAN_UNBUFFERED_PRECONNECTED=y in the shell before Python starts (the "
                                   "fit record reads the vertical stability coil current and the residual history "
                                   "from the solver's printed output), or use setup_only=True")
    t = float(t)
    rec = {"front_end": dict(fe_rec, values=jsonable(vals), setup_only=bool(setup_only)),
           "discharge_file": dict(path=os.path.abspath(str(discharge_file)), sha256=_sha256(discharge_file)),
           "t_s": t, "mesh": dict(path=os.path.abspath(str(mesh)), sha256=_sha256(mesh)),
           "ida_lite": dict(path=os.path.abspath(str(ida_lite)), sha256=_sha256(ida_lite)),
           "beam_description": dict(path=os.path.abspath(str(beam_description)), sha256=_sha256(beam_description))}
    paths = {}
    if out_dir is not None:
        os.makedirs(out_dir, exist_ok=True)
        paths["record"] = os.path.join(out_dir, "record.json")
    stage = ["start"]

    def finish(status, **kw):
        rec["status"] = status
        if "record" in paths:
            with open(paths["record"], "w") as fh:
                json.dump(jsonable(rec), fh)
        return KineticSliceFit(status=status, record=rec, paths=paths, **kw)

    try:
        with tempfile.TemporaryDirectory() as tmp:
            gpath = os.path.join(out_dir if out_dir is not None else tmp, "efit.geqdsk")
            if out_dir is not None:
                paths["anchor_gfile"] = gpath
            out = _run(discharge_file, t, mesh, ida_lite, beam_description, vals, rec, stage, gpath, setup_only,
                       fit_settings, beam_tree, beam_time_axis, ida_lite_time_unit, label, out_dir, write_gfile,
                       paths)
            return finish(**out)
    except ValueError as exc:
        rec["refusal"] = {"class": type(exc).__name__, "message": str(exc), "stage": stage[0]}
        if on_refusal == "raise":
            if "record" in paths:
                finish("refused_inputs")
            raise
        return finish("refused_inputs")
    except Exception as exc:
        rec["exception"] = {"class": type(exc).__name__, "message": str(exc)[:2000], "stage": stage[0],
                            "traceback": traceback.format_exc()[-8000:]}
        if "record" in paths:
            finish("exception")
        raise


def _run(dfile, t, mesh, ida_lite, ods, K, rec, stage, gpath, setup_only, fit_settings, beam_tree, beam_time_axis,
         ida_time_unit, label, out_dir, write_gfile, paths):
    from OpenFUSIONToolkit.TokaMaker.eqdsk import GEQDSKEquilibrium
    from OpenFUSIONToolkit.TokaMaker.kinetic import zeff_sources
    from OpenFUSIONToolkit.TokaMaker.kinetic.forward import ForwardSettings
    from OpenFUSIONToolkit.TokaMaker.kinetic.kinetics import TiCoverageWarning, assemble_kinetic_inputs
    from OpenFUSIONToolkit.TokaMaker.meshing import load_gs_mesh
    from OpenFUSIONToolkit.TokaMaker.reconstruction import kinetic_reconstruction, kinetic_slice_data
    from OpenFUSIONToolkit.TokaMaker.sources import (FluxSurfaceField, IonSpecies, SimpleBeamModel, fast_ion_density,
                                                     to_source_profiles)
    from . import profiles as pr
    from .fit_inputs import kinetic_inputs
    if float(K["z_imp"]) != BEAM_MODEL_IONS[1][2]:
        raise KineticOverrideRefused(f"z_imp: this front end models carbon (Z = 6; the beam model's impurity "
                                     f"{BEAM_MODEL_IONS[1]}); another impurity is not supported here")
    stage[0] = "measurements"
    data = sf.read_shot_file(dfile)
    tree = sf._name(K["efit_tree"], "efit_tree")
    run = _efit_tree(data, tree)
    for item, group, node in (("mse", "mse", "TANGAM"), ("equilibrium", "geqdsk", "PSIRZ")):
        if ((run.get(group) or {}).get(node) or {}).get("status") != "fetched":
            raise KineticInputMissing(f"the discharge file holds no {item} item of {tree}: fetch it ({item}=True; "
                                      "fetch_kinetic does)")
    window, wrec = _time_window(data, t, tree, K["time_window_rule"])
    storage, psiref, srec = _flux_storage(data, run, t, K["flux_storage_rule"])
    coil_turns = load_gs_mesh(mesh)[3]
    ipw = _ip_weight_stored(run)
    kfile_rules = [k for k, v in (("ip_sigma", None if ipw else K["ip_sigma"]), ("e_coil_sigma", K["e_coil_sigma"]))
                   if v == "kfile"]
    if kfile_rules and not any(isinstance(n, dict) and n.get("kind") == "node" for n in (run.get("kfiles") or
                                                                                        {}).values()):
        raise KineticInputMissing(f"{' and '.join(kfile_rules)} = 'kfile' (EFIT's bit rule) take the constants of a "
                                  f"k-file of the discharge, and the discharge file holds no k-file of {tree}: fetch "
                                  "it with fetch_kinetic (generated, or kfiles=[...]), or state the uncertainty in A "
                                  "(" + ", ".join(f"{k}=<A>" for k in kfile_rules) + ")")
    meas = dict(time_window=window, flux_storage=storage, mse=True, er_corrected=False, mesh_coil_turns=coil_turns,
                coil_turn_conversion=K["coil_turn_conversion"], groups=list(K["fit_groups"]), source=tree)
    if not ipw:
        meas["ip_sigma"] = K["ip_sigma"]
    if storage == "relative":
        meas["flux_reference"] = K["flux_reference"]
    meas.update(e_coil_role=K["e_coil_role"], e_coil_sigma=K["e_coil_sigma"])
    rec["measurements"] = dict(time_window=wrec, flux_storage=srec, ip_weight_stored=ipw,
                               options={k: v for k, v in meas.items() if k != "mesh_coil_turns"})
    stage[0] = "profiles"
    ida = pr.ida_lite_profiles(ida_lite, t, time_unit=ida_time_unit, max_offset_s=K["profile_max_offset_s"],
                               nodes=_IDA_NODES, quantities=_IDA_QUANTITIES, raw_points=_IDA_RAW)
    ilabel = f"IDA-lite file {os.path.basename(str(ida_lite))}"
    er = pr.ida_lite_mse_er(ida, label=ilabel)
    stage[0] = "measurements"
    ki = kinetic_inputs(data, t, measurements=meas,
                        mse_er=dict(max_dropped=K["mse_er_max_dropped"], er={k: er[k] for k in ("psi_n", "e_r",
                                                                                                "dpsin_dr")},
                                    er_source=er["source"]),
                        equilibrium=dict(gfile=gpath, cocos=int(K["gfile_cocos"])))
    _refuse_negative_ip(ki)
    ms, eq = ki["measurements"], ki["equilibrium"]
    if ki["F0"] is None or "discharge_orientation" not in ms.meta:
        raise KineticInputMissing("the slice has no valid plasma-current sample or no F0 (the EFIT run's BCENTR x "
                                  "RZERO): fetch the magnetics item again")
    geo = eq["geometry"]
    G = geo.geometry
    mesh_check = _mesh_resolution_check(mesh, eq["boundary"])
    rec["mesh_check"] = mesh_check
    rec["anchor"] = {k: eq[k] for k in eq if k not in ("geometry", "start", "jphi", "boundary")}
    rec["measurements"].update(meta=ms.meta, slice_meta=ki["slice_tables"].meta,
                               groups={k: dict(n=len(v.labels), n_valid=int(np.sum(v.valid)), meta=v.meta)
                                       for k, v in ms.groups.items()})
    rec["mse_er_correction"] = ki["mse_er_correction"]
    stage[0] = "kinetics"
    x = np.linspace(0.0, 1.0, int(K["profile_grid_points"]))
    cands, rule = pr.ida_lite_zeff_inputs(ida, x, slice_time=t, thresholds=K["zeff_thresholds"], label=ilabel)
    raw_ti = (ida.get("raw_points") or {}).get("ITEMPFIT")
    tip = (dict(value=np.zeros(0), sigma=np.zeros(0), psi_N=np.zeros(0)) if raw_ti is None else
           {k: raw_ti[k] for k in ("value", "sigma", "psi_N")})
    xm, rm, mlab = pr.ida_lite_midplane_radius(ida, label=ilabel)
    v = ida["values"]
    ne, te, ti = (pr.profile_on_grid(x, ida["x"], v[n], q) for n, q in (("EDENSFIT", "n_e"), ("ETEMPFIT", "T_e"),
                                                                      ("ITEMPFIT", "T_C")))

    def assemble(n_fast, n_fast_source):
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always", zeff_sources.ZeffSourceWarning)
            warnings.simplefilter("always", TiCoverageWarning)
            kin = assemble_kinetic_inputs(
                x, ne, te, ti, zeff_candidates=cands, zeff_source=K["zeff_source"], zeff_rule=rule,
                z_imp=float(K["z_imp"]), coordinate="psi_n", n_fast=n_fast, n_fast_source=n_fast_source,
                source=f"{ilabel} at t = {t} s", provenance=dict(ne=f"{ilabel} n_e", te=f"{ilabel} T_e",
                                                                 ti=f"{ilabel} T_12C6 (T_i = T_C)"),
                ti_coverage=dict(points=dict(tip, label=f"{ilabel} raw T_C points (T_i = T_C)"),
                                 core_psi_n_max=K["ti_core_psi_n_max"]),
                midplane_radius=(xm, rm, mlab))
        return kin, [str(m.message)[:400] for m in w]
    kin0, w0 = assemble("none", "none (first pass, for the beam deposition)")
    stage[0] = "beams"
    psi_tab, rho_tab = geo.psi_rho_tables()
    d = kin0.profiles_at(psi_n=geo.psi_n_of_rho(G.rho))
    ions = [IonSpecies(n, a, z, d[k]) for (n, a, z), k in zip(BEAM_MODEL_IONS, ("ni", "nimp"))]
    ip_sign = ms.meta["discharge_orientation"]["ip_sign"]
    beams, brec = pr.beams_from_nbi_ids(ods, data, t, ip_sign=ip_sign, time_window=K["beam_window_s"],
                                        min_power_w=K["beam_min_power_w"], on_fraction=K["beam_on_fraction"],
                                        source=beam_tree, time_axis=beam_time_axis)
    if not beams:
        raise KineticInputMissing(f"no beam injects at t = {t} s (power above {K['beam_min_power_w']} W in the "
                                  "window): this front end models the fast ions with the beam model only")
    optics, orec = pr.beam_optics_from_nbi_ids(ods, beams)
    bm = dict(K["beam_model"])
    model = SimpleBeamModel(beams, smoothing_width=bm["smoothing_width"], compute_nbcd=bm["compute_nbcd"],
                            deposition=bm["deposition"], optics=optics, n_beamlets=bm["n_beamlets"],
                            trapping=bm["trapping"])
    s = model.compute(G.rho, time=t, ne=d["ne"], te_ev=d["te"], ions=ions, zeff=d["zeff"], ft=G.trapped_fraction,
                      B0=G.B0, R0=G.R0, dvol_drho=G.dvol_drho, rho_of_rz=geo.rho_of_rz,
                      time_window=K["beam_window_s"], field=FluxSurfaceField(*geo.field_surfaces(), geo.b_of_rz))
    src = to_source_profiles(s, acknowledge="DIII-D kinetic front end: the beam model's driven current (flagged "
                                            "not validated by the model), used as the slice's driven current")
    nf, nfs = fast_ion_density(s, x, coordinate="psi_n", psi_n_table=psi_tab, rho_table=rho_tab)
    stage[0] = "kinetics"
    kin, w1 = assemble(nf, "sources module beam model (fast_ion_density): " + nfs)
    rec["beams"] = dict(beams=brec, optics=orec, settings=model.settings(), not_validated=dict(s.not_validated),
                        ions=[list(i) for i in BEAM_MODEL_IONS])
    rec["kinetics"] = dict(ida_lite={k: ida.get(k) for k in ("sha256", "coverage", "units", "slice_window",
                                                             "time_index")},
                           zeff_source=kin.record.get("zeff_source"), zeff_rule=kin.record.get("zeff_rule"),
                           ti_coverage=kin.record.get("ti_coverage"), warnings_pass0=w0, warnings=w1,
                           coordinate=kin.coordinate, candidates=kin.record.get("candidates"))
    stage[0] = "starting_state"
    xj, jj = eq["jphi"]
    rx = geo.rho_of_psi_n(xj)
    pg = np.asarray(kin.thermal_pressure_at(psi_n=xj), float) + np.asarray(src.p_fast_at(xj, rho=rx), float)
    rec["starting_state"] = dict(psi=eq["start_rule"], jphi="the g-file geometry's <j_phi>", jphi_axis=float(jj[0]),
                                 pressure_rule="kinetic thermal + fast-ion pressure of the inputs", p_axis=float(pg[0]))
    r0 = K["r0_rule"]
    if r0 == KINETIC_DEFAULTS["r0_rule"]["value"]:
        r0 = float(GEQDSKEquilibrium(gpath, cocos=int(K["gfile_cocos"])).R_center)
    else:
        r0 = float(r0)
    machine = {"name": "DIII-D", "vsc": dict(K["vsc"]), "r0": r0}
    sl = kinetic_slice_data(ms, kin, src, np.asarray(eq["boundary"], float), ki["F0"], start=eq["start"],
                            reference_points=None, initial_profiles=(xj, jj, pg))
    fwd = ForwardSettings(vsc=dict(K["vsc"]), fe_order=K["fe_order"])
    inputs = dict(kinetic_inputs=ki, ida_lite=ida, kinetics=kin, kinetics_pass0=kin0, sources=src, beams=beams,
                  beam_optics=optics, beam_model=model, beam_sources=s, slice_data=sl, machine=machine,
                  forward_settings=fwd, data=data)
    if setup_only:
        recon = kinetic_reconstruction(None, str(mesh), machine, forward_settings=fwd, fit_settings=fit_settings)
        inputs["reconstruction"] = recon
        rec["settings_in"] = dict(forward=recon.forward_settings.as_dict(), fit=recon.fit_settings.as_dict(),
                                  model=recon.model_settings.as_dict(), machine=machine)
        return dict(status="setup_only", inputs=inputs, mesh_check=mesh_check)
    stage[0] = "fit"
    from OpenFUSIONToolkit import OFT_env
    from OpenFUSIONToolkit.TokaMaker.kinetic.fit import CONVERGED_STATUSES
    env = OFT_env(nthreads=int(K["nthreads"]))
    recon = kinetic_reconstruction(env, str(mesh), machine, forward_settings=fwd, fit_settings=fit_settings)
    inputs["reconstruction"] = recon
    rec["settings_in"] = dict(forward=recon.forward_settings.as_dict(), fit=recon.fit_settings.as_dict(),
                              model=recon.model_settings.as_dict(), machine=machine)
    res = recon.run(sl, ms.time, mode="slice", label=label or f"{data['meta'].get('discharge')}@{t * 1e3:.0f}")
    R = res.record
    rec.update(free=list(res.free), theta=res.theta, sigma=res.sigma, params=res.params, covariance=res.covariance,
               chi2=res.chi2, fit_record=R, q_axis=R.get("q_axis"))
    gfile = None
    snap = res.equilibrium()
    if snap is not None:
        gs = recon.gs
        recon.forward_model.restore(snap)
        qn = np.linspace(0.02, 0.98, 49)
        _, qv, _, _, _, _ = gs.get_q(psi=qn)
        rec["q_profile"] = dict(psi_n=qn, q=np.abs(np.asarray(qv)))
        rec["boundary_solved"] = np.asarray(gs.trace_surf(0.999), float)
        rec["stats"] = gs.get_stats(li_normalization="iter")
        if out_dir is not None and (res.status in CONVERGED_STATUSES or write_gfile == "always"):
            name = "fit.geqdsk" if res.status in CONVERGED_STATUSES else f"fit.{res.status}.geqdsk"
            gfile = os.path.join(out_dir, name)
            rec["eqdsk"] = dict(res.save_geqdsk(gfile, convention="facility"), path=gfile, sha256=_sha256(gfile))
            paths["fit_gfile"] = gfile
    return dict(status=res.status, result=res, inputs=inputs, gfile=gfile, mesh_check=mesh_check)
