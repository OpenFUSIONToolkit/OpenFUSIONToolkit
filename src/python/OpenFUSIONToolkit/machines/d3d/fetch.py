#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! Data fetch for one discharge into its discharge file, on a login host the user names, with the user's own ssh
configuration

:func:`fetch_discharge` is the entry point: it takes a discharge number, the file to write, a :class:`Connection`
and the choice of what to fetch, and writes everything fetched into one HDF5 file per discharge
(:mod:`.shot_file`).  What can be fetched (:data:`.shot_file.ITEMS`):

| Item | Option | Default | Nodes |
|------|--------|---------|-------|
| ``magnetics`` | ``efit_tree`` (required) | always | the EFIT run's measurement block (:data:`MAGNETICS_NODES`); ``BCENTR``, ``RZERO``, ``GTIME``; ``PSIREF``, ``ATIME`` (:data:`AEQDSK_NODES`) |
| ``mse`` | ``mse=True`` | off | the EFIT run's MSE arrays (:data:`MSE_NODES`) |
| ``equilibrium`` | ``equilibrium=True`` | off | the EFIT run's g-file block (:data:`EQUILIBRIUM_NODES`) |
| ``kfiles`` | ``kfiles=[remote paths]`` | none | k-files copied from the login host |
| ``thomson`` | ``thomson_tree=`` | off | :data:`THOMSON_QUANTITIES` per system of ``thomson_systems`` |
| ``profiles`` | ``profile_tree=`` | off | :data:`PROFILE_FIT_NODES` |
| ``profile_fit_points`` | ``profile_tree=`` | off | the input points of the ion-temperature fit (:data:`PROFILE_FIT_POINT_PARTS`) |
| ``beams`` | ``beam_tree=`` | off | :data:`BEAM_FIELDS` per beam of :data:`BEAM_NAMES` (power by tag and by path, time, voltage, scalar voltage, gas) |
| ``transport_code`` | ``transport_tree=`` | off | :data:`TRANSPORT_CODE_POINTS`, :data:`TRANSPORT_CODE_THERMAL_POINTS`, :data:`TRANSPORT_CODE_RUN_NODES` |
| ``extra`` | ``extra=[(tree, expression)]`` | none | as given |

A node is either required by its item or optional; what is required is decided by what a fit needs (the measured
values, their fit weights, the time base, the coil currents and the plasma current), not by what a complete tree would
hold.  An optional node the server cannot deliver (a stored uncertainty, a chi-squared value, a computed signal, ...)
is recorded as ``not available`` with the server's reason.  The ``magnetics`` item is required: when one of its
required nodes is not available, the fetch stores what it got and then raises :class:`FetchError` naming the nodes.
Any other item that the server cannot deliver is recorded as ``not available``, and the fetch goes on.

Everything a call still needs is pulled by one remote pull and one copy back (:func:`compose_fetch`), each k-file
by one copy; the pulled nodes are written to the file item by item, so a fetch that stops part-way keeps what was
stored, and calling again fetches only what the file does not hold yet (``refetch=True`` fetches again).  A call
that finds everything in the file runs no remote command at all.  A fetch stops at the first failed command and
never retries; a command that runs longer than its timeout fails.  ``dry_run=True`` returns the connection mode and
every command that would run, and runs none.

What the commands do to the network: by default the fetch uses ONLY an ssh connection the user opened
(:class:`Connection` ``control_path``).  Every remote command is preceded by ``ssh -O check`` on that control socket
and carries ``ControlMaster=no``, ``ProxyCommand=false`` and ``BatchMode=yes``: when the socket is gone, the check
fails and the fetch stops with one error saying how to open the connection; even without the check, ssh would run
``false`` instead of connecting (OpenSSH ``ssh_config(5)``).  No command can open a connection, try to authenticate
or prompt.  The opt-out ``allow_new_login=True`` (never selected implicitly) runs plain ``ssh`` calls with the
user's ssh configuration, which may log in on their own (see :class:`Connection` for the risk).  Commands are argument
vectors; the remote command strings are built from ``shlex.quote``-d words and need a POSIX shell on the login host.
The only remote file written is the pulled file, inside the user-named scratch directory, removed when it is copied
back.  Host names, user names, paths, discharge numbers and tree names are always arguments.
'''
import hashlib
import json
import os
import posixpath
import re
import shlex
import subprocess
from dataclasses import dataclass, field
from typing import Optional

import numpy as np

from . import shot_file as sf
from .tables import EFIT_GROUP_NODES, EFIT_NODE_UNITS, EFIT_REQUIRED_NODES, MSE_GEOMETRY_NODES

# =====================================================================================================
# What can be fetched
# =====================================================================================================
#: EFIT measurement nodes of the ``magnetics`` item.  Required: what a magnetics fit needs, the time base ``MTIME``
#: and per group the measured values and their fit weights (:data:`.tables.EFIT_REQUIRED_NODES`; coil currents and
#: Ip included).  Optional: the stored uncertainties, chi-squared values and computed signals, the Ip fit weight
#: and the diamagnetic flux.
_MAG_GROUPS = ("flux_loop", "bpol_probe", "f_coil", "e_coil", "ip")
MAGNETICS_NODES = ("MTIME",) + tuple(n for g in _MAG_GROUPS for n in EFIT_REQUIRED_NODES[g])
MAGNETICS_OPTIONAL_NODES = tuple(n for g in _MAG_GROUPS for n in EFIT_GROUP_NODES[g] if n not in
                                 EFIT_REQUIRED_NODES[g]) + EFIT_GROUP_NODES["diamagnetic_flux"]
#: The run's vacuum field and its radius, for the signed ``F0`` (optional; OMAS ``_efit.json`` g-file block).
GEQDSK_NODES = ("BCENTR", "RZERO", "GTIME")
#: The measured reference flux of relative loop storage (optional; needed only for it) and its time base.  An EFIT
#: run stores ``PSIREF`` with its a-file results, on that block's own time base ``ATIME``, which can hold fewer times
#: than ``MTIME`` (no a-file result for some times).  ``TAVEM``, on the same time base, is the half-width of the
#: run's averaging window of the measurements (EFIT input ``TAVEM``; :func:`.fit_inputs.efit_averaging_window`).
AEQDSK_NODES = ("PSIREF", "ATIME", "TAVEM")
#: The rest of the run's g-file block, for :func:`.equilibrium.write_gfile` (the ``equilibrium`` item; OMAS
#: ``_efit.json``): required are the grids, the flux, the profiles and the boundary; the limiter is optional.
EQUILIBRIUM_NODES = ("R", "Z", "PSIRZ", "RMAXIS", "ZMAXIS", "SSIMAG", "SSIBRY", "CPASMA", "FPOL", "PRES", "FFPRIM",
                     "PPRIME", "QPSI", "NBBBS", "RBBBS", "ZBBBS")
EQUILIBRIUM_OPTIONAL_NODES = ("XLIM", "YLIM")
#: EFIT MSE nodes of the ``mse`` item.  Required: the angles, their weights, the chord positions and ``A1GAM`` ..
#: ``A4GAM``.  Optional: the stored uncertainty, chi-squared and computed angles, and ``A5GAM`` .. ``A7GAM`` (the
#: reader takes absent ones as 0 and records it).
MSE_NODES = EFIT_REQUIRED_NODES["mse"] + MSE_GEOMETRY_NODES[:6]
MSE_OPTIONAL_NODES = tuple(n for n in EFIT_GROUP_NODES["mse"] if n not in MSE_NODES) + MSE_GEOMETRY_NODES[6:]
#: Thomson quantities per system; OMAS ``d3d.py``, ``thomson_scattering_hardware`` (``.TS.<revision>.<system>``).
THOMSON_QUANTITIES = ("DENSITY", "DENSITY_E", "TEMP", "TEMP_E", "TIME", "R", "Z")
#: Unit of a Thomson system's time node ``TIME``: the facility's convention, milliseconds (OMAS ``d3d.py``,
#: ``thomson_scattering_data``: ``n_e.time = <system>_TIME / 1e3`` into IMAS seconds).  A fetch can store the node
#: with no unit (the server states none); :func:`.shot_file.time_base` then takes this unit and says so in the time
#: base's description (``[ms, the reader's unit (THOMSON_TIME_UNIT); server silent]``).  A stored unit is always
#: used instead.  A reader rule: files written before it was stated benefit too, unchanged.
THOMSON_TIME_UNIT = "ms"
#: Profile-fit nodes of a profile-fit tree (tree name an argument); OMAS ``d3d.py`` core-profiles mapping.
PROFILE_FIT_NODES = ("EDENSFIT", "ETEMPFIT", "ITEMPFIT", "ZDENSFIT", "TROTFIT")
#: The input points of a profile fit (``:RAWDATA`` under the fit node; the ``profile_fit_points`` item, fetched with
#: ``profile_tree``), for the fits of :data:`PROFILE_FIT_POINT_FITS`: per part ``(expression suffix, required, reader
#: units)``.  ``RAWDATA`` holds the measured values (time x point, padded with non-finite values), ``dim0`` the radial
#: position of each point in the fit's own radial coordinate and ``dim1`` the fit's own time base (the server states
#: no unit for either; the readers take the time in ms, as for the fits, :func:`.profiles.profile_fit_points_at`);
#: ``ERROR`` the stored uncertainty of each point and ``CHORD`` the channel name of each point (both optional).
PROFILE_FIT_POINT_FITS = ("ITEMPFIT",)
PROFILE_FIT_POINT_PARTS = {
    "RAWDATA": (":RAWDATA", True, "as stored (units); dim0: the fit's own radial coordinate (normalized toroidal rho), "
                                  "dim1: ms, the reader's unit when the server states none"),
    "ERROR": (":RAWDATA", False, "as RAWDATA"),
    "CHORD": (":RAWDATA:CHORD", False, "channel names, as stored")}
#: Neutral-beam names; OMAS ``d3d.py``, ``nbi_active_hardware``.  Per beam ``b`` the ``beams`` item asks for
#: :data:`BEAM_FIELDS`: the injected power by its tag ``PINJ_<b>`` (``PINJ``) and by the source's node path
#: (``PINJ_PATH``; older trees do not hold it there), ``TINJ``, the time-dependent voltage ``VBEAM``, the source's
#: stored scalar voltage ``NBVAC_SCALAR`` (used by :func:`.profiles.neutral_beams` only when ``VBEAM`` holds no data)
#: and the gas ``GAS``.
BEAM_NAMES = ("30L", "30R", "15L", "15R", "21L", "21R", "33L", "33R")
BEAM_FIELDS = ("PINJ", "PINJ_PATH", "TINJ", "VBEAM", "NBVAC_SCALAR", "GAS")
#: Unit of the time dimension (``dim0``) of the beam tree's power and voltage nodes (``PINJ``, ``PINJ_PATH``,
#: ``VBEAM``): the facility's convention, milliseconds (OMAS ``d3d.py``, ``nbi_active_hardware``: ``dim_of(...)/1E3``).
#: A fetch can store that dimension with no unit (the stored ``dim0_units`` is then empty); the beam readers
#: (:func:`.profiles.neutral_beams`, :func:`.profiles.beams_from_nbi_ids`) then take this unit, record that this
#: module stated it (not read from the file), and refuse unless the slice time in this unit lies inside the node's
#: stored time range.  A stored unit is always used instead, and a unit the caller states (``time_axis=``) wins.
#: The time base of these nodes in the file's reports (:func:`.shot_file.time_base`, :func:`.shot_file.time_coverage`)
#: follows the same rule and says so (``dim0 [ms, the reader's unit (BEAM_TIME_UNIT); server silent]``).
BEAM_TIME_UNIT = "ms"
#: Stored transport-code points (autoONETWO run trees; tree name an argument) read by
#: :func:`.fit_inputs.transport_code_sources`: profiles on the run's own normalized toroidal rho (``dim1``) per stored
#: time (``dim0``, the run's good times) -- the fast-ion pressure ``EQU:PRESS_BEAM`` (the isotropic equivalent, 2/3 of
#: the fast-ion energy density), the fast-ion density ``NBI:ENBEAM``, the beam-driven current ``NBI:J_NBCD`` and the
#: total driven current ``HCD:J_CD`` (both ``<J_phi R0/R>``, in the lab frame), the poloidal flux ``EQU:POL_FLUX``
#: (for the coordinate check) and the neutral density ``EQU:ENN_D`` (fetched, never used by a fit); per stored time
#: the reference radius ``EQU:RMAJ0``, the run's current and field signs ``EQU:IPSIGN`` / ``EQU:BTSIGN``, and for the
#: record the beam powers ``NBI:PINJ``, ``NBI:PNB_INJ``, ``NBI:PNB_ABS``, the fast-ion power loss ``HCD:PFLOSS``, the
#: beam-driven current ``NBI:I_NBCD`` and the electron-cyclotron current ``HCD:I_EC``.  All optional at fetch.
TRANSPORT_CODE_POINTS = ("EQU:PRESS_BEAM", "NBI:ENBEAM", "NBI:J_NBCD", "HCD:J_CD", "EQU:POL_FLUX", "EQU:ENN_D",
                         "EQU:RMAJ0", "EQU:IPSIGN", "EQU:BTSIGN", "NBI:PINJ", "NBI:PNB_INJ", "NBI:PNB_ABS",
                         "HCD:PFLOSS", "NBI:I_NBCD", "HCD:I_EC")
#: The run's own thermal profiles (electron density, electron and ion temperature, Z_eff; on the same rho and time
#: grids as the points above), the profiles the run computed its fast ions with: read only for the record
#: :func:`.fit_inputs.transport_code_profile_consistency` (never by a fit).  Optional at fetch.
TRANSPORT_CODE_THERMAL_POINTS = ("EQU:DENS_E", "EQU:T_E", "EQU:T_I", "EQU:Z_EFF")
#: Nodes of the run itself (``\<tree>::TOP:<NODE>``, stored at ``/transport_code/<tree>/run/<NODE>``): every time
#: the run attempted (``TIME``) with its ``SUCCESS`` flag, the good times (``GOOD_TIMES``, the stored profiles' time
#: base), the run's own label (``TREE``), the EFIT run it used (``EFITID``), ``RUN_DATE`` and ``TREE_VERSION``.  All
#: optional at fetch; the time rule needs the first three.
TRANSPORT_CODE_RUN_NODES = ("TIME", "GOOD_TIMES", "SUCCESS", "TREE", "EFITID", "RUN_DATE", "TREE_VERSION")


@dataclass(frozen=True)
class Node:
    '''One node of a fetch: its item, where it is stored in the discharge file, its tree and exact expression,
    whether its item needs it, and the units this module's readers take its values to be (None: not read here).'''
    item: str
    path: str
    tree: str
    expression: str
    required: bool
    reader_units: Optional[str] = None


def request_nodes(*, efit_tree, mse=False, equilibrium=False, thomson_tree=None, thomson_revision="BLESSED",
                  thomson_systems=("CORE", "TANGENTIAL"), profile_tree=None, beam_tree=None, transport_tree=None,
                  extra=()):
    '''The nodes of a fetch per item, ``{item: [Node]}``; every tree name is the caller's.

    @param efit_tree EFIT tree whose measurement block is the reconstruction input (required)
    @param mse Add the EFIT run's MSE arrays
    @param equilibrium Add the EFIT run's g-file block (:data:`EQUILIBRIUM_NODES`), for a g-file of a slice
    @param thomson_tree Add Thomson scattering from this tree, revision ``thomson_revision`` (OMAS's default name),
    systems ``thomson_systems``
    @param profile_tree Add the fitted kinetic profiles of this profile-fit tree, and the input points of its
    ion-temperature fit (the ``profile_fit_points`` item)
    @param beam_tree Add the neutral-beam nodes of this tree
    @param transport_tree Add the transport-code points and run nodes of this tree
    @param extra Further ``(tree, expression)`` pairs (``tree = ""`` for expressions that need no tree)
    '''
    t = sf._name(efit_tree, "efit_tree")
    meas = f"\\{t}::TOP.MEASUREMENTS."
    out = {"magnetics": [Node("magnetics", f"efit/{t}/measurements/{n}", t, meas + n, True, EFIT_NODE_UNITS.get(n))
                         for n in MAGNETICS_NODES]
           + [Node("magnetics", f"efit/{t}/measurements/{n}", t, meas + n, False, EFIT_NODE_UNITS.get(n))
              for n in MAGNETICS_OPTIONAL_NODES]
           + [Node("magnetics", f"efit/{t}/geqdsk/{n}", t, f"\\{t}::TOP.RESULTS.GEQDSK.{n}", False,
                   EFIT_NODE_UNITS.get(n)) for n in GEQDSK_NODES]
           + [Node("magnetics", f"efit/{t}/aeqdsk/{n}", t, f"\\{t}::TOP.RESULTS.AEQDSK.{n}", False,
                   EFIT_NODE_UNITS.get(n)) for n in AEQDSK_NODES]}
    if mse:
        out["mse"] = [Node("mse", f"efit/{t}/mse/{n}", t, meas + n, n in MSE_NODES, EFIT_NODE_UNITS.get(n))
                      for n in MSE_NODES + MSE_OPTIONAL_NODES]
    if equilibrium:
        out["equilibrium"] = [Node("equilibrium", f"efit/{t}/geqdsk/{n}", t, f"\\{t}::TOP.RESULTS.GEQDSK.{n}",
                                   n in EQUILIBRIUM_NODES, "as stored (g-file units)")
                              for n in EQUILIBRIUM_NODES + EQUILIBRIUM_OPTIONAL_NODES]
    if thomson_tree:
        tt, rev = sf._name(thomson_tree, "thomson_tree"), sf._name(thomson_revision, "thomson_revision")
        out["thomson"] = [Node("thomson", f"thomson/{tt}/{sf._name(s, 'Thomson system')}/{q}", tt,
                               f"\\{tt}::TOP.TS.{rev}.{s}:{q}", False,
                               f"{THOMSON_TIME_UNIT}, the reader's unit when the server states none" if q == "TIME"
                               else None) for s in thomson_systems for q in THOMSON_QUANTITIES]
    if profile_tree:
        pt = sf._name(profile_tree, "profile_tree")
        out["profiles"] = [Node("profiles", f"profiles/{pt}/{n}", pt, f"\\TOP.PROFILES.{n}", False)
                           for n in PROFILE_FIT_NODES]
        out["profile_fit_points"] = [
            Node("profile_fit_points", f"profile_fit_points/{pt}/{n}/{part}", pt,
                 (f"error_of(\\TOP.PROFILES.{n}{suffix})" if part == "ERROR" else f"\\TOP.PROFILES.{n}{suffix}"),
                 required, units)
            for n in PROFILE_FIT_POINT_FITS for part, (suffix, required, units) in PROFILE_FIT_POINT_PARTS.items()]
    if beam_tree:
        bt = sf._name(beam_tree, "beam_tree")
        out["beams"] = []
        for b in BEAM_NAMES:
            exprs = {"PINJ": f"\\{bt}::PINJ_{b}", "PINJ_PATH": f"\\{bt}::TOP.NB{b}.PINJ_{b}",
                     "TINJ": f"\\{bt}::TOP.NB{b}.TINJ_{b}", "VBEAM": f"\\{bt}::TOP.NB{b}.VBEAM",
                     "NBVAC_SCALAR": f"\\{bt}::TOP.NB{b}:NBVAC_SCALAR", "GAS": f"\\{bt}::TOP.NB{b}.GAS"}
            out["beams"] += [Node("beams", f"beams/{bt}/{b}/{f}", bt, exprs[f], False) for f in BEAM_FIELDS]
    if transport_tree:
        ct = sf._name(transport_tree, "transport_tree")
        out["transport_code"] = ([Node("transport_code", f"transport_code/{ct}/{p}", ct, f"\\{ct}::TOP.{p}", False)
                                  for p in TRANSPORT_CODE_POINTS + TRANSPORT_CODE_THERMAL_POINTS]
                                 + [Node("transport_code", f"transport_code/{ct}/run/{n}", ct, f"\\{ct}::TOP:{n}",
                                         False) for n in TRANSPORT_CODE_RUN_NODES])
    if extra:
        out["extra"] = [Node("extra", f"extra/{sf._name(tree or '_', 'extra tree')}/n{i:03d}", str(tree), str(expr),
                             False) for i, (tree, expr) in enumerate(extra)]
    for nodes in out.values():
        for n in nodes:
            if re.search(r"[\x00-\x1f]", n.tree + n.expression):
                raise ValueError(f"control character in {n.tree!r} / {n.expression!r}")
    return out


# =====================================================================================================
# Commands
# =====================================================================================================

# The pull, run on the login host with the user's Python and MDSplus.  argv: server, node list (JSON), output
# file, discharge.  Reads data only; writes the output file only.  Each node opens its own tree; a node that fails
# is recorded with its error and the others are still read.
_REMOTE_PULL = '''import json, sys
import numpy as np
import MDSplus
server, spec, out_file, discharge = sys.argv[1], json.loads(sys.argv[2]), sys.argv[3], int(sys.argv[4])
conn = MDSplus.Connection(server)
d, errs = {}, {}
for i, (tree, expr) in enumerate(spec):
    try:
        if tree:
            conn.openTree(tree, discharge)
        v = np.asarray(conn.get(expr).data())
        d["n%d_data" % i] = v.astype(float) if v.dtype.kind in "biuf" else np.array(str(v.tolist()))
        for ax in (0, 1):
            try:
                d["n%d_dim%d" % (i, ax)] = np.asarray(conn.get("dim_of(%s,%d)" % (expr, ax)).data(), float)
                d["n%d_dim%d_units" % (i, ax)] = np.array(str(conn.get("units_of(dim_of(%s,%d))" % (expr, ax)).data()))
            except Exception:
                pass
        try:
            d["n%d_units" % i] = np.array(str(conn.get("units_of(%s)" % expr).data()))
        except Exception:
            pass
    except Exception as e:
        errs[str(i)] = "%s: %s" % (type(e).__name__, str(e))
    finally:
        if tree:
            try:
                conn.closeTree(tree, discharge)
            except Exception:
                pass
np.savez_compressed(out_file, nodes=np.array(["%s\\t%s" % (t, x) for t, x in spec]), errors=json.dumps(errs), **d)
print("PULL_DONE", len(spec) - len(errs), "of", len(spec))
'''




class FetchError(RuntimeError):
    '''A fetch step failed, or a required item is not available; the fetch stopped there (no retry).

    ``step``: the failed step's name (None for a missing required item); ``returncode``: its return code (None for a
    timeout, a command that could not start, or a missing required item).'''

    def __init__(self, message, step=None, returncode=None):
        super().__init__(message)
        self.step, self.returncode = step, returncode


@dataclass
class FetchPlan:
    '''The commands of one pull, composed by :func:`compose_fetch` and never run by it.

    ``steps``: ``[(name, argv, timeout_s, stdout_path or None)]`` in order; ``result``: local path of the pulled
    file (None for remote commands that copy nothing back); ``remote_file``: the one remote file (or directory) the
    commands write (inside the scratch directory; None for a copy).
    '''
    discharge: int
    spec: list
    steps: list
    result: Optional[str]
    remote_file: Optional[str]
    mode: str


#: What to do when no ssh connection of the user's is open (the text of the refusal).
OPEN_A_CONNECTION = (
    "the fetch uses only an ssh connection you opened yourself: open it first (for example ControlMaster auto, "
    "ControlPath and ControlPersist in your ssh configuration, then 'ssh <host>' and log in yourself), and pass its "
    "control socket as control_path='<socket path>'; nothing was retried and no new connection was attempted")
_MODE = {False: "existing connection only", True: "may open new connections (allow_new_login=True)"}


@dataclass
class Connection:
    '''How to reach the data: the user's login host, the data server as seen from it, and the user's own open ssh
    connection.  Nothing here has a default host, user or path.

    @param host The ssh destination: a host or an alias of the user's ssh configuration (no leading ``-``)
    @param server Data server as seen from the login host
    @param scratch_dir Absolute directory on the login host for the pulled file (created when absent; the only
    remote write)
    @param control_path The control socket of the ssh connection the user opened (required unless
    ``allow_new_login``).  Every remote command is preceded by ``ssh -O check`` on it and runs with
    ``ControlMaster=no``, ``ProxyCommand=false`` and ``BatchMode=yes``: when the connection is closed the fetch stops
    at once (:data:`OPEN_A_CONNECTION`), and no command can open a connection or try to authenticate
    @param setup Commands that prepare the user's Python with MDSplus on the login host, each an argument vector
    (e.g. ``[["module", "load", "<module>"]]``), run in a login bash before the pull
    @param python The Python on the login host
    @param timeout_s Timeout of one pull [s]
    @param allow_new_login Opt-out, never selected implicitly: plain ``ssh`` calls with the user's ssh configuration
    (``BatchMode=yes``), which MAY open new connections and authenticate with the user's keys or agent.  Risk: a
    login attempt that fails (an expired key, an agent without the key, a host that wants a second factor) counts
    as a failed login, and facilities that count failed logins can block the user's address.
    '''
    host: str
    server: str
    scratch_dir: str
    control_path: Optional[str] = None
    setup: list = field(default_factory=list)
    python: str = "python3"
    timeout_s: int = 3600
    allow_new_login: bool = False

    def __post_init__(self):
        if not isinstance(self.allow_new_login, bool):
            raise ValueError("allow_new_login must be True or False")
        if not self.allow_new_login and not self.control_path:
            raise ValueError("Connection: no control_path: " + OPEN_A_CONNECTION)

    @property
    def mode(self):
        return _MODE[self.allow_new_login]

    def compose_kwargs(self):
        return dict(host=self.host, server=self.server, scratch_dir=self.scratch_dir, setup=self.setup,
                    python=self.python, timeout_s=self.timeout_s, control_path=self.control_path,
                    allow_new_login=self.allow_new_login)


def _shell_join(argv):
    '''The words ``argv`` as one shell command line, each ``shlex.quote``-d (``shlex.join``, which needs Python 3.8)'''
    return " ".join(shlex.quote(x) for x in argv)


def _plain(name, s):
    if not isinstance(s, str) or not s:
        raise ValueError(f"compose_fetch: {name} is required (a non-empty string; no default)")
    if re.search(r"[\x00-\x1f]", s):
        raise ValueError(f"compose_fetch: {name} contains a control character")
    return s


def _pull_key(discharge, spec):
    text = json.dumps({"discharge": int(discharge), "spec": [list(map(str, s)) for s in spec]}, sort_keys=True)
    return hashlib.sha256(text.encode()).hexdigest()[:16]


def _ssh(host, control_path, allow_new_login):
    '''``(remote(cmd) -> argv, check step or None)`` for one login host'''
    host = _plain("host", host)
    if host.startswith("-") or re.search(r"\s", host):
        raise ValueError("compose_fetch: host must not start with '-' or contain white space")
    if not allow_new_login:
        if not control_path:
            raise ValueError("compose_fetch: no control_path: " + OPEN_A_CONNECTION)
        control_path = _plain("control_path", control_path)
        opts = ["-S", control_path, "-o", "ControlMaster=no", "-o", "ProxyCommand=false",
                "-o", "CanonicalizeHostname=no", "-o", "BatchMode=yes"]
        check = ("check_master", ["ssh", "-S", control_path, "-O", "check", "--", host], 15, None)
    else:
        if control_path is not None:
            raise ValueError("compose_fetch: control_path is not used with allow_new_login=True")
        opts, check = ["-o", "BatchMode=yes"], None

    def remote(cmd):
        return ["ssh"] + opts + ["--", host, cmd]
    return remote, check


def compose_fetch(discharge, spec, *, host, scratch_dir, server, local_dir, control_path=None, setup=(),
                  python="python3", timeout_s=3600, allow_new_login=False):
    '''Commands that pull ``spec`` for one discharge on the user's login host (the arguments of
    :class:`Connection`, plus the node list and a local directory).

    @param discharge Discharge number (the caller's)
    @param spec Node list ``[(tree, expression)]``
    @param local_dir Local directory for the pulled file
    @param control_path The control socket of the user's open ssh connection: ``ssh -O check`` on it before EVERY
    remote command, and every remote command with ``ControlMaster=no``, ``ProxyCommand=false`` and ``BatchMode=yes``
    (when the socket is gone ssh fails locally instead of connecting; OpenSSH ``ssh_config(5)``).  Required unless
    ``allow_new_login``.
    @param allow_new_login Opt-out (default False): plain ``ssh`` with the user's configuration, which may open a
    connection and authenticate (see :class:`Connection` for the risk)

    Two remote commands: ``pull`` (create the scratch directory, run the setup and the pull) and ``fetch_result``
    (``cat`` of the remote file into the local one, then ``rm -f`` of the remote file), each preceded by
    ``check_master`` unless ``allow_new_login``.  Every user-supplied string reaches the remote shell as one
    ``shlex.quote``-d word.
    '''
    discharge = int(discharge)
    remote, check = _ssh(host, control_path, allow_new_login)
    server, local_dir = _plain("server", server), _plain("local_dir", local_dir)
    scratch_dir, python = _plain("scratch_dir", scratch_dir), _plain("python", python)
    if not scratch_dir.startswith("/") or ".." in scratch_dir.split("/"):
        raise ValueError("compose_fetch: scratch_dir must be an absolute path without '..'")
    if isinstance(setup, str) or any(isinstance(cmd, str) or not cmd for cmd in setup):
        raise ValueError("compose_fetch: setup is a list of argument vectors (lists of words)")
    setup = [[_plain("setup word", w) for w in cmd] for cmd in setup]
    spec = [(str(t), str(e)) for t, e in spec]
    remote_file = posixpath.join(scratch_dir, f"d3d_{discharge}_{_pull_key(discharge, spec)}.npz")
    pull = [["mkdir", "-p", "--", scratch_dir]] + setup + \
        [[python, "-c", _REMOTE_PULL, server, json.dumps(spec), remote_file, str(discharge)]]
    pull_cmd = _shell_join(["bash", "-l", "-c", " && ".join(_shell_join(c) for c in pull)])
    result = os.path.join(local_dir, os.path.basename(remote_file))
    back = _shell_join(["cat", "--", remote_file]) + " && " + _shell_join(["rm", "-f", "--", remote_file])
    steps = [("pull", remote(pull_cmd), int(timeout_s), None), ("fetch_result", remote(back), 900, result)]
    if check is not None:
        steps = [s for step in steps for s in (check, step)]
    return FetchPlan(discharge=discharge, spec=spec, steps=steps, result=result, remote_file=remote_file,
                     mode=_MODE[bool(allow_new_login)])


def compose_copy(discharge, remote_path, *, host, local_dir, control_path=None, allow_new_login=False,
                 timeout_s=900):
    '''Commands that copy one file (a k-file) from the user's login host: ``cat`` of ``remote_path`` (absolute, no
    ``..``) into ``local_dir``, with ``check_master`` first unless ``allow_new_login``.  Nothing remote is
    written.'''
    remote, check = _ssh(host, control_path, allow_new_login)
    remote_path, local_dir = _plain("remote_path", remote_path), _plain("local_dir", local_dir)
    if not remote_path.startswith("/") or ".." in remote_path.split("/") or remote_path.endswith("/"):
        raise ValueError("compose_copy: remote_path must be an absolute file path without '..'")
    result = os.path.join(local_dir, posixpath.basename(remote_path))
    steps = [("copy", remote(_shell_join(["cat", "--", remote_path])), int(timeout_s), result)]
    if check is not None:
        steps = [check] + steps
    return FetchPlan(discharge=int(discharge), spec=[("", remote_path)], steps=steps, result=result,
                     remote_file=None, mode=_MODE[bool(allow_new_login)])


def run_command(argv, timeout, stdout=None):
    '''Run one argument vector locally (no shell); ``stdout``: a file path that receives the standard output.
    Returns the ``subprocess.CompletedProcess``.  An ``execute`` for :func:`run_fetch`.'''
    if stdout is None:
        return subprocess.run(list(argv), stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                              stderr=subprocess.PIPE, timeout=timeout, check=False)
    with open(stdout, "wb") as fh:
        return subprocess.run(list(argv), stdin=subprocess.DEVNULL, stdout=fh, stderr=subprocess.PIPE,
                              timeout=timeout, check=False)


def run_fetch(plan, execute, stderr_chars=400):
    '''Run a :class:`FetchPlan` with ``execute(argv, timeout=..., stdout=...)`` (e.g. :func:`run_command`; required,
    no default).  A failed step's message ends with the last ``stderr_chars`` characters of its standard error.

    Runs the steps in order and stops at the first failure with :class:`FetchError` (no retry; nothing further is
    run on the remote host, and the message names a remote file left behind).  A step that exceeds its timeout or
    cannot be started fails the same way.  Returns the local path of the pulled file (None for a plan whose
    ``result`` is None: remote commands only, nothing copied back).
    '''
    if execute is None:
        raise ValueError("run_fetch needs execute= (e.g. run_command): nothing runs by default")
    if plan.result is not None:
        os.makedirs(os.path.dirname(plan.result) or ".", exist_ok=True)
    pulled = False
    for name, argv, timeout, stdout in plan.steps:
        try:
            res = execute(argv, timeout=timeout, stdout=stdout)
            rc = getattr(res, "returncode", res)
            what = f"return code {rc}"
        except subprocess.TimeoutExpired:
            rc, what = None, f"timed out after {timeout} s"
        except OSError as e:
            rc, what = None, f"could not start: {e}"
        if rc != 0:
            hint = ""
            if name == "check_master":
                hint = " -- the ssh connection you opened is not open (or not yours): " + OPEN_A_CONNECTION
            err = getattr(res, "stderr", None) if rc is not None else None
            if err:
                text = err.decode(errors="replace") if isinstance(err, bytes) else str(err)
                hint += " -- " + text.strip()[-int(stderr_chars):]
            if pulled:
                hint += f"; the remote file {plan.remote_file} may remain: remove it yourself"
            raise FetchError(f"fetch step '{name}' failed ({what}){hint}; stopped, nothing retried", step=name,
                             returncode=rc)
        if name == "pull":
            pulled = True
    if plan.result is None:
        return None
    if not os.path.isfile(plan.result) or os.path.getsize(plan.result) == 0:
        raise FetchError(f"fetch finished but {plan.result} is missing or empty", step="result")
    return plan.result


def load_pull(path):
    '''A pulled file to ``{(tree, expression): {"data", "dim0", "dim1", "units", "dim0_units", "dim1_units"} or
    {"error": text}}``'''
    with np.load(path, allow_pickle=False) as z:
        nodes = [str(n) for n in z["nodes"]]
        errs = json.loads(str(z["errors"]))
        out = {}
        for i, n in enumerate(nodes):
            tree, expr = n.split("\t", 1)
            if str(i) in errs:
                out[(tree, expr)] = {"error": errs[str(i)]}
                continue
            rec = {}
            for k in ("data", "dim0", "dim1", "units", "dim0_units", "dim1_units"):
                key = f"n{i}_{k}"
                if key in z.files:
                    rec[k] = str(z[key]) if k.endswith("units") else z[key]
            out[(tree, expr)] = rec
    return out


# =====================================================================================================
# The entry point
# =====================================================================================================
def fetch_discharge(discharge, path, connection, *, efit_tree, mse=False, equilibrium=False, thomson_tree=None,
                    thomson_revision="BLESSED", thomson_systems=("CORE", "TANGENTIAL"), profile_tree=None,
                    beam_tree=None, transport_tree=None, kfiles=(), kfile_source=None, extra=(), device=None,
                    times=None, refetch=False, dry_run=False, execute=run_command):
    '''Fetch one discharge into its discharge file ``path`` (created when absent, added to when present).

    @param discharge Discharge number
    @param path The discharge file (HDF5, layout in :mod:`.shot_file`); one file per discharge
    @param connection :class:`Connection` (login host, data server, scratch directory, the user's open connection)
    @param efit_tree EFIT tree whose measurement block is fetched (the ``magnetics`` item, always required)
    @param mse Fetch the EFIT run's MSE arrays (opt-in; needed only for a fit with MSE)
    @param equilibrium Fetch the EFIT run's g-file block (opt-in; for :func:`.equilibrium.write_gfile`, the prior
    equilibrium of a kinetic fit)
    @param thomson_tree Fetch Thomson scattering from this tree (opt-in; for comparisons, :func:`.checks.thomson_check`)
    @param thomson_revision, thomson_systems Thomson revision and systems
    @param profile_tree Fetch the fitted kinetic profiles of this tree and the input points of its ion-temperature fit
    (opt-in; for a kinetic fit)
    @param beam_tree Fetch the neutral-beam nodes of this tree (opt-in)
    @param transport_tree Fetch the stored transport-code points and run nodes of this tree (opt-in;
    :data:`TRANSPORT_CODE_POINTS`, :data:`TRANSPORT_CODE_THERMAL_POINTS`, :data:`TRANSPORT_CODE_RUN_NODES`)
    @param kfiles Absolute paths of k-files on the login host to copy into the file (opt-in)
    @param kfile_source Name the k-files are stored under (default: ``efit_tree``)
    @param extra Further ``(tree, expression)`` nodes (opt-in)
    @param device :class:`.device.Device`, or the path of the user's ``mhdin.dat`` (stored as it is and read when the
    tables are built, so fetching needs no compiled library): stored in the file so that the file alone feeds
    :func:`.fit_inputs.slice_tables`
    @param times Slice times [s] to check the fetched time bases against (reported in ``coverage``; nothing refused)
    @param refetch Fetch again what the file already holds
    @param dry_run Return what would be fetched, the connection mode and every command; run nothing, write nothing
    @param execute ``execute(argv, timeout=..., stdout=...)`` that runs one command (default :func:`run_command`)
    @result Report ``{"discharge", "path", "dry_run", "connection_mode", "commands", "items": {item: {"status",
    "source", "fetch", "in_file", ...}}, "coverage"}``; with ``dry_run`` the status of an item to fetch is
    ``"would fetch"``

    Every node still missing from the file, of every requested item, is pulled by ONE remote pull and ONE copy back
    (:func:`compose_fetch`); each k-file by one copy.  When the file already holds everything requested, no remote
    command runs at all.  The pulled nodes are written to the file item by item, each write crash-safe
    (:func:`.shot_file.writing`), so a fetch that stops keeps what it stored and a second call fetches only the
    rest.  :class:`FetchError` is raised when a command fails (the connection is closed, a timeout, the pull) or when
    the required ``magnetics`` item is not available; its message names the step or the nodes.
    '''
    discharge = int(discharge)
    if not isinstance(connection, Connection):
        raise ValueError("connection must be a Connection(host=..., server=..., scratch_dir=..., control_path=...)")
    nodes = request_nodes(efit_tree=efit_tree, mse=mse, equilibrium=equilibrium, thomson_tree=thomson_tree,
                          thomson_revision=thomson_revision,
                          thomson_systems=thomson_systems, profile_tree=profile_tree, beam_tree=beam_tree,
                          transport_tree=transport_tree, extra=extra)
    kfiles = [str(k) for k in kfiles]
    ksource = sf._name(kfile_source or efit_tree, "kfile_source")
    path = str(path)
    local_dir = path + ".transfer"
    held = _held(path, discharge, nodes, kfiles, ksource)
    kw = connection.compose_kwargs()
    report = {"discharge": discharge, "path": os.path.abspath(path), "dry_run": bool(dry_run),
              "connection_mode": connection.mode, "commands": [], "items": {}}
    todo = {}
    for item, ns in nodes.items():
        todo[item] = [n for n in ns if refetch or n.path not in held]
        report["items"][item] = {"source": ns[0].tree, "fetch": [n.expression for n in todo[item]],
                                 "in_file": len(ns) - len(todo[item]),
                                 "required_nodes": [n.expression for n in ns if n.required]}
    pull_nodes = [n for item in nodes for n in todo[item]]
    plan = compose_fetch(discharge, [(n.tree, n.expression) for n in pull_nodes], local_dir=local_dir, **kw) \
        if pull_nodes else None
    copies = []
    if kfiles:
        ktodo = [k for k in kfiles if refetch or _kfile_path(ksource, k) not in held]
        copies = [compose_copy(discharge, k, host=kw["host"], local_dir=local_dir, control_path=kw["control_path"],
                               allow_new_login=kw["allow_new_login"]) for k in ktodo]
        todo["kfiles"] = ktodo
        report["items"]["kfiles"] = {"source": ksource, "fetch": ktodo, "in_file": len(kfiles) - len(ktodo)}
    report["commands"] = [s[1] for p in ([plan] if plan else []) + copies for s in p.steps]
    for item, rec in report["items"].items():
        rec["status"] = ("would fetch" if dry_run else None) if todo[item] else "in file"
    if dry_run:
        return report
    request = {"discharge": discharge, "options": dict(efit_tree=efit_tree, mse=bool(mse),
                                                       equilibrium=bool(equilibrium), thomson_tree=thomson_tree,
                                                       thomson_revision=thomson_revision,
                                                       thomson_systems=list(thomson_systems),
                                                       profile_tree=profile_tree, beam_tree=beam_tree,
                                                       transport_tree=transport_tree, kfiles=kfiles,
                                                       kfile_source=ksource, extra=[list(e) for e in extra],
                                                       refetch=bool(refetch), times=times),
               "connection": dict(kw, mode=connection.mode), "commands": report["commands"],
               "started_utc": sf._now(),
               "items": {k: {kk: vv for kk, vv in v.items() if kk != "status"} for k, v in report["items"].items()}}
    with sf.writing(path, discharge, conventions=_CONVENTIONS) as h5:
        req = sf.append_request(h5, request)
    if isinstance(device, (str, os.PathLike)):
        sf.store_device_file(path, device, discharge)
    elif device is not None:
        sf.store_device(path, device, discharge)
    order = [i for i in sf.ITEMS if i in report["items"]]
    try:
        stage = "pull"
        if plan is not None:
            pulled_path = run_fetch(plan, execute)
            try:
                pulled = load_pull(pulled_path)
                sha = _sha256(pulled_path)
            finally:
                os.remove(pulled_path)
            for item in order:
                if item != "kfiles" and todo[item]:
                    report["items"][item].update(_write_item(path, discharge, item, nodes[item], pulled, sha, req))
        stage = "kfiles"
        if copies:
            report["items"]["kfiles"].update(_fetch_kfiles(path, discharge, copies, ksource, req, execute))
    except FetchError as e:
        for item in order:
            rec = report["items"][item]
            if rec["status"] is None and todo[item]:
                failed = item == "kfiles" or stage == "pull"
                rec.update(status="failed" if failed else "not fetched", reason=str(e) if failed else
                           f"the fetch stopped at '{e.step}'")
                _set(path, discharge, item, rec["source"], rec["status"], rec["reason"], req)
        _finish(path, discharge, req, "stopped", report)
        raise FetchError(f"{e} -- discharge file {path}: what was stored is kept; call fetch_discharge "
                         "again to fetch the rest", step=e.step, returncode=e.returncode) from None
    finally:
        if os.path.isdir(local_dir) and not os.listdir(local_dir):
            os.rmdir(local_dir)
    for item in order:
        if report["items"][item]["status"] == "in file":
            report["items"][item]["status"] = _item_status(path, item, report["items"][item]["source"])
    report["coverage"] = {} if not times else {float(t): sf.time_coverage(path, float(t)) for t in times}
    mag = report["items"]["magnetics"]
    if mag["status"] != "fetched":
        _finish(path, discharge, req, "required item not available", report)
        raise FetchError(f"required item 'magnetics' of discharge {discharge} is not available from tree "
                         f"{efit_tree!r}: {mag.get('reason')} -- check that the EFIT tree name is right and that it "
                         f"holds a run for this discharge; what was stored is kept in {path}")
    _finish(path, discharge, req, "done", report)
    return report


_CONVENTIONS = ("values as stored by the data server; this module's readers take EFIT's loop fluxes in Wb/rad in "
                "EFIT's sign (COCOS 7), probe angles AMP2 in degrees counter-clockwise from +R, F-coil currents in "
                "ampere-turns, E-coil currents, Ip and coil currents with the signs of the file, MTIME and GTIME in "
                "ms (see reader_units of each node)")




def _kfile_path(source, remote_path):
    return f"efit/{source}/kfiles/{sf._name(posixpath.basename(remote_path), 'k-file name')}"


def _held(path, discharge, nodes, kfiles, ksource):
    '''Storage paths of the requested nodes and k-files the file already holds: fetched, or recorded as not
    available by an earlier fetch (asked again only with ``refetch``)'''
    if not os.path.isfile(path):
        return set()
    with sf._h5py().File(path, "r") as h5:
        sf.check_meta(h5, path, discharge)
        paths = [n.path for ns in nodes.values() for n in ns] + [_kfile_path(ksource, k) for k in kfiles]
        return {p for p in paths if p in h5 and h5[p].attrs.get("kind") == "node"}


def _set(path, discharge, item, source, status, reason, req, **extra):
    with sf.writing(path, discharge) as h5:
        sf.set_status(h5, item, source, status=status, reason=reason, request=req, **extra)


def _finish(path, discharge, req, outcome, report):
    with sf.writing(path, discharge) as h5:
        sf.update_request(h5, req, outcome=outcome, finished_utc=sf._now(),
                          status={k: v.get("status") for k, v in report["items"].items()})


def _item_status(path, item, source):
    with sf._h5py().File(path, "r") as h5:
        return sf.status(h5).get(item, {}).get(source, {}).get("status", "fetched")


def _write_item(path, discharge, item, all_nodes, pulled, sha, req):
    '''Write one item's pulled nodes and set its status from the nodes now in the file (one crash-safe write)'''
    by_key = {(n.tree, n.expression): n for n in all_nodes}
    with sf.writing(path, discharge) as h5:
        for key, rec in pulled.items():
            n = by_key.get(key)
            if n is not None:
                sf.write_node(h5, n.path, rec, tree=n.tree, expression=n.expression, item=item, request=req,
                              reader_units=n.reader_units)
        missing = [n for n in all_nodes if not sf.has_node(h5, n.path)]
        req_missing = [n for n in missing if n.required]
        why = {n.expression: str(h5[n.path].attrs.get("reason", "not pulled")) if n.path in h5 else "not pulled"
               for n in missing}
        if req_missing or len(missing) == len(all_nodes):
            st = "not available"
            shown = req_missing or missing
            reason = (f"{len(shown)} node(s) the item needs are not available, e.g. {shown[0].expression}: "
                      f"{why[shown[0].expression]}")
        else:
            st, reason = "fetched", ""
        sf.set_status(h5, item, all_nodes[0].tree, status=st, reason=reason, request=req,
                      missing_required=[n.expression for n in req_missing],
                      missing_optional=[n.expression for n in missing if not n.required], transfer_sha256=sha)
    return {"status": st, "reason": reason, "missing": why}


def _fetch_kfiles(path, discharge, plans, source, req, execute):
    '''Copy each k-file; a file the login host cannot read (the remote ``cat`` fails) is recorded as not
    available; a failed connection (ssh return code 255, a timeout, a closed connection) stops the fetch.'''
    missing = {}
    for plan in plans:
        remote_path = plan.spec[0][1]
        try:
            local = run_fetch(plan, execute)
        except FetchError as e:
            if e.returncode in (None, 255) or e.step != "copy":
                raise
            missing[remote_path] = str(e)
            continue
        try:
            sf.add_kfile(path, discharge, local, source=source, origin=remote_path, request=req)
        finally:
            os.remove(local)
    st = "fetched" if not missing else "not available"
    reason = "" if not missing else f"{len(missing)} k-file(s) not copied: " + "; ".join(missing)
    with sf.writing(path, discharge) as h5:
        sf.set_status(h5, "kfiles", source, status=st, reason=reason, request=req, missing_optional=sorted(missing))
    return {"status": st, "reason": reason, "missing": missing}


def _sha256(p):
    with open(p, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()
