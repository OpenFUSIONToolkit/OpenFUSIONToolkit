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
| ``magnetics`` | ``efit_tree`` (required) | always | the EFIT run's measurement block (:data:`MAGNETICS_NODES`); ``BCENTR``, ``RZERO``, ``GTIME`` |
| ``mse`` | ``mse=True`` | off | the EFIT run's MSE arrays (:data:`MSE_NODES`) |
| ``kfiles`` | ``kfiles=[remote paths]`` | none | k-files copied from the login host |
| ``thomson`` | ``thomson_tree=`` | off | :data:`THOMSON_QUANTITIES` per system of ``thomson_systems`` |
| ``profiles`` | ``profile_tree=`` | off | :data:`PROFILE_FIT_NODES` |
| ``beams`` | ``beam_tree=`` | off | power, time, voltage and gas per beam of :data:`BEAM_NAMES` |
| ``transport_code`` | ``transport_tree=`` | off | :data:`TRANSPORT_CODE_POINTS` |
| ``extra`` | ``extra=[(tree, expression)]`` | none | as given |

A node is either required by its item or optional.  The ``magnetics`` item is required: when one of its required
nodes is not available, the fetch stores what it got and then raises :class:`FetchError` naming the nodes.  Any other
item that the server cannot deliver is recorded as ``not available`` with the server's reason, and the fetch goes on.

Each item is pulled by its own commands (:func:`compose_fetch`: a pull on the login host, a copy back, a cleanup),
so a fetch that stops part-way keeps what was stored; calling again fetches only what the file does not hold yet
(``refetch=True`` fetches again).  A fetch stops at the first failed command and never retries; a command that runs
longer than its timeout fails.  ``dry_run=True`` returns every command that would run and runs none.

What the commands do to the network: by default every remote command is an ordinary ``ssh`` call with the user's
ssh configuration (``BatchMode=yes``: no password prompt), so it MAY open a new connection and authenticate with the
user's keys or agent.  With ``require_existing_connection=True`` every remote command is preceded by ``ssh -O
check`` on the user's control socket and carries ``ControlMaster=no`` with ``ProxyCommand=false``: when the socket
is gone, ssh runs ``false`` instead of connecting and the step fails locally (OpenSSH ``ssh_config(5)``).  Commands
are argument vectors; the one remote command string is built from ``shlex.quote``-d words and needs a POSIX shell on
the login host.  The only remote file written is the pulled file, inside the user-named scratch directory, removed
after it is copied back.  Host names, user names, paths, discharge numbers and tree names are always arguments.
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
from .tables import EFIT_GROUP_NODES, EFIT_NODE_UNITS, MSE_GEOMETRY_NODES

# =====================================================================================================
# What can be fetched
# =====================================================================================================
#: EFIT measurement nodes of the ``magnetics`` item: required (the groups :func:`.tables.efit_array_tables` builds
#: for a magnetics fit) and optional (``PSIREF``, needed only for relative loop storage; the diamagnetic flux).
MAGNETICS_NODES = ("MTIME",) + tuple(n for g in ("flux_loop", "bpol_probe", "f_coil", "e_coil", "ip")
                                     for n in EFIT_GROUP_NODES[g])
MAGNETICS_OPTIONAL_NODES = ("PSIREF",) + EFIT_GROUP_NODES["diamagnetic_flux"]
#: The run's vacuum field and its radius, for the signed ``F0`` (optional; OMAS ``_efit.json`` g-file block).
GEQDSK_NODES = ("BCENTR", "RZERO", "GTIME")
#: EFIT MSE nodes of the ``mse`` item (``A5GAM`` .. ``A7GAM`` optional: the reader takes absent ones as 0).
MSE_NODES = EFIT_GROUP_NODES["mse"] + MSE_GEOMETRY_NODES[:6]
MSE_OPTIONAL_NODES = MSE_GEOMETRY_NODES[6:]
#: Thomson quantities per system; OMAS ``d3d.py``, ``thomson_scattering_hardware`` (``.TS.<revision>.<system>``).
THOMSON_QUANTITIES = ("DENSITY", "DENSITY_E", "TEMP", "TEMP_E", "TIME", "R", "Z")
#: Profile-fit nodes of a profile-fit tree (tree name an argument); OMAS ``d3d.py`` core-profiles mapping.
PROFILE_FIT_NODES = ("EDENSFIT", "ETEMPFIT", "ITEMPFIT", "ZDENSFIT", "TROTFIT")
#: Neutral-beam names and per-beam node fields; OMAS ``d3d.py``, ``nbi_active_hardware``.
BEAM_NAMES = ("30L", "30R", "15L", "15R", "21L", "21R", "33L", "33R")
#: Stored transport-code point names used by :func:`.fit_inputs.transport_code_sources` (tree name an argument).
TRANSPORT_CODE_POINTS = ("EQU:PRESS_BEAM", "HCD:J_CD", "NBI:J_NBCD", "EQU:RMAJ0")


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


def request_nodes(*, efit_tree, mse=False, thomson_tree=None, thomson_revision="BLESSED",
                  thomson_systems=("CORE", "TANGENTIAL"), profile_tree=None, beam_tree=None, transport_tree=None,
                  extra=()):
    '''The nodes of a fetch per item, ``{item: [Node]}``; every tree name is the caller's.

    @param efit_tree EFIT tree whose measurement block is the reconstruction input (required)
    @param mse Add the EFIT run's MSE arrays
    @param thomson_tree Add Thomson scattering from this tree, revision ``thomson_revision`` (OMAS's default name),
    systems ``thomson_systems``
    @param profile_tree Add the fitted kinetic profiles of this profile-fit tree
    @param beam_tree Add the neutral-beam nodes of this tree
    @param transport_tree Add the transport-code points of this tree
    @param extra Further ``(tree, expression)`` pairs (``tree = ""`` for expressions that need no tree)
    '''
    t = sf._name(efit_tree, "efit_tree")
    meas = f"\\{t}::TOP.MEASUREMENTS."
    out = {"magnetics": [Node("magnetics", f"efit/{t}/measurements/{n}", t, meas + n, True, EFIT_NODE_UNITS.get(n))
                         for n in MAGNETICS_NODES]
           + [Node("magnetics", f"efit/{t}/measurements/{n}", t, meas + n, False, EFIT_NODE_UNITS.get(n))
              for n in MAGNETICS_OPTIONAL_NODES]
           + [Node("magnetics", f"efit/{t}/geqdsk/{n}", t, f"\\{t}::TOP.RESULTS.GEQDSK.{n}", False,
                   EFIT_NODE_UNITS.get(n)) for n in GEQDSK_NODES]}
    if mse:
        out["mse"] = [Node("mse", f"efit/{t}/mse/{n}", t, meas + n, n in MSE_NODES, EFIT_NODE_UNITS.get(n))
                      for n in MSE_NODES + MSE_OPTIONAL_NODES]
    if thomson_tree:
        tt, rev = sf._name(thomson_tree, "thomson_tree"), sf._name(thomson_revision, "thomson_revision")
        out["thomson"] = [Node("thomson", f"thomson/{tt}/{sf._name(s, 'Thomson system')}/{q}", tt,
                               f"\\{tt}::TOP.TS.{rev}.{s}:{q}", False) for s in thomson_systems
                          for q in THOMSON_QUANTITIES]
    if profile_tree:
        pt = sf._name(profile_tree, "profile_tree")
        out["profiles"] = [Node("profiles", f"profiles/{pt}/{n}", pt, f"\\TOP.PROFILES.{n}", False)
                           for n in PROFILE_FIT_NODES]
    if beam_tree:
        bt = sf._name(beam_tree, "beam_tree")
        out["beams"] = [Node("beams", f"beams/{bt}/{b}/{f}", bt, f"\\{bt}::TOP.NB{b}.{f}_{b}", False)
                        for b in BEAM_NAMES for f in ("PINJ", "TINJ")]
        out["beams"] += [Node("beams", f"beams/{bt}/{b}/{f}", bt, f"\\{bt}::TOP.NB{b}.{f}", False)
                         for b in BEAM_NAMES for f in ("VBEAM", "GAS")]
    if transport_tree:
        ct = sf._name(transport_tree, "transport_tree")
        out["transport_code"] = [Node("transport_code", f"transport_code/{ct}/{p}", ct, f"\\{ct}::TOP.{p}", False)
                                 for p in TRANSPORT_CODE_POINTS]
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
    file; ``remote_file``: the one remote file the pull writes (inside the scratch directory; None for a copy).
    '''
    discharge: int
    spec: list
    steps: list
    result: str
    remote_file: Optional[str]
    mode: str


@dataclass
class Connection:
    '''How to reach the data: the user's login host and the data server as seen from it.  Nothing here has a
    default host, user or path.

    @param host The ssh destination: a host or an alias of the user's ssh configuration (no leading ``-``)
    @param server Data server as seen from the login host
    @param scratch_dir Absolute directory on the login host for the pulled file (created when absent; the only
    remote write)
    @param setup Commands that prepare the user's Python with MDSplus on the login host, each an argument vector
    (e.g. ``[["module", "load", "<module>"]]``), run in a login bash before the pull
    @param python The Python on the login host
    @param timeout_s Timeout of one pull [s]
    @param require_existing_connection Use only the user's open master connection (needs ``control_path``)
    @param control_path The user's ssh control socket
    '''
    host: str
    server: str
    scratch_dir: str
    setup: list = field(default_factory=list)
    python: str = "python3"
    timeout_s: int = 3600
    require_existing_connection: bool = False
    control_path: Optional[str] = None

    def compose_kwargs(self):
        return dict(host=self.host, server=self.server, scratch_dir=self.scratch_dir, setup=self.setup,
                    python=self.python, timeout_s=self.timeout_s,
                    require_existing_connection=self.require_existing_connection, control_path=self.control_path)


def _plain(name, s):
    if not isinstance(s, str) or not s:
        raise ValueError(f"compose_fetch: {name} is required (a non-empty string; no default)")
    if re.search(r"[\x00-\x1f]", s):
        raise ValueError(f"compose_fetch: {name} contains a control character")
    return s


def _pull_key(discharge, spec):
    text = json.dumps({"discharge": int(discharge), "spec": [list(map(str, s)) for s in spec]}, sort_keys=True)
    return hashlib.sha256(text.encode()).hexdigest()[:16]


def _ssh(host, require_existing_connection, control_path):
    '''``(remote(cmd) -> argv, check step or None)`` for one login host'''
    host = _plain("host", host)
    if host.startswith("-") or re.search(r"\s", host):
        raise ValueError("compose_fetch: host must not start with '-' or contain white space")
    if require_existing_connection:
        control_path = _plain("control_path", control_path)
        opts = ["-S", control_path, "-o", "ControlMaster=no", "-o", "ProxyCommand=false",
                "-o", "CanonicalizeHostname=no", "-o", "BatchMode=yes"]
        check = ("check_master", ["ssh", "-S", control_path, "-O", "check", "--", host], 15, None)
    else:
        if control_path is not None:
            raise ValueError("compose_fetch: control_path is used only with require_existing_connection=True")
        opts, check = ["-o", "BatchMode=yes"], None

    def remote(cmd):
        return ["ssh"] + opts + ["--", host, cmd]
    return remote, check


def compose_fetch(discharge, spec, *, host, scratch_dir, server, local_dir, setup=(), python="python3",
                  timeout_s=3600, require_existing_connection=False, control_path=None):
    '''Commands that pull ``spec`` for one discharge on the user's login host (the arguments of
    :class:`Connection`, plus the node list and a local directory).

    @param discharge Discharge number (the caller's)
    @param spec Node list ``[(tree, expression)]``
    @param local_dir Local directory for the pulled file
    @param require_existing_connection Use only the user's open master connection: ``ssh -O check`` on
    ``control_path`` before EVERY remote command, and every remote command with ``ControlMaster=no`` and
    ``ProxyCommand=false`` (when the socket is gone ssh fails locally instead of connecting); requires
    ``control_path``.  False (default): plain ``ssh`` with the user's configuration, which may open a connection
    and authenticate.

    Steps: ``pull`` (create the scratch directory, run the setup and the pull), ``fetch_result`` (``cat`` of the
    remote file into the local one), ``cleanup`` (``rm -f`` of the remote file); with
    ``require_existing_connection`` each is preceded by ``check_master``.  Every user-supplied string reaches the
    remote shell as one ``shlex.quote``-d word.
    '''
    discharge = int(discharge)
    remote, check = _ssh(host, require_existing_connection, control_path)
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
    pull_cmd = shlex.join(["bash", "-l", "-c", " && ".join(shlex.join(c) for c in pull)])
    result = os.path.join(local_dir, os.path.basename(remote_file))
    steps = [("pull", remote(pull_cmd), int(timeout_s), None),
             ("fetch_result", remote(shlex.join(["cat", "--", remote_file])), 900, result),
             ("cleanup", remote(shlex.join(["rm", "-f", "--", remote_file])), 60, None)]
    if check is not None:
        steps = [s for step in steps for s in (check, step)]
    return FetchPlan(discharge=discharge, spec=spec, steps=steps, result=result, remote_file=remote_file,
                     mode="existing connection only" if require_existing_connection else "user's ssh configuration")


def compose_copy(discharge, remote_path, *, host, local_dir, require_existing_connection=False, control_path=None,
                 timeout_s=900):
    '''Commands that copy one file (a k-file) from the user's login host: ``cat`` of ``remote_path`` (absolute, no
    ``..``) into ``local_dir`` (with ``check_master`` first under ``require_existing_connection``).  Nothing remote
    is written.'''
    remote, check = _ssh(host, require_existing_connection, control_path)
    remote_path, local_dir = _plain("remote_path", remote_path), _plain("local_dir", local_dir)
    if not remote_path.startswith("/") or ".." in remote_path.split("/") or remote_path.endswith("/"):
        raise ValueError("compose_copy: remote_path must be an absolute file path without '..'")
    result = os.path.join(local_dir, posixpath.basename(remote_path))
    steps = [("copy", remote(shlex.join(["cat", "--", remote_path])), int(timeout_s), result)]
    if check is not None:
        steps = [check] + steps
    return FetchPlan(discharge=int(discharge), spec=[("", remote_path)], steps=steps, result=result,
                     remote_file=None,
                     mode="existing connection only" if require_existing_connection else "user's ssh configuration")


def run_command(argv, timeout, stdout=None):
    '''Run one argument vector locally (no shell); ``stdout``: a file path that receives the standard output.
    Returns the ``subprocess.CompletedProcess``.  An ``execute`` for :func:`run_fetch`.'''
    if stdout is None:
        return subprocess.run(list(argv), stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                              stderr=subprocess.PIPE, timeout=timeout, check=False)
    with open(stdout, "wb") as fh:
        return subprocess.run(list(argv), stdin=subprocess.DEVNULL, stdout=fh, stderr=subprocess.PIPE,
                              timeout=timeout, check=False)


def run_fetch(plan, execute):
    '''Run a :class:`FetchPlan` with ``execute(argv, timeout=..., stdout=...)`` (e.g. :func:`run_command`; required,
    no default).

    Runs the steps in order and stops at the first failure with :class:`FetchError` (no retry; nothing further is
    run on the remote host, and the message names a remote file left behind).  A step that exceeds its timeout or
    cannot be started fails the same way.  Returns the local path of the pulled file.
    '''
    if execute is None:
        raise ValueError("run_fetch needs execute= (e.g. run_command): nothing runs by default")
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
                hint = " -- the ssh master connection is not open: open it yourself, then call again"
            err = getattr(res, "stderr", None) if rc is not None else None
            if err:
                hint += " -- " + (err.decode(errors="replace") if isinstance(err, bytes) else str(err)).strip()[-400:]
            if pulled and name != "cleanup":
                hint += f"; the remote file {plan.remote_file} may remain: remove it yourself"
            elif pulled:
                hint += f"; the remote file {plan.remote_file} was not removed: remove it yourself"
            raise FetchError(f"fetch step '{name}' failed ({what}){hint}; stopped, nothing retried", step=name,
                             returncode=rc)
        if name == "pull":
            pulled = True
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
def fetch_discharge(discharge, path, connection, *, efit_tree, mse=False, thomson_tree=None,
                    thomson_revision="BLESSED", thomson_systems=("CORE", "TANGENTIAL"), profile_tree=None,
                    beam_tree=None, transport_tree=None, kfiles=(), kfile_source=None, extra=(), device=None,
                    times=None, refetch=False, dry_run=False, execute=run_command):
    '''Fetch one discharge into its discharge file ``path`` (created when absent, added to when present).

    @param discharge Discharge number
    @param path The discharge file (HDF5, layout in :mod:`.shot_file`); one file per discharge
    @param connection :class:`Connection` (login host, data server, scratch directory, ...)
    @param efit_tree EFIT tree whose measurement block is fetched (the ``magnetics`` item, always required)
    @param mse Fetch the EFIT run's MSE arrays (opt-in; needed only for a fit with MSE)
    @param thomson_tree Fetch Thomson scattering from this tree (opt-in; for comparisons, :func:`.checks.thomson_check`)
    @param thomson_revision, thomson_systems Thomson revision and systems
    @param profile_tree Fetch the fitted kinetic profiles of this tree (opt-in; for a kinetic fit)
    @param beam_tree Fetch the neutral-beam nodes of this tree (opt-in)
    @param transport_tree Fetch the stored transport-code points of this tree (opt-in)
    @param kfiles Absolute paths of k-files on the login host to copy into the file (opt-in)
    @param kfile_source Name the k-files are stored under (default: ``efit_tree``)
    @param extra Further ``(tree, expression)`` nodes (opt-in)
    @param device :class:`.device.Device` or the path of the user's ``mhdin.dat``: stored in the file so that the
    file alone feeds :func:`.fit_inputs.slice_tables`
    @param times Slice times [s] to check the fetched time bases against (reported in ``coverage``; nothing refused)
    @param refetch Fetch again what the file already holds
    @param dry_run Return what would be fetched and every command, run nothing and write nothing
    @param execute ``execute(argv, timeout=..., stdout=...)`` that runs one command (default :func:`run_command`)
    @result Report ``{"discharge", "path", "dry_run", "items": {item: {"status", "source", "fetch", "in_file",
    "commands", ...}}, "coverage"}``; with ``dry_run`` the status of an item to fetch is ``"would fetch"``

    The file is written after each item, so a fetch that fails part-way keeps what it stored and a second call
    fetches only the rest.  :class:`FetchError` is raised when a command fails (connection, timeout, the pull) or
    when the required ``magnetics`` item is not available; its message names the step or the nodes.
    '''
    discharge = int(discharge)
    if not isinstance(connection, Connection):
        raise ValueError("connection must be a Connection(host=..., server=..., scratch_dir=...)")
    nodes = request_nodes(efit_tree=efit_tree, mse=mse, thomson_tree=thomson_tree, thomson_revision=thomson_revision,
                          thomson_systems=thomson_systems, profile_tree=profile_tree, beam_tree=beam_tree,
                          transport_tree=transport_tree, extra=extra)
    kfiles = [str(k) for k in kfiles]
    ksource = sf._name(kfile_source or efit_tree, "kfile_source")
    if isinstance(device, (str, os.PathLike)):
        from .device import device_from_mhdin
        device = device_from_mhdin(device)
    path = str(path)
    local_dir = path + ".transfer"
    held = _held(path, discharge, nodes, kfiles, ksource)
    kw = connection.compose_kwargs()
    report = {"discharge": discharge, "path": os.path.abspath(path), "dry_run": bool(dry_run), "items": {}}
    plans = {}
    for item, ns in nodes.items():
        todo = [n for n in ns if refetch or n.path not in held]
        rec = {"source": ns[0].tree, "fetch": [n.expression for n in todo], "in_file": len(ns) - len(todo),
               "required_nodes": [n.expression for n in ns if n.required]}
        if todo:
            plans[item] = (todo, compose_fetch(discharge, [(n.tree, n.expression) for n in todo],
                                               local_dir=local_dir, **kw))
            rec["commands"] = [s[1] for s in plans[item][1].steps]
        rec["status"] = "would fetch" if (dry_run and todo) else ("in file" if not todo else None)
        report["items"][item] = rec
    if kfiles:
        todo = [k for k in kfiles if refetch or _kfile_path(ksource, k) not in held]
        plans["kfiles"] = (todo, [compose_copy(discharge, k, host=kw["host"], local_dir=local_dir,
                                               require_existing_connection=kw["require_existing_connection"],
                                               control_path=kw["control_path"]) for k in todo])
        report["items"]["kfiles"] = {"source": ksource, "fetch": todo, "in_file": len(kfiles) - len(todo),
                                     "commands": [s[1] for p in plans["kfiles"][1] for s in p.steps],
                                     "status": "would fetch" if (dry_run and todo) else
                                     ("in file" if not todo else None)}
    if dry_run:
        return report
    request = {"discharge": discharge, "options": dict(efit_tree=efit_tree, mse=bool(mse), thomson_tree=thomson_tree,
                                                       thomson_revision=thomson_revision,
                                                       thomson_systems=list(thomson_systems),
                                                       profile_tree=profile_tree, beam_tree=beam_tree,
                                                       transport_tree=transport_tree, kfiles=kfiles,
                                                       kfile_source=ksource, extra=[list(e) for e in extra],
                                                       refetch=bool(refetch), times=times),
               "connection": {k: v for k, v in kw.items()}, "started_utc": sf._now(),
               "items": {k: {kk: vv for kk, vv in v.items() if kk != "status"} for k, v in report["items"].items()}}
    h5 = sf.open_shot_file(path, discharge, conventions=_CONVENTIONS)
    try:
        req = sf.append_request(h5, request)
    finally:
        h5.close()
    if device is not None:
        sf.store_device(path, device, discharge)
    order = [i for i in sf.ITEMS if i in report["items"]]
    try:
        for k, item in enumerate(order):
            rec = report["items"][item]
            if item not in plans:
                rec["status"] = _item_status(path, discharge, item, rec["source"])
                continue
            try:
                if item == "kfiles":
                    rec.update(_fetch_kfiles(path, discharge, plans[item][1], ksource, req, execute))
                else:
                    rec.update(_fetch_item(path, discharge, item, nodes[item], plans[item][1], req, execute))
            except FetchError as e:
                _set(path, discharge, item, rec["source"], "failed", str(e), req)
                rec.update(status="failed", reason=str(e))
                for later in order[k + 1:]:
                    if later in plans:
                        _set(path, discharge, later, report["items"][later]["source"], "not fetched",
                             f"the fetch stopped when '{item}' failed", req)
                        report["items"][later]["status"] = "not fetched"
                _finish(path, discharge, req, "stopped", report)
                raise FetchError(f"{e} -- discharge file {path}: what was stored is kept; call fetch_discharge "
                                 "again to fetch the rest", step=e.step, returncode=e.returncode) from None
    finally:
        if os.path.isdir(local_dir) and not os.listdir(local_dir):
            os.rmdir(local_dir)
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
    h5 = sf.open_shot_file(path, discharge)
    try:
        sf.set_status(h5, item, source, status=status, reason=reason, request=req, **extra)
    finally:
        h5.close()


def _finish(path, discharge, req, outcome, report):
    h5 = sf.open_shot_file(path, discharge)
    try:
        sf.update_request(h5, req, outcome=outcome, finished_utc=sf._now(),
                          status={k: v.get("status") for k, v in report["items"].items()})
    finally:
        h5.close()


def _item_status(path, discharge, item, source):
    h5 = sf.open_shot_file(path, discharge)
    try:
        return sf.status(h5).get(item, {}).get(source, {}).get("status", "fetched")
    finally:
        h5.close()


def _fetch_item(path, discharge, item, all_nodes, plan, req, execute):
    '''Run one item's pull, write its nodes, set its status from the nodes now in the file'''
    pulled_path = run_fetch(plan, execute)
    try:
        pulled = load_pull(pulled_path)
        sha = _sha256(pulled_path)
    finally:
        os.remove(pulled_path)
    by_key = {(n.tree, n.expression): n for n in all_nodes}
    h5 = sf.open_shot_file(path, discharge)
    try:
        for key, rec in pulled.items():
            n = by_key.get(key)
            if n is None:
                raise FetchError(f"the pulled file holds a node that was not requested: {key}", step="result")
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
    finally:
        h5.close()
    return {"status": st, "reason": reason, "missing": why}


def _fetch_kfiles(path, discharge, plans, source, req, execute):
    '''Copy each k-file; a file the login host cannot read (the remote ``cat`` fails) is recorded as not
    available; a failed connection (ssh return code 255, a timeout, a closed master) stops the fetch.'''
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
    h5 = sf.open_shot_file(path, discharge)
    try:
        st = "fetched" if not missing else "not available"
        reason = "" if not missing else f"{len(missing)} k-file(s) not copied: " + "; ".join(missing)
        sf.set_status(h5, "kfiles", source, status=st, reason=reason, request=req, missing_optional=sorted(missing))
    finally:
        h5.close()
    return {"status": st, "reason": reason, "missing": missing}


def _sha256(p):
    with open(p, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()
