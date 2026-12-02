#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! Data fetch on a login host the user names, with the user's own ssh configuration
'''
import hashlib
import json
import os
import posixpath
import re
import shlex
import shutil
import subprocess
from dataclasses import dataclass

import numpy as np

from .tables import EFIT_MEASUREMENT_NODES

# =====================================================================================================
# Fetch (on a login host the user names, with the user's ssh configuration) and cache
# =====================================================================================================
#: Profile-fit nodes of a profile-fit tree (tree name an argument); OMAS ``d3d.py`` core-profiles mapping.
PROFILE_FIT_NODES = ("EDENSFIT", "ETEMPFIT", "ITEMPFIT", "ZDENSFIT", "TROTFIT")
#: Neutral-beam names and per-beam node fields; OMAS ``d3d.py``, ``nbi_active_hardware``.
BEAM_NAMES = ("30L", "30R", "15L", "15R", "21L", "21R", "33L", "33R")
#: Stored transport-code point names used by :func:`transport_code_sources` (tree name an argument).
TRANSPORT_CODE_POINTS = ("EQU:PRESS_BEAM", "HCD:J_CD", "NBI:J_NBCD", "EQU:RMAJ0")


def node_spec(*, efit_tree=None, profile_tree=None, transport_tree=None, beam_tree=None, extra=()):
    '''Node list ``[(tree, TDI expression)]`` of the named node sets.  Every tree name is the caller's.

    ``efit_tree``: :data:`EFIT_MEASUREMENT_NODES` as ``\\TREE::TOP.MEASUREMENTS.NAME`` (the OMAS form);
    ``profile_tree``: :data:`PROFILE_FIT_NODES` as ``\\TOP.PROFILES.NAME``; ``transport_tree``:
    :data:`TRANSPORT_CODE_POINTS` as ``\\TREE::TOP.POINT``; ``beam_tree``: per beam of :data:`BEAM_NAMES` the
    injected power and time, voltage and gas (OMAS form); ``extra``: further ``(tree, expression)`` pairs
    (``tree = ""`` for expressions that need no tree).
    '''
    spec = []
    if efit_tree:
        spec += [(efit_tree, f"\\{efit_tree}::TOP.MEASUREMENTS.{n}") for n in EFIT_MEASUREMENT_NODES]
    if profile_tree:
        spec += [(profile_tree, f"\\TOP.PROFILES.{n}") for n in PROFILE_FIT_NODES]
    if transport_tree:
        spec += [(transport_tree, f"\\{transport_tree}::TOP.{p}") for p in TRANSPORT_CODE_POINTS]
    if beam_tree:
        for b in BEAM_NAMES:
            spec += [(beam_tree, f"\\{beam_tree}::TOP.NB{b}.{f}_{b}") for f in ("PINJ", "TINJ")]
            spec += [(beam_tree, f"\\{beam_tree}::TOP.NB{b}.{f}") for f in ("VBEAM", "GAS")]
    for tree, expr in extra:
        spec.append((str(tree), str(expr)))
    if not spec:
        raise ValueError("node_spec: no node set selected")
    for tree, expr in spec:
        if re.search(r"[\x00-\x1f]", tree + expr):
            raise ValueError(f"node_spec: control character in {tree!r} / {expr!r}")
    return spec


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
    '''A fetch step failed; the fetch stopped there (no retry)'''


@dataclass
class FetchPlan:
    '''The commands of one pull, composed by :func:`compose_fetch` and never run by it.

    ``steps``: ``[(name, argv, timeout_s, stdout_path or None)]`` in order; ``result``: local path of the pulled
    file; ``remote_file``: the one remote file the pull writes (inside the scratch directory).
    '''
    discharge: int
    spec: list
    steps: list
    result: str
    remote_file: str
    mode: str


def _plain(name, s):
    if not isinstance(s, str) or not s:
        raise ValueError(f"compose_fetch: {name} is required (a non-empty string; no default)")
    if re.search(r"[\x00-\x1f]", s):
        raise ValueError(f"compose_fetch: {name} contains a control character")
    return s


def compose_fetch(discharge, spec, *, host, scratch_dir, server, local_dir, setup=(), python="python3",
                  timeout_s=3600, require_existing_connection=False, control_path=None):
    '''Commands that pull ``spec`` for one discharge on the user's login host.

    @param discharge Discharge number (the caller's)
    @param spec Node list (:func:`node_spec`)
    @param host The ssh destination: a host or an alias of the user's ssh configuration (no leading ``-``)
    @param scratch_dir Absolute directory on the login host for the pulled file (created when absent; the only
    remote write)
    @param server Data server as seen from the login host
    @param local_dir Local directory for the pulled file
    @param setup Commands that prepare the user's Python with MDSplus on the login host, each an argument vector
    (e.g. ``[["module", "load", "<module>"]]``), run in a login bash before the pull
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
    host, server, local_dir = _plain("host", host), _plain("server", server), _plain("local_dir", local_dir)
    scratch_dir, python = _plain("scratch_dir", scratch_dir), _plain("python", python)
    if host.startswith("-") or re.search(r"\s", host):
        raise ValueError("compose_fetch: host must not start with '-' or contain white space")
    if not scratch_dir.startswith("/") or ".." in scratch_dir.split("/"):
        raise ValueError("compose_fetch: scratch_dir must be an absolute path without '..'")
    if require_existing_connection:
        control_path = _plain("control_path", control_path)
    elif control_path is not None:
        raise ValueError("compose_fetch: control_path is used only with require_existing_connection=True")
    if isinstance(setup, str) or any(isinstance(cmd, str) or not cmd for cmd in setup):
        raise ValueError("compose_fetch: setup is a list of argument vectors (lists of words)")
    setup = [[_plain("setup word", w) for w in cmd] for cmd in setup]
    spec = [(str(t), str(e)) for t, e in spec]
    remote_file = posixpath.join(scratch_dir, f"d3d_{discharge}_{FetchCache.key(discharge, spec)}.npz")
    pull = [["mkdir", "-p", "--", scratch_dir]] + setup + \
        [[python, "-c", _REMOTE_PULL, server, json.dumps(spec), remote_file, str(discharge)]]
    pull_cmd = shlex.join(["bash", "-l", "-c", " && ".join(shlex.join(c) for c in pull)])
    if require_existing_connection:
        opts = ["-S", control_path, "-o", "ControlMaster=no", "-o", "ProxyCommand=false",
                "-o", "CanonicalizeHostname=no", "-o", "BatchMode=yes"]
        check = ("check_master", ["ssh", "-S", control_path, "-O", "check", "--", host], 15, None)
    else:
        opts = ["-o", "BatchMode=yes"]
        check = None

    def remote(cmd):
        return ["ssh"] + opts + ["--", host, cmd]

    result = os.path.join(local_dir, os.path.basename(remote_file))
    steps = [("pull", remote(pull_cmd), int(timeout_s), None),
             ("fetch_result", remote(shlex.join(["cat", "--", remote_file])), 900, result),
             ("cleanup", remote(shlex.join(["rm", "-f", "--", remote_file])), 60, None)]
    if check is not None:
        steps = [s for step in steps for s in (check, step)]
    return FetchPlan(discharge=discharge, spec=spec, steps=steps, result=result, remote_file=remote_file,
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
    run on the remote host, and the message names a remote file left behind).  Returns the local path of the pulled
    file.
    '''
    if execute is None:
        raise ValueError("run_fetch needs execute= (e.g. run_command): nothing runs by default")
    os.makedirs(os.path.dirname(plan.result) or ".", exist_ok=True)
    pulled = False
    for name, argv, timeout, stdout in plan.steps:
        res = execute(argv, timeout=timeout, stdout=stdout)
        rc = getattr(res, "returncode", res)
        if rc != 0:
            hint = ""
            if name == "check_master":
                hint = " -- the ssh master connection is not open: open it yourself, then call again"
            if pulled and name != "cleanup":
                hint += f"; the remote file {plan.remote_file} may remain: remove it yourself"
            elif pulled:
                hint += f"; the remote file {plan.remote_file} was not removed: remove it yourself"
            raise FetchError(f"fetch step '{name}' failed (return code {rc}){hint}; stopped, nothing retried")
        if name == "pull":
            pulled = True
    if not os.path.isfile(plan.result) or os.path.getsize(plan.result) == 0:
        raise FetchError(f"fetch finished but {plan.result} is missing or empty")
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


class FetchCache:
    '''Pulled files by discharge and node list under ``root``: ``d3d_<discharge>_<key>.npz`` with a JSON manifest
    (the node list and the file's SHA-256).  A changed node list is a different entry; a file whose SHA-256 does
    not match its manifest is refused.'''

    def __init__(self, root):
        self.root = str(root)

    @staticmethod
    def key(discharge, spec):
        text = json.dumps({"discharge": int(discharge), "spec": [list(map(str, s)) for s in spec]}, sort_keys=True)
        return hashlib.sha256(text.encode()).hexdigest()[:16]

    def path(self, discharge, spec):
        return os.path.join(self.root, f"d3d_{int(discharge)}_{self.key(discharge, spec)}.npz")

    def has(self, discharge, spec):
        p = self.path(discharge, spec)
        return os.path.isfile(p) and os.path.isfile(p + ".json")

    def store(self, discharge, spec, pulled):
        os.makedirs(self.root, exist_ok=True)
        p = self.path(discharge, spec)
        shutil.copyfile(pulled, p)
        with open(p, "rb") as fh:
            sha = hashlib.sha256(fh.read()).hexdigest()
        with open(p + ".json", "w") as fh:
            json.dump({"discharge": int(discharge), "spec": [list(s) for s in spec], "sha256": sha}, fh, indent=1)
        return p

    def load(self, discharge, spec):
        p = self.path(discharge, spec)
        if not self.has(discharge, spec):
            raise FileNotFoundError(f"no cache entry for discharge {int(discharge)} with this node list ({p})")
        with open(p + ".json") as fh:
            man = json.load(fh)
        with open(p, "rb") as fh:
            sha = hashlib.sha256(fh.read()).hexdigest()
        if sha != man["sha256"] or man["spec"] != [list(s) for s in spec]:
            raise ValueError(f"cache entry {p} does not match its manifest: refused")
        return load_pull(p)
