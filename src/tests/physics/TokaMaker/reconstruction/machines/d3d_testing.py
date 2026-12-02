#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# Writers of synthetic EFIT namelist files (machine description and k-file) and a fake login host for the
# machine-module tests.
import os

import numpy as np


def fmt(v):
    if isinstance(v, (bool, np.bool_)):
        return "T" if v else "F"
    if isinstance(v, str):
        return f"'{v}'"
    return repr(float(v))


def block(name, d, per_line=1):
    '''One namelist group ``&NAME ... /`` with ``per_line`` assignments per line'''
    items = [f"{k} = " + ", ".join(fmt(x) for x in np.atleast_1d(np.asarray(v, dtype=object))) for k, v in d.items()]
    lines = ["  " + "  ".join(items[i:i + per_line]) for i in range(0, len(items), per_line)]
    return f"&{name}\n" + "\n".join(lines) + "\n/\n"


def mhdin_text(loops, probes, turns, ecid, per_line=3, n_avg=25):
    '''A machine description: ``loops`` = (names, r, z), ``probes`` = (names, r, z, AMP2 [deg], SMP2 [m]),
    ``turns`` per F-coil (18), ``ecid`` the E-coil group number of each E-coil element.'''
    nf = len(turns)
    d = {"LPNAME": list(loops[0]), "RSI": loops[1], "ZSI": loops[2], "MPNAM2": list(probes[0]), "XMP2": probes[1],
         "YMP2": probes[2], "AMP2": probes[3], "SMP2": probes[4], "RF": [1.0 + 0.05 * i for i in range(nf)],
         "ZF": [0.1 * i - 0.9 for i in range(nf)], "WF": [0.05] * nf, "HF": [0.2] * nf, "TURNFC": list(turns),
         "FCID": list(range(1, nf + 1)), "ECID": list(ecid), "RE": [0.8] * len(ecid), "ZE": [0.0] * len(ecid),
         "WE": [0.01] * len(ecid), "HE": [0.1] * len(ecid)}
    if n_avg is not None:
        d["NSMP2"] = [n_avg]
    return block("IN3", d, per_line) + "comment: synthetic description\n"


def kfile_text(in1, ins=None, per_line=4):
    '''A k-file: group ``IN1`` then ``INS``'''
    return block("IN1", in1, per_line) + (block("INS", ins, 2) if ins else "")


# ------------------------------------------------------------------------------------------------ fake login host
class _Value:
    def __init__(self, v):
        self._v = v

    def data(self):
        return self._v


class FakeMDSplus:
    '''A stand-in for the ``MDSplus`` module of the login host: ``nodes`` maps an exact node expression to
    ``{"data", "dims": [dim0, dim1], "units", "dim_units": [..]}``; an expression not in ``nodes`` raises as a
    missing node does; a tree in ``bad_trees`` cannot be opened.'''

    def __init__(self, nodes, bad_trees=()):
        self.nodes, self.bad_trees, self.queries = nodes, set(bad_trees), []
        fake = self

        class Connection:
            def __init__(self, server):
                fake.server = server

            def openTree(self, tree, discharge):
                if tree in fake.bad_trees:
                    raise RuntimeError(f"TreeFOPENR: tree {tree} discharge {discharge}")

            def closeTree(self, tree, discharge):
                pass

            def get(self, q):
                fake.queries.append(q)
                return _Value(fake.query(q))

        self.Connection = Connection

    def node(self, expr):
        if expr not in self.nodes:
            raise KeyError(f"TreeNNF: node not found {expr}")
        return self.nodes[expr]

    def query(self, q):
        for head, field in (("units_of(dim_of(", "dim_units"), ("dim_of(", "dims")):
            if q.startswith(head):
                expr, ax = q[len(head):].rstrip(")").rsplit(",", 1)
                vals = self.node(expr).get(field) or []
                if int(ax) >= len(vals) or vals[int(ax)] is None:
                    raise IndexError("no such dimension")
                return vals[int(ax)]
        if q.startswith("units_of("):
            return self.node(q[len("units_of("):-1]).get("units", "")
        return self.node(q)["data"]


class FakeLoginHost:
    '''An ``execute`` for ``run_fetch`` that plays the login host on the local file system: the pull runs the real
    remote script with :class:`FakeMDSplus`; ``cat`` copies a local file (``files`` maps remote paths to text for
    k-files) and, when followed by ``&& rm -f``, removes it; the control-socket check succeeds.  ``fail`` = ``{(step number, ...): return code}``; ``timeout_at``: step numbers
    that time out.  ``calls`` records ``(step kind, argv)``.'''

    def __init__(self, mds, files=None, fail=None, timeout_at=()):
        self.mds, self.files, self.fail, self.timeout_at = mds, dict(files or {}), dict(fail or {}), set(timeout_at)
        self.calls, self.pulled_specs = [], []

    def __call__(self, argv, timeout, stdout=None):
        import json
        import shlex
        import subprocess
        import sys
        n = len(self.calls) + 1
        cmd = argv[-1]
        kind = "check" if "-O" in argv else ("pull" if cmd.startswith("bash ") else shlex.split(cmd)[0])
        self.calls.append((kind, list(argv)))
        if n in self.timeout_at:
            raise subprocess.TimeoutExpired(argv, timeout)
        if n in self.fail:
            return self.fail[n]
        if kind == "pull":
            words = shlex.split(shlex.split(cmd)[3])
            i = words.index("-c")
            script, server, spec, out_file, discharge = words[i + 1:i + 6]
            self.pulled_specs.append(json.loads(spec))
            os.makedirs(os.path.dirname(out_file), exist_ok=True)
            saved_argv, saved_mod = sys.argv, sys.modules.get("MDSplus")
            sys.argv, sys.modules["MDSplus"] = ["-c", server, spec, out_file, discharge], self.mds
            try:
                exec(compile(script, "<remote pull>", "exec"), {"__name__": "__main__"})
            finally:
                sys.argv = saved_argv
                if saved_mod is None:
                    del sys.modules["MDSplus"]
                else:
                    sys.modules["MDSplus"] = saved_mod
            return 0
        if kind == "cat":
            words = shlex.split(cmd)
            src = words[2]
            if src in self.files:
                with open(stdout, "w") as fh:
                    fh.write(self.files[src])
                return 0
            if not os.path.isfile(src):
                return 1
            with open(src, "rb") as fi, open(stdout, "wb") as fo:
                fo.write(fi.read())
            if words[3:5] == ["&&", "rm"]:              # the copy back also removes the remote file
                os.remove(words[7])
            return 0
        return 0
