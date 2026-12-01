#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# Writers of synthetic EFIT namelist files (machine description and k-file) for the machine-module tests.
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
