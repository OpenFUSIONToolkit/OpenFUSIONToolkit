#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: the DIII-D kinetic slice-fit example notebook is stored clean.  It needs the user's own data
# access and input files, so it is never executed here: these tests read the notebook as JSON and check that it holds
# no stored output, no execution count, no non-ASCII character and no machine-specific metadata, and that every code
# cell parses as Python (no IPython magics or shell escapes).  They need neither the OFT library nor any data.
import ast
import json
import os

import pytest

NOTEBOOK = "DIIID_kinetic_slice_fit_ex.ipynb"
HERE = os.path.dirname(os.path.abspath(__file__))
# next to this test in the build tree (CMakeLists.txt copies it), else in the source tree (src/examples/...)
CANDIDATES = (os.path.join(HERE, NOTEBOOK),
              os.path.join(HERE, "..", "..", "..", "..", "..", "examples", "TokaMaker", "DIIID", NOTEBOOK))
NOTEBOOK_METADATA = {"kernelspec", "language_info"}
KERNELSPEC = {"display_name": "Python 3 (ipykernel)", "language": "python", "name": "python3"}


def _path():
    for p in CANDIDATES:
        if os.path.isfile(p):
            return p
    raise AssertionError(f"{NOTEBOOK} not found at {[os.path.normpath(p) for p in CANDIDATES]}")


@pytest.fixture(scope="module")
def raw():
    with open(_path(), "rb") as fh:
        return fh.read()


@pytest.fixture(scope="module")
def nb(raw):
    return json.loads(raw.decode("utf-8"))


def _source(cell):
    s = cell.get("source", "")
    return "".join(s) if isinstance(s, list) else s


def _strings(o):
    if isinstance(o, str):
        yield o
    elif isinstance(o, dict):
        for k, v in o.items():
            yield k
            yield from _strings(v)
    elif isinstance(o, list):
        for v in o:
            yield from _strings(v)


def test_ascii_only(raw, nb):
    bad = [i for i, b in enumerate(raw) if b > 127]
    assert not bad, f"{NOTEBOOK}: non-ASCII byte(s) at offset(s) {bad[:10]}"
    # also a non-ASCII character written as a JSON escape (backslash-u)
    esc = sorted({c for s in _strings(nb) for c in s if ord(c) > 127})
    assert not esc, f"{NOTEBOOK}: non-ASCII character(s) {[hex(ord(c)) for c in esc][:10]}"


def test_format(nb):
    assert nb.get("nbformat") == 4
    assert nb.get("cells"), "the notebook has no cells"
    first = nb["cells"][0]
    assert first["cell_type"] == "markdown" and "{#doc_" in _source(first), \
        "the first cell must be markdown with the {#doc_...} label of the documentation"


def test_no_outputs_and_no_execution_counts(nb):
    for i, cell in enumerate(nb["cells"]):
        assert "attachments" not in cell, f"cell {i}: stored attachments"
        if cell["cell_type"] != "code":
            assert "outputs" not in cell and "execution_count" not in cell, f"cell {i}: output fields on a non-code cell"
            continue
        assert cell.get("outputs") == [], f"cell {i}: stored output"
        assert cell.get("execution_count") is None, f"cell {i}: execution count {cell.get('execution_count')!r}"


def test_clean_metadata(nb):
    meta = nb.get("metadata", {})
    extra = sorted(set(meta) - NOTEBOOK_METADATA)
    assert not extra, f"notebook metadata keys {extra}: only {sorted(NOTEBOOK_METADATA)} are kept"
    assert meta.get("kernelspec") == KERNELSPEC, f"kernelspec {meta.get('kernelspec')!r}: expected {KERNELSPEC}"
    assert set(meta.get("language_info", {})) <= {"name"}, "language_info: only the language name is kept"
    for i, cell in enumerate(nb["cells"]):
        assert not cell.get("metadata"), f"cell {i}: metadata {cell.get('metadata')!r} (keep cell metadata empty)"


def test_code_cells_parse(nb):
    n = 0
    for i, cell in enumerate(nb["cells"]):
        if cell["cell_type"] != "code":
            continue
        src = _source(cell)
        magic = [ln for ln in src.splitlines() if ln.lstrip().startswith(("%", "!"))]
        assert not magic, f"cell {i}: IPython magic or shell escape {magic[:3]}"
        ast.parse(src, filename=f"{NOTEBOOK}[{i}]")
        n += 1
    assert n > 0, "the notebook has no code cells"
