#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: Fortran namelist reader behind read_kfile and read_mhdin (pure Python, synthetic files)
import os
import sys

import numpy as np
import pytest

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..', 'python')))
from OpenFUSIONToolkit.util import read_fortran_namelist


def write_text(tmp_path, text, name='input.nml'):
    path = tmp_path / name
    path.write_text(text)
    return str(path)


def test_namelist_values_are_literals(tmp_path):
    '''Single values are read as literals: integers, reals and quoted strings keep their types, and a token that
    is not a literal (an expression or a name defined in the reader's module) comes back as its text'''
    path = write_text(tmp_path, "&IN1\n NI = 3\n XR = 2.5\n XE = 1.0E-3\n NAME = 'DEV-1'\n LOG = T\n"
                                " EXPR = abs(-2)\n CONST = mu0\n LAST = 0\n/\n")
    nml = read_fortran_namelist(path)
    assert nml['NI'] == 3 and isinstance(nml['NI'], int)
    assert nml['XR'] == 2.5 and nml['XE'] == 1.0E-3
    assert nml['NAME'] == 'DEV-1'
    assert nml['LOG'] == 'T'
    assert nml['EXPR'] == 'abs(-2)'
    assert nml['CONST'] == 'mu0'


def test_namelist_several_assignments_per_line(tmp_path):
    '''Several assignments on one line, including after an array that continues from the previous line, are
    read as separate names'''
    path = write_text(tmp_path, "&IN1\n NA=1 XB=2.5, NAME='x'\n ARR = 1.0, 2.0,\n   3.0 NE=3\n LAST = 0\n/\n")
    nml = read_fortran_namelist(path)
    assert nml['NA'] == 1 and nml['XB'] == 2.5 and nml['NAME'] == 'x'
    assert np.array_equal(nml['ARR'], [1.0, 2.0, 3.0])
    assert nml['NE'] == 3


def test_namelist_repeated_names(tmp_path):
    '''A name assigned again takes the later value, within one group and from a later group, as a Fortran program
    reading the groups in order would; the later group's spelling does not rename it, an element assignment in a
    later group sets that element of the earlier array, and the other names keep their own values'''
    path = write_text(tmp_path, "&IN1\n WT = 1.0, 0.0, 1.0\n NX = 5\n AR = 1.0, 2.0, 3.0\n/\n&EXTRA\n"
                                " wt = 3*2.0\n NY = 7\n NZ = 8\n AR(2) = 9.0\n NV = 1\n NV = 2\n LAST = 0\n/\n")
    nml = read_fortran_namelist(path)
    assert np.array_equal(nml['WT'], [2.0, 2.0, 2.0]) and ('wt' not in nml)
    assert np.array_equal(nml['AR'], [1.0, 9.0, 3.0])
    assert nml['NX'] == 5 and nml['NY'] == 7 and nml['NZ'] == 8
    assert nml['NV'] == 2


def test_namelist_strings_and_group_delimiters(tmp_path):
    '''Values on a group's header or terminator line are read; quoted strings may hold slashes, commas and "!";
    text between groups is ignored; groups may also end with &END or $END'''
    path = write_text(tmp_path, "&IN1 NI=4\n PATH = '/a/b/'\n NAME = 'x!y,z' ! comment\n XA = 1.0 /\n"
                                "free text between groups\n&IN2\n XB = 2.0\n&END\n$IN3\n NC = 3\n LAST = 0\n$END\n")
    nml = read_fortran_namelist(path)
    assert nml['NI'] == 4
    assert nml['PATH'] == '/a/b/' and nml['NAME'] == 'x!y,z'
    assert nml['XA'] == 1.0 and nml['XB'] == 2.0 and nml['NC'] == 3


MHDIN_SEVERAL_PER_LINE = """&IN3
 MPNAM2 = 'PRB1', 'PRB2', LPNAME = 'LOOP1', 'LOOP2' AMP2 = 0.0, 90.0
 FCID = 1., 2.  ECID = 1., 1.
 RF = 1.0, 1.1, ZF = 0.5, -0.5, WF = 0.1, 0.1, HF = 0.2, 0.2, TURNFC = 10., 20.
 RE = 0.5, 0.5 ZE = 0.1, -0.1 WE = 0.05, 0.05 HE = 0.3, 0.3
/
"""


def test_read_mhdin_several_assignments_per_line(tmp_path):
    '''read_mhdin on a machine file that puts several assignments on a line returns the names, coil geometry
    and probe angles written in it'''
    from OpenFUSIONToolkit.TokaMaker.util import read_mhdin
    machine, _ = read_mhdin(write_text(tmp_path, MHDIN_SEVERAL_PER_LINE, 'mhdin.dat'))
    assert machine['MPNAM2'] == ['PRB1', 'PRB2'] and machine['LPNAME'] == ['LOOP1', 'LOOP2']
    assert list(machine['AMP2'].values()) == [0.0, 90.0]
    assert machine['FCOIL']['FCOIL001'] == [1.0, 0.5, 0.1, 0.2, 10.0]
    assert machine['FCOIL']['FCOIL002'] == [1.1, -0.5, 0.1, 0.2, 20.0]
    assert machine['ECOIL']['ECOIL001'] == [[0.5, 0.1, 0.05, 0.3], [0.5, -0.1, 0.05, 0.3]]


KFILE_TWO_GROUPS = """&IN1
 COILS = 1.0, 2.0
 FWTSI = 1.0, 0.0
 EXPMP2 = 0.1, 0.2  FWTMP2 = 1.0, 0.0
 BRSP = 10., 20.
 FWTFC = 0., 1.
 ECURRT = 5., 6.
 FWTEC = 1., 1.
/
&EXTRA
 FWTSI = 2*1.0   COILS = 9.0 9.0
 FWTMP2 = 2*1.0
/
"""


def test_read_kfile_trailing_group(tmp_path):
    '''read_kfile on a k-file whose trailing group assigns measurements and weights again (several assignments per
    line) returns the trailing group's values where it gives them and the first group's elsewhere'''
    from OpenFUSIONToolkit.TokaMaker.util import read_kfile
    machine = {'MPNAM2': ['PRB1', 'PRB2'], 'LPNAME': ['LOOP1', 'LOOP2'],
               'ECOIL': {'ECOIL001': [], 'ECOIL002': []}, 'FCOIL': {'FCOIL001': [], 'FCOIL002': []}}
    probes, loops, ecoils, fcoils, _ = read_kfile(write_text(tmp_path, KFILE_TWO_GROUPS, 'k.in'), machine)
    assert [list(v) for v in probes.values()] == [[0.1, 1.0], [0.2, 1.0]]
    assert [list(v) for v in loops.values()] == [[9.0, 1.0], [9.0, 1.0]]
    assert [list(v) for v in fcoils.values()] == [[10.0, 0.0], [20.0, 1.0]]
    assert [list(v) for v in ecoils.values()] == [[5.0, 1.0], [6.0, 1.0]]


def test_namelist_double_precision_exponents(tmp_path):
    '''Fortran double precision exponents (D or d) are read as numbers, alone, in arrays and in repeats'''
    path = write_text(tmp_path, "&IN1\n XS = 1.5D-03\n XA = 1.0D0, 2.0d+1\n XR = 2*1.0D2\n LAST = 0\n/\n")
    nml = read_fortran_namelist(path)
    assert nml['XS'] == 1.5E-3
    assert np.array_equal(nml['XA'], [1.0, 20.0]) and np.array_equal(nml['XR'], [100.0, 100.0])


def test_namelist_null_values(tmp_path):
    '''A null value (an empty entry between separators, or a repeat count with no value), which Fortran leaves
    unchanged, keeps its position in the array as NaN; a trailing separator is not a null'''
    path = write_text(tmp_path, "&IN1\n XN = 1.0, , 3.0\n XM = 2*, 5.0\n XT = 1.0, 2.0,\n LAST = 0\n/\n")
    nml = read_fortran_namelist(path)
    assert np.array_equal(nml['XN'], [1.0, np.nan, 3.0], equal_nan=True)
    assert np.array_equal(nml['XM'], [np.nan, np.nan, 5.0], equal_nan=True)
    assert np.array_equal(nml['XT'], [1.0, 2.0])


def test_namelist_conventions(tmp_path):
    '''Conventions of the reader: names are case-insensitive as in Fortran (keyed by their first spelling, the
    later assignment wins), repeat counts and continued lines give arrays, a trailing comma adds nothing, an
    empty value is an empty string, logicals stay text, string arrays are returned as their text, and the last
    assignment of the file is returned as an array'''
    path = write_text(tmp_path, "&IN1\n abc = 1\n ABC = 2\n REP = 3*0.5 ! comment\n CONT = 1.0,\n   2.0,\n"
                                " EMPTY =\n LOGS = .T., F\n NAMES = 'A1', 'B2'\n LAST = 7\n/\n")
    nml = read_fortran_namelist(path)
    assert nml['abc'] == 2 and 'ABC' not in nml
    assert np.array_equal(nml['REP'], [0.5, 0.5, 0.5]) and np.array_equal(nml['CONT'], [1.0, 2.0])
    assert nml['EMPTY'] == ''
    assert nml['LOGS'].split() == ['.T.', 'F']
    assert nml['NAMES'].replace("'", ' ').split() == ['A1', 'B2']
    assert isinstance(nml['LAST'], np.ndarray) and np.array_equal(nml['LAST'], [7.0])


def test_namelist_element_assignments(tmp_path):
    '''An assignment to an element or section of an array sets those elements (a null leaves its element
    unchanged); an element beyond the array read earlier extends it, an element of an array not read earlier
    creates it, and the elements the file does not set are NaN, as for a null; a text element that cannot be
    applied is kept under its own key'''
    path = write_text(tmp_path, "&IN1\n FWTSI = 4*1.0\n fwtsi(2) = 0.0\n FWTSI(3:4) = , 5.0\n"
                                " OTHER(2) = 3.0\n FWTSI(9) = 1.0\n NAME = 'A'\n NAME(2) = 'B'\n LAST = 0\n/\n")
    nml = read_fortran_namelist(path)
    assert np.array_equal(nml['FWTSI'], [1.0, 0.0, 1.0, 5.0] + 4*[np.nan] + [1.0], equal_nan=True)
    assert np.array_equal(nml['OTHER'], [np.nan, 3.0], equal_nan=True)
    assert 'OTHER(2)' not in nml and 'FWTSI(9)' not in nml
    assert nml['NAME'] == 'A' and nml['NAME(2)'] == 'B'


def test_namelist_element_assignment_without_a_base(tmp_path):
    '''An element assignment to an array the file never assigns whole creates the array (sized by the subscripts,
    unset elements NaN) instead of leaving the value under the literal key "NAME(i)"; a single number read earlier
    is extended like an array, and a section with an upper bound sizes the array to that bound'''
    path = write_text(tmp_path, "&IN1\n RCOIL(1) = 1.2\n FWTSI(2) = 1.0, 1.0\n ZC = 0.0\n ZC(2) = 1.2\n"
                                " WC(2:4) = 7.0\n LAST = 0\n/\n")
    nml = read_fortran_namelist(path)
    assert np.array_equal(nml['RCOIL'], [1.2])
    assert np.array_equal(nml['FWTSI'], [np.nan, 1.0, 1.0], equal_nan=True)
    assert np.array_equal(nml['ZC'], [0.0, 1.2])
    assert np.array_equal(nml['WC'], [np.nan, 7.0, np.nan, np.nan], equal_nan=True)
    assert not any('(' in key for key in nml)


def test_namelist_derived_type_members(tmp_path):
    '''A derived-type member (NAME%PART) is a name of its own: it neither ends the previous value nor loses its
    first part, and an element of a member array is applied to that member'''
    path = write_text(tmp_path, "&IN1\n A = 1.0\n OPT%TOL = 2.0\n B = 3\n OPT%ARR = 1.0, 2.0\n OPT%ARR(2) = 5.0\n"
                                " LAST = 0\n/\n")
    nml = read_fortran_namelist(path)
    assert nml['A'] == 1.0 and nml['B'] == 3
    assert nml['OPT%TOL'] == 2.0 and 'TOL' not in nml
    assert np.array_equal(nml['OPT%ARR'], [1.0, 5.0])


def test_namelist_double_quoted_strings_with_blanks(tmp_path):
    '''String arrays in double quotes keep names with blanks together: the joined text writes every quoted string
    in single quotes, so read_mhdin returns the same names for either quoting'''
    path = write_text(tmp_path, "&IN1\n N2 = \"PRB 1\", \"PRB 2\"\n Q = \"it's\", 'x y'\n LAST = 0\n/\n")
    nml = read_fortran_namelist(path)
    assert nml['N2'] == "'PRB 1' 'PRB 2'"
    assert nml['Q'] == "'it''s' 'x y'"
    from OpenFUSIONToolkit.TokaMaker.util import read_mhdin
    text = MHDIN_SEVERAL_PER_LINE.replace("'PRB1', 'PRB2'", '"PRB 1", "PRB 2"')
    machine, _ = read_mhdin(write_text(tmp_path, text, 'mhdin.dat'))
    assert machine['MPNAM2'] == ['PRB 1', 'PRB 2']


def test_namelist_comment_marker(tmp_path):
    '''"comment:" inside a "!" comment or a quoted string is ignored; after the first group it ends the input,
    so the text that follows (which may contain "&", "/" or "=") is not read'''
    path = write_text(tmp_path, "! comment: written by a tool\n&IN1\n NAME = 'comment: x'\n XA = 1.0\n/\n"
                                "comment: free text, A = 1 / & B = 2\n")
    nml = read_fortran_namelist(path)
    assert nml['NAME'] == 'comment: x' and nml['XA'] == 1.0
    assert list(nml.keys()) == ['NAME', 'XA']


def test_namelist_assignment_after_group_end(tmp_path):
    '''A bare "$" or "&" ends a group (older files); an assignment that follows it outside any group, which a
    Fortran program would not read, raises instead of being dropped'''
    path = write_text(tmp_path, "&IN1\n A = 1\n B = 2 $\n C = 3\n/\n")
    with pytest.raises(ValueError, match='C on line 4'):
        read_fortran_namelist(path)
    path = write_text(tmp_path, "$IN1 A = 1, B = 2 $\n$IN2 C = 3 $END\n", 'old.nml')
    nml = read_fortran_namelist(path)
    assert nml['A'] == 1 and nml['B'] == 2 and np.array_equal(nml['C'], [3.0])


def test_namelist_repeated_strings(tmp_path):
    '''Repeat counts apply to quoted strings as a whole, including strings with blanks'''
    path = write_text(tmp_path, "&IN1\n S = 2*'A B', 'C'\n T = 'x y'\n LAST = 0\n/\n")
    nml = read_fortran_namelist(path)
    assert nml['S'] == "'A B' 'A B' 'C'"
    assert nml['T'] == 'x y'


def test_namelist_number_forms(tmp_path):
    '''Fortran input forms: a signed exponent without a letter (as written for three digit exponents) is a
    number, a trailing null before the next name is kept, and a token Fortran would not read as a number (Python
    digit grouping) stays text'''
    path = write_text(tmp_path, "&IN1\n XE = 1.0-100\n XN = 1.0, ,\n XG = 1_0\n LAST = 0\n/\n")
    nml = read_fortran_namelist(path)
    assert nml['XE'] == 1.0E-100
    assert np.array_equal(nml['XN'], [1.0, np.nan], equal_nan=True)
    assert nml['XG'] == '1_0'


def test_namelist_bottom_table(tmp_path):
    '''With b_arr=True the table after the namelist gives the F-coil and vessel geometry (older machine files)'''
    path = write_text(tmp_path, "&IN3\n TURNFC = 1., 1.\n RSISVS = 1*0.\n IECOIL = 0\n/\n"
                                " 1.0 0.5 0.1 0.2 0.0 0.0\n 1.1 -0.5 0.1 0.2 0.0 0.0\n 2.0 0.0 0.05 0.05 0.0 0.0\n")
    nml = read_fortran_namelist(path, b_arr=True)
    assert nml['b_arr'].shape == (3, 6)
    assert np.array_equal(nml['RF'], [1.0, 1.1]) and np.array_equal(nml['ZF'], [0.5, -0.5])
    assert np.array_equal(nml['RVS'], [2.0]) and np.array_equal(nml['HVS'], [0.05])


def test_namelist_bottom_table_lowercase_names(tmp_path):
    '''With b_arr=True the table is split by the namelist arrays whatever their case (names are case-insensitive)'''
    path = write_text(tmp_path, "&IN3\n turnfc = 1., 1.\n rsisvs = 1*0.\n iecoil = 0\n/\n"
                                " 1.0 0.5 0.1 0.2 0.0 0.0\n 1.1 -0.5 0.1 0.2 0.0 0.0\n 2.0 0.0 0.05 0.05 0.0 0.0\n")
    nml = read_fortran_namelist(path, b_arr=True)
    assert np.array_equal(nml['RF'], [1.0, 1.1]) and np.array_equal(nml['ZF'], [0.5, -0.5])
    assert np.array_equal(nml['RVS'], [2.0]) and np.array_equal(nml['HVS'], [0.05])
    assert 'RE' not in nml


def test_namelist_bottom_table_terminator_on_last_line(tmp_path):
    '''With b_arr=True the table starts after the terminator that follows the last assignment, also when the
    terminator shares that assignment's line or a comment there holds a "/"; without a terminator it raises'''
    table = " 1.0 0.5 0.1 0.2 0.0 0.0\n 1.1 -0.5 0.1 0.2 0.0 0.0\n 2.0 0.0 0.05 0.05 0.0 0.0\n"
    for tail in (" IECOIL = 0 /\n", " IECOIL = 0 ! A/m\n/\n"):
        path = write_text(tmp_path, "&IN3\n TURNFC = 1., 1.\n RSISVS = 1*0.\n" + tail + table)
        nml = read_fortran_namelist(path, b_arr=True)
        assert nml['IECOIL'] == 0 and nml['b_arr'].shape == (3, 6)
        assert np.array_equal(nml['RF'], [1.0, 1.1]) and np.array_equal(nml['RVS'], [2.0])
    path = write_text(tmp_path, " TURNFC = 1., 1.\n RSISVS = 1*0.\n IECOIL = 0\n" + table, 'noterm.nml')
    with pytest.raises(ValueError, match='terminator'):
        read_fortran_namelist(path, b_arr=True)


def test_read_kfile_nulls_and_case(tmp_path):
    '''read_kfile reads names in any case and applies element assignments; a null measurement or weight (which
    Fortran would leave at the program default) raises'''
    from OpenFUSIONToolkit.TokaMaker.util import read_kfile
    machine = {'MPNAM2': ['PRB1', 'PRB2'], 'LPNAME': ['LOOP1', 'LOOP2'],
               'ECOIL': {'ECOIL001': [], 'ECOIL002': []}, 'FCOIL': {'FCOIL001': [], 'FCOIL002': []}}
    text = ("&in1\n coils = 1.0, 2.0\n fwtsi = 1.0, 0.0\n expmp2 = 0.1, 0.2  fwtmp2 = 1.0, 0.0\n"
            " brsp = 10., 20.\n fwtfc = 0., 1.\n ecurrt = 5., 6.\n fwtec = 1., 1.\n fwtsi(2) = 0.5\n/\n")
    probes, loops, _, _, _ = read_kfile(write_text(tmp_path, text, 'k.in'), machine)
    assert [list(v) for v in probes.values()] == [[0.1, 1.0], [0.2, 0.0]]
    assert [list(v) for v in loops.values()] == [[1.0, 1.0], [2.0, 0.5]]
    text = KFILE_TWO_GROUPS.replace('FWTMP2 = 1.0, 0.0', 'FWTMP2 = 1.0, ,').replace(' FWTMP2 = 2*1.0\n', '')
    with pytest.raises(ValueError, match='FWTMP2'):
        read_kfile(write_text(tmp_path, text, 'knull.in'), machine)


def test_read_mhdin_names_with_blanks(tmp_path):
    '''Quoted probe and loop names may contain blanks'''
    from OpenFUSIONToolkit.TokaMaker.util import read_mhdin
    text = MHDIN_SEVERAL_PER_LINE.replace("'PRB1', 'PRB2'", "'PRB 1', 'PRB 2'")
    machine, _ = read_mhdin(write_text(tmp_path, text, 'mhdin.dat'))
    assert machine['MPNAM2'] == ['PRB 1', 'PRB 2']
    assert list(machine['AMP2'].keys()) == ['PRB 1', 'PRB 2']
