#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
'''! Helper functions for Open FUSION Toolkit (OFT) Python interfaces

@authors Chris Hansen
@date May 2023
@ingroup doxy_oft_python
'''
import os
import subprocess
import re
import numpy
from collections import OrderedDict

# Common parameters
## Vacuum magnetic permeability
mu0 = numpy.pi*4.E-7
## Electron charge
eC = 1.60217663e-19


def oft_warning(warning,details=()):
    '''! Print warning in common format

    @param warning String describing warning
    @param details List of additional details
    '''
    print("Warning: {0}".format(warning))
    for detail_line in details:
        print("         {0}".format(detail_line))


def run_shell_command(command, timeout=10, env_vars=None):
    '''! Run a shell command

    @param command Command and arguments to run
    @param timeout Timeout for command to complete [seconds]
    @param env_vars Modifications to runtime environment
    @returns `result` STDOUT, `errcode` Error code from command
    '''
    # Run shell command
    my_env = os.environ.copy()
    if env_vars is not None:
        my_env.update(env_vars)
    pid = subprocess.Popen(command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=my_env)
    # Wait for process to complete or timeout
    try:
        outs, _ = pid.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        pid.kill()
        outs, _ = pid.communicate()
        oft_warning("Timeout for command `{0}`".format(command))
    errcode = pid.poll()
    result = outs.decode("utf-8")
    return result, errcode


## @cond
_NML_INT = re.compile(r"[+-]?\d+")
# Real numbers: an exponent with a letter (E or D), or a signed exponent without one (1.0-100), as Fortran reads
_NML_REAL = re.compile(r"([+-]?(?:\d+\.?\d*|\.\d+))(?:[eEdD]([+-]?\d+)|([+-]\d+))?")
# IEEE values accepted by Fortran 2003 input
_NML_IEEE = re.compile(r"[+-]?(?:inf|infinity|nan)", re.IGNORECASE)
# Quoted strings (a doubled quote stands for one quote; no line breaks), and the same or a comment
_NML_STRING = r"'(?:[^'\n]|'')*'|\"(?:[^\"\n]|\"\")*\""
_NML_STRING_OR_COMMENT = re.compile(_NML_STRING + r"|!.*")
# Value tokens: a quoted string with an optional repeat count, a separator, or a bare token
_NML_TOKEN = re.compile(r"(?:\d+\*)?(?:" + _NML_STRING + r")|,|[^\s,]+")
# Assignment target NAME or NAME(subscripts), also a derived-type member (NAME%PART, each part with optional
# subscripts), not preceded by part of a value
_NML_PART = r"[A-Za-z_]\w*(?:\s*\([^()=]*\))?"
_NML_KEY = re.compile(r"(?<![\w.%'\"])(" + _NML_PART + r"(?:%" + _NML_PART + r")*)\s*=")
# Element or section of a one-dimensional array: NAME(i) or NAME(i:j), 1-based (NAME may be a member A%B)
_NML_ELEMENT = re.compile(r"([A-Za-z_]\w*(?:%[A-Za-z_]\w*)*)\s*\(\s*(\d+)\s*(?::\s*(\d+)\s*)?\)")
# Group start (&NAME, $NAME) and group end (/, &END, $END, or a bare & or $)
_NML_START = re.compile(r"[&$](?!END\b)([A-Za-z_]\w*)", re.IGNORECASE)
_NML_END = re.compile(r"/|[&$]END\b|[&$](?![A-Za-z_])", re.IGNORECASE)
## @endcond


def _namelist_float(token):
    r'''! Real value of a token written as a Fortran real or integer, or `None` when it is not one

    @param token Token text
    @result `float` or `None`
    '''
    m = _NML_REAL.fullmatch(token)
    if m is not None:
        exponent = m.group(2) if m.group(2) is not None else m.group(3)
        if exponent is None:
            return float(m.group(1))
        return float(m.group(1) + 'e' + exponent)
    if _NML_IEEE.fullmatch(token):
        return float(token)
    return None


def _namelist_scalar(token):
    r'''! Value of a single namelist token, read as a literal and never evaluated as code

    @param token Token text
    @result `str` for a quoted string, `int` for an integer, `float` for a real number; any other token
    raises `ValueError`
    '''
    if len(token) >= 2 and token[0] in "'\"" and token[-1] == token[0]:
        return token[1:-1].replace(2*token[0], token[0])
    if _NML_INT.fullmatch(token):
        return int(token)
    value = _namelist_float(token)
    if value is None:
        raise ValueError("Not a namelist literal: {0}".format(token))
    return value


def _namelist_value(text, as_array=False):
    r'''! Value of one namelist assignment

    Numbers give an `int` or `float` for one value and a `float` array for several values or an `r*v` repeat;
    a null value (`a, , b`, `r*`), which Fortran leaves unchanged, is NaN in its position. A single string
    gives the string without its quotes, and a single other token (a logical, a name) gives its text. Several
    entries that are not all numbers give their text joined by blanks, with nulls left out and every quoted
    string written in single quotes (a double-quoted string is rewritten in single quotes, a single quote inside
    it doubled), so that names with blanks stay together in either quoting.

    @param text Text after the `=` up to the next assignment or the end of the group, without comments
    @param as_array Return numbers as an array even for a single value, and text as written
    @result Value
    '''
    entries = []
    repeated = False
    after_separator = True
    for token in _NML_TOKEN.findall(text):
        if token == ',':
            if after_separator:
                entries.append(None)
            after_separator = True
            continue
        after_separator = False
        count, star, value = token.partition('*')
        if star and count.isdigit():
            entries.extend(int(count)*[value if value else None])
            repeated = True
        else:
            entries.append(token)
    if not entries:
        return numpy.zeros((0,)) if as_array else ''
    numbers = [numpy.nan if entry is None else _namelist_float(entry) for entry in entries]
    if all(number is not None for number in numbers):
        if as_array or repeated or len(entries) > 1 or (entries[0] is None):
            return numpy.array(numbers, dtype=float)
        return _namelist_scalar(entries[0])
    if len(entries) == 1 and not as_array:
        try:
            return _namelist_scalar(entries[0])
        except ValueError:
            return entries[0]
    return ' '.join(_namelist_single_quoted(entry) for entry in entries if entry is not None)


def _namelist_single_quoted(entry):
    r'''! A double-quoted string token rewritten in single quotes (doubled quotes as Fortran writes them); any
    other token unchanged'''
    if len(entry) >= 2 and entry[0] == '"' and entry[-1] == '"':
        return "'" + entry[1:-1].replace('""', '"').replace("'", "''") + "'"
    return entry


def _namelist_set_elements(data_dict, name, subscript, value):
    r'''! Apply an assignment to an element or section of a numeric array, as Fortran does

    Values fill the elements from the first subscript on; a null leaves its element unchanged. An array not read
    earlier is created, and one read earlier (or a single number read earlier) is extended when the elements lie
    beyond its end; elements the file does not set are NaN, as for a null (the program keeps its own value
    there).

    @param data_dict Values read so far
    @param name Key of the array in `data_dict`, or `None` if it has not been read
    @param subscript Match of `_NML_ELEMENT` for the target
    @param value Value read for the target (`_namelist_value` with `as_array=True`)
    @result Key of the array in `data_dict` if applied; `None` if the value or the earlier value is not numeric,
    or a section holds more values than its subscripts give
    '''
    if not isinstance(value, numpy.ndarray):
        return None
    if name is None:
        name = subscript.group(1)
        array = numpy.zeros((0,))
    else:
        earlier = data_dict[name]
        if isinstance(earlier, numpy.ndarray):
            array = numpy.array(earlier, dtype=float)
        elif isinstance(earlier, (int, float)) and not isinstance(earlier, bool):
            array = numpy.array([earlier], dtype=float)
        else:
            return None
    first = int(subscript.group(2)) - 1
    size = first + value.size
    if subscript.group(3) is not None:
        if size > int(subscript.group(3)):
            return None
        size = int(subscript.group(3))
    if first < 0:
        return None
    if size > array.size:
        array = numpy.concatenate((array, numpy.full(size - array.size, numpy.nan)))
    for i, entry in enumerate(value):
        if not numpy.isnan(entry):
            array[first+i] = entry
    data_dict[name] = array
    return name


def _namelist_bottom_array(rows, data_dict, nml_keys):
    r'''! Read the coil and vessel table that follows the namelist in older machine files (`b_arr=True`)

    @param rows Table lines (without line breaks, commas or comments)
    @param data_dict Namelist values; the table (`b_arr`) and coil/vessel arrays derived from it are added
    @param nml_keys Keys read from the namelist itself
    '''
    # Names are case-insensitive: look the namelist arrays up by their upper-case names
    keys = {str(k).upper(): k for k in data_dict}
    nml_keys = {str(k).upper() for k in nml_keys}

    def get(name):
        return data_dict[keys[name]]

    b_arr_len = len(rows)
    data_dict['b_arr'] = numpy.zeros((b_arr_len,6))

    for j in range(b_arr_len):
        try:
            b_line = numpy.array(re.split(r'(\s+)', rows[j]))
            b_line_space_idx = []
            b_line_rmv_idx = []

            for k in range(len(b_line)):
                if b_line[k].isspace():
                    b_line_space_idx.append(k)

            b_line_space_len = (lambda x:[len(k) for k in x])(b_line[b_line_space_idx])

            # A gap of 10 or more blanks stands for an empty (zero) column
            for k in range(len(b_line_space_idx)):
                if b_line_space_len[k] < 10:
                    b_line_rmv_idx.append(b_line_space_idx[k])
                else:
                    b_line[b_line_space_idx[k]] = 0.0

            b_line = numpy.delete(b_line, b_line_rmv_idx)

            data_dict['b_arr'][j][0:len(b_line)] = b_line

        except ValueError:
            data_dict['b_arr'][j][:] = numpy.nan

    if 'RF' not in nml_keys:
        try:
            n_f = len(get('TURNFC'))
            data_dict['RF'] = data_dict['b_arr'][0:n_f,0]
            data_dict['ZF'] = data_dict['b_arr'][0:n_f,1]
            data_dict['WF'] = data_dict['b_arr'][0:n_f,2]
            data_dict['HF'] = data_dict['b_arr'][0:n_f,3]
            data_dict['AF'] = data_dict['b_arr'][0:n_f,4]
            data_dict['AF2'] = data_dict['b_arr'][0:n_f,5]
        except (KeyError, TypeError):
            oft_warning('F-coil geometry not set from the table (TURNFC missing or not an array)')

    RVS_in_barr = False
    if 'RVS' not in nml_keys:
        try:
            VS_idx_start = len(data_dict['b_arr'])-len(get('RSISVS'))
            VS_idx_end = len(data_dict['b_arr'])

            data_dict['RVS'] = data_dict['b_arr'][VS_idx_start:VS_idx_end,0]
            data_dict['ZVS'] = data_dict['b_arr'][VS_idx_start:VS_idx_end,1]
            data_dict['WVS'] = data_dict['b_arr'][VS_idx_start:VS_idx_end,2]
            data_dict['HVS'] = data_dict['b_arr'][VS_idx_start:VS_idx_end,3]
            data_dict['AVS'] = data_dict['b_arr'][VS_idx_start:VS_idx_end,4]
            data_dict['AVS2'] = data_dict['b_arr'][VS_idx_start:VS_idx_end,5]

            RVS_in_barr = True
        except (KeyError, TypeError):
            oft_warning('Vessel geometry not set from the table (RSISVS missing or not an array)')

    if ('RE' not in nml_keys) and numpy.all((get('IECOIL') if 'IECOIL' in keys else 0) == 1):
        try:
            if 'RF' in data_dict.keys():
                EC_idx_start = len(get('TURNFC'))
            else:
                EC_idx_start = 0

            if RVS_in_barr:
                EC_idx_end = VS_idx_start
            else:
                EC_idx_end = len(data_dict['b_arr'])

            data_dict['RE'] = data_dict['b_arr'][EC_idx_start:EC_idx_end,0]
            data_dict['ZE'] = data_dict['b_arr'][EC_idx_start:EC_idx_end,1]
            data_dict['WE'] = data_dict['b_arr'][EC_idx_start:EC_idx_end,2]
            data_dict['HE'] = data_dict['b_arr'][EC_idx_start:EC_idx_end,3]
            data_dict['ECID'] = data_dict['b_arr'][EC_idx_start:EC_idx_end,4]
        except (KeyError, TypeError):
            oft_warning('E-coil geometry not set from the table (TURNFC missing or not an array)')


def _namelist_line(text, pos):
    r'''! Line number (1-based) of a position in a text'''
    return text.count('\n', 0, pos) + 1


def read_fortran_namelist(file0, silent=True, b_arr=False):
    r'''Return a dictionary with the parameters in the namelist file (file0)

    All groups (`&NAME ... /`, also ended by `&END`, `$END`, or a bare `&` or `$`) are merged into one
    dictionary. Names are case-insensitive, as in Fortran: a name is keyed by its spelling at its first
    assignment; a derived-type member (`NAME%PART = ...`) is a name of its own. A numeric assignment to an element
    or section of an array (`NAME(i) = ...`, `NAME(i:j) = ...`) sets those elements, creating the array, or
    extending one read earlier, when needed; elements the file does not set are NaN, as for a null. One that
    cannot be applied (text values, or a text value read earlier) is kept under its own key, as written. A
    name assigned again, in the same group or in a later one, takes the later value, as a Fortran program reading
    the groups in order would. Several assignments may share a line; comments (`!` outside
    quoted strings) and text outside the groups are ignored, but an assignment after the end of a group and
    before the next one raises `ValueError` (it would not be read). After the first group, `comment:` outside
    strings and comments ends the input. A file without group headers is read as one group. The last
    assignment of the file is returned as an array (or, for text, as written).

    @param file0 File to read from
    @param silent If false, print dictionary entries after reading
    @param b_arr Read the coil and vessel table that follows the namelist terminator of the last assignment
    (older machine files)
    @result Dictionary containing data from file0.
    '''
    with open(str(file0), 'r') as f:
        text = f.read()

    # Blank out comments; `masked` also blanks quoted strings, leaving only namelist syntax
    clean = []
    masked = []
    pos = 0
    for m in _NML_STRING_OR_COMMENT.finditer(text):
        clean.append(text[pos:m.start()])
        masked.append(text[pos:m.start()])
        if m.group(0).startswith('!'):
            clean.append(' '*len(m.group(0)))
            masked.append(' '*len(m.group(0)))
        else:
            clean.append(m.group(0))
            masked.append('\0'*len(m.group(0)))
        pos = m.end()
    clean = ''.join(clean) + text[pos:]
    masked = ''.join(masked) + text[pos:]

    # The namelist part ends at "comment:" (outside groups) and, with a table, at the terminator after the
    # last assignment
    end_input = len(masked)
    if _NML_START.search(masked) is None:
        comment = masked.find('comment:')
        if comment >= 0:
            end_input = comment
    table_start = None
    if b_arr:
        keys = list(_NML_KEY.finditer(masked, 0, end_input))
        stop = _NML_END.search(masked, keys[-1].end() if keys else 0, end_input)
        if stop is None:
            raise ValueError("No namelist terminator before the table in {0}".format(file0))
        table_start = stop.end()
        end_input = stop.end()

    # Group bodies as (start, end) offsets; text after a group's end up to the next group must not assign
    groups = []
    outside = []
    m = _NML_START.search(masked, 0, end_input)
    while m is not None:
        end = end_input
        after = end_input
        stop = _NML_END.search(masked, m.end(), end_input)
        if stop is not None:
            end = stop.start()
            after = stop.end()
        m_next = _NML_START.search(masked, m.end(), end_input)
        if m_next is not None and m_next.start() < end:
            end = m_next.start()
            after = end
        groups.append((m.end(), end))
        m = _NML_START.search(masked, after, end_input)
        outside_end = m.start() if m is not None else end_input
        comment = masked.find('comment:', after, outside_end)
        if comment >= 0:
            end_input = comment
            outside_end = comment
            m = None
        outside.append((after, outside_end))
    if len(groups) == 0:
        start = 0
        for stop in _NML_END.finditer(masked, 0, end_input):
            groups.append((start, stop.start()))
            start = stop.end()
        groups.append((start, end_input))
    for start, end in outside:
        stray = _NML_KEY.search(masked, start, end)
        if stray is not None:
            raise ValueError("Assignment to {0} on line {1} of {2} follows the end of a namelist group".format(
                stray.group(1).strip(), _namelist_line(masked, stray.start()), file0))

    # Assignments in file order: (group, name, value text)
    assignments = []
    for igroup, (start, end) in enumerate(groups):
        keys = list(_NML_KEY.finditer(masked, start, end))
        for i, key in enumerate(keys):
            value_end = end
            if i < len(keys)-1:
                value_end = keys[i+1].start()
            assignments.append((igroup, key.group(1).strip(), clean[key.end():value_end]))

    data_dict = OrderedDict()
    spelling = {}
    for i, (igroup, key, value_text) in enumerate(assignments):
        element = _NML_ELEMENT.fullmatch(key)
        name = key.split('(')[0].strip().upper()
        if element is not None:
            value = _namelist_value(value_text, True)
            applied = _namelist_set_elements(data_dict, spelling.get(name), element, value)
            if applied is not None:
                spelling.setdefault(name, applied)
                continue
        # The last assignment of the file is always returned as an array (former behavior)
        as_array = (i == len(assignments)-1) and (not b_arr)
        value = _namelist_value(value_text, as_array)
        if '(' in key:
            data_dict[key] = value
        else:
            data_dict[spelling.setdefault(name, key)] = value

    if b_arr:
        rows = []
        for line in text[table_start:].splitlines()[1:]:
            line = line.replace(',', ' ').replace('"', '')
            if (line.find('&') >= 0) or (line.find('/') >= 0):
                continue
            if line.find('comment:') >= 0:
                break
            line = line.split('!')[0].strip()
            if line != '':
                rows.append(line)
        _namelist_bottom_array(rows, data_dict, list(data_dict.keys()))

    if not silent:
        for key in data_dict:
            print(key, data_dict[key])

    return data_dict
