#!/usr/bin/env python
#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
#
# Script for (optionally) executing a Jupyter notebook and removing unneeded
# metadata, for use when updating the example notebooks in the Open FUSION
# Toolkit (OFT).
#
# The following metadata is removed:
#   - Notebook: all keys except "kernelspec" and "language_info", which are
#     normalized (generic "python3" kernel, no Python version)
#   - Cells: all keys except non-empty "tags"
#
# Consecutive stream outputs with the same name (eg. stdout) are merged into
# one output, as Jupyter frontends do when displaying them. Headless execution
# saves each stream message from the kernel as a separate output.
#
# Outputs (including output metadata, such as image sizes) and cell IDs are
# otherwise kept. Executing the notebook (--execute) replaces all outputs and execution
# counts. The notebook is only overwritten if execution completes without
# errors.
#
# Requires nbformat, and nbclient (with an IPython kernel) for --execute.
#
#------------------------------------------------------------------------------
import argparse
import os
import sys

import nbformat

## Kernel specification written to all cleaned notebooks
KERNELSPEC = {
    'display_name': 'Python 3 (ipykernel)',
    'language': 'python',
    'name': 'python3'
}
## Notebook-level metadata keys that are kept
KEEP_NB_METADATA = ('kernelspec', 'language_info')
## Language info keys that are removed (vary with the local Python install)
DROP_LANGUAGE_INFO = ('version',)
## Cell-level metadata keys that are kept (if not empty)
KEEP_CELL_METADATA = ('tags',)


def clean_notebook(nb):
    '''Remove unneeded notebook and cell metadata in place'''
    metadata = nb.metadata
    for key in list(metadata.keys()):
        if key not in KEEP_NB_METADATA:
            del metadata[key]
    metadata['kernelspec'] = dict(KERNELSPEC)
    language_info = metadata.get('language_info', {})
    for key in DROP_LANGUAGE_INFO:
        language_info.pop(key, None)
    language_info.setdefault('name', 'python')
    metadata['language_info'] = language_info
    for cell in nb.cells:
        cell_metadata = cell.get('metadata', {})
        for key in list(cell_metadata.keys()):
            if (key not in KEEP_CELL_METADATA) or (not cell_metadata[key]):
                del cell_metadata[key]
    return nb


def merge_streams(nb):
    '''Merge consecutive stream outputs with the same name in place'''
    for cell in nb.cells:
        outputs = cell.get('outputs', None)
        if not outputs:
            continue
        merged = []
        for output in outputs:
            if output['output_type'] == 'stream':
                text = output['text']
                if isinstance(text, list):
                    text = ''.join(text)
                prev = merged[-1] if merged else None
                if (prev is not None) and (prev['output_type'] == 'stream') and (prev['name'] == output['name']):
                    prev['text'] += text
                    continue
                output['text'] = text
            merged.append(output)
        cell['outputs'] = merged
    return nb


def execute_notebook(nb, path, kernel_name, timeout):
    '''Execute all cells of a notebook in the given working directory'''
    from nbclient import NotebookClient
    client = NotebookClient(
        nb,
        kernel_name=kernel_name,
        timeout=timeout,
        resources={'metadata': {'path': path}}
    )
    client.execute()
    return nb


def main(argv=None):
    parser = argparse.ArgumentParser(
        description='Clean metadata from a Jupyter notebook, optionally executing it first.'
    )
    parser.add_argument('notebook', help='Path to notebook (.ipynb)')
    parser.add_argument('--execute', action='store_true', help='Execute notebook before cleaning')
    parser.add_argument('--kernel', default='python3', help='Kernel used for execution (default: python3)')
    parser.add_argument('--timeout', type=int, default=-1,
                        help='Per-cell execution timeout in seconds, -1 for none (default: -1)')
    parser.add_argument('--output', default=None, help='Write result here instead of in place')
    args = parser.parse_args(argv)

    nb_path = os.path.abspath(args.notebook)
    nb = nbformat.read(nb_path, as_version=4)
    if args.execute:
        try:
            execute_notebook(nb, os.path.dirname(nb_path), args.kernel, args.timeout)
        except Exception as err:
            print('Execution failed, notebook not written: {0}'.format(nb_path), file=sys.stderr)
            print(err, file=sys.stderr)
            return 1
    merge_streams(nb)
    clean_notebook(nb)
    nbformat.validate(nb)
    out_path = nb_path if args.output is None else os.path.abspath(args.output)
    nbformat.write(nb, out_path)
    return 0


if __name__ == '__main__':
    sys.exit(main())
