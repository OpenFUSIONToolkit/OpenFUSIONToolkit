#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: plot orientation setting (`rotate_plots`) and plotting coordinates (pure Python)
import os
import sys
from types import SimpleNamespace

import numpy as np
import pytest

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..', 'python')))
from OpenFUSIONToolkit.TokaMaker._core import TokaMaker, tokamaker_settings


def get_c_struct_values(settings):
    '''Get the values of all fields in the C struct representation of `settings`'''
    c_struct = settings.get_c_struct(None)
    return {field[0]: getattr(c_struct, field[0]) for field in c_struct._fields_}


@pytest.mark.coverage
def test_rotate_plots_default():
    '''`rotate_plots` is off by default and follows `mirror_mode` until set explicitly'''
    settings = tokamaker_settings()
    assert settings.rotate_plots is False
    settings.mirror_mode = True
    assert settings.rotate_plots is True
    settings.mirror_mode = False
    assert settings.rotate_plots is False


@pytest.mark.coverage
@pytest.mark.parametrize('rotate_first', [True, False])
@pytest.mark.parametrize('rotate', [True, False])
def test_rotate_plots_explicit(rotate, rotate_first):
    '''An explicit `rotate_plots` value overrides `mirror_mode`, regardless of the order they are set'''
    settings = tokamaker_settings()
    if rotate_first:
        settings.rotate_plots = rotate
        settings.mirror_mode = True
    else:
        settings.mirror_mode = True
        settings.rotate_plots = rotate
    assert settings.rotate_plots is rotate
    settings.mirror_mode = False
    assert settings.rotate_plots is rotate
    # Setting `None` restores the default of following `mirror_mode`
    settings.mirror_mode = True
    settings.rotate_plots = None
    assert settings.rotate_plots is True


@pytest.mark.coverage
def test_rotate_plots_python_only():
    '''`rotate_plots` does not change the settings passed to Fortran'''
    settings = tokamaker_settings()
    reference = get_c_struct_values(settings)
    assert 'rotate_plots' not in reference
    settings.rotate_plots = True
    assert get_c_struct_values(settings) == reference


@pytest.mark.coverage
def test_settings_reject_new_attributes():
    '''Adding `rotate_plots` as a property does not allow new attributes to be created'''
    settings = tokamaker_settings()
    with pytest.raises(AttributeError):
        settings.rotate_plot = True


@pytest.mark.coverage
@pytest.mark.parametrize('rotate', [False, True])
def test_get_plot_coords(rotate):
    '''Plotting coordinates are (R,Z), or (Z,R) if plots are rotated, for single points and arrays of points'''
    settings = tokamaker_settings()
    settings.rotate_plots = rotate
    gs_mock = SimpleNamespace(settings=settings)
    # Single point [2]
    horiz, vert = TokaMaker._get_plot_coords(gs_mock, np.r_[0.5, -0.2])
    if rotate:
        assert np.allclose(horiz, [-0.2]) and np.allclose(vert, [0.5])
    else:
        assert np.allclose(horiz, [0.5]) and np.allclose(vert, [-0.2])
    # Mesh points [n,3] (third coordinate is ignored)
    pts = np.array([[1.0, 2.0, 0.0], [3.0, 4.0, 0.0], [5.0, 6.0, 0.0]])
    horiz, vert = TokaMaker._get_plot_coords(gs_mock, pts)
    if rotate:
        assert np.allclose(horiz, pts[:,1]) and np.allclose(vert, pts[:,0])
    else:
        assert np.allclose(horiz, pts[:,0]) and np.allclose(vert, pts[:,1])
