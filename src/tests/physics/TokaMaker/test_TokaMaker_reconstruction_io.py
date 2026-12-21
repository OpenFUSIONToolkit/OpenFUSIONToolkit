#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: reading and writing reconstruction constraint files (pure Python, mocked solver)
import os
import sys
from unittest.mock import Mock

import pytest

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..', 'python')))
from OpenFUSIONToolkit.TokaMaker.reconstruction import Ip_con, Press_con, reconstruction, saddle_con


@pytest.fixture
def recon(tmp_path):
    '''Reconstruction object with a mocked TokaMaker object, writing its files to `tmp_path`'''
    maker = Mock()
    maker._oft_env.oft_in_groups = {}
    maker.coil_sets = {'PF1': {'id': 0}}
    return reconstruction(maker, in_filename=str(tmp_path / 'fit.in'),
                          out_filename=str(tmp_path / 'fit.out'))


@pytest.mark.parametrize('constraint', ['current', 'pressure'])
def test_reconstruction_positive_constraint_round_trip(recon, constraint):
    '''Plasma current and pressure constraints, which must be positive, round-trip through the constraint file'''
    if constraint == 'current':
        recon.set_Ip(100000.0, 1000.0)
    else:
        recon.add_pressure([0.3, 0.1], 1000.0, 10.0)
    recon.write_fit_in()
    recon.read_fit_in()
    if constraint == 'current':
        assert recon._Ip_con.val == pytest.approx(100000.0)
        assert recon._Ip_con.err == pytest.approx(1000.0)
    else:
        assert len(recon._pressure_cons) == 1
        restored = recon._pressure_cons[0]
        assert restored.loc == pytest.approx([0.3, 0.1])
        assert restored.val == pytest.approx(1000.0)
        assert restored.err == pytest.approx(10.0)


def test_reconstruction_repeated_coil_constraint_read(recon):
    '''Reading the constraint file repeatedly replaces coil current constraints instead of duplicating them, and
    reset_constraints() clears them'''
    recon.set_coil_currents({'PF1': 100.0}, {'PF1': 10.0})
    recon.write_fit_in()
    for _ in range(2):
        recon.read_fit_in()
        assert len(recon._coil_current_cons) == 1
        restored = recon._coil_current_cons[0]
        assert restored.ind == 0
        assert restored.val == pytest.approx(100.0)
        assert restored.err == pytest.approx(10.0)
    recon.reset_constraints()
    recon.write_fit_in()
    with open(recon.con_file) as stream:
        assert int(stream.readline()) == 0


@pytest.mark.parametrize('constraint_class', [Ip_con, Press_con])
@pytest.mark.parametrize('value', [0.0, -1.0])
def test_reconstruction_rejects_nonpositive_constraint(constraint_class, value):
    '''Plasma current and pressure constraints reject zero and negative values'''
    with pytest.raises(ValueError, match='must be positive'):
        constraint_class(val=value, err=1.0)


@pytest.mark.parametrize('constraint_type,location', [(2, ''), (9, '0.3 0.1\n')])
@pytest.mark.parametrize('value', [0.0, -1.0])
def test_reconstruction_rejects_nonpositive_file_value(recon, constraint_type, location, value):
    '''A constraint file with a zero or negative plasma current (type 2) or pressure (type 9) value is rejected'''
    with open(recon.con_file, 'w') as stream:
        stream.write('1\n\n{0}\n{1}{2} 1.0\n\n'.format(constraint_type, location, value))
    with pytest.raises(ValueError, match='must be positive'):
        recon.read_fit_in()


def test_reconstruction_add_saddle_round_trip(recon):
    '''`add_saddle` must build a saddle_con and round-trip through the constraint file.

    Regression test: `add_saddle` passed `p1`/`p2` to `saddle_con`, whose signature is
    `pt1`/`pt2`, so every call raised TypeError and the method could never have been used.
    '''
    recon.add_saddle([1.24, 0.168], [1.24, -0.168], 0.6981317, 0.05, 0.001)
    assert len(recon._saddles) == 1
    recon.write_fit_in()
    recon.read_fit_in()
    assert len(recon._saddles) == 1
    restored = recon._saddles[0]
    assert restored.pt1 == pytest.approx([1.24, 0.168])
    assert restored.pt2 == pytest.approx([1.24, -0.168])
    assert restored.width == pytest.approx(0.6981317)
    assert restored.val == pytest.approx(0.05)
    assert restored.err == pytest.approx(0.001)


def test_reconstruction_add_methods_construct_their_constraints(recon):
    '''Every `add_*`/`set_*` helper must actually construct its constraint object.

    A keyword mismatch between a helper and its constraint class is invisible until the
    helper is called, which is how the `add_saddle` defect survived: each of these is a
    single call that fails loudly if the two ever drift apart again.
    '''
    recon.add_flux_loop([1.5, 0.0], 0.1, 0.01)
    recon.add_Mirnov([1.5, 0.0], [1.0, 0.0, 0.0], 0.2, 0.02)
    recon.add_saddle([1.5, 0.1], [1.5, -0.1], 0.7, 0.3, 0.03)
    recon.add_pressure([1.5, 0.0], 1000.0, 10.0)
    recon.set_Ip(1.0E5, 1.0E3)
    recon.set_DFlux(0.5, 0.05)
    assert len(recon._flux_loops) == 1
    assert len(recon._mirnovs) == 1
    assert len(recon._saddles) == 1
    assert len(recon._pressure_cons) == 1
    assert recon._Ip_con is not None
    assert recon._Dflux_con is not None
