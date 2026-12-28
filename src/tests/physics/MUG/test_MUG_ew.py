#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# MUG tests: Eisenstat-Walker Choice 2 adaptive Newton forcing (ew_forcing) and
# relative linear tolerance (lin_rtol) in xmhd_run (xmhd.F90).
import math
import os
import pytest
from mug_testing import (
    test_dir, ALFVEN_TEMPLATE, SOUND_TEMPLATE, namelist_flag, mug_command,
    write_schur_xml, schur_mg_xml, read_results,
)
from oft_testing import run_OFT
from OpenFUSIONToolkit.io import histfile


def run_nonlinear_sound_ew(mf=False, petsc=False, use_schur=True, ew_forcing=False):
    '''Run a moderately nonlinear wall-bounded sound wave that requires multiple Newton
    iterations per step and return (errors, total_lits, mean_nlits).'''
    os.chdir(test_dir)
    nbase = 1
    nlevels = 2
    order = 2
    minlev = 2
    nsteps = 5
    xml = write_schur_xml(schur_mg_xml(schur_type='lower', s_mg=True)) if use_schur else None
    rep_options = (
        " bbc='bc'\n"
        " nu_visc=1.E-3\n"
        " xmhd_advec=T\n"
        " xmhd_upwind=F\n"
        " gmres_maxits=400\n"
        " ew_forcing={0}\n"
    ).format(namelist_flag(ew_forcing))
    # Use a larger perturbation (delta=0.15) and tighter nl_tol so fixed-tolerance Newton takes >=2 NL steps
    content = SOUND_TEMPLATE.format(
        nbase=nbase, nlevels=nlevels, order=order, minlev=minlev, nu_mhd='0,2,2',
        linear='F', dt='4.E-6', nsteps=str(nsteps), lin_tol='1.E-13',
        mfnk=namelist_flag(mf), petsc=namelist_flag(petsc),
        mesh_type=1, two_temp='F', rep_options=rep_options, ref_per='F,F,F',
        vbc='all', debug=0,
    )
    content = content.replace('delta=1.e-3', 'delta=0.15')
    content = content.replace('nl_tol=1.E-5', 'nl_tol=1.E-8')
    content = content.replace('xmhd_advec=F\n', '')
    with open('oft.in', 'w+') as fid:
        fid.write(content)
    assert run_OFT(mug_command('./test_sound', nlevels, order, minlev, petsc, xml), 2, 300)
    errs = read_results('sound.results')
    assert len(errs) == 3, "Expected density, temperature and velocity errors, got {!r}".format(errs)
    assert all(math.isfinite(value) for value in errs), "Nonfinite sound errors {!r}".format(errs)
    hist = histfile('xmhd.hist')
    lits = [int(v) for v in hist['lits']]
    nlits = [int(v) for v in hist['nlits']]
    assert len(lits) == nsteps
    return errs, sum(lits), float(sum(nlits)) / float(len(nlits))


@pytest.mark.mpi
@pytest.mark.parametrize("mf,petsc_flag,use_schur", (
    pytest.param(False, False, True, marks=pytest.mark.coverage),
    pytest.param(True, False, True, marks=pytest.mark.coverage),
    pytest.param(False, True, True, marks=pytest.mark.coverage),
    (False, False, False),
))
def test_mug_ew_forcing_mpi(mf, petsc_flag, use_schur):
    '''Verify Eisenstat-Walker forcing in xmhd_run matches fixed-tolerance accuracy while strictly
    reducing cumulative linear iterations across analytic, MFNK, PETSc MPI, and monolithic MG.'''
    errs_base, lits_base, nl_base = run_nonlinear_sound_ew(
        mf=mf, petsc=petsc_flag, use_schur=use_schur, ew_forcing=False
    )
    errs_ew, lits_ew, _ = run_nonlinear_sound_ew(
        mf=mf, petsc=petsc_flag, use_schur=use_schur, ew_forcing=True
    )
    assert nl_base >= 2.0, "Expected multi-iteration Newton baseline, got mean nlits={0:.2f}".format(nl_base)
    assert lits_ew < lits_base, (
        "Expected EW forcing to reduce cumulative linear iterations: base={0}, ew={1}".format(
            lits_base, lits_ew
        )
    )
    for eb, ee in zip(errs_base, errs_ew):
        assert abs(ee - eb) <= 1.e-4 * max(abs(eb), 1.e-12), (
            "EW solution mismatch vs baseline: base={0:.8E}, ew={1:.8E}".format(eb, ee)
        )


@pytest.mark.parametrize("opt_line,expected_msg", (
    ("ew_forcing=T\n ew_gamma=1.5", '"ew_gamma" must be in (0, 1]'),
    ("ew_forcing=T\n ew_alpha=1.0", '"ew_alpha" must be in (1, 2]'),
    ("ew_forcing=T\n ew_eta0=0.0", '"ew_eta0" must be in (0, 1)'),
    ("ew_forcing=T\n ew_eta_max=1.0", '"ew_eta_max" must be in (0, 1)'),
    ("lin_rtol=-1.E-6", '"lin_rtol" must be non-negative'),
    pytest.param("ew_forcing=T\n lin_rtol=0.5\n ew_eta_max=0.2",
                 '"lin_rtol" must not exceed "ew_eta_max" when EW forcing is enabled',
                 marks=pytest.mark.coverage),
    ("lin_rtol=NaN", '"lin_rtol" must be finite'),
    ("ew_forcing=T\n ew_gamma=NaN", '"ew_gamma" must be finite'),
    ("ew_forcing=T\n ew_alpha=NaN", '"ew_alpha" must be finite'),
    ("ew_forcing=T\n ew_eta0=NaN", '"ew_eta0" must be finite'),
    ("ew_forcing=T\n ew_eta_max=Infinity", '"ew_eta_max" must be finite'),
))
def test_mug_ew_invalid_abort(opt_line, expected_msg):
    '''Invalid or nonfinite Eisenstat-Walker parameters or lin_rtol must abort in xmhd_read_settings.'''
    os.chdir(test_dir)
    rep_options = " bbc='bc'\n nu_visc=1.E-3\n {0}\n".format(opt_line)
    with open('oft.in', 'w+') as fid:
        fid.write(ALFVEN_TEMPLATE.format(
            nbase=1, nlevels=1, order=2, minlev=2, nu_mhd='-1',
            linear='F', dt='8.E-7', eta='1.e-3', nsteps='1',
            rst_freq='1', rst_ind='0', lin_tol='1.E-13',
            nclean='5000', maxextrap='2', ittarget='100',
            mfnk='F', petsc='F', mesh_type=1, test_options='',
            rep_options=rep_options, plot_t0='.9e-5', rst_start='0', rst_end='1',
            vbc='all', debug=0,
        ))
    assert run_OFT('./test_alfven oft.in', 1, 60, expect_abort=expected_msg)


@pytest.mark.parametrize("opt_line", (
    pytest.param("ew_forcing=T\n lin_rtol=0.2\n ew_eta_max=0.2", marks=pytest.mark.coverage),
    "ew_forcing=F\n lin_rtol=0.9\n ew_eta_max=0.2",
))
def test_mug_ew_lin_rtol_edge_cases(opt_line):
    '''Allow lin_rtol == ew_eta_max with EW forcing enabled, and lin_rtol > ew_eta_max when EW forcing is disabled.'''
    os.chdir(test_dir)
    rep_options = " bbc='bc'\n nu_visc=1.E-3\n {0}\n".format(opt_line)
    with open('oft.in', 'w+') as fid:
        fid.write(ALFVEN_TEMPLATE.format(
            nbase=1, nlevels=1, order=2, minlev=2, nu_mhd='-1',
            linear='F', dt='8.E-7', eta='1.e-3', nsteps='1',
            rst_freq='1', rst_ind='0', lin_tol='1.E-13',
            nclean='5000', maxextrap='2', ittarget='100',
            mfnk='F', petsc='F', mesh_type=1, test_options='',
            rep_options=rep_options, plot_t0='.9e-5', rst_start='0', rst_end='1',
            vbc='all', debug=0,
        ))
    assert run_OFT('./test_alfven oft.in oft_in_xmhd.xml', 1, 60)
