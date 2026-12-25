#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# ThinCurr tests: direct (LAPACK) eigenvalue and frequency-response solvers, and model reduction with a compressed
# inductance matrix, checked against the L and R matrices of the model
import os
import numpy as np
import pytest
import scipy.linalg
from thincurr_testing import mp_run, mu0, test_dir, oft_testing
from test_ThinCurr_junctions import ring, write_pair
from OpenFUSIONToolkit.io import write_oft_xml
from OpenFUSIONToolkit.ThinCurr.coils import ThinCurr_Vcoil, ThinCurr_XML
from OpenFUSIONToolkit._interface import oftpy_dump_cov

FREQ = 5.E3
NEIGS = 12
# More vectors than are processed at once in products with a compressed matrix (64)
NBASIS = 70


def run_direct(mesh_file, xml_file, mp_q):
    '''Matrices of a model with its direct eigenmodes and frequency responses, and the inductance matrix reduced with
    HODLR compression, using one product for all vectors (reduced model) and one product for each vector'''
    result = None
    try:
        from OpenFUSIONToolkit import OFT_env
        from OpenFUSIONToolkit.ThinCurr import ThinCurr
        myOFT = OFT_env(nthreads=-1)
        result = {}
        for use_hodlr in (False, True):
            tw_model = ThinCurr(myOFT)
            if xml_file is None:
                tw_model.setup_model(mesh_file=mesh_file)
            else:
                tw_model.setup_model(mesh_file=mesh_file, xml_filename=xml_file)
            if use_hodlr:
                tw_model.set_hodlr_options(target_size=100)
            tw_model.compute_Mcoil()
            tw_model.compute_Lmat(use_hodlr=use_hodlr)
            tw_model.compute_Rmat()
            rng = np.random.default_rng(1)
            if use_hodlr:
                basis = rng.standard_normal((NBASIS, tw_model.nelems))
                reduced = tw_model.build_reduced_model(basis, filename='tCurr_reduced_direct.h5')
                products = np.array([tw_model.apply_Lmat(vec) for vec in basis])
                # First index is the vector L is applied to, as the compressed matrix is only symmetric to its tolerance
                result['L_reduced'] = (reduced.L, np.dot(products, basis.T))
            else:
                result['L'] = np.array(tw_model.Lmat)
                result['R'] = tw_model.Rmat.toarray()
                result['eigs'] = tw_model.get_eigs(NEIGS, direct=True)
                result['driver'] = rng.standard_normal((2, tw_model.nelems))
                result['fr'] = [tw_model.compute_freq_response(vdriver=result['driver'], freq=FREQ, fr_limit=fr_limit,
                                                               direct=True) for fr_limit in range(3)]
    except BaseException as e:
        print(e)
        result = None
    oftpy_dump_cov()
    mp_q.put(result)


@pytest.fixture(scope='module', params=('torus', 'junction'))
def direct_results(request):
    '''Results for a closed torus with two holes, and for a flanged ring with a junction, each with a V-coil'''
    os.chdir(test_dir)
    if request.param == 'torus':
        mesh_file, xml_file = 'tw_test-torus.h5', 'oft_in_direct.xml'
        vcoil = ThinCurr_Vcoil(name='VC', resistivity_per_length=1.E-5, radius=1.E-2)
        vcoil.add_circular_subcoil([1.5, 0.5])
        xml = ThinCurr_XML()
        xml.set_eta([10.0*mu0])
        xml.add_Vcoil(vcoil)
        write_oft_xml([xml], xml_file)
    else:
        files, _ = write_pair(*ring(), 'junction_direct', vcoil=True)
        mesh_file, xml_file = files[0], None
    result = mp_run(run_direct, (mesh_file, xml_file))
    assert result is not None  # Timeout, crash, or exception
    return result


@pytest.mark.coverage
def test_direct_eigs(direct_results):
    '''Slowest L/R eigenmodes from the direct solver are in descending order with unit length eigenvectors that
    satisfy L*v = lambda*R*v, and the eigenvalues match SciPy'''
    L, R = direct_results['L'], direct_results['R']
    # The direct solver relies on both matrices being symmetric
    assert np.abs(L-L.T).max() <= 1.E-14*np.abs(L).max()
    assert np.abs(R-R.T).max() <= 1.E-14*np.abs(R).max()
    eig_vals, eig_vecs = direct_results['eigs']
    assert np.all(np.diff(eig_vals) <= 0.0)
    assert np.allclose(np.linalg.norm(eig_vecs, axis=1), 1.0, rtol=0.0, atol=1.E-12)
    Lv = np.dot(eig_vecs, L)
    residual = Lv - eig_vals[:, np.newaxis]*np.dot(eig_vecs, R)
    assert np.all(np.linalg.norm(residual, axis=1) < 1.E-10*np.linalg.norm(Lv, axis=1))
    assert np.allclose(eig_vals, scipy.linalg.eigvalsh(L, R)[::-1][:NEIGS], rtol=1.E-10, atol=0.0)


@pytest.mark.coverage
@pytest.mark.parametrize('fr_limit', (0, 1, 2))
def test_direct_freq(direct_results, fr_limit):
    '''Direct frequency response satisfies (i*omega*L + R)*I = V, or its inductive (i*L) or resistive (R) limit'''
    L, R = direct_results['L'], direct_results['R']
    A = (2.0j*np.pi*FREQ*L + R, 1.0j*L, R.astype(complex))[fr_limit]
    driver, response = direct_results['driver'], direct_results['fr'][fr_limit]
    b = driver[0, :] + 1.0j*driver[1, :]
    x = response[0, :] + 1.0j*response[1, :]
    # Backward error, which does not depend on the conditioning of the matrix
    assert np.linalg.norm(np.dot(A, x)-b) < 1.E-13*np.linalg.norm(A)*np.linalg.norm(x)


@pytest.mark.coverage
def test_hodlr_reduction(direct_results):
    '''Inductance matrix of a reduced model built with a compressed inductance matrix equals the projection of
    products with one basis vector at a time'''
    L_reduced, L_ref = direct_results['L_reduced']
    assert np.allclose(L_reduced, L_ref, rtol=0.0, atol=1.E-12*np.abs(L_ref).max())


def write_eigs_input(neigs, indefinite):
    '''Input file for test_thin_wall_eigs'''
    os.chdir(test_dir)
    with open('oft_eigs.in', 'w+') as fid:
        fid.write('&runtime_options\n ppn=1\n debug=0\n test_run=T\n/\n\n')
        fid.write('&test_eigs_options\n neigs={0}\n indefinite={1}\n/\n'.format(neigs, 'T' if indefinite else 'F'))


@pytest.mark.coverage
@pytest.mark.parametrize('neigs', (4, 50))
def test_eigs_analytic(neigs):
    '''Some or all eigenmodes of L*v = lambda*R*v with R the 1D Laplacian (-1,2,-1) and L its inverse match the
    analytic solution, and the imaginary parts are set to zero'''
    write_eigs_input(neigs, False)
    assert oft_testing.run_OFT('./test_thin_wall_eigs oft_eigs.in', 1, 60)
    data = np.loadtxt('thin_wall_eigs.results')
    assert data.shape == (neigs, 52)
    # Eigenvalues of R are mu_k = 2 - 2*cos(k*pi/(n+1)), with sine eigenvectors shared by L
    modes = np.arange(1, neigs+1)*np.pi/51.0
    assert np.allclose(data[:, 0], (2.0 - 2.0*np.cos(modes))**-2, rtol=1.E-10, atol=0.0)
    assert np.all(data[:, 1] == 0.0)
    vecs = np.sin(np.outer(modes, np.arange(1, 51)))
    vecs /= np.linalg.norm(vecs, axis=1)[:, np.newaxis]
    # The sign of each eigenvector is arbitrary
    assert np.allclose(np.abs(np.sum(vecs*data[:, 2:], axis=1)), 1.0, rtol=0.0, atol=1.E-10)
    assert np.allclose(np.linalg.norm(data[:, 2:], axis=1), 1.0, rtol=0.0, atol=1.E-12)


@pytest.mark.coverage
def test_eigs_indefinite():
    '''The direct eigenvalue solver stops with an error if the resistance matrix is not positive definite'''
    write_eigs_input(4, True)
    assert oft_testing.run_OFT('./test_thin_wall_eigs oft_eigs.in', 1, 60, expect_abort='not positive definite')
