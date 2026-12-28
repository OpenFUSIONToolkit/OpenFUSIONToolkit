#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# ThinCurr tests: junctions, where three or more sheets share an edge or sheets touch at a point
#
# Model matrices of a junction mesh are checked against those of the "expanded" mesh, whose split sheets carry
# independent unknowns, mapped through the junction map P (eg. L = P^T L_x P). Mesh files are written to the test
# folder and passed to the solver by name, relative to the folder mp_run() runs in.
import os
import re
import sys
import copy
import warnings
import subprocess
import numpy as np
import scipy.sparse
import pytest
from thincurr_testing import mp_run, test_dir, oft_testing
from OpenFUSIONToolkit.ThinCurr.junctions import (split_junctions, junction_table, find_junction_holes,
                                                  current_loop_count, has_junctions)
from OpenFUSIONToolkit.ThinCurr.meshing import write_ThinCurr_mesh, read_ThinCurr_mesh
from OpenFUSIONToolkit.ThinCurr._homology_cli import compute_homology
from OpenFUSIONToolkit._gmsh_cli import read_mesh


def sheet(n1, n2, mapping, region):
    '''Structured triangulation of the unit square mapped to 3D by `mapping(u, v)`, all in `region`'''
    u, v = np.meshgrid(np.linspace(0.0, 1.0, n1 + 1), np.linspace(0.0, 1.0, n2 + 1), indexing='ij')
    r = mapping(u.ravel(), v.ravel())
    idx = lambda i, j: i*(n2 + 1) + j
    lc = [[idx(i, j), idx(i + 1, j), idx(i + 1, j + 1)] for i in range(n1) for j in range(n2)]
    lc += [[idx(i, j), idx(i + 1, j + 1), idx(i, j + 1)] for i in range(n1) for j in range(n2)]
    return r, np.array(lc), np.full(len(lc), region)


def merge(*sheets):
    '''Combine sheets into one mesh, merging coincident vertices'''
    r = np.vstack([s[0] for s in sheets])
    offsets = np.cumsum([0] + [len(s[0]) for s in sheets[:-1]])
    lc = np.vstack([s[1] + o for s, o in zip(sheets, offsets)])
    reg = np.hstack([s[2] for s in sheets])
    _, first, inv = np.unique(np.round(r, 9), axis=0, return_index=True, return_inverse=True)
    return r[first], inv.ravel()[lc].astype(np.int32), reg.astype(np.int32)


def tplate():
    '''Flat plate with a perpendicular stem along its center line: an open junction line shared by three sheets'''
    a = sheet(4, 8, lambda u, v: np.c_[-0.5*u, v, 0*u], 1)
    b = sheet(4, 8, lambda u, v: np.c_[0.5*u, v, 0*u], 2)
    c = sheet(4, 8, lambda u, v: np.c_[0*u, v, 0.5*u], 3)
    return merge(a, b, c)


def ring():
    '''Two cylinders joined by an annular flange: a closed junction line shared by three sheets'''
    cyl = lambda z0: (lambda u, v: np.c_[0.5*np.cos(2*np.pi*v), 0.5*np.sin(2*np.pi*v), z0 + 0.5*u])
    up = sheet(4, 24, cyl(0.0), 1)
    low = sheet(4, 24, cyl(-0.5), 2)
    flange = sheet(3, 24, lambda u, v: np.c_[(0.5 + 0.3*u)*np.cos(2*np.pi*v), (0.5 + 0.3*u)*np.sin(2*np.pi*v), 0*u], 3)
    return merge(up, low, flange)


def torus_sector_sheet(k, nsect=3):
    '''Toroidal sector `k` of `nsect` of a circular torus (R0 = 1, a = 0.3), in region k + 1'''
    return sheet(4, 8, lambda u, v: np.c_[(1.0 + 0.3*np.cos(2*np.pi*v))*np.cos(2*np.pi*(k + u)/nsect),
                                           (1.0 + 0.3*np.cos(2*np.pi*v))*np.sin(2*np.pi*(k + u)/nsect),
                                           0.3*np.sin(2*np.pi*v)], k + 1)


def torus(nsect=3):
    '''Torus split into toroidal sectors, each its own region: region boundaries but no junctions'''
    return merge(*[torus_sector_sheet(k, nsect) for k in range(nsect)])


def rel_err(a, b):
    '''Maximum absolute difference relative to the largest entry of the reference `b`'''
    return np.abs(a - b).max()/np.abs(b).max()


MESHES = {'tplate': tplate, 'ring': ring, 'torus': torus}


def test_tplate():
    '''Splitting the T-plate at its junction line duplicates the line vertices once per extra sheet, and the
    number of current unknowns equals the independent current loops, also with one sheet insulated'''
    r, lc, reg = tplate()
    assert has_junctions(lc)
    rs, lcs, jedges, lines, vmap = split_junctions(r, lc, reg)
    assert len(lines) == 1 and not lines[0]['closed'] and len(lines[0]['vertices']) == 9
    assert len(rs) == len(r) + 2*9
    kje, lje = junction_table(lc, lcs, jedges)
    assert len(kje) == 9 and len(lje) == 3*8
    out = find_junction_holes(r, lc, reg)
    assert out['n_unknowns'] == out['n_loops'] == current_loop_count(lc, reg)
    gap = find_junction_holes(r, lc, reg, insulated=(3,))
    assert gap['n_unknowns'] == out['n_unknowns'] - 7


@pytest.mark.parametrize("insulated", ((), (3,)))
def test_ring(insulated):
    '''A closed junction line is found on the flanged ring, and the current unknowns equal the independent loops
    with and without the flange insulated'''
    r, lc, reg = ring()
    out = find_junction_holes(r, lc, reg, insulated=insulated)
    assert out['lines'][0]['closed']
    assert out['n_unknowns'] == out['n_loops']


def test_torus_sectors():
    '''Region boundaries without shared edges are not junctions'''
    r, lc, reg = torus()
    assert not has_junctions(lc)
    out = find_junction_holes(r, lc, reg, split_regions=True)
    assert len(out['jedges']) == 3*8
    assert out['n_unknowns'] == out['n_loops']


def test_homology_file(tmp_path):
    '''The homology tool writes split vertices, junction edges, and a junction map of the expected size to the
    output mesh file'''
    r, lc, reg = ring()
    in_file = str(tmp_path / 'ring.h5')
    write_ThinCurr_mesh(in_file, r, lc, reg)
    compute_homology(in_file)
    mesh = read_ThinCurr_mesh(str(tmp_path / 'ring-homology.h5'))
    junc = mesh['thincurr']['junctions']
    assert mesh['r'].shape[0] == r.shape[0] + 2*24
    assert len(junc['kje']) == 25
    assert junc['P'].shape[1] == current_loop_count(lc, reg)
    assert junc['P'].shape[0] == np.count_nonzero(junc['pmap']) + len(junc['holes'])
    assert mesh['thincurr']['holes_version'] == 1


def corner_map(lc, pmap, holes, nexp):
    '''Map from expanded unknowns (active vertices, then holes) to the three corner values of each cell'''
    nc = len(lc)
    I, J, S = [], [], []
    for c in range(nc):
        for i in range(3):
            if pmap[lc[c, i]] > 0:
                I.append(3*c + i)
                J.append(pmap[lc[c, i]] - 1)
                S.append(1)
    nact = np.count_nonzero(pmap)
    for h, hole in enumerate(holes):
        for c, v, sgn in hole:
            I.append(3*c + list(lc[c]).index(v))
            J.append(nact + h)
            S.append(sgn)
    return scipy.sparse.csr_matrix((np.array(S, dtype=float), (I, J)), shape=(3*nc, nexp))


@pytest.mark.parametrize("mesh", ('tplate', 'ring', 'torus'))
def test_expanded_map(mesh):
    '''The junction map P composed with the corner map of the expanded mesh reproduces the corner map M of the
    junction unknowns'''
    r, lc, reg = MESHES[mesh]()
    out = find_junction_holes(r, lc, reg, split_regions=True)
    B = corner_map(out['lc'], out['pmap'], out['holes'], out['P'].shape[0])
    assert abs(B @ out['P'] - out['M']).max() < 1.0E-12


def write_msh2(path, elements, physical_names=None, version='2.2 0 8'):
    '''Write a GMSH (MSH2) unit square with 4 nodes and the given element lines'''
    lines = ['$MeshFormat', version, '$EndMeshFormat']
    if physical_names is not None:
        lines += ['$PhysicalNames', str(len(physical_names))] + physical_names + ['$EndPhysicalNames']
    lines += ['$Nodes', '4', '1 0 0 0', '2 1 0 0', '3 1 1 0', '4 0 1 0', '$EndNodes']
    lines += ['$Elements', str(len(elements))] + elements + ['$EndElements', '']
    path.write_text('\n'.join(lines))


def test_gmsh_physical_regions(tmp_path, capsys):
    '''The GMSH reader returns a single region by default (warning that physical groups will be used in the future),
    or one region per physical group, numbered in order of physical tag and named from $PhysicalNames, on request'''
    msh = tmp_path / 'two.msh'
    names = ['1 4 "EDGE"', '2 9 "UPPER SHEET"', '2 7 "LOWER"']
    write_msh2(msh, ['1 1 2 4 1 1 2', '2 2 2 9 1 1 3 4', '3 2 2 7 1 1 2 3'], names)
    out = read_mesh(str(msh))
    assert list(out[3]) == [1, 1]
    assert out[5] is None
    assert 'future version' in capsys.readouterr().out
    out = read_mesh(str(msh), physical_regions=False)
    assert list(out[3]) == [1, 1]
    assert 'future version' not in capsys.readouterr().out
    out = read_mesh(str(msh), physical_regions=True)
    assert list(out[3]) == [2, 1]
    assert out[5] == ['LOWER', 'UPPER SHEET']
    assert 'renumbered' in capsys.readouterr().out
    # Contiguous tags without names
    write_msh2(msh, ['1 2 2 2 1 1 3 4', '2 2 2 1 1 1 2 3'])
    out = read_mesh(str(msh), physical_regions=True)
    assert list(out[3]) == [2, 1]
    assert out[5] is None
    assert 'renumbered' not in capsys.readouterr().out
    # Without physical groups (all cells tagged 0)
    write_msh2(msh, ['1 2 2 0 1 1 3 4', '2 2 2 0 1 1 2 3'])
    out = read_mesh(str(msh))
    assert list(out[3]) == [1, 1]
    assert 'future version' not in capsys.readouterr().out
    assert list(read_mesh(str(msh), physical_regions=True)[3]) == [1, 1]
    # Only some cells in a physical group
    write_msh2(msh, ['1 2 2 9 1 1 3 4', '2 2 2 0 1 1 2 3'])
    out = read_mesh(str(msh), physical_regions=True)
    assert list(out[3]) == [1, 1]
    assert 'do not belong to a physical group' in capsys.readouterr().out


def test_gmsh_duplicate_cells(tmp_path, capsys):
    '''Cells written once per physical group are kept once, and are an error with physical regions if the groups
    differ'''
    msh = tmp_path / 'dup.msh'
    names = ['2 7 "A"', '2 9 "B"', '2 20 "ALL"']
    write_msh2(msh, ['1 2 2 7 1 1 2 3', '2 2 2 20 1 1 2 3', '3 2 2 9 2 1 3 4', '4 2 2 20 2 3 4 1'], names)
    out = read_mesh(str(msh))
    assert out[2].shape[0] == 2
    assert list(out[3]) == [1, 1]
    assert 'duplicate' in capsys.readouterr().out
    with pytest.raises(ValueError, match='more than one physical group'):
        read_mesh(str(msh), physical_regions=True)
    # Duplicates in the same physical group
    write_msh2(msh, ['1 2 2 7 1 1 2 3', '2 2 2 7 1 2 3 1', '3 2 2 9 2 1 3 4'], names)
    out = read_mesh(str(msh), physical_regions=True)
    assert out[2].shape[0] == 2
    assert list(out[3]) == [1, 2]
    assert out[5] == ['A', 'B']


def test_gmsh_msh3(tmp_path):
    '''Physical groups of MSH3 files are read from the geometric entities'''
    def write_msh3(path, surf_phys):
        lines = ['$MeshFormat', '3 0 8', '$EndMeshFormat',
                 '$PhysicalNames', '3', '2 5 "LEFT"', '2 8 "RIGHT"', '2 20 "ALL"', '$EndPhysicalNames',
                 '$Entities', '4 4 2 0', '1 0', '2 0', '3 0', '4 0', '1 2 1 2 0', '2 2 2 3 0', '3 2 3 4 0', '4 2 4 1 0',
                 '1 3 1 2 -5 ' + surf_phys[0], '2 3 5 3 4 ' + surf_phys[1], '$EndEntities',
                 '$Nodes', '4', '1 0 0 0 0', '2 1 0 0 0', '3 1 1 0 0', '4 0 1 0 0', '$EndNodes',
                 '$Elements', '3', '1 1 2 2 2 3', '2 2 1 3 1 2 3', '3 2 2 3 1 3 4', '$EndElements', '']
        path.write_text('\n'.join(lines))
    msh = tmp_path / 'v3.msh'
    write_msh3(msh, ('1 5', '1 8'))
    out = read_mesh(str(msh), physical_regions=True)
    assert out[0] == 'TRI_P1'
    assert list(out[3]) == [1, 2]
    assert out[5] == ['LEFT', 'RIGHT']
    write_msh3(msh, ('2 5 20', '2 8 20'))
    assert list(read_mesh(str(msh))[3]) == [1, 1]
    with pytest.raises(ValueError, match='more than one physical group'):
        read_mesh(str(msh), physical_regions=True)
    # MSH4 is not supported
    write_msh2(msh, ['1 2 2 0 1 1 2 3'], version='4.1 0 8')
    with pytest.raises(ValueError, match='Unsupported GMSH format'):
        read_mesh(str(msh))


def test_gmsh_invalid_physical_names(tmp_path):
    '''A $PhysicalNames entry without a name is an error'''
    msh = tmp_path / 'bad.msh'
    write_msh2(msh, ['1 2 2 9 1 1 2 3'], ['2 9'])
    with pytest.raises(ValueError, match='Invalid \\$PhysicalNames entry'):
        read_mesh(str(msh))


def test_gmsh_convert_cli(tmp_path, monkeypatch):
    '''The command line converter writes region numbers and names to the native mesh file'''
    import sys
    from OpenFUSIONToolkit._gmsh_cli import script_entry
    from OpenFUSIONToolkit.meshing import read_native_mesh
    msh = tmp_path / 'two.msh'
    write_msh2(msh, ['1 2 2 9 1 1 3 4', '2 2 2 7 1 1 2 3'], ['2 9 "UPPER"', '2 7 "LOWER"'])
    for flag, reg, reg_names in (('--physical_regions', [2, 1], ['LOWER', 'UPPER']), ('--single_region', [1, 1], None),
                                 (None, [1, 1], None)):
        out_file = tmp_path / 'two.h5'
        argv = ['OFT_convert_gmsh', '--in_file={0}'.format(msh), '--out_file={0}'.format(out_file)]
        if flag is not None:
            argv.append(flag)
        monkeypatch.setattr(sys, 'argv', argv)
        script_entry()
        mesh = read_native_mesh(str(out_file))
        assert list(mesh['reg']) == reg
        assert mesh.get('reg_names') == reg_names


def test_insulate_file(tmp_path):
    '''Insulating a sheet in an existing junction mesh file rewrites its junction map consistently, and a file whose
    insulation record is removed fails verification'''
    from OpenFUSIONToolkit.ThinCurr.junctions import insulate_junction_file
    r, lc, reg = ring()
    in_file = str(tmp_path / 'ring.h5')
    write_ThinCurr_mesh(in_file, r, lc, reg)
    compute_homology(in_file)
    out = insulate_junction_file(str(tmp_path / 'ring-homology.h5'), (3,), str(tmp_path / 'ring-gap.h5'))
    junc = read_ThinCurr_mesh(str(tmp_path / 'ring-gap.h5'))['thincurr']['junctions']
    assert junc['P'].shape[1] == current_loop_count(lc, reg, insulated=(3,)) == out['n_unknowns']
    assert len(junc['holes']) == len(out['holes'])
    assert np.all(junc['vmap'] == out['vmap'])
    assert junc['insulated'] == [3]
    compute_homology(str(tmp_path / 'ring-gap.h5'), verify_only=True)
    import h5py
    with h5py.File(str(tmp_path / 'ring-gap.h5'), 'r+') as h5_file:
        del h5_file['thincurr/junctions/INSULATED']
    with pytest.raises(ValueError, match='unknowns'):
        compute_homology(str(tmp_path / 'ring-gap.h5'), verify_only=True)


def write_pair(r, lc, reg, prefix, insulated=(), vcoil=False, split_regions=True):
    """Junction mesh file with its map P and the same mesh with P = identity (expanded reference), with an I-coil
    (and a V-coil if `vcoil`). The mesh is split at region interfaces too unless `split_regions` is False."""
    from OpenFUSIONToolkit.ThinCurr.coils import ThinCurr_Icoil, ThinCurr_Vcoil
    out = find_junction_holes(r, lc, reg, insulated=insulated, split_regions=split_regions)
    ident = copy.copy(out)
    ident['P'] = scipy.sparse.identity(out['P'].shape[0], format='csr')
    coil = ThinCurr_Icoil('IC')
    coil.add_circular_subcoil([0.7, 0.3])
    coils = [coil]
    if vcoil:
        coil = ThinCurr_Vcoil('VC', 1.0E-4, 0.01)
        coil.add_circular_subcoil([0.6, -0.2])
        coils.append(coil)
    files = []
    for tag, junc in (('junction', out), ('expanded', ident)):
        filename = '{0}_{1}.h5'.format(prefix, tag)
        write_ThinCurr_mesh(os.path.join(test_dir, filename), out['r'], out['lc'], reg, junctions=junc,
                            eta_surf=1.0E-4*np.ones(reg.max()), coil_sets=coils)
        files.append(filename)
    return files, out['P'].toarray()


def run_reduction(files, P, insulated_runtime, mp_q):
    '''Junction model L, R, and coil coupling against P applied to the expanded model's; with P None, return the
    slowest L/R eigenvalues instead'''
    result = True
    try:
        from OpenFUSIONToolkit import OFT_env
        from OpenFUSIONToolkit.ThinCurr import ThinCurr
        myOFT = OFT_env(nthreads=-1)
        mats = []
        for path, ins in ((files[0], insulated_runtime), (files[1], None)):
            tw = ThinCurr(myOFT)
            # The expanded reference (P = identity) is not a valid reduced model, so it is not verified
            tw.setup_model(mesh_file=path, insulated_junctions=ins, no_verify_holes=(path == files[1]))
            Mc = np.array(tw.compute_Mcoil())
            tw.compute_Lmat()
            tw.compute_Rmat()
            mats.append((np.array(tw.Lmat), tw.Rmat.toarray(), Mc, np.sort(tw.get_eigs(4, direct=True)[0])))
        (L, R, Mc, eig), (Lx, Rx, Mcx, _) = mats
        if P is not None:
            errs = [rel_err(L, P.T @ Lx @ P), rel_err(R, P.T @ Rx @ P), rel_err(Mc, Mcx @ P)]
            print('L, R, Mcoil errors', errs)
            result = max(errs) < 1.0E-12
        else:
            result = eig
    except BaseException as e:
        print(e)
        result = False
    mp_q.put(result)


@pytest.mark.parametrize("mesh", ('tplate', 'ring', 'torus'))
def test_reduction(mesh):
    '''Inductance, resistance, and coil coupling matrices of a junction model equal the expanded model's reduced by
    the junction map, to round-off'''
    r, lc, reg = MESHES[mesh]()
    files, P = write_pair(r, lc, reg, 'junction_' + mesh)
    assert mp_run(run_reduction, (files, P, None))


def run_cache(path, mp_q):
    '''Inductance and sensor matrices computed directly, written to a cache, and read back from it'''
    result = False
    try:
        from OpenFUSIONToolkit import OFT_env
        from OpenFUSIONToolkit.ThinCurr import ThinCurr
        from OpenFUSIONToolkit.ThinCurr.sensor import Mirnov, save_sensors
        save_sensors([Mirnov([0.2, 0.5, 0.1], [0.0, 0.0, 1.0], 'B1'), Mirnov([0.1, 0.3, 0.2], [1.0, 0.0, 0.0], 'B2')],
                     'junction_cache.loc')
        myOFT = OFT_env(nthreads=-1)
        mats = []
        for suffix in (None, '.save', '.save'):
            tw = ThinCurr(myOFT)
            tw.setup_model(mesh_file=path)
            tw.compute_Lmat(cache_file=suffix and 'junction_cache_L' + suffix)
            Ms, Msc, _ = tw.compute_Msensor('junction_cache.loc', cache_file=suffix and 'junction_cache_Ms' + suffix)
            mats.append((np.array(tw.Lmat), np.array(Ms), np.array(Msc)))
        result = all(a.shape == b.shape and np.allclose(a, b, rtol=0.0, atol=1.E-12*np.abs(a).max())
                     for m in mats[1:] for a, b in zip(mats[0], m))
    except BaseException as e:
        print(e)
    mp_q.put(result)


def test_cache():
    '''Inductance and sensor coupling matrices of a junction model read from cache files equal the computed ones'''
    for f in ('junction_cache_L.save', 'junction_cache_Ms.save'):
        if os.path.exists(os.path.join(test_dir, f)):
            os.remove(os.path.join(test_dir, f))
    files, _ = write_pair(*tplate(), 'junction_cache')
    assert mp_run(run_cache, (files[0],))


def run_dense_vcoil(files, P, mp_q):
    '''Dense L and B operators of a junction model with a V-coil against P applied to the expanded model's'''
    result = False
    try:
        from OpenFUSIONToolkit import OFT_env
        from OpenFUSIONToolkit.ThinCurr import ThinCurr
        myOFT = OFT_env(nthreads=-1)
        mats = []
        for path in files:
            tw = ThinCurr(myOFT)
            tw.setup_model(mesh_file=path, no_verify_holes=(path == files[1]))
            tw.compute_Mcoil()
            tw.compute_Lmat()
            Bel, Bdr = tw.compute_Bmat()
            mats.append((np.array(tw.Lmat), np.array(Bel), np.array(Bdr), tw.n_vcoils))
        (L, B, Bdr, nv), (Lx, Bx, Bdrx, _) = mats
        # V-coil rows of the junction map are the identity
        Pv = scipy.sparse.block_diag((P, scipy.sparse.identity(nv))).toarray()
        errs = [rel_err(L, Pv.T @ Lx @ Pv), rel_err(B, np.einsum('dep,ea->dap', Bx, Pv)), rel_err(Bdr, Bdrx)]
        print('L, B, Bdr errors', errs)
        result = (nv == 1) and (max(errs) < 1.0E-12)
    except BaseException as e:
        print(e)
    mp_q.put(result)


@pytest.mark.parametrize("mesh", ('tplate', 'ring', 'torus'))
def test_dense_vcoil(mesh):
    '''Inductance and magnetic field operators of a junction model with a voltage-driven coil equal the expanded
    model's reduced by the junction map, which acts as the identity on the coil'''
    r, lc, reg = MESHES[mesh]()
    files, P = write_pair(r, lc, reg, 'junction_dense_' + mesh, vcoil=True)
    assert mp_run(run_dense_vcoil, (files, P))


def run_mutual(models, mp_q):
    '''Mutual inductances between junction and plain models against P applied to those of the expanded models

    `models` holds (junction file, expanded reference file, P) for each model, with P `None` for a plain model.
    '''
    result = False
    try:
        from OpenFUSIONToolkit import OFT_env
        from OpenFUSIONToolkit.ThinCurr import ThinCurr
        myOFT = OFT_env(nthreads=-1)
        tws = {}
        for name, (path, path_x, _) in models.items():
            for tag, file in (('', path), ('x', path_x)):
                tws[name + tag] = ThinCurr(myOFT)
                tws[name + tag].setup_model(mesh_file=file, no_verify_holes=(tag == 'x'))
        maps = {name: (P if P is not None else np.eye(tws[name].nelems)) for name, (_, _, P) in models.items()}
        errs = []
        for row, col in (('tplate', 'plate'), ('plate', 'tplate'), ('tplate', 'ring')):
            M = tws[row].cross_coupling(tws[col])
            Mx = tws[row + 'x'].cross_coupling(tws[col + 'x'])
            errs.append(rel_err(M, maps[row].T @ Mx @ maps[col]))
        # Cache round trip for a mutual matrix between two junction models
        if os.path.exists('junction_mutual_M.save'):
            os.remove('junction_mutual_M.save')
        Mc = [tws['tplate'].cross_coupling(tws['ring'], cache_file='junction_mutual_M.save') for _ in range(2)]
        errs.append(rel_err(Mc[1], Mc[0]))
        print('Mutual errors', errs)
        result = max(errs) < 1.0E-12
    except BaseException as e:
        print(e)
    mp_q.put(result)


def test_mutual():
    '''Mutual inductances between junction models and a plain plate equal the expanded models' reduced by the
    junction maps, and survive a cache round trip'''
    tfiles, tP = write_pair(*tplate(), 'junction_mutual_tplate')
    r, lc, reg = ring()
    rfiles, rP = write_pair(r + np.array([0.0, 0.0, 1.5]), lc, reg, 'junction_mutual_ring')
    plate_file = 'junction_mutual_plate.h5'
    pr, plc, preg = sheet(5, 5, lambda u, v: np.c_[u - 0.5, v, 0*u + 0.8], 1)
    write_ThinCurr_mesh(os.path.join(test_dir, plate_file), pr, plc, preg, eta_surf=1.0E-4*np.ones(1))
    models = {'tplate': (tfiles[0], tfiles[1], tP), 'ring': (rfiles[0], rfiles[1], rP),
              'plate': (plate_file, plate_file, None)}
    assert mp_run(run_mutual, (models,))


def run_cache_insulation(path, mp_q):
    '''L and B operators for two insulation choices on one mesh, computed and read from a shared cache file'''
    result = False
    try:
        from OpenFUSIONToolkit import OFT_env
        from OpenFUSIONToolkit.ThinCurr import ThinCurr
        myOFT = OFT_env(nthreads=-1)
        mats = []
        for insulated, cache in (([2], None), ([1], 'save'), ([2], 'save')):
            tw = ThinCurr(myOFT)
            tw.setup_model(mesh_file=path, insulated_junctions=insulated)
            tw.compute_Lmat(cache_file=cache and 'junction_ins_L.' + cache)
            Bel, _ = tw.compute_Bmat(cache_file=cache and 'junction_ins_B.' + cache)
            mats.append((np.array(tw.Lmat), np.array(Bel)))
        (L2, B2), (L1, B1), (L2c, B2c) = mats
        # Same number of unknowns but a different map, so only the map hash tells the cached matrices apart
        print('Map change', rel_err(L1, L2), rel_err(B1, B2), 'cached errors', rel_err(L2c, L2), rel_err(B2c, B2))
        result = (L1.shape == L2.shape) and (rel_err(L1, L2) > 1.0E-3) and (rel_err(B1, B2) > 1.0E-3) and \
            (rel_err(L2c, L2) < 1.0E-12) and (rel_err(B2c, B2) < 1.0E-12)
    except BaseException as e:
        print(e)
    mp_q.put(result)


def test_cache_insulation():
    '''A cached operator is not reused for a different junction map with the same number of unknowns, and is
    reused for the matching one'''
    for f in ('junction_ins_L.save', 'junction_ins_B.save'):
        if os.path.exists(os.path.join(test_dir, f)):
            os.remove(os.path.join(test_dir, f))
    files, _ = write_pair(*torus(), 'junction_cache_ins')
    assert mp_run(run_cache_insulation, (files[0],))


def run_lmat_pair(files, mp_q):
    '''Whether two mesh files give the same inductance matrix'''
    result = False
    try:
        from OpenFUSIONToolkit import OFT_env
        from OpenFUSIONToolkit.ThinCurr import ThinCurr
        myOFT = OFT_env(nthreads=-1)
        mats = []
        for path in files:
            tw = ThinCurr(myOFT)
            tw.setup_model(mesh_file=path)
            tw.compute_Lmat()
            mats.append(np.array(tw.Lmat))
        result = np.allclose(mats[0], mats[1], rtol=0.0, atol=1.E-12*np.abs(mats[0]).max())
    except BaseException as e:
        print(e)
    mp_q.put(result)


def test_holes_share_vertices():
    '''A junction hole on the same vertices as another but with opposite sign is kept as a separate hole; with a
    zero row in the map it leaves the inductance matrix unchanged'''
    out = find_junction_holes(*tplate())
    extra = copy.copy(out)
    extra['holes'] = out['holes'] + [out['holes'][0]*np.array([1, 1, -1])]
    extra['P'] = scipy.sparse.vstack([out['P'], scipy.sparse.csr_matrix((1, out['P'].shape[1]))]).tocsr()
    files = []
    for tag, junc in (('base', out), ('extra', extra)):
        files.append('junction_shared_{0}.h5'.format(tag))
        write_ThinCurr_mesh(os.path.join(test_dir, files[-1]), out['r'], out['lc'], out['reg'], junctions=junc,
                            eta_surf=1.0E-4*np.ones(out['reg'].max()))
    assert mp_run(run_lmat_pair, (files,))


def tplate_jumpers():
    '''T-plate jumpers at y = 0.5: across the plate (crossing the junction) and up the stem'''
    r, lc, reg = tplate()
    on_line = np.isclose(r[:, 1], 0.5)
    plate = np.where(on_line & np.isclose(r[:, 2], 0.0))[0]
    stem = np.where(on_line & np.isclose(r[:, 0], 0.0))[0]
    return r, lc, reg, [plate, stem]


def test_split_jumper():
    '''A jumper crossing a junction line is split at the line, one along the stem is unchanged, and one lying along
    the junction edge is rejected'''
    from OpenFUSIONToolkit.ThinCurr.junctions import split_jumper
    r, lc, reg, jumpers = tplate_jumpers()
    out = find_junction_holes(r, lc, reg)
    plate, stem = [split_jumper(lc, out['lc'], out['vmap'], out['jedges'], j) for j in jumpers]
    assert np.count_nonzero(plate == -1) == 1 and len(plate) == len(jumpers[0]) + 2
    assert np.count_nonzero(stem == -1) == 0 and len(stem) == len(jumpers[1])
    along = np.where(np.isclose(r[:, 0], 0.0) & np.isclose(r[:, 2], 0.0))[0]
    with pytest.raises(ValueError, match='along a junction edge'):
        split_jumper(lc, out['lc'], out['vmap'], out['jedges'], along)


def run_jumpers(path, mp_q):
    '''Whether the currents through the two jumpers are equal and opposite, since together they cut the T-plate'''
    result = False
    try:
        from OpenFUSIONToolkit import OFT_env
        from OpenFUSIONToolkit.ThinCurr import ThinCurr
        from OpenFUSIONToolkit.io import histfile
        myOFT = OFT_env(nthreads=-1)
        tw = ThinCurr(myOFT)
        tw.setup_model(mesh_file=path)
        tw.setup_io()
        tw.compute_Lmat()
        tw.compute_Rmat()
        _, _, sensor_obj = tw.compute_Msensor('none')
        tw.compute_Mcoil()
        tw.run_td(1.E-4, 10, direct=True, coil_currs=np.array([[0.0, 0.0], [1.E-4, 1.E3], [1.0, 1.E3]]), sensor_obj=sensor_obj)
        hist = histfile('jumpers.hist')
        plate, stem = [hist[field][-1] for field in list(hist)[1:3]]
        print('Jumper currents', plate, stem)
        result = (abs(plate) > 1.E-3) and (abs(plate + stem) < 1.E-8*abs(plate) or abs(plate - stem) < 1.E-8*abs(plate))
    except BaseException as e:
        print(e)
    mp_q.put(result)


def run_hodlr_coarse(path, use_hodlr, mp_q):
    '''Current potential after a short time-domain run: HODLR L with the two-level preconditioner (iterative), or
    dense L (direct)'''
    result = False
    try:
        import h5py
        from OpenFUSIONToolkit import OFT_env
        from OpenFUSIONToolkit.ThinCurr import ThinCurr
        myOFT = OFT_env(nthreads=-1)
        tw = ThinCurr(myOFT)
        tw.setup_model(mesh_file=path)
        basepath = f'junction_coarse_{use_hodlr}/'
        tw.setup_io(basepath=basepath)
        if use_hodlr:
            tw.set_hodlr_options(target_size=150, L_svd_tol=1.E-12, pre_coarse=True)
        tw.compute_Mcoil()
        tw.compute_Lmat(use_hodlr=use_hodlr)
        tw.compute_Rmat()
        tw.run_td(1.E-4, 10, direct=(not use_hodlr), coil_currs=np.array([[0.0, 0.0], [1.E-4, 1.E3], [1.0, 1.E3]]),
                  lin_tol=1.E-12, lin_rtol=1.E-20, plot_freq=10)
        with h5py.File(basepath + 'pThinCurr_0010.rst', 'r') as fid:
            result = np.array(fid['U'])
    except BaseException as e:
        print(e)
    mp_q.put(result)


def test_hodlr_coarse():
    '''Time-dependent run on a junction mesh with a compressed inductance matrix and the two-level preconditioner
    matches the dense direct solution'''
    r, lc, reg = ring()
    files, _ = write_pair(r, lc, reg, 'junction_ring_coarse')
    ref = mp_run(run_hodlr_coarse, (files[0], False))
    out = mp_run(run_hodlr_coarse, (files[0], True))
    # None on timeout, False if the run failed
    assert not any(res is None or res is False for res in (ref, out))
    assert np.max(np.abs(ref)) > 0.0
    assert np.allclose(out, ref, rtol=0.0, atol=1.E-5*np.max(np.abs(ref)))


def nested_tori(ribs=True, nphi=24, ntheta=12):
    '''Two concentric tori (major radius 1, minor radii 0.5 and 0.55, regions 1 and 2), joined by toroidal ribs at
    poloidal angles 0, 90, 180 and 270 degrees (regions 3-6) if `ribs`: eight closed junction lines'''
    def toroidal(a, theta):
        '''Points at minor radius `a` and poloidal angle `theta`, toroidal angle 2 pi u'''
        def mapping(u, v):
            R = 1.0 + a(v)*np.cos(theta(v))
            return np.c_[R*np.cos(2*np.pi*u), R*np.sin(2*np.pi*u), a(v)*np.sin(theta(v))]
        return mapping
    sheets = [sheet(nphi, ntheta, toroidal(lambda v, a=a: a, lambda v: 2*np.pi*v), region)
              for region, a in ((1, 0.5), (2, 0.55))]
    if ribs:
        for k in range(4):
            sheets.append(sheet(nphi, 2, toroidal(lambda v: 0.5 + 0.05*v, lambda v, k=k: 0.5*np.pi*k + 0*v), 3 + k))
    return merge(*sheets)


# Runs a time-domain simulation and a frequency response with dense L (direct) and HODLR L (iterative) in a fresh
# Python process, so that the CG iteration counts printed for each time step can be read. Python output is sent to stderr,
# as its order relative to Fortran output in the same stream depends on how the Fortran runtime buffers it. Arguments:
# mesh file, pre_single (0/1), output file, pre_coarse (0/1).
JUNCTION_HODLR_DRIVER = '''
import sys
import numpy as np
import h5py
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit.ThinCurr import ThinCurr
sys.stdout = sys.stderr
mesh_file, pre_single, out_file, pre_coarse = sys.argv[1], sys.argv[2] == '1', sys.argv[3], sys.argv[4] == '1'
myOFT = OFT_env(nthreads=-1)
out = {}
for use_hodlr in (False, True):
    tw = ThinCurr(myOFT)
    tw.setup_model(mesh_file=mesh_file)
    basepath = 'hodlr_{0}/'.format(use_hodlr)
    tw.setup_io(basepath=basepath)
    if use_hodlr:
        tw.set_hodlr_options(target_size=100, pre_single=pre_single, pre_coarse=pre_coarse)
    Mc = tw.compute_Mcoil()
    tw.compute_Lmat(use_hodlr=use_hodlr)
    tw.compute_Rmat()
    tw.run_td(2.E-4, 8, direct=(not use_hodlr), coil_currs=np.array([[0.0, 1.E6], [4.E-3, 0.0], [1.0, 0.0]]),
              status_freq=1, plot_freq=8, lin_tol=1.E-10, lin_rtol=1.E-7)
    with h5py.File(basepath + 'pThinCurr_0008.rst', 'r') as fid:
        out['U_{0}'.format(use_hodlr)] = np.array(fid['U'])
    fdriver = np.zeros((2, tw.nelems))
    fdriver[0, :] = Mc[0, :]
    out['fr_{0}'.format(use_hodlr)] = tw.compute_freq_response(fdriver=fdriver, freq=1.E3, direct=(not use_hodlr))
np.savez(out_file, **out)
# Write coverage data in coverage builds (no-op otherwise)
from OpenFUSIONToolkit._interface import oftpy_dump_cov
oftpy_dump_cov()
'''


def run_junction_hodlr(tmp_path, ribs, pre_single=False, pre_coarse=False):
    '''Nested tori with or without ribs: CG iterations of each HODLR time step, and the HODLR and direct results'''
    from OpenFUSIONToolkit.ThinCurr.coils import ThinCurr_Icoil
    tag = 'nested_{0}_{1}_{2}'.format('ribs' if ribs else 'noribs', int(pre_single), int(pre_coarse))
    r, lc, reg = nested_tori(ribs)
    coil = ThinCurr_Icoil('IC')
    coil.add_circular_subcoil([1.1, 0.0])
    write_ThinCurr_mesh(str(tmp_path / (tag + '.h5')), r, lc, reg, eta_surf=1.257E-5*np.ones(reg.max()),
                        coil_sets=[coil])
    compute_homology(str(tmp_path / (tag + '.h5')))
    (tmp_path / 'driver.py').write_text(JUNCTION_HODLR_DRIVER)
    import OpenFUSIONToolkit
    # The package location (set up by the test harness through sys.path, not the environment)
    pkg_dir = os.path.dirname(os.path.dirname(os.path.abspath(OpenFUSIONToolkit.__file__)))
    python_path = os.pathsep.join([pkg_dir] + [p for p in os.environ.get('PYTHONPATH', '').split(os.pathsep) if p])
    env = dict(os.environ, PYTHONPATH=python_path)
    timeout = 240*(4 if oft_testing.env_flag('OFT_DEBUG_TEST') else 1)
    # Relative file names: OFT rejects long paths
    proc = subprocess.run([sys.executable, 'driver.py', tag + '-homology.h5', str(int(pre_single)), tag + '.npz',
                           str(int(pre_coarse))],
                          cwd=tmp_path, env=env, capture_output=True, text=True, timeout=timeout)
    print(proc.stdout[-5000:], proc.stderr[-5000:])
    assert proc.returncode == 0
    # Time steps of the second (HODLR) run, between the headings OFT prints for each run
    td_runs = proc.stdout.split('Starting time-domain simulation')[1:]
    assert len(td_runs) == 2
    td_out = td_runs[1].split('Starting frequency-domain run')[0]
    its = [int(m) for m in re.findall(r'^\s*\d+\s+\S+E[-+]\d+\s+\S+E[-+]\d+\s+(\d+)\s+\S+\s*$', td_out, re.MULTILINE)]
    assert len(its) == 8
    return its, np.load(tmp_path / (tag + '.npz'))


@pytest.mark.coverage
@pytest.mark.parametrize('pre_single', (False, True))
def test_hodlr_junction_preconditioner(tmp_path, pre_single):
    '''HODLR time-domain and frequency-response runs on nested tori joined by ribs (closed junction lines) match the
    dense direct solution, and the block preconditioner (the inverse of the projected blocks, (P^T B P)^-1) converges
    in a number of CG iterations comparable to the same tori without ribs (applying P^T B^-1 P took over 10x more)'''
    its_ref, _ = run_junction_hodlr(tmp_path, False, pre_single)
    its, out = run_junction_hodlr(tmp_path, True, pre_single)
    print('CG iterations: ribs {0}, no ribs {1}'.format(its, its_ref))
    assert max(its) <= 2*max(its_ref)
    # HODLR approximation of L (hole columns in particular) limits agreement on this ill-conditioned system
    for key in ('U', 'fr'):
        assert rel_err(out[key + '_True'], out[key + '_False']) < 1.E-2


@pytest.mark.coverage
def test_hodlr_junction_coarse(tmp_path):
    '''On nested tori joined by ribs, the two-level preconditioner (smoothed coarse space, balancing correction) needs
    far fewer CG iterations than block-Jacobi alone, and matches the dense direct solution'''
    its_ref, _ = run_junction_hodlr(tmp_path, True)
    its, out = run_junction_hodlr(tmp_path, True, pre_coarse=True)
    print('CG iterations: two-level {0}, block-Jacobi {1}'.format(its, its_ref))
    assert sum(its) <= 0.4*sum(its_ref)
    for key in ('U', 'fr'):
        assert rel_err(out[key + '_True'], out[key + '_False']) < 1.E-2


def test_jumpers(tmp_path):
    '''Jumpers on a junction mesh survive the homology tool, and the currents through two jumpers that together
    cut the T-plate are equal and opposite in a time-dependent run'''
    from OpenFUSIONToolkit.ThinCurr.coils import ThinCurr_Icoil
    r, lc, reg, jumpers = tplate_jumpers()
    # Ring in the corner between the plate (x > 0) and the stem, so current loops through the junction
    t = np.linspace(0.0, 2.0*np.pi, 61)
    ring_pts = np.c_[0.15 + 0.07*np.cos(t), 0.5 + 0.1*np.sin(t), 0.15 + 0.07*np.cos(t)]
    coil = ThinCurr_Icoil('IC')
    coil.add_subcoil(pts=ring_pts)
    in_file = os.path.join(test_dir, 'junction_jumpers.h5')
    write_ThinCurr_mesh(in_file, r, lc, reg, jumpers=jumpers, eta_surf=1.0E-4*np.ones(reg.max()), coil_sets=[coil])
    compute_homology(in_file)
    assert len(read_ThinCurr_mesh(os.path.join(test_dir, 'junction_jumpers-homology.h5'))['thincurr']['jumpers']) == 2
    assert mp_run(run_jumpers, ('junction_jumpers-homology.h5',))


def run_jumper_start(path, mp_q):
    '''Whether setup_model rejects jumper_start for a junction mesh with a ValueError naming it'''
    result = False
    try:
        from OpenFUSIONToolkit import OFT_env
        from OpenFUSIONToolkit.ThinCurr import ThinCurr
        ThinCurr(OFT_env(nthreads=1)).setup_model(mesh_file=path, jumper_start=1)
    except ValueError as e:
        result = 'jumper_start' in str(e)
    except BaseException as e:
        print(e)
    mp_q.put(result)


def test_jumper_start_rejected():
    '''Setting jumpers by index (jumper_start) on a junction mesh raises an error instead of aborting'''
    files, _ = write_pair(*tplate(), 'junction_jumper_start')
    assert mp_run(run_jumper_start, (files[0],))


def test_runtime_insulation():
    '''Insulating a sheet when the model is set up gives the same L/R eigenvalues as insulating it in the mesh file'''
    r, lc, reg = ring()
    files_rt, _ = write_pair(r, lc, reg, 'junction_ring_rt')
    files_ins, _ = write_pair(r, lc, reg, 'junction_ring_ins', insulated=(3,))
    eig_rt = mp_run(run_reduction, (files_rt, None, [3]))
    eig_ins = mp_run(run_reduction, (files_ins, None, None))
    # None on timeout, False if the run failed
    assert not any(res is None or res is False for res in (eig_rt, eig_ins))
    assert np.allclose(eig_rt, eig_ins, rtol=1.0E-10, atol=0.0)


@pytest.mark.parametrize("insulated", ([1], [(1, 2)], [(1, 2), (2, 3)], [1, 2, 3]))
def test_torus_insulation(insulated):
    '''Insulating whole sectors or individual sector-to-sector boundaries of the sectored torus keeps the current
    unknowns equal to the independent loops'''
    r, lc, reg = torus()
    out = find_junction_holes(r, lc, reg, insulated=insulated, split_regions=True)
    assert out['n_unknowns'] == out['n_loops'] == current_loop_count(lc, reg, insulated=insulated, split_regions=True)


def test_split_regions_file(tmp_path):
    '''The homology tool can split a mesh at all region boundaries, giving one junction edge set per boundary'''
    r, lc, reg = torus()
    in_file = str(tmp_path / 'torus.h5')
    write_ThinCurr_mesh(in_file, r, lc, reg)
    compute_homology(in_file, split_regions=True)
    junc = read_ThinCurr_mesh(str(tmp_path / 'torus-homology.h5'))['thincurr']['junctions']
    assert junc['P'].shape[1] == current_loop_count(lc, reg, split_regions=True)
    assert len(junc['kje']) - 1 == 3*8
    assert junc['split_regions']
    compute_homology(str(tmp_path / 'torus-homology.h5'), verify_only=True)


def test_runtime_pair_insulation():
    '''Insulating a boundary between two regions at setup gives the same L/R eigenvalues as insulating it in the
    mesh file'''
    r, lc, reg = torus()
    files_rt, _ = write_pair(r, lc, reg, 'junction_torus_rt')
    files_ins, _ = write_pair(r, lc, reg, 'junction_torus_ins', insulated=[(1, 2)])
    eig_rt = mp_run(run_reduction, (files_rt, None, [(1, 2)]))
    eig_ins = mp_run(run_reduction, (files_ins, None, None))
    # None on timeout, False if the run failed
    assert not any(res is None or res is False for res in (eig_rt, eig_ins))
    assert np.allclose(eig_rt, eig_ins, rtol=1.0E-10, atol=0.0)


def test_region_both_sides():
    '''A junction where one region lies on both sides of the line is handled'''
    r, lc, reg = tplate()
    reg = np.where(reg == 2, 1, reg)
    out = find_junction_holes(r, lc, reg)
    assert out['n_unknowns'] == out['n_loops']


def test_point_contact():
    '''Two sheets touching at a single vertex are a junction: the vertex is split once'''
    a = sheet(4, 4, lambda u, v: np.c_[-0.5 + 0.5*u, -0.5 + 0.5*v, 0*u], 1)
    b = sheet(4, 4, lambda u, v: np.c_[0.5*u, 0.5*v, 0.3*u*v], 2)
    r, lc, reg = merge(a, b)
    assert has_junctions(lc, reg)
    out = find_junction_holes(r, lc, reg)
    assert out['n_unknowns'] == out['n_loops']
    assert len(out['r']) == len(r) + 1


def test_pair_at_three_sheets_warns():
    '''Insulating one sheet pair at a three-sheet junction has no effect and warns'''
    r, lc, reg = tplate()
    with pytest.warns(UserWarning):
        out = find_junction_holes(r, lc, reg, insulated=[(1, 2)])
    assert out['n_unknowns'] == find_junction_holes(r, lc, reg)['n_unknowns']


def test_torus_with_rib():
    '''A poloidal rib attached around the sectored torus forms a closed junction line'''
    rib = sheet(2, 8, lambda u, v: np.c_[1.0 + (0.3 + 0.15*u)*np.cos(2*np.pi*v), 0*u, (0.3 + 0.15*u)*np.sin(2*np.pi*v)], 4)
    r, lc, reg = merge(*[torus_sector_sheet(k) for k in range(3)], rib)
    assert has_junctions(lc, reg)
    out = find_junction_holes(r, lc, reg)
    assert out['n_unknowns'] == out['n_loops']


def torus_with_rib():
    '''Torus in three sectors (regions 1-3) with a rib (region 4) standing on it away from the sector interfaces'''
    rib = sheet(2, 8, lambda u, v: np.c_[(1.0 + (0.3 + 0.15*u)*np.cos(2*np.pi*v))*np.cos(np.pi/3),
                                         (1.0 + (0.3 + 0.15*u)*np.cos(2*np.pi*v))*np.sin(np.pi/3),
                                         (0.3 + 0.15*u)*np.sin(2*np.pi*v)], 4)
    return merge(*[torus_sector_sheet(k) for k in range(3)], rib)


def test_split_regions_with_junctions():
    '''A mesh with junctions is only split at its junction edges unless region interfaces are also requested'''
    r, lc, reg = torus_with_rib()
    assert has_junctions(lc, reg)
    out = find_junction_holes(r, lc, reg)
    assert not out['split_regions']
    assert len(out['jedges']) == 8 and all(len(cells) == 3 for cells in out['jedges'].values())
    assert out['n_unknowns'] == out['n_loops'] == current_loop_count(lc, reg)
    full = find_junction_holes(r, lc, reg, split_regions=True)
    assert full['split_regions']
    assert len(full['jedges']) == 8 + 3*8
    assert full['n_unknowns'] == full['n_loops'] == out['n_loops']
    # Sectors can only be insulated from each other if the mesh is split at their interfaces
    with pytest.raises(ValueError, match='split_regions'):
        find_junction_holes(r, lc, reg, insulated=[(1, 2)])
    gap = find_junction_holes(r, lc, reg, insulated=[(1, 2)], split_regions=True)
    assert gap['n_unknowns'] == gap['n_loops'] == current_loop_count(lc, reg, insulated=[(1, 2)], split_regions=True)
    assert gap['n_unknowns'] < full['n_unknowns']
    # Insulation that cannot take effect is rejected even when the mesh is split at region interfaces: sector 2 and
    # the rib (on sector 1) never meet
    with pytest.raises(ValueError, match='already split') as err:
        find_junction_holes(r, lc, reg, insulated=[(2, 4)], split_regions=True)
    assert '--split_regions' not in str(err.value)
    # Without the split, regions that never meet (or do not exist) get no "--split_regions" hint either
    for insulated, msg in (([(2, 4)], 'do not meet along an edge'), ([9], 'region 9 is not in the mesh'),
                           ([(1, 9)], 'region 9 is not in the mesh')):
        with pytest.raises(ValueError, match=msg) as err:
            find_junction_holes(r, lc, reg, insulated=insulated)
        assert '--split_regions' not in str(err.value)


@pytest.mark.parametrize("insulated", ([1], [1, 4]))
def test_partial_insulation_warns(insulated):
    '''Without "split_regions", insulation that also leaves a region joined across unsplit two-cell edges warns'''
    r, lc, reg = torus_with_rib()
    with pytest.warns(UserWarning, match='only partial.*--split_regions'):
        part = find_junction_holes(r, lc, reg, insulated=insulated)
    assert part['n_unknowns'] == part['n_loops'] == current_loop_count(lc, reg, insulated=insulated)
    # Insulation at the junction alone does not warn, and splitting at region interfaces insulates fully
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        find_junction_holes(r, lc, reg, insulated=[(1, 4)])
        full = find_junction_holes(r, lc, reg, insulated=insulated, split_regions=True)
    assert full['n_unknowns'] < part['n_unknowns']


@pytest.mark.parametrize("split_regions", (False, True))
def test_split_regions_with_junctions_file(tmp_path, split_regions):
    '''The hole tool honours "split_regions" for meshes with junctions, and the file records it for verification
    and insulation'''
    from OpenFUSIONToolkit.ThinCurr.junctions import insulate_junction_file
    r, lc, reg = torus_with_rib()
    in_file = str(tmp_path / 'rib.h5')
    out_file = str(tmp_path / 'rib-homology.h5')
    write_ThinCurr_mesh(in_file, r, lc, reg)
    compute_homology(in_file, split_regions=split_regions)
    junc = read_ThinCurr_mesh(out_file)['thincurr']['junctions']
    assert junc['split_regions'] == split_regions
    assert len(junc['kje']) - 1 == (8 + 3*8 if split_regions else 8)
    compute_homology(out_file, verify_only=True)
    insulated = [(1, 2)]
    if not split_regions:
        # The sectors only meet on two-cell edges, which are not split, so they cannot be insulated
        with pytest.raises(ValueError, match='split_regions'):
            insulate_junction_file(out_file, insulated, str(tmp_path / 'rib-gap.h5'))
        return
    out = insulate_junction_file(out_file, insulated, str(tmp_path / 'rib-gap.h5'))
    assert out['split_regions']
    assert out['n_unknowns'] == current_loop_count(lc, reg, insulated=insulated, split_regions=True)
    compute_homology(str(tmp_path / 'rib-gap.h5'), verify_only=True)


def test_split_regions_verify_note(tmp_path, capsys):
    '''Verifying a mesh that is already split notes that a "split_regions" request does not match the file'''
    r, lc, reg = torus_with_rib()
    in_file = str(tmp_path / 'rib.h5')
    write_ThinCurr_mesh(in_file, r, lc, reg)
    compute_homology(in_file)
    capsys.readouterr()
    compute_homology(str(tmp_path / 'rib-homology.h5'), verify_only=True, split_regions=True)
    assert 'not split at region interfaces' in capsys.readouterr().out


def test_mesh_tool_rejects_split(tmp_path):
    '''The mesh tool rejects meshes that are already split at junctions, alone or combined with an unsplit mesh'''
    from OpenFUSIONToolkit.ThinCurr._mesh_cli import ThinCurrMesh, combine_meshes
    r, lc, reg = tplate()
    in_file = str(tmp_path / 'tplate.h5')
    write_ThinCurr_mesh(in_file, r, lc, reg)
    compute_homology(in_file)
    split_file = str(tmp_path / 'tplate-homology.h5')
    with pytest.raises(ValueError, match='split at junctions'):
        ThinCurrMesh.load(split_file)
    with pytest.raises(ValueError, match='split at junctions'):
        combine_meshes([in_file, split_file])


def fin_plate():
    '''Plate (region 1) with a fin (region 2) standing on a single interior edge: both ends of the junction edge lie
    on the fin's only boundary'''
    plate = sheet(4, 4, lambda u, v: np.c_[u, v, 0*u], 1)
    fin = sheet(2, 1, lambda u, v: np.c_[0.5 + 0*u, 0.5 + 0.25*v, 0.3*u], 2)
    return merge(plate, fin)


def test_boundary_coefficients_summed():
    '''Junction constraint coefficients of split vertices on the same sheet boundary are summed (here to zero), so the
    fin's boundary is a reference and not a spurious constrained hole element with an empty row in P'''
    out = find_junction_holes(*fin_plate())
    assert out['n_unknowns'] == out['n_loops']
    assert len(out['holes']) == 0
    assert len(out['info']['references']) == 2
    assert np.all(np.diff(out['P'].tocsr().indptr) > 0)


def strip(n, twist):
    '''Closed strip of 2n cells, a cylinder or (with `twist`) a Mobius strip'''
    th = 2.0*np.pi*np.arange(n)/n
    r = np.vstack([np.c_[(1.0 + w*np.cos(th/2))*np.cos(th), (1.0 + w*np.cos(th/2))*np.sin(th), w*np.sin(th/2)]
                   if twist else np.c_[np.cos(th), np.sin(th), w + 0*th] for w in (-0.2, 0.2)])
    def vert(i, j):
        if j == n:
            j, i = 0, (1 - i if twist else i)
        return i*n + j
    lc = [[vert(0, j), vert(1, j), vert(1, j + 1)] for j in range(n)] + [[vert(0, j), vert(1, j + 1), vert(0, j + 1)] for j in range(n)]
    return r, np.array(lc, dtype=np.int32)


def test_orient_nonorientable():
    '''Cell orientation is consistent on an orientable sheet, and a non-orientable sheet is rejected'''
    from OpenFUSIONToolkit.ThinCurr.junctions import orient_cells, _edge_table
    _, lc = strip(12, False)
    lco = orient_cells(lc)
    tab = _edge_table(lco)
    two = np.flatnonzero(tab['count'] == 2)
    flat = lco.ravel()
    # Consistently oriented neighbours traverse their shared edge in opposite directions
    assert np.all(flat[tab['corners'][tab['ptr'][two]]] != flat[tab['corners'][tab['ptr'][two] + 1]])
    _, lc = strip(12, True)
    with pytest.raises(ValueError, match='not orientable'):
        orient_cells(lc)


def test_legacy_rejected(tmp_path):
    '''The legacy hole method does not support junctions: it is an error, not a fallback to the junction split'''
    r, lc, reg = torus_with_rib()
    in_file = str(tmp_path / 'rib.h5')
    write_ThinCurr_mesh(in_file, r, lc, reg)
    with pytest.raises(ValueError, match='legacy'):
        compute_homology(in_file, use_legacy=True)
    r, lc, reg = torus()
    in_file = str(tmp_path / 'torus.h5')
    write_ThinCurr_mesh(in_file, r, lc, reg)
    with pytest.raises(ValueError, match='legacy'):
        compute_homology(in_file, use_legacy=True, split_regions=True)


def periodic_torus_file(path, nfp=3, nphi=7, ntheta=12):
    '''Write a periodic torus mesh with two regions per field period'''
    from OpenFUSIONToolkit.ThinCurr.meshing import ThinCurr_periodic_toroid
    import h5py
    phi = np.linspace(0.0, 2.0*np.pi/nfp, nphi)
    th = np.linspace(0.0, 2.0*np.pi, ntheta, endpoint=False)
    P, T = np.meshgrid(phi, th, indexing='ij')
    r_grid = np.stack(((1.0 + 0.3*np.cos(T))*np.cos(P), (1.0 + 0.3*np.cos(T))*np.sin(P), 0.3*np.sin(T)), axis=-1)
    toroid = ThinCurr_periodic_toroid(r_grid, nfp, ntheta, nphi)
    centers = toroid.r[toroid.lc].mean(axis=1)
    reg = np.where(np.mod(np.arctan2(centers[:, 1], centers[:, 0]), 2.0*np.pi/nfp) < np.pi/nfp, 1, 2).astype(np.int32)
    toroid.write_to_file(path, reg=reg)
    with h5py.File(path, 'r+') as h5:
        h5.create_dataset('thincurr/ETA_SURF', data=1.0E-4*np.ones(2))


def test_periodic_rejected(tmp_path):
    '''Splitting regions of a periodic mesh is rejected'''
    path = str(tmp_path / 'ptorus.h5')
    periodic_torus_file(path)
    with pytest.raises(ValueError, match='periodic'):
        compute_homology(path, split_regions=True)


def run_pmap(path, user_pmap, mp_q):
    '''Whether setup_model rejects a point map for a junction mesh with an error naming it'''
    result = False
    try:
        from OpenFUSIONToolkit import OFT_env
        from OpenFUSIONToolkit.ThinCurr import ThinCurr
        np_mesh = read_ThinCurr_mesh(path)['r'].shape[0]
        ThinCurr(OFT_env(nthreads=1)).setup_model(mesh_file=path, no_verify_holes=True,
                                                  pmap=np.arange(np_mesh, dtype=np.int32) if user_pmap else None)
    except BaseException as e:
        result = 'pmap' in str(e)
        print(e)
    mp_q.put(result)


@pytest.mark.parametrize("user_pmap", (True, False))
def test_pmap_rejected(user_pmap):
    '''A point map from setup_model or from the mesh file is rejected for junction meshes, without aborting'''
    import h5py
    files, _ = write_pair(*tplate(), 'junction_pmap')
    if not user_pmap:
        with h5py.File(os.path.join(test_dir, files[0]), 'r+') as h5_file:
            h5_file.create_dataset('thincurr/periodicity/PMAP', data=np.arange(h5_file['mesh/R'].shape[0]) + 1, dtype='i4')
    assert mp_run(run_pmap, (files[0], user_pmap))


def run_vcoil_switch(path, mp_q):
    '''L and R for a coil read as an I-coil and switched to a V-coil, and for the same coil read as a V-coil'''
    result = False
    try:
        from OpenFUSIONToolkit import OFT_env
        from OpenFUSIONToolkit.ThinCurr import ThinCurr
        myOFT = OFT_env(nthreads=-1)
        mats = []
        for group in ('icoils', 'vcoils'):
            xml_file = 'junction_vcoil_{0}.xml'.format(group)
            with open(xml_file, 'w') as fid:
                fid.write('<oft><thincurr><{0}><coil_set name="C" res_per_len="1.0E-4" radius="0.01">'
                          '<coil>0.7, 0.3</coil></coil_set></{0}></thincurr></oft>\n'.format(group))
            tw = ThinCurr(myOFT)
            tw.setup_model(mesh_file=path, xml_filename=xml_file)
            if group == 'icoils':
                # Names of coils read from XML keep their trailing blanks
                tw.update_coil_types(vcoils=[name for name in tw.coils if name.strip() == 'C'])
            tw.compute_Mcoil()
            tw.compute_Lmat()
            tw.compute_Rmat()
            mats.append((np.array(tw.Lmat), tw.Rmat.toarray()))
        (L1, R1), (L2, R2) = mats
        result = (L1.shape == L2.shape) and np.allclose(L1, L2, rtol=0.0, atol=1.E-12*np.abs(L2).max()) and \
            np.allclose(R1, R2, rtol=0.0, atol=1.E-12*np.abs(R2).max())
    except BaseException as e:
        print(e)
    mp_q.put(result)


def test_vcoil_after_setup():
    '''On a junction mesh, a coil switched to a voltage-driven coil after setup gives the same model as one defined
    that way'''
    out = find_junction_holes(*tplate())
    path = 'junction_vcoil_switch.h5'
    write_ThinCurr_mesh(os.path.join(test_dir, path), out['r'], out['lc'], out['reg'], junctions=out,
                        eta_surf=1.0E-4*np.ones(out['reg'].max()))
    assert mp_run(run_vcoil_switch, (path,))
