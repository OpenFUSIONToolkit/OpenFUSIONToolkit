#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# ThinCurr tests: combining meshes (OFT_ThinCurr_mesh_tool combine)
#
# Sheets are built in-test by "_sheet", so no mesh files are needed.
import os
import sys
import shlex
import pytest
import numpy as np
from oft_testing import run_command, oft_python_dir


def _sheet(n1, n2, mapping):
    u, v = np.meshgrid(np.linspace(0.0, 1.0, n1 + 1), np.linspace(0.0, 1.0, n2 + 1), indexing='ij')
    r = mapping(u.ravel(), v.ravel())
    idx = lambda i, j: i*(n2 + 1) + j
    lc = [[idx(i, j), idx(i + 1, j), idx(i + 1, j + 1)] for i in range(n1) for j in range(n2)]
    lc += [[idx(i, j), idx(i + 1, j + 1), idx(i, j + 1)] for i in range(n1) for j in range(n2)]
    return r, np.array(lc, dtype=np.int32)


@pytest.mark.coverage
def test_combine_merge_points(tmp_path):
    '''Combining sheets that share an edge joins them only with --merge_points'''
    from OpenFUSIONToolkit.ThinCurr.meshing import write_ThinCurr_mesh, read_ThinCurr_mesh
    from OpenFUSIONToolkit.ThinCurr._mesh_cli import combine_meshes
    sheets = (lambda u, v: np.c_[-0.5*u, v, 0*u], lambda u, v: np.c_[0.5*u, v, 0*u], lambda u, v: np.c_[0*u, v, 0.5*u])
    files = []
    for k, mapping in enumerate(sheets):
        r, lc = _sheet(4, 8, mapping)
        files.append(str(tmp_path / 'sheet{0}.h5'.format(k)))
        write_ThinCurr_mesh(files[-1], r, lc, np.ones(lc.shape[0], dtype=np.int32), holes=[np.arange(3)],
                            jumpers=[np.arange(0, 45, 9)], eta_surf=np.array([1.E-4]))
    separate = combine_meshes(files)
    assert separate.np == 3*45 and separate.nholes == 3
    joined = combine_meshes(files, merge_points=True)
    # The three sheets share the 9 points of the line x = z = 0
    assert joined.np == 3*45 - 2*9 and joined.nc == separate.nc
    assert np.all(joined.reg == separate.reg)
    assert joined.holes is None and joined.closures is None
    assert [len(j) for j in joined.jumpers] == [len(j) for j in separate.jumpers]
    edges = {}
    for cell in joined.lc:
        for k in range(3):
            e = tuple(sorted((int(cell[k]), int(cell[(k + 1) % 3]))))
            edges[e] = edges.get(e, 0) + 1
    assert max(edges.values()) == 3
    # Command line
    out_file = str(tmp_path / 'joined.h5')
    command = ' '.join([shlex.quote(sys.executable),
                        shlex.quote(os.path.join(oft_python_dir, "OFT_ThinCurr_mesh_tool.py")),
                        "combine", "--in_files"] + [shlex.quote(f) for f in files]
                       + ["--out_file", shlex.quote(out_file), "--merge_points"])
    _outs, _errs, errcode = run_command(command)
    assert errcode == 0
    mesh = read_ThinCurr_mesh(out_file)
    assert mesh['r'].shape[0] == joined.np and np.all(mesh['thincurr']['eta_surf'] == 1.E-4)
    # A tolerance large enough to collapse cells is rejected
    with pytest.raises(ValueError, match='collapses cells'):
        combine_meshes(files, merge_points=True, merge_tol=0.2)


@pytest.mark.coverage
def test_combine_regions(tmp_path):
    '''Inputs with several regions: only points of different inputs merge, and excluded regions stay separate'''
    from OpenFUSIONToolkit.ThinCurr.meshing import write_ThinCurr_mesh
    from OpenFUSIONToolkit.ThinCurr._mesh_cli import combine_meshes
    # Input 0: two sheets meeting along x = z = 0 with separate, coincident points (an intended break)
    # Input 1: a sheet meeting the first sheet of input 0 along x = -0.5, z = 0, and a sheet far from everything
    inputs = ((lambda u, v: np.c_[-0.5*u, v, 0*u], lambda u, v: np.c_[0.5*u, v, 0*u]),
              (lambda u, v: np.c_[-0.5 + 0*u, v, 0.5*u], lambda u, v: np.c_[u, v, 5.0 + 0*u]))
    files = []
    for k, sheets in enumerate(inputs):
        parts = [_sheet(4, 8, mapping) for mapping in sheets]
        r = np.vstack([p[0] for p in parts])
        lc = np.vstack((parts[0][1], parts[1][1] + parts[0][0].shape[0]))
        reg = np.repeat(np.array([1, 2], dtype=np.int32), [parts[0][1].shape[0], parts[1][1].shape[0]])
        files.append(str(tmp_path / 'input{0}.h5'.format(k)))
        write_ThinCurr_mesh(files[-1], r, lc, reg, eta_surf=np.array([1.E-4, 1.E-4]))
    # Only the 9 points shared by the two inputs merge; the break within input 0 and the far sheet are kept
    joined = combine_meshes(files, merge_points=True)
    assert joined.np == 4*45 - 9 and joined.nregions == 4
    # Excluding the touching sheet of input 1 (region 3 of the combined mesh) leaves it separate
    excluded = combine_meshes(files, merge_points=True, no_stitch_regions=[3])
    assert excluded.np == 4*45


@pytest.mark.coverage
def test_combine_stitch_edge_on_face(tmp_path):
    '''A plate's hole edge lying across a tube that passes through it is joined to the tube (T connection)'''
    from OpenFUSIONToolkit.ThinCurr.meshing import write_ThinCurr_mesh
    from OpenFUSIONToolkit.ThinCurr._mesh_cli import combine_meshes
    # Plate z = 0 on [-1, 1]^2 with a square hole [-0.2, 0.2]^2
    r, lc = _sheet(10, 10, lambda u, v: np.c_[2*u - 1, 2*v - 1, 0*u])
    lc = lc[np.max(np.abs(r[lc][:, :, :2].mean(axis=1)), axis=1) > 0.2]
    # Square tube through the hole, with no ring of vertices at z = 0
    n, nz = 12, 7
    s = np.arange(n)*1.6/n
    side, t = (s//0.4).astype(int), s % 0.4 - 0.2
    xy = np.c_[np.select([side == 0, side == 1, side == 2], [t, 0*t + 0.2, -t], 0*t - 0.2),
               np.select([side == 0, side == 1, side == 2], [0*t - 0.2, t, 0*t + 0.2], -t)]
    rt = np.vstack([np.c_[xy, np.full(n, z)] for z in np.linspace(-0.5, 0.5, nz + 1)])
    lct = [[k*n + i, k*n + (i + 1) % n, (k + 1)*n + (i + 1) % n] for k in range(nz) for i in range(n)]
    lct += [[k*n + i, (k + 1)*n + (i + 1) % n, (k + 1)*n + i] for k in range(nz) for i in range(n)]
    files = [str(tmp_path / 'plate.h5'), str(tmp_path / 'tube.h5')]
    write_ThinCurr_mesh(files[0], r, lc, np.ones(lc.shape[0], dtype=np.int32))
    write_ThinCurr_mesh(files[1], rt, np.array(lct, dtype=np.int32), np.ones(len(lct), dtype=np.int32))
    joined = combine_meshes(files, stitch=True)
    edges = {}
    for cell in joined.lc:
        for k in range(3):
            e = tuple(sorted((int(cell[k]), int(cell[(k + 1) % 3]))))
            edges[e] = edges.get(e, 0) + 1
    # The hole edge is shared by the plate and both halves of the tube, all around
    tee = [e for e, c in edges.items() if c == 3]
    assert len(tee) > 0 and max(edges.values()) == 3
    assert all(np.allclose(joined.r[list(e)][:, 2], 0.0) for e in tee)
    hole = np.isclose(np.abs(joined.r[:, :2]).max(axis=1), 0.2) & np.isclose(joined.r[:, 2], 0.0)
    assert all(c == 3 for e, c in edges.items() if hole[list(e)].all())


@pytest.mark.coverage
def test_combine_stitch_two_seams(tmp_path):
    '''A sheet with two seams (joined on both sides to sheets of another input) is stitched along both'''
    from OpenFUSIONToolkit.ThinCurr.meshing import write_ThinCurr_mesh
    from OpenFUSIONToolkit.ThinCurr._mesh_cli import combine_meshes
    # Input 0: plates on x in [-1, 0] and [1, 2]; input 1: a plate on x in [0, 1] with a different resolution
    (ra, lca), (rc, lcc) = _sheet(4, 6, lambda u, v: np.c_[-u, v, 0*u]), _sheet(4, 6, lambda u, v: np.c_[1.0 + u, v, 0*u])
    rb, lcb = _sheet(5, 9, lambda u, v: np.c_[u, v, 0*u])
    files = [str(tmp_path / 'outer.h5'), str(tmp_path / 'middle.h5')]
    write_ThinCurr_mesh(files[0], np.vstack((ra, rc)), np.vstack((lca, lcc + ra.shape[0])),
                        np.ones(lca.shape[0] + lcc.shape[0], dtype=np.int32))
    write_ThinCurr_mesh(files[1], rb, lcb, np.ones(lcb.shape[0], dtype=np.int32))
    joined = combine_meshes(files, stitch=True)
    edges = {}
    for cell in joined.lc:
        for k in range(3):
            e = tuple(sorted((int(cell[k]), int(cell[(k + 1) % 3]))))
            edges[e] = edges.get(e, 0) + 1
    # Both seams are joined: every edge on x = 0 or x = 1 is shared by two cells
    on_seams = [e for e in edges if np.allclose(joined.r[list(e)][:, 0], 0.0) or np.allclose(joined.r[list(e)][:, 0], 1.0)]
    assert len(on_seams) > 0 and all(edges[e] == 2 for e in on_seams)
    assert max(edges.values()) == 2


@pytest.mark.coverage
def test_combine_stitch(tmp_path):
    '''Sheets whose vertices do not line up along a shared edge are stitched to a common set of seam vertices'''
    from OpenFUSIONToolkit.ThinCurr.meshing import write_ThinCurr_mesh
    from OpenFUSIONToolkit.ThinCurr._mesh_cli import combine_meshes
    sheets = ((3, 6, lambda u, v: np.c_[-0.5*u, v, 0*u]), (5, 9, lambda u, v: np.c_[0.5*u, v, 0*u]),
              (4, 7, lambda u, v: np.c_[0*u, v, 0.5*u]))
    files = []
    for k, (n1, n2, mapping) in enumerate(sheets):
        r, lc = _sheet(n1, n2, mapping)
        files.append(str(tmp_path / 'sheet{0}.h5'.format(k)))
        write_ThinCurr_mesh(files[-1], r, lc, np.ones(lc.shape[0], dtype=np.int32))
    def edge_counts(mesh):
        edges = {}
        for cell in mesh.lc:
            for k in range(3):
                e = tuple(sorted((int(cell[k]), int(cell[(k + 1) % 3]))))
                edges[e] = edges.get(e, 0) + 1
        return edges
    # Without stitching the seam is not joined (no edge is shared by the three sheets)
    assert max(edge_counts(combine_meshes(files, merge_points=True)).values()) == 2
    joined = combine_meshes(files, stitch=True)
    edges = edge_counts(joined)
    on_seam = [e for e in edges if np.allclose(joined.r[list(e)][:, [0, 2]], 0.0)]
    # 7 seam segments (the average of 6, 9 and 7), each shared by the three sheets
    assert len(on_seam) == 7 and all(edges[e] == 3 for e in on_seam)
    assert max(edges.values()) == 3
    # Consistent orientation: each sheet's normals keep one direction
    n = np.cross(joined.r[joined.lc[:, 1]] - joined.r[joined.lc[:, 0]], joined.r[joined.lc[:, 2]] - joined.r[joined.lc[:, 0]])
    for reg in np.unique(joined.reg):
        nr = n[joined.reg == reg]
        assert np.all(nr @ nr[0] > 0.0)
    # Keeping the finest input: its cells are unchanged and the seam has its 9 segments
    kept = combine_meshes(files, stitch=True, stitch_keep=1)
    r1, lc1 = _sheet(*sheets[1][:2], sheets[1][2])
    keys = lambda r, lc: set(tuple(sorted(map(tuple, np.round(r[c], 9) + 0.0))) for c in lc)
    assert keys(r1, lc1) <= keys(kept.r, kept.lc)
    edges = edge_counts(kept)
    on_seam = [e for e in edges if np.allclose(kept.r[list(e)][:, [0, 2]], 0.0)]
    assert len(on_seam) == 9 and all(edges[e] == 3 for e in on_seam)


@pytest.mark.coverage
def test_combine_stitch_partial(tmp_path):
    '''A sheet along part of a shared edge (a stem on half of a plate seam) is stitched into it'''
    from OpenFUSIONToolkit.ThinCurr.meshing import write_ThinCurr_mesh
    from OpenFUSIONToolkit.ThinCurr._mesh_cli import combine_meshes
    sheets = ((3, 6, lambda u, v: np.c_[-0.5*u, v, 0*u]), (4, 9, lambda u, v: np.c_[0.5*u, v, 0*u]),
              (4, 7, lambda u, v: np.c_[0*u, 0.5*v, 0.5*u]))
    files = []
    for k, (n1, n2, mapping) in enumerate(sheets):
        r, lc = _sheet(n1, n2, mapping)
        files.append(str(tmp_path / 'sheet{0}.h5'.format(k)))
        write_ThinCurr_mesh(files[-1], r, lc, np.ones(lc.shape[0], dtype=np.int32))
    joined = combine_meshes(files, stitch=True)
    edges = {}
    for cell in joined.lc:
        for k in range(3):
            e = tuple(sorted((int(cell[k]), int(cell[(k + 1) % 3]))))
            edges[e] = edges.get(e, 0) + 1
    on_seam = [e for e in edges if np.allclose(joined.r[list(e)][:, [0, 2]], 0.0)]
    under_stem = [e for e in on_seam if joined.r[list(e), 1].max() <= 0.5 + 1.E-12]
    # The whole seam is joined, with three sheets on the stem's half and two on the other half
    assert all(edges[e] == 3 for e in under_stem) and all(edges[e] == 2 for e in on_seam if e not in under_stem)
    assert len(under_stem) > 0 and len(under_stem) < len(on_seam)
    assert max(edges.values()) == 3


@pytest.mark.coverage
def test_combine_stitch_aligned_graded(tmp_path):
    '''Stitching leaves seams whose vertices already coincide unchanged, and keeps a grading common to the inputs'''
    from OpenFUSIONToolkit.ThinCurr.meshing import write_ThinCurr_mesh
    from OpenFUSIONToolkit.ThinCurr._mesh_cli import combine_meshes
    def graded_sheet(n1, vs, mapping):
        u, v = np.meshgrid(np.linspace(0.0, 1.0, n1 + 1), vs, indexing='ij')
        n2 = len(vs) - 1
        idx = lambda i, j: i*(n2 + 1) + j
        lc = [[idx(i, j), idx(i + 1, j), idx(i + 1, j + 1)] for i in range(n1) for j in range(n2)]
        lc += [[idx(i, j), idx(i + 1, j + 1), idx(i, j + 1)] for i in range(n1) for j in range(n2)]
        return mapping(u.ravel(), v.ravel()), np.array(lc, dtype=np.int32)
    maps = ((3, lambda u, v: np.c_[-0.5*u, v, 0*u]), (5, lambda u, v: np.c_[0.5*u, v, 0*u]), (4, lambda u, v: np.c_[0*u, v, 0.5*u]))
    keys = lambda m: set(tuple(sorted(map(tuple, np.round(m.r[c], 9) + 0.0))) for c in m.lc)
    def write(tag, vlist):
        files = []
        for k, ((n1, mapping), vs) in enumerate(zip(maps, vlist)):
            r, lc = graded_sheet(n1, vs, mapping)
            files.append(str(tmp_path / '{0}{1}.h5'.format(tag, k)))
            write_ThinCurr_mesh(files[-1], r, lc, np.ones(lc.shape[0], dtype=np.int32))
        return files
    # Aligned (graded) seam: same result as merging points only
    files = write('aligned', [np.linspace(0.0, 1.0, 9)**1.8]*3)
    merged = combine_meshes(files, merge_points=True)
    for keep in (None, 0):
        stitched = combine_meshes(files, stitch=True, stitch_keep=keep)
        assert stitched.np == merged.np and keys(stitched) == keys(merged)
    # Same grading, different counts (6, 9, 7): the 7-segment seam keeps the grading
    files = write('graded', [np.linspace(0.0, 1.0, n + 1)**1.8 for n in (6, 9, 7)])
    stitched = combine_meshes(files, stitch=True)
    # No zero-area cells along the seam (a shared seam end must not fan over the new seam vertices)
    area = np.linalg.norm(np.cross(stitched.r[stitched.lc[:, 1]] - stitched.r[stitched.lc[:, 0]],
                                   stitched.r[stitched.lc[:, 2]] - stitched.r[stitched.lc[:, 0]]), axis=1)
    assert area.min() > 1.E-6
    ys = np.sort([p[1] for p in stitched.r if abs(p[0]) < 1.E-12 and abs(p[2]) < 1.E-12])
    assert ys.size == 8
    assert np.allclose(np.diff(ys), np.diff(np.linspace(0.0, 1.0, 8)**1.8), atol=0.01)


@pytest.mark.coverage
def test_combine_close_gaps(tmp_path):
    '''Sheets stopping short of a shared edge are extended to where their surfaces meet, then stitched'''
    from OpenFUSIONToolkit.ThinCurr.meshing import write_ThinCurr_mesh
    from OpenFUSIONToolkit.ThinCurr._mesh_cli import combine_meshes
    g, th = 0.02, np.radians(25.0)
    sheets = ((3, 6, lambda u, v: np.c_[-(g + 0.48*u)*np.cos(th), v, -(g + 0.48*u)*np.sin(th)]),
              (5, 9, lambda u, v: np.c_[(g + 0.48*u)*np.cos(th), v, -(g + 0.48*u)*np.sin(th)]),
              (4, 7, lambda u, v: np.c_[0*u, v, g + 0.48*u]))
    files = []
    for k, (n1, n2, mapping) in enumerate(sheets):
        r, lc = _sheet(n1, n2, mapping)
        files.append(str(tmp_path / 'sheet{0}.h5'.format(k)))
        write_ThinCurr_mesh(files[-1], r, lc, np.ones(lc.shape[0], dtype=np.int32))
    joined = combine_meshes(files, close_gaps_tol=0.05)
    edges = {}
    for cell in joined.lc:
        for k in range(3):
            e = tuple(sorted((int(cell[k]), int(cell[(k + 1) % 3]))))
            edges[e] = edges.get(e, 0) + 1
    # The roof planes and the stem meet on the line x = z = 0
    junction = [e for e, n in edges.items() if n == 3]
    assert len(junction) == 7
    assert np.allclose(joined.r[np.unique(junction)][:, [0, 2]], 0.0, atol=1.E-12)
    # Gaps larger than the tolerance are left open
    still_open = combine_meshes(files, close_gaps_tol=0.01)
    counts = {}
    for cell in still_open.lc:
        for k in range(3):
            e = tuple(sorted((int(cell[k]), int(cell[(k + 1) % 3]))))
            counts[e] = counts.get(e, 0) + 1
    assert max(counts.values()) == 2




def _edge_counts(lc):
    edges = {}
    for cell in lc:
        for k in range(3):
            e = tuple(sorted((int(cell[k]), int(cell[(k + 1) % 3]))))
            edges[e] = edges.get(e, 0) + 1
    return edges


def _plate_and_tube():
    # Plate z = 0 on [-1, 1]^2 with a square hole [-0.2, 0.2]^2, and a square tube through the hole with no ring of
    # vertices at z = 0
    r, lc = _sheet(10, 10, lambda u, v: np.c_[2*u - 1, 2*v - 1, 0*u])
    lc = lc[np.max(np.abs(r[lc][:, :, :2].mean(axis=1)), axis=1) > 0.2]
    n, nz = 12, 7
    s = np.arange(n)*1.6/n
    side, t = (s//0.4).astype(int), s % 0.4 - 0.2
    xy = np.c_[np.select([side == 0, side == 1, side == 2], [t, 0*t + 0.2, -t], 0*t - 0.2),
               np.select([side == 0, side == 1, side == 2], [0*t - 0.2, t, 0*t + 0.2], -t)]
    rt = np.vstack([np.c_[xy, np.full(n, z)] for z in np.linspace(-0.5, 0.5, nz + 1)])
    lct = [[k*n + i, k*n + (i + 1) % n, (k + 1)*n + (i + 1) % n] for k in range(nz) for i in range(n)]
    lct += [[k*n + i, (k + 1)*n + (i + 1) % n, (k + 1)*n + i] for k in range(nz) for i in range(n)]
    return (r, lc), (rt, np.array(lct, dtype=np.int32))


@pytest.mark.coverage
def test_combine_stitch_edge_on_face_excluded(tmp_path):
    '''An edge-on-face cut with --no_stitch_regions: the cut mesh's excluded vertices follow the cut'''
    from OpenFUSIONToolkit.ThinCurr.meshing import write_ThinCurr_mesh
    from OpenFUSIONToolkit.ThinCurr._mesh_cli import combine_meshes
    (r, lc), (rt, lct) = _plate_and_tube()
    # An insulated sheet far from everything in each input (regions 2 and 4 of the combined mesh)
    rf, lcf = _sheet(3, 3, lambda u, v: np.c_[u, v, 5.0 + 0*u])
    files = [str(tmp_path / 'plate.h5'), str(tmp_path / 'tube.h5')]
    for fn, (rm, lcm) in zip(files, ((r, lc), (rt, lct))):
        write_ThinCurr_mesh(fn, np.vstack((rm, rf + [0.0, 0.0, 1.0 if fn == files[1] else 0.0])),
                            np.vstack((lcm, lcf + rm.shape[0])),
                            np.repeat(np.array([1, 2], dtype=np.int32), [lcm.shape[0], lcf.shape[0]]))
    joined = combine_meshes(files, stitch=True, no_stitch_regions=[2, 4])
    edges = _edge_counts(joined.lc)
    hole = np.isclose(np.abs(joined.r[:, :2]).max(axis=1), 0.2) & np.isclose(joined.r[:, 2], 0.0)
    assert max(edges.values()) == 3 and all(c == 3 for e, c in edges.items() if hole[list(e)].all())
    # The insulated sheets keep all their points
    assert np.sum(joined.r[:, 2] > 4.0) == 2*16


@pytest.mark.coverage
def test_combine_merge_points_same_input(tmp_path):
    '''Coincident points of one input are never joined through a point of another input'''
    from OpenFUSIONToolkit.ThinCurr.meshing import write_ThinCurr_mesh
    from OpenFUSIONToolkit.ThinCurr._mesh_cli import combine_meshes
    # Input 0: two sheets meeting along x = z = 0 with separate, coincident points (an intended break)
    # Input 1: a stem meeting the same line
    parts = [_sheet(4, 8, lambda u, v: np.c_[-0.5*u, v, 0*u]), _sheet(4, 8, lambda u, v: np.c_[0.5*u, v, 0*u])]
    rs, lcs = _sheet(4, 8, lambda u, v: np.c_[0*u, v, 0.5*u])
    files = [str(tmp_path / 'pair.h5'), str(tmp_path / 'stem.h5')]
    write_ThinCurr_mesh(files[0], np.vstack((parts[0][0], parts[1][0])),
                        np.vstack((parts[0][1], parts[1][1] + parts[0][0].shape[0])),
                        np.repeat(np.array([1, 2], dtype=np.int32), [parts[0][1].shape[0], parts[1][1].shape[0]]))
    write_ThinCurr_mesh(files[1], rs, lcs, np.ones(lcs.shape[0], dtype=np.int32))
    with pytest.raises(ValueError, match='same input'):
        combine_meshes(files, merge_points=True)
    # Insulating one sheet of the pair leaves a merge that keeps the break
    joined = combine_meshes(files, merge_points=True, no_stitch_regions=[2])
    assert joined.np == 3*45 - 9 and max(_edge_counts(joined.lc).values()) == 2


@pytest.mark.coverage
def test_combine_stitch_in_stages(tmp_path):
    '''A combined mesh with a three-way junction can itself be stitched to another input'''
    from OpenFUSIONToolkit.ThinCurr.meshing import write_ThinCurr_mesh
    from OpenFUSIONToolkit.ThinCurr._mesh_cli import combine_meshes
    sheets = (lambda u, v: np.c_[-0.5*u, v, 0*u], lambda u, v: np.c_[0.5*u, v, 0*u], lambda u, v: np.c_[0*u, v, 0.5*u])
    files = []
    for k, mapping in enumerate(sheets):
        r, lc = _sheet(4, 8, mapping)
        files.append(str(tmp_path / 'sheet{0}.h5'.format(k)))
        write_ThinCurr_mesh(files[-1], r, lc, np.ones(lc.shape[0], dtype=np.int32))
    stage1 = str(tmp_path / 'stage1.h5')
    tee = combine_meshes(files, merge_points=True)
    write_ThinCurr_mesh(stage1, tee.r, tee.lc, tee.reg)
    # Stage 2: a sheet on y = 0 below the first sheet, meeting its edge (which ends at the junction) with 5 segments
    r, lc = _sheet(5, 3, lambda u, v: np.c_[-0.5*u, 0*u, -0.5*v])
    write_ThinCurr_mesh(str(tmp_path / 'flap.h5'), r, lc, np.ones(lc.shape[0], dtype=np.int32))
    for extra in ({'stitch': True}, {'close_gaps_tol': 0.01}):
        joined = combine_meshes([stage1, str(tmp_path / 'flap.h5')], **extra)
        edges = _edge_counts(joined.lc)
        seam = [e for e in edges if np.allclose(joined.r[list(e)][:, 1:], 0.0) and np.all(joined.r[list(e), 0] <= 1.E-12)]
        assert len(seam) > 0 and all(edges[e] == 2 for e in seam)
        junction = [e for e, c in edges.items() if c == 3]
        assert len(junction) == 8 and np.allclose(joined.r[np.unique(junction)][:, [0, 2]], 0.0)


@pytest.mark.coverage
def test_combine_checks(tmp_path):
    '''Invalid --stitch_keep indices, uncategorized nodesets and overlapping inputs are rejected'''
    from OpenFUSIONToolkit.ThinCurr.meshing import write_ThinCurr_mesh
    from OpenFUSIONToolkit.ThinCurr._mesh_cli import combine_meshes, ThinCurrMesh
    r, lc = _sheet(4, 8, lambda u, v: np.c_[u, v, 0*u])
    files = []
    for k in range(2):
        files.append(str(tmp_path / 'sheet{0}.h5'.format(k)))
        write_ThinCurr_mesh(files[-1], r + [k, 0.0, 0.0], lc, np.ones(lc.shape[0], dtype=np.int32))
    for keep in (-1, 2):
        with pytest.raises(ValueError, match='stitch_keep'):
            combine_meshes(files, stitch=True, stitch_keep=keep)
    # Without stitching, stitch_keep would be silently ignored: rejected, in range or not
    for keep in (0, 5):
        with pytest.raises(ValueError, match='stitch_keep'):
            combine_meshes(files, merge_points=True, stitch_keep=keep)
    with pytest.raises(ValueError, match='nodesets'):
        ThinCurrMesh(r, lc, np.ones(lc.shape[0]), nodesets=[np.arange(3)]).merge_points()
    write_ThinCurr_mesh(files[1], r, lc, np.ones(lc.shape[0], dtype=np.int32))
    with pytest.raises(ValueError, match='duplicate cells'):
        combine_meshes(files, merge_points=True)


@pytest.mark.coverage
def test_combine_corner_touch():
    '''Two sheets of one input touching at a single corner: the corner ends open boundary chains and is never moved'''
    from OpenFUSIONToolkit.ThinCurr._mesh_cli import ThinCurrMesh, _boundary_chains, close_gaps
    # Sheet A on [-1, 0]^2 and sheet B on [0, 1]^2 (z = 0), sharing only the corner vertex 0 at the origin
    ra, lca = _sheet(4, 4, lambda u, v: np.c_[-u, -v, 0*u])
    rb, lcb = _sheet(4, 4, lambda u, v: np.c_[u, v, 0*u])
    lcb = np.where(lcb == 0, 0, lcb - 1 + ra.shape[0])
    r, lc = np.vstack((ra, rb[1:])), np.vstack((lca, lcb))
    chains = _boundary_chains(lc)
    through = [(ch, closed) for ch, closed in chains if 0 in ch]
    assert len(through) == 2
    assert all((not closed) and ch[0] == 0 and ch[-1] == 0 and 0 not in ch[1:-1] for ch, closed in through)
    # A wall whose lower edge runs 0.01 above the sheets' shared line y = 0: gap closing extends sheet A's edge to
    # it but leaves the shared corner (and so sheet B) in place
    rw, lcw = _sheet(8, 2, lambda u, v: np.c_[2*u - 1, 0.01 + 0*u, 0.5*v])
    sheets = ThinCurrMesh(r.copy(), lc, np.ones(lc.shape[0]))  # the mesh keeps (and gap closing moves) its array
    wall = ThinCurrMesh(rw, lcw, np.ones(lcw.shape[0]))
    assert close_gaps([sheets, wall], 0.05) > 0
    assert np.allclose(sheets.r[0], 0.0)
    moved = np.flatnonzero(np.linalg.norm(sheets.r - r, axis=1) > 1.E-12)
    assert len(moved) > 0 and np.all(r[moved, 0] < 0.0) and np.allclose(sheets.r[moved, 1], 0.01)
