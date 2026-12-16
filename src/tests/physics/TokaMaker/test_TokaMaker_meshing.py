#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: mesh domain setup (extents, region definitions, JSON round-trip), meshing of regions
# that share part of a boundary segment, and region assignment when meshing (runs Triangle through the
# compiled OFT library, so a built liboft_triangle is required)
import numpy as np
import pytest
from tokamaker_testing import mp_run  # Also adds the OFT python package to the path
from OpenFUSIONToolkit._interface import oftpy_dump_cov
from OpenFUSIONToolkit.TokaMaker.meshing import gs_Domain


def build_domain(scale, **kwargs):
    '''Plasma rectangle inside a vacuum rectangle, both scaled vertically by `scale`, with an automatic boundary'''
    gs_mesh = gs_Domain(**kwargs)
    gs_mesh.define_region('air',0.1,'boundary')
    gs_mesh.define_region('plasma',0.1,'plasma')
    gs_mesh.define_region('vac',0.1,'vacuum')
    gs_mesh.add_rectangle(1.0,0.0,0.5,0.5*scale,'plasma')
    gs_mesh.add_rectangle(1.0,0.0,0.9,0.9*scale,'vac')
    return gs_mesh


@pytest.mark.coverage
def test_default_zextents_not_shared():
    '''Two domains built in one process with default z-extents must each pad their own geometry.

    Previously the default `zextents` list was shared between instances and filled in by
    `build_mesh()`, so the second domain reused (and could fail against) the first one's extents.
    '''
    for scale in (1.0, 2.0):
        gs_mesh = build_domain(scale)
        gs_mesh.build_mesh(setup_only=True)
        # Default padding is 1.2x the vertical extent of the vacuum region (half-height 0.45*scale)
        assert np.allclose(gs_mesh.zextents, [-1.2*0.45*scale, 1.2*0.45*scale])


@pytest.mark.coverage
def test_user_zextents_validated():
    '''User-specified z-extents that do not enclose all regions must raise, for both the lower and upper bound.'''
    with pytest.raises(ValueError, match=r'zextents\[0\]'):
        build_domain(1.0, zextents=[-0.1, 1.0]).build_mesh(setup_only=True)
    with pytest.raises(ValueError, match=r'zextents\[1\]'):
        build_domain(1.0, zextents=[-1.0, 0.1]).build_mesh(setup_only=True)


@pytest.mark.coverage
def test_mesh_reg_defs_not_shared():
    '''Region definitions must not accumulate across mesh setups, or leak into the domain's own list.'''
    nreg_defs = []
    for _ in range(2):
        gs_mesh = build_domain(1.0)
        gs_mesh.build_mesh(setup_only=True)
        nreg_defs.append(len(gs_mesh.mesh._reg_defs))
        assert len(gs_mesh._extra_reg_defs) == 0
    assert nreg_defs[0] == nreg_defs[1] == 3


@pytest.mark.coverage
def test_json_roundtrip(tmp_path):
    '''A domain saved with `save_json()` (including a region added with `add_enclosed()`) and reloaded
    with `gs_Domain(json_filename=...)` must produce the same extents and region definitions.'''
    json_file = tmp_path / 'domain.json'
    gs_ref = build_domain(1.0)
    gs_ref.define_region('gap',0.1,'vacuum')
    gs_ref.add_enclosed([1.0, 0.4],'gap')
    # Non-default small-feature threshold (default is dx_curve/2) must also survive the round-trip
    gs_ref.define_region('coil',0.1,'coil')
    gs_ref.add_polygon(np.array([[1.6,-0.1],[1.7,-0.1],[1.7,0.1],[1.6,0.1]]),'coil',small_thresh=0.3)
    gs_ref.save_json(str(json_file))
    gs_ref.build_mesh(setup_only=True)

    gs_load = gs_Domain(json_filename=str(json_file))
    gs_load.build_mesh(setup_only=True)
    assert len(gs_load.regions) == len(gs_ref.regions)
    assert np.allclose(gs_load.zextents, gs_ref.zextents)
    assert np.isclose(gs_load.rextent, gs_ref.rextent)
    assert np.allclose(gs_load.mesh._reg_defs, gs_ref.mesh._reg_defs)
    assert [region._small_thresh for region in gs_load.regions] == [region._small_thresh for region in gs_ref.regions]


# Pairs of regions whose boundaries share only part of a curve segment (between corners)
SHARED_SEGMENT_CASES = {
    # B's foot lies on A's straight top edge: B's segment is contained in A's
    'contained': {
        'A': [[1.0,-0.5],[1.4,-0.5],[1.4,0.0],[1.25,0.0],[1.15,0.0],[1.0,0.0]],
        'B': [[1.15,0.0],[1.25,0.0],[1.25,0.1],[1.15,0.1]]
    },
    # Collinear edges that overlap on [1.3,1.4], each extending beyond the overlap on opposite sides
    'staggered': {
        'A': [[1.0,-0.5],[1.4,-0.5],[1.4,0.0],[1.3,0.0],[1.0,0.0]],
        'B': [[1.3,0.0],[1.4,0.0],[1.6,0.0],[1.6,0.1],[1.3,0.1]]
    },
    # Curves sharing a middle stretch, both extending beyond it, with an enclosed vacuum pocket between them
    'pocket': {
        'A': [[1.0,0.0],[1.1,0.05],[1.2,0.0],[1.3,0.0],[1.3,0.1],[1.0,0.1]],
        'B': [[1.0,0.0],[1.0,-0.3],[1.5,-0.3],[1.5,0.0],[1.3,0.0],[1.2,0.0]],
        'pocket': [[1.0,0.0],[1.2,0.0],[1.1,0.05]]
    }
}


def polygon_area(contour):
    '''Area of a simple polygon (shoelace formula)'''
    contour = np.asarray(contour)
    return 0.5*abs(np.dot(contour[:,0],np.roll(contour[:,1],-1)) - np.dot(contour[:,1],np.roll(contour[:,0],-1)))


def run_shared_segment_case(case,reverse,mp_q):
    # Mesh the case and return the meshed and exact area of each region
    geom = SHARED_SEGMENT_CASES[case]
    order = ['A', 'B'][::-1] if reverse else ['A', 'B']
    gs_mesh = gs_Domain(rextent=2.0, zextents=[-1.0, 1.0])
    gs_mesh.define_region('air',0.1,'boundary')
    gs_mesh.define_region('plasma',0.02,'plasma')
    gs_mesh.define_region('A',0.02,'conductor',eta=1.E-6)
    gs_mesh.define_region('B',0.02,'conductor',eta=1.E-6)
    gs_mesh.add_rectangle(0.5,0.0,0.2,0.2,'plasma')
    for name in order:
        gs_mesh.add_polygon(geom[name],name)
    if 'pocket' in geom:
        gs_mesh.define_region('pocket',0.02,'vacuum')
        gs_mesh.add_enclosed(np.mean(geom['pocket'],axis=0),'pocket')
    mesh_pts, mesh_lc, mesh_reg = gs_mesh.build_mesh()
    d1 = mesh_pts[mesh_lc[:,1],:] - mesh_pts[mesh_lc[:,0],:]
    d2 = mesh_pts[mesh_lc[:,2],:] - mesh_pts[mesh_lc[:,0],:]
    cell_area = 0.5*np.abs(d1[:,0]*d2[:,1] - d1[:,1]*d2[:,0])
    areas = {}
    for name, contour in geom.items():
        reg_area = cell_area[mesh_reg == gs_mesh.region_info[name.upper()]['id']].sum()
        areas[name] = (reg_area, polygon_area(contour))
    mp_q.put(areas)
    oftpy_dump_cov()


@pytest.mark.coverage
@pytest.mark.parametrize('case', SHARED_SEGMENT_CASES.keys())
@pytest.mark.parametrize('reverse', (False, True))
def test_partial_shared_segments(case, reverse):
    '''Regions that share part of a boundary segment must each mesh to their own area, whichever is added first.

    Previously a region whose segment only partly overlapped one already added lost the
    non-shared pieces of its boundary, so its seed point could land outside it. Meshing runs in
    a child process so that a crash in the Triangle library fails only this test.
    '''
    areas = mp_run(run_shared_segment_case,(case,reverse))
    assert areas is not None, 'Meshing failed or crashed'
    for name, (reg_area, exact_area) in areas.items():
        assert np.isclose(reg_area, exact_area, rtol=1.E-8, atol=0.0), name


# Plasma region touching the axis (R = 0) along a straight edge, as in a mirror or FRC
axis_plasma = np.array([[0.0,-0.6],[0.2,-0.6],[0.3,-0.5],[0.3,0.5],[0.2,0.6],[0.0,0.6]])


def mesh_region_areas(gs_mesh):
    '''Mesh a domain and return the number of unassigned cells and the area of each region'''
    mesh_pts, mesh_lc, mesh_reg = gs_mesh.build_mesh()
    verts = mesh_pts[mesh_lc,:]
    cell_area = 0.5*np.abs((verts[:,1,0]-verts[:,0,0])*(verts[:,2,1]-verts[:,0,1])
        - (verts[:,2,0]-verts[:,0,0])*(verts[:,1,1]-verts[:,0,1]))
    return {
        'unassigned': int(np.sum(mesh_reg <= 0)),
        'areas': {name: float(np.sum(cell_area[mesh_reg == info['id']])) for name, info in gs_mesh.region_info.items()},
        'box_area': float(gs_mesh.rextent*(gs_mesh.zextents[1]-gs_mesh.zextents[0]))
    }


def run_axis_mesh(extents,plasma_dx,air_dx,coil_rect,coil_dx,mp_q):
    '''Mesh the axis-touching plasma and a coil (rc, zc, w, h) with an automatic boundary'''
    gs_mesh = gs_Domain(**extents)
    gs_mesh.define_region('air',air_dx,'boundary')
    gs_mesh.define_region('plasma',plasma_dx,'plasma')
    gs_mesh.define_region('coil',coil_dx,'coil')
    gs_mesh.add_polygon(axis_plasma,'plasma',parent_name='air')
    gs_mesh.add_rectangle(*coil_rect,'coil',parent_name='air')
    mp_q.put(mesh_region_areas(gs_mesh))


explicit_extents = {'rextent': 0.8, 'zextents': [-1.0, 1.0]}


@pytest.mark.coverage
@pytest.mark.parametrize('extents,plasma_dx,air_dx,coil_rect,coil_dx', (
    ({}, 0.05, 0.1, (0.45,0.0,0.1,0.2), 0.05),
    (explicit_extents, 0.05, 0.1, (0.45,0.0,0.1,0.2), 0.05),
    (explicit_extents, 0.1, 0.1, (0.45,0.0,0.1,0.2), 0.1),
    (explicit_extents, 0.3, 0.05, (0.45,0.0,0.1,0.2), 0.05),
    (explicit_extents, 0.1, 0.1, (0.5,0.9,0.25,0.2), 0.1),
    (explicit_extents, 0.1, 0.05, (0.75,0.0,0.1,0.3), 0.1),
    (explicit_extents, 0.05, 0.1, (0.75,0.9,0.1,0.2), 0.05)
), ids=('default','explicit','explicit_equal_dx','explicit_coarse_plasma','explicit_top_wall','explicit_outer_wall','explicit_outer_corner'))
def test_axis_region_auto_boundary(extents,plasma_dx,air_dx,coil_rect,coil_dx):
    '''A region touching R = 0 must not leave the automatic boundary region unassigned, with default or
    explicit extents, for plasma resolutions finer and coarser than the boundary's, and with a coil
    touching the top wall, the outer wall or both.

    Previously the automatic boundary's edges were not split where other regions meet them, so overlapping
    edges were resampled separately and could produce coincident points. The boundary's marker point also
    came from a resolution-based heuristic that could place it on the domain edge or inside a region touching
    the boundary. Either way the air region was left unassigned or Triangle crashed.
    '''
    result = mp_run(run_axis_mesh,(extents,plasma_dx,air_dx,coil_rect,coil_dx))
    assert result is not None
    assert result['unassigned'] == 0
    plasma_area = polygon_area(axis_plasma)
    coil_area = coil_rect[2]*coil_rect[3]
    assert result['areas']['PLASMA'] == pytest.approx(plasma_area, rel=1.E-10)
    assert result['areas']['COIL'] == pytest.approx(coil_area, rel=1.E-10)
    assert result['areas']['AIR'] == pytest.approx(result['box_area']-plasma_area-coil_area, rel=1.E-10)


def run_split_mesh(mp_q):
    '''Mesh a domain where a wall from the axis to the outer boundary splits the air in two, and the
    plasma is the area enclosed by a C-shaped conductor and the axis, defined with `add_enclosed()`'''
    gs_mesh = gs_Domain(**explicit_extents)
    gs_mesh.define_region('air',0.1,'boundary')
    gs_mesh.define_region('plasma',0.05,'plasma')
    gs_mesh.define_region('vv',0.05,'conductor',eta=1.E-6)
    gs_mesh.define_region('wall',0.05,'conductor',eta=1.E-6)
    gs_mesh.add_polygon(split_wall,'wall',parent_name='air')
    gs_mesh.add_polygon(split_vv,'vv',parent_name='air')
    gs_mesh.add_enclosed([0.2,0.0],'plasma')
    mp_q.put(mesh_region_areas(gs_mesh))


split_wall = np.array([[0.0,0.7],[0.8,0.7],[0.8,0.75],[0.0,0.75]])
split_vv = np.array([[0.0,-0.4],[0.5,-0.4],[0.5,0.4],[0.0,0.4],[0.0,0.35],[0.45,0.35],[0.45,-0.35],[0.0,-0.35]])


@pytest.mark.coverage
def test_split_region_auto_boundary():
    '''Every separate area of a region must be assigned, and an area defined with `add_enclosed()` must not
    be claimed by the boundary region enclosing it.'''
    result = mp_run(run_split_mesh,())
    assert result is not None
    assert result['unassigned'] == 0
    plasma_area = 0.45*0.7
    assert result['areas']['PLASMA'] == pytest.approx(plasma_area, rel=1.E-10)
    assert result['areas']['VV'] == pytest.approx(polygon_area(split_vv), rel=1.E-10)
    assert result['areas']['WALL'] == pytest.approx(polygon_area(split_wall), rel=1.E-10)
    assert result['areas']['AIR'] == pytest.approx(
        result['box_area']-plasma_area-polygon_area(split_vv)-polygon_area(split_wall), rel=1.E-10)


def run_conductor_mesh(extents,conductors,plasma_rect,gap_point,mp_q):
    '''Mesh conductor polygons, added in the order given as (name, points), and a plasma rectangle
    (rc, zc, w, h) with an automatic boundary, plus a vacuum region at `gap_point` unless it is None'''
    gs_mesh = gs_Domain(**extents)
    gs_mesh.define_region('air',0.2,'boundary')
    gs_mesh.define_region('plasma',0.1,'plasma')
    for name, _ in conductors:
        if name.upper() not in gs_mesh.region_info:
            gs_mesh.define_region(name,0.05,'conductor',eta=1.E-6)
    for name, pts in conductors:
        gs_mesh.add_polygon(pts,name,parent_name='air')
    gs_mesh.add_rectangle(*plasma_rect,'plasma',parent_name='air')
    if gap_point is not None:
        gs_mesh.define_region('gap',0.05,'vacuum')
        gs_mesh.add_enclosed(gap_point,'gap')
    try:
        mp_q.put(mesh_region_areas(gs_mesh))
    except ValueError as err:
        mp_q.put({'error': str(err)})


# Conductor whose first segment (its right edge) is partly shared with a second, shorter conductor
seg0_a = np.array([[1.0,0.0],[1.0,0.5],[1.0,1.0],[1.0,1.5],[0.5,1.5],[0.5,0.0]])
seg0_b = np.array([[1.0,1.5],[1.0,1.0],[1.5,1.0],[1.5,1.5]])
# Conductors sharing part of a straight edge, where each also extends past the other along it
overhang_a = np.array([[1.0,0.0],[1.5,0.0],[2.0,0.0],[2.5,0.0],[2.5,1.0],[1.0,1.0]])
overhang_b = np.array([[3.0,0.0],[2.5,0.0],[2.0,0.0],[2.0,-0.5],[3.0,-0.5]])


@pytest.mark.coverage
@pytest.mark.parametrize('extents,conductors,plasma_rect', (
    ({'rextent': 3.0, 'zextents': [-1.0, 3.0]}, (('a',seg0_a),('b',seg0_b)), (2.2,-0.3,0.4,0.6)),
    ({'rextent': 4.0, 'zextents': [-1.0, 2.0]}, (('a',overhang_a),('b',overhang_b)), (0.5,1.5,0.4,0.4)),
    ({'rextent': 4.0, 'zextents': [-1.0, 2.0]}, (('b',overhang_b),('a',overhang_a)), (0.5,1.5,0.4,0.4))
), ids=('split_first_segment','overhang','overhang_reversed'))
def test_partially_shared_edges(extents,conductors,plasma_rect):
    '''Regions sharing part of an edge must each keep their full area.

    Previously splitting segment 0 added its pieces to a region twice (as 0 and -0), a new segment's part
    beyond a longer shared segment was dropped, and a corner partway along another region's segment could be
    duplicated by resampling. Either a region was left open and merged with its neighbour, or Triangle crashed.
    '''
    result = mp_run(run_conductor_mesh,(extents,conductors,plasma_rect,None))
    assert result is not None
    assert result['unassigned'] == 0
    plasma_area = plasma_rect[2]*plasma_rect[3]
    assert result['areas']['PLASMA'] == pytest.approx(plasma_area, rel=1.E-10)
    cond_area = 0.0
    for name, pts in conductors:
        assert result['areas'][name.upper()] == pytest.approx(polygon_area(pts), rel=1.E-10)
        cond_area += polygon_area(pts)
    assert result['areas']['AIR'] == pytest.approx(result['box_area']-plasma_area-cond_area, rel=1.E-10)


def run_gap_mesh(define_gap,mp_q):
    '''Mesh a plasma inside a vessel made of two halves, with or without a region for the gap between them'''
    gs_mesh = gs_Domain(rextent=2.5,zextents=[-1.5,1.5])
    gs_mesh.define_region('air',0.2,'boundary')
    gs_mesh.define_region('plasma',0.05,'plasma')
    gs_mesh.define_region('vv',0.05,'conductor',eta=1.E-6)
    gs_mesh.add_polygon(gap_vv,'vv',parent_name='air')
    gs_mesh.add_polygon(gap_vv[::-1,:]*[1.0,-1.0],'vv',parent_name='air')
    gs_mesh.add_rectangle(1.25,0.0,0.6,1.0,'plasma',parent_name='air')
    if define_gap:
        gs_mesh.define_region('vac',0.1,'vacuum')
        gs_mesh.add_enclosed([0.8,0.0],'vac')
    try:
        mp_q.put(mesh_region_areas(gs_mesh))
    except ValueError as err:
        mp_q.put({'error': str(err)})


# Upper half of a vessel; the lower half is its mirror image
gap_vv = np.array([[0.5,0.0],[0.6,0.0],[0.6,0.9],[1.9,0.9],[1.9,0.0],[2.0,0.0],[2.0,1.0],[0.5,1.0]])


@pytest.mark.coverage
def test_undefined_region_error():
    '''An area with no region defined for it must raise an error, not be filled by the region enclosing it.

    The gap between the plasma and the vessel is enclosed only by the boundary region, but is cut off from it
    by the vessel, so it must be left unassigned unless a region is defined for it.
    '''
    result = mp_run(run_gap_mesh,(False,))
    assert result is not None
    assert 'unclaimed region' in result.get('error','')
    result = mp_run(run_gap_mesh,(True,))
    assert result is not None
    assert result['unassigned'] == 0
    vv_area = 2.0*polygon_area(gap_vv)
    gap_area = 1.3*1.8 - 0.6
    assert result['areas']['PLASMA'] == pytest.approx(0.6, rel=1.E-10)
    assert result['areas']['VV'] == pytest.approx(vv_area, rel=1.E-10)
    assert result['areas']['VAC'] == pytest.approx(gap_area, rel=1.E-10)
    assert result['areas']['AIR'] == pytest.approx(result['box_area']-0.6-vv_area-gap_area, rel=1.E-10)


# Conductors sharing separate stretches of an edge, with a gap between them where the edges part
rejoin_r1 = np.array([[0.0,0.0],[1.0,0.0],[2.0,0.0],[3.0,0.0],[3.0,-1.0],[0.0,-1.0]])
rejoin_r2 = np.array([[0.0,0.0],[1.0,0.0],[2.0,0.2],[3.0,0.0],[3.0,1.0],[0.0,1.0]])
rejoin_r2_runs = np.array([[0.0,0.0],[1.0,0.0],[1.5,0.2],[2.0,0.0],[3.0,0.0],[3.0,1.0],[0.0,1.0]])


@pytest.mark.coverage
@pytest.mark.parametrize('conductors,gap_point,gap_area', (
    ((('r1',rejoin_r1),('r2',rejoin_r2)), (2.0,0.1), 0.2),
    ((('r2',rejoin_r2),('r1',rejoin_r1)), (2.0,0.1), 0.2),
    ((('r1',rejoin_r1),('r2',rejoin_r2_runs)), (1.5,0.1), 0.1),
    ((('r2',rejoin_r2_runs),('r1',rejoin_r1)), (1.5,0.1), 0.1)
), ids=('rejoin','rejoin_reversed','two_runs','two_runs_reversed'))
def test_rejoining_shared_edges(conductors,gap_point,gap_area):
    '''Edges that are shared, part and meet again must keep the geometry between the shared stretches.

    Previously every point two segments had in common was treated as one shared stretch, so the points of
    the new segment between them were replaced by the existing segment and the gap was meshed as part of a
    conductor. Without a region for the gap, meshing must report it as unclaimed.
    '''
    extents = {'rextent': 4.0, 'zextents': [-1.5, 2.0]}
    plasma_rect = (3.5,1.5,0.4,0.4)
    result = mp_run(run_conductor_mesh,(extents,conductors,plasma_rect,None))
    assert result is not None
    assert 'unclaimed region' in result.get('error','')
    result = mp_run(run_conductor_mesh,(extents,conductors,plasma_rect,gap_point))
    assert result is not None
    assert result['unassigned'] == 0
    plasma_area = plasma_rect[2]*plasma_rect[3]
    assert result['areas']['PLASMA'] == pytest.approx(plasma_area, rel=1.E-10)
    assert result['areas']['GAP'] == pytest.approx(gap_area, rel=1.E-10)
    cond_area = 0.0
    for name, pts in conductors:
        assert result['areas'][name.upper()] == pytest.approx(polygon_area(pts), rel=1.E-10)
        cond_area += polygon_area(pts)
    assert result['areas']['AIR'] == pytest.approx(result['box_area']-plasma_area-gap_area-cond_area, rel=1.E-10)
