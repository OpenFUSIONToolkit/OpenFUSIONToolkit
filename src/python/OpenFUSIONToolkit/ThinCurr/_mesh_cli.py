#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
'''! ThinCurr mesh manipulation and combination utility script and supporting functions

See @ref thincurr_mesh_tool

@authors Open FUSION Toolkit contributors
@date July 2026
'''
import os
import collections
import xml.etree.ElementTree as ET
import numpy as np
import scipy.sparse
import scipy.sparse.csgraph
import scipy.spatial
from .meshing import read_ThinCurr_mesh, write_ThinCurr_mesh
from .coils import ThinCurr_XML, convert_circular_coils


class ThinCurrMesh:
    '''! Container for a 3-node triangular ThinCurr surface mesh'''

    #: ThinCurr properties preserved verbatim on a geometry-only round-trip
    _PROP_KEYS = ('eta_surf', 'eta_vol', 'thickness') # Ignore 'pmap' and 'nfp' for now (only limited uses)
    _MESH_PROP_KEYS = ('reg_names', 'reg_attrs')

    def __init__(self, r, lc, reg, holes=None, jumpers=None, closures=None,
                 nodesets=None, tc_props=None, mesh_props=None,
                 coil_sets=None):
        '''! Construct a mesh from its component arrays

        @param r Vertex list [np,3]
        @param lc Triangle vertex list [nc,3], 0-based
        @param reg Per-cell region index [nc]
        @param holes List of 0-based node-index arrays for holes (optional)
        @param jumpers List of 0-based node-index arrays for jumpers (optional)
        @param closures List of 0-based cell-index arrays for closures (optional)
        @param nodesets List of 0-based node-index arrays for unclassified nodesets (optional)
        @param tc_props Dict of ThinCurr properties to carry through (optional)
        @param mesh_props Dict of base mesh properties to carry through (optional)
        @param coil_sets List of ThinCurr coil sets (optional)
        '''
        self.r = np.ascontiguousarray(r, dtype=np.float64)
        if self.r.ndim != 2 or self.r.shape[1] not in (2, 3):
            raise ValueError("Vertex list must have shape [np,2] or [np,3]")
        if self.r.shape[1] == 2:  # Upgrade 2D point list to 3D (Z=0)
            self.r = np.hstack((self.r, np.zeros((self.r.shape[0], 1))))
        #
        self.lc = np.ascontiguousarray(lc, dtype=np.int32)
        if self.lc.ndim != 2 or self.lc.shape[1] != 3:
            raise ValueError("Cell list must have shape [nc,3] (3-node triangles)")
        #
        self.reg = np.ascontiguousarray(reg, dtype=np.int32).reshape(-1)
        if self.reg.shape[0] != self.lc.shape[0]:
            raise ValueError("Region list length must match number of cells")
        #
        if nodesets is not None and (holes is not None or jumpers is not None):
            raise ValueError("Cannot supply both nodesets and holes/jumpers")
        #
        self.holes = [np.ascontiguousarray(v, dtype=np.int32).reshape(-1) for v in holes] if holes is not None else None
        self.jumpers = [np.ascontiguousarray(v, dtype=np.int32).reshape(-1) for v in jumpers] if jumpers is not None else None
        self.closures = np.ascontiguousarray(closures, dtype=np.int32) if closures is not None else None
        self.nodesets = [np.ascontiguousarray(v, dtype=np.int32).reshape(-1) for v in nodesets] if nodesets is not None else None
        #
        self.tc_props = dict(tc_props) if tc_props else {}
        self.mesh_props = dict(mesh_props) if mesh_props else {}
        self.coil_sets = coil_sets

    @property
    def np(self):
        '''! Number of vertices'''
        return self.r.shape[0]

    @property
    def nc(self):
        '''! Number of cells (triangles)'''
        return self.lc.shape[0]

    @property
    def nregions(self):
        '''! Number of regions (maximum region index)'''
        return self.reg.max()

    @property
    def nholes(self):
        '''! Number of hole nodesets'''
        if self.nodesets is not None:
            return len(self.nodesets)
        else:
            return len(self.holes) if self.holes is not None else 0

    @property
    def nclosures(self):
        '''! Number of closure nodesets'''
        return self.closures.shape[0] if self.closures is not None else 0

    @property
    def njumpers(self):
        '''! Number of jumper nodesets'''
        return len(self.jumpers) if self.jumpers is not None else 0

    def copy(self):
        '''! Return a deep copy of the mesh'''
        new = ThinCurrMesh(
            self.r.copy(),
            self.lc.copy(),
            self.reg.copy(),
            holes=[h.copy() for h in self.holes] if self.holes is not None else None,
            jumpers=[j.copy() for j in self.jumpers] if self.jumpers is not None else None,
            closures=self.closures.copy() if self.closures is not None else None,
            nodesets=[ns.copy() for ns in self.nodesets] if self.nodesets is not None else None,
            tc_props={k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in self.tc_props.items()},
            mesh_props={k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in self.mesh_props.items()},
            coil_sets=self.coil_sets)
        return new

    # ------------------------------------------------------------------ I/O
    @classmethod
    def load(cls, filename):
        '''! Load a mesh using @ref OpenFUSIONToolkit.ThinCurr.meshing.read_ThinCurr_mesh "read_ThinCurr_mesh" and
        create instance of @ref ThinCurrMesh.

        @param filename Path to input mesh file
        @result New @ref ThinCurrMesh instance
        '''
        print()
        print("Reading mesh: {0}".format(filename))
        mesh_info = read_ThinCurr_mesh(filename)
        if 'ho_info' in mesh_info:
            raise ValueError("High-order meshes are not supported (found high-order node info)")
        # mesh_type = mesh_info.get('type', 'tri')
        r = mesh_info.pop('r')
        lc = mesh_info.pop('lc')
        reg = mesh_info.pop('reg')
        if r.ndim == 2 and r.shape[1] == 2:
            print("  Note: input mesh is 2D; padding point list to 3D (Z=0)")
        tc = mesh_info.get('thincurr', {})

        # Read holes and jumpers, falling back to nodesets for old meshes
        nodesets = None
        holes = None
        jumpers = None
        if 'nodesets' in mesh_info:
            if ('holes' in tc) or ('jumpers' in tc):
                raise ValueError("Input mesh contains both native NODESETs and ThinCurr holes/jumpers")
            nodesets = mesh_info.get('nodesets')
        else:
            holes = tc.get('holes')
            jumpers = tc.get('jumpers')

        # Read closures, falling back to sideset 1 for old meshes
        closures = None
        if 'sidesets' in mesh_info:
            if 'closures' in tc:
                raise ValueError("Input mesh contains both native side sets and ThinCurr closures")
            closures = mesh_info['sidesets'][0]
        else:
            closures = tc.get('closures')

        # Detect periodicity and throw error for now (not yet supported)
        if ('pmap' in tc) or ('nfp' in tc):
            raise ValueError("Input mesh contains periodicity information, which is not yet supported")

        # Meshes split at junctions cannot be edited or combined: their junction data would be lost, leaving the
        # split sheets disconnected
        if 'junctions' in tc:
            raise ValueError("Input mesh '{0}' is split at junctions (thincurr/junctions), which is not supported; use "
                             "the unsplit mesh and run OFT_ThinCurr_holes on the result".format(filename))

        # Copy other fields to keep
        tc_props = {k: tc[k] for k in cls._PROP_KEYS if k in tc}
        mesh_props = {k: mesh_info[k] for k in cls._MESH_PROP_KEYS if k in mesh_info}

        # Create mesh object
        mesh = cls(r, lc, reg,
                   holes=holes, jumpers=jumpers, closures=closures,
                   nodesets=nodesets,
                   tc_props=tc_props,
                   mesh_props=mesh_props,
                   coil_sets=tc.get('coil_sets'))

        # Display info and return
        mesh.print_info()
        return mesh

    def save(self, filename):
        '''! Save the mesh contained in this object using
        @ref OpenFUSIONToolkit.ThinCurr.meshing.write_ThinCurr_mesh "write_ThinCurr_mesh"

        @param filename Path to output mesh file
        '''
        # Convert from legacy to modern ThinCurr representation if needed
        if self.holes is None:
            self.holes = self.nodesets
            self.nodesets = None
        write_ThinCurr_mesh(filename, self.r, self.lc, self.reg,
                            reg_attrs=self.mesh_props.get('reg_attrs'),
                            reg_names=self.mesh_props.get('reg_names'),
                            holes=self.holes, jumpers=self.jumpers, closures=self.closures,
                            eta_surf=self.tc_props.get('eta_surf'),
                            eta_vol=self.tc_props.get('eta_vol'),
                            thickness=self.tc_props.get('thickness'),
                            coil_sets=self.coil_sets,
                            pmap=self.tc_props.get('pmap'),
                            nfp=self.tc_props.get('nfp'))
        self.print_info()

    def print_info(self):
        '''! Print a short summary of the mesh contents'''
        print("  # of points   = {0}".format(self.np))
        print("  # of cells    = {0}".format(self.nc))
        print("  # of regions  = {0}".format(self.nregions))
        print("  # of holes    = {0}".format(self.nholes))
        print("  # of jumpers  = {0}".format(self.njumpers))
        print("  # of closures = {0}".format(self.nclosures))
        print("  # of coils    = {0}".format(len(self.coil_sets) if self.coil_sets is not None else 0))
        if self.tc_props:
            print("  ThinCurr props: {0}".format(", ".join(sorted(self.tc_props))))
        if self.mesh_props:
            print("  Mesh props: {0}".format(", ".join(sorted(self.mesh_props))))

    def _drop_props(self, operation):
        '''! Clear ThinCurr properties that a structural operation would invalidate'''
        if self.tc_props:
            print("  Warning: dropping ThinCurr properties ({0}) that cannot be "
                  "remapped through {1}".format(", ".join(sorted(self.tc_props)), operation))
            self.tc_props = {}

    # ------------------------------------------------------------- editing
    def transform(self, shift=None, rotate=None, scale=None, center=None):
        '''! Apply a transform to the mesh coordinates (in place)

        Multiple operations, if supplied, are applied in the order `rotate`, `scale`, `shift`
        (scaling is always about the origin)

        @param shift Translation vector [3] (optional)
        @param rotate Tuple `(axis, angle_deg)` where axis is `'x'`, `'y'`, or `'z'` (optional)
        @param scale Per-axis scale factors [3] applied about the origin (optional)
        @param center Center of rotation [3] (default: origin)
        '''
        if rotate is not None:
            axis, angle_deg = rotate
            rmat = rotation_matrix(axis, angle_deg)
            c = np.zeros(3) if center is None else np.asarray(center, dtype=np.float64)
            self.r = (self.r - c) @ rmat.T + c
        if scale is not None:
            self.r = self.r * np.asarray(scale, dtype=np.float64)
        if shift is not None:
            self.r = self.r + np.asarray(shift, dtype=np.float64)
        return self

    def set_resistivity(self, eta_surf=None, eta_vol=None, thickness=None):
        '''! Set per-region resistivity (and optional thickness) on the mesh (in place)

        Resistivity may be stored as surface resistivity (`eta_surf`, with
        `thickness` optional) or volumetric resistivity (`eta_vol`, which requires
        `thickness`); the two forms are mutually exclusive. Each argument is a
        per-region list; a single value is broadcast to every region. Values are
        stored in the ThinCurr property table and written to the output mesh.

        @param eta_surf Surface resistivity per region (scalar or [nregions])
        @param eta_vol Volumetric resistivity per region (scalar or [nregions])
        @param thickness Thickness per region (scalar or [nregions])
        '''
        if eta_surf is None and eta_vol is None:
            raise ValueError("Resistivity requires either eta_surf or eta_vol")
        if eta_surf is not None and eta_vol is not None:
            raise ValueError("Specify only one of eta_surf or eta_vol, not both")
        if eta_vol is not None and thickness is None:
            raise ValueError("eta_vol requires thickness to also be specified")
        nreg = self.nregions

        def _resolve(name, vals):
            if vals is None:
                return None
            arr = np.atleast_1d(np.asarray(vals, dtype=np.float64)).reshape(-1)
            if arr.shape[0] == 1:  # Broadcast a single value to all regions
                arr = np.full((nreg,), arr[0], dtype=np.float64)
            if arr.shape[0] != nreg:
                raise ValueError("{0} has {1} value(s) but mesh has {2} region(s)".format(
                    name, arr.shape[0], nreg))
            if np.any(arr <= 0.0):
                raise ValueError("All {0} values must be > 0".format(name))
            return arr

        resolved = {'eta_surf': _resolve('eta_surf', eta_surf),
                    'eta_vol': _resolve('eta_vol', eta_vol),
                    'thickness': _resolve('thickness', thickness)}
        # Replace any previously carried resistivity with the requested values
        for key in ('eta_surf', 'eta_vol', 'thickness'):
            self.tc_props.pop(key, None)
            if resolved[key] is not None:
                self.tc_props[key] = resolved[key]

    def set_jumpers(self, indices):
        '''! Mark the given nodesets as jumpers (all others become holes; in place)

        Indices are 0-based positions into the ordered `nodesets` list and may be
        negative (Python-style backward indexing).

        @param indices Iterable of nodeset indices to mark as jumpers
        '''
        if self.nodesets is None:
            raise ValueError("Cannot set jumpers on a mesh with no nodesets")
        n = len(self.nodesets)
        flags = [False] * n
        for raw in indices:
            i = int(raw)
            if i < -n or i >= n:
                raise ValueError("jumper index {0} is out of range for {1} nodeset(s)".format(raw, n))
            flags[i % n if n > 0 else 0] = True
        # Perform conversion
        self.holes = [ns for i, ns in enumerate(self.nodesets) if not flags[i]]
        self.jumpers = [ns for i, ns in enumerate(self.nodesets) if flags[i]]
        self.nodesets = None

    def remove_regions(self, regions):
        '''! Remove all cells belonging to the specified regions (in place)

        Surviving regions are renumbered contiguously (1..N), unreferenced
        vertices are dropped, and nodesets/sidesets are remapped, dropping any
        entries that reference removed nodes/cells.

        @param regions Iterable of region indices to remove
        '''
        def _remap_index_sets(sets, old_to_new, label):
            out = []
            for i, s in enumerate(sets):
                mapped = old_to_new[s]
                keep = (mapped >= 0)
                if not np.all(keep):
                    print("  Warning: dropping {0} entries from {1} {2}".format(
                          int(np.sum(~keep)), label, i + 1))
                mapped = mapped[keep].astype(np.int32)
                if mapped.shape[0] > 0:
                    out.append(mapped)
                else:
                    print("  Warning: {0} {1} became empty and was dropped".format(label, i + 1))
            return out
        #
        if self.nodesets is not None:
            raise ValueError(
                "Mesh contains native NODESET entries; region removal does not support "
                "uncategorized nodesets. Run 'modify' on it first to convert them "
                "into ThinCurr holes/jumpers.")
        remove = set(int(x) for x in regions)
        missing = remove - set(int(x) for x in np.unique(self.reg))
        if missing:
            print("  Warning: region(s) {0} not present in mesh".format(sorted(missing)))
        keep_cell = np.array([r not in remove for r in self.reg], dtype=bool)
        n_removed = int(np.sum(~keep_cell))
        print("  Removing {0} cell(s) in region(s) {1}".format(n_removed, sorted(remove)))

        # Renumber surviving regions to a contiguous 1..N range
        surviving = np.unique(self.reg[keep_cell]) if np.any(keep_cell) else np.array([], dtype=np.int32)
        remap = {int(old): new + 1 for new, old in enumerate(surviving)}
        self.lc = self.lc[keep_cell, :]
        self.reg = np.array([remap[int(r)] for r in self.reg[keep_cell]], dtype=np.int32)
        # Remap eta_surf, eta_vol, thickness properties (if any)
        for key in ('eta_surf', 'eta_vol', 'thickness'):
            if key in self.tc_props:
                arr = self.tc_props[key]
                self.tc_props[key] = np.array([arr[old - 1] for old in surviving], dtype=np.float64)
        # Remap closures (cell indices)
        cell_new = -np.ones((keep_cell.shape[0],), dtype=np.int64)
        cell_new[keep_cell] = np.arange(int(np.sum(keep_cell)))
        remapped_closures = _remap_index_sets([self.closures], cell_new, "closures") if self.closures is not None else None
        self.closures = remapped_closures[0] if remapped_closures else None

        # Remove unreferenced vertices and remap connectivity/nodesets (in place)
        used = np.zeros((self.np,), dtype=bool)
        if self.nc > 0:
            used[self.lc.reshape(-1)] = True
        new_of_old = -np.ones((self.np,), dtype=np.int64)
        new_of_old[used] = np.arange(int(np.sum(used)))
        self.r = self.r[used, :]
        if self.nc > 0:
            self.lc = new_of_old[self.lc].astype(np.int32)
        # Remap holes/jumpers
        self.holes = _remap_index_sets(self.holes, new_of_old, "holes") if self.holes is not None else None
        self.jumpers = _remap_index_sets(self.jumpers, new_of_old, "jumpers") if self.jumpers is not None else None

    def append(self, other, distinct_regions=True):
        '''! Append another mesh onto this one (in place)

        @param other The @ref ThinCurrMesh to append
        @param distinct_regions If True, offset the appended mesh's region indices
            so its regions remain distinct from this mesh's regions
        '''
        np_offset = self.np
        nc_offset = self.nc
        reg_offset = self.nregions if distinct_regions else 0
        self.r = np.vstack((self.r, other.r)) if self.np > 0 else other.r.copy()
        self.lc = np.vstack((self.lc, other.lc + np_offset)) if nc_offset > 0 else (other.lc + np_offset)
        self.reg = np.concatenate((self.reg, other.reg + reg_offset))
        # Append holes
        if other.holes is not None:
            existing_holes = self.holes if self.holes is not None else []
            self.holes = existing_holes + [ns + np_offset for ns in other.holes]
        # Append jumpers
        if other.jumpers is not None:
            existing_jumpers = self.jumpers if self.jumpers is not None else []
            self.jumpers = existing_jumpers + [ns + np_offset for ns in other.jumpers]
        # Append closures
        if other.closures is not None:
            appended_closures = other.closures + nc_offset
            self.closures = appended_closures if self.closures is None else np.concatenate((self.closures, appended_closures))
        # Append resistivity properties (if any) and warn if they exist in either mesh
        if distinct_regions:
            for key in ('eta_surf', 'eta_vol', 'thickness'):
                 if (key in self.tc_props) and (key in other.tc_props):
                     self.tc_props[key] = np.concatenate((self.tc_props[key], other.tc_props[key]))
                 elif (key in self.tc_props) or (key in other.tc_props):
                     print("  Warning: dropping {0}; it is not defined on both meshes".format(key))
                     self.tc_props.pop(key, None)
        else:
            self._drop_props("append with non-distinct regions")


    def merge_points(self, tol=None, groups=None, frozen=None):
        '''! Merge coincident points (in place), e.g. where combined meshes share an edge

        Points closer than `tol` are replaced by a single point, which joins sheets that meet along shared
        edges. Holes and closures are dropped if any points are merged, since joining sheets changes the
        mesh topology; run `OFT_ThinCurr_holes` on the result. Jumpers are remapped.

        @param tol Distance below which points are merged (default: 1E-8 times the bounding-box diagonal)
        @param groups Group of each point [np] (optional); only points of different groups are merged, so
            coincident points within a group (e.g. an intended break between sheets of one input) are kept. A merge
            that would join two points of one group through a point of another group raises an error
        @param frozen Points that are never merged [np] (bool, optional)
        @result Number of points removed
        '''
        if self.nodesets is not None:
            raise ValueError("merging points does not support uncategorized nodesets; convert them into "
                             "holes/jumpers first")
        if tol is None:
            tol = 1.E-8*np.linalg.norm(self.r.max(axis=0) - self.r.min(axis=0))
        pairs = scipy.spatial.cKDTree(self.r).query_pairs(tol, output_type='ndarray')
        if (groups is not None) and (pairs.shape[0] > 0):
            groups = np.asarray(groups)
            pairs = pairs[groups[pairs[:, 0]] != groups[pairs[:, 1]]]
        if (frozen is not None) and (pairs.shape[0] > 0):
            frozen = np.asarray(frozen, dtype=bool)
            pairs = pairs[~(frozen[pairs[:, 0]] | frozen[pairs[:, 1]])]
        if pairs.shape[0] == 0:
            print("  No coincident points found (tolerance {0:.3E})".format(tol))
            return 0
        graph = scipy.sparse.coo_matrix((np.ones(pairs.shape[0]), (pairs[:, 0], pairs[:, 1])),
                                        shape=(self.np, self.np))
        ncomp, label = scipy.sparse.csgraph.connected_components(graph, directed=False)
        first = np.full((ncomp,), self.np, dtype=np.int64)
        np.minimum.at(first, label, np.arange(self.np))
        order = np.argsort(first)
        new_of_comp = np.empty((ncomp,), dtype=np.int64)
        new_of_comp[order] = np.arange(ncomp)
        new_of_old = new_of_comp[label]
        lc = new_of_old[self.lc]
        if np.any((lc[:, 0] == lc[:, 1]) | (lc[:, 1] == lc[:, 2]) | (lc[:, 0] == lc[:, 2])):
            raise ValueError("merging points within {0:.3E} collapses cells; use a smaller tolerance".format(tol))
        if groups is not None:
            # Each merged point may take at most one point of each group: pairs only link different groups, but a
            # chain of pairs (A-B, B-C) can still join two points of one group (A, C) through another (B)
            merged = np.unique(pairs.reshape(-1))
            keys = np.unique(np.c_[label[merged], groups[merged]], axis=0)
            if keys.shape[0] < merged.size:
                raise ValueError("merging points within {0:.3E} would join coincident points of the same input "
                                 "through a point of another input; keep the sheets of that input apart with "
                                 "no_stitch_regions, or join them in the input itself".format(tol))
        if np.unique(np.sort(lc, axis=1), axis=0).shape[0] < lc.shape[0]:
            raise ValueError("merging points within {0:.3E} creates duplicate cells; the meshes overlap".format(tol))
        nremoved = self.np - ncomp
        self.r = self.r[first[order], :]
        self.lc = lc.astype(np.int32)
        if self.jumpers is not None:
            self.jumpers = [np.array(list(dict.fromkeys(new_of_old[ns].tolist())), dtype=np.int32)
                            for ns in self.jumpers]
        if (self.holes is not None) or (self.closures is not None):
            print("  Note: dropping holes and closures after merging points; run OFT_ThinCurr_holes on the result")
            self.holes = None
            self.closures = None
        print("  Merged {0} coincident point(s) (tolerance {1:.3E})".format(nremoved, tol))
        return nremoved


def rotation_matrix(axis, angle_deg):
    '''! Build a rotation matrix about a principal Cartesian axis

    @param axis Rotation axis: 'x', 'y', or 'z' (case-insensitive)
    @param angle_deg Rotation angle in degrees (right-handed about `axis`)
    @result 3x3 rotation matrix
    '''
    a = str(axis).lower()
    t = np.deg2rad(float(angle_deg))
    c, s = np.cos(t), np.sin(t)
    if a == 'x':
        return np.array([[1, 0, 0], [0, c, -s], [0, s, c]], dtype=np.float64)
    if a == 'y':
        return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]], dtype=np.float64)
    if a == 'z':
        return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]], dtype=np.float64)
    raise ValueError("Rotation axis must be one of 'x', 'y', or 'z' (got '{0}')".format(axis))


def resolve_jumper_indices(nnodesets, explicit=None, index_range=None):
    '''! Resolve jumper nodeset indices from CLI options

    @param nnodesets Number of nodesets available to categorize
    @param explicit Iterable of explicit 0-based indices (negative allowed)
    @param index_range `(start, stop)` half-open range with Python slice
        semantics (negative allowed)
    @result Sorted list of resolved 0-based jumper indices
    '''
    if nnodesets == 0:
        raise ValueError("no nodesets are available to mark as jumpers")
    if explicit is not None:
        out = set()
        for raw in explicit:
            i = int(raw)
            if (i < -nnodesets) or (i >= nnodesets):
                raise ValueError("jumper index {0} is out of range for {1} "
                                 "nodeset(s)".format(raw, nnodesets))
            out.add(i % nnodesets)
        return sorted(out)
    if index_range is not None:
        start = int(index_range[0])
        stop = int(index_range[1]) if len(index_range) > 1 else None  # None -> to end
        return list(range(nnodesets))[start:stop]  # Python slice semantics
    return []


def _boundary_chains(lc):
    """! Ordered boundary chains of a triangle mesh

    The boundary is split at branching vertices (more than two boundary edges, e.g. the ends of a three-way junction
    or sheets touching at a corner): chains between branching vertices are open, with a branching vertex at each end,
    and loops without one are closed.

    @param lc Cell list [nc,3]
    @result List of (vertex list, closed) for each boundary chain
    """
    count = {}
    for cell in lc:
        for k in range(3):
            e = (min(int(cell[k]), int(cell[(k + 1) % 3])), max(int(cell[k]), int(cell[(k + 1) % 3])))
            count[e] = count.get(e, 0) + 1
    adj = {}
    for (a, b), n in count.items():
        if n == 1:
            adj.setdefault(a, []).append(b)
            adj.setdefault(b, []).append(a)
    for v in adj:
        adj[v].sort()
    used = set()

    def walk(start, first):
        # Follow boundary edges from start through first until a branching vertex or back to start
        chain, prev, cur = [start], start, first
        used.add((min(start, first), max(start, first)))
        while cur != start and len(adj[cur]) == 2:
            chain.append(cur)
            nxt = adj[cur][0] if adj[cur][0] != prev else adj[cur][1]
            used.add((min(cur, nxt), max(cur, nxt)))
            prev, cur = cur, nxt
        if cur == start and len(adj[start]) == 2:
            return chain, True
        # Ended on a branching vertex -- possibly the start itself, for a loop through it (e.g. two sheets
        # touching at a corner): open, with the branching vertex at both ends
        chain.append(cur)
        return chain, False
    chains = []
    for start in sorted(v for v in adj if len(adj[v]) != 2):
        for first in adj[start]:
            if (min(start, first), max(start, first)) not in used:
                chains.append(walk(start, first))
    for start in sorted(adj):
        if (min(start, adj[start][0]), max(start, adj[start][0])) not in used:
            chains.append(walk(start, adj[start][0]))
    return chains


def _chain_lengths(pts, closed):
    """! Segment lengths and local edge lengths of a vertex chain

    @param pts Chain vertex positions [n,3]
    @param closed True if the chain is a closed loop
    @result `(seg, h)`: length of each segment ([n] if closed, else [n-1]) and the mean length of the segments at each
    vertex [n]
    """
    if closed:
        seg = np.linalg.norm(pts - np.roll(pts, -1, axis=0), axis=1)
        return seg, 0.5*(seg + np.roll(seg, 1))
    seg = np.linalg.norm(np.diff(pts, axis=0), axis=1)
    h = np.empty(pts.shape[0])
    h[0], h[-1] = seg[0], seg[-1]
    h[1:-1] = 0.5*(seg[:-1] + seg[1:])
    return seg, h


def _boxes_overlap(lo1, hi1, lo2, hi2, margin):
    """! Check whether two axis-aligned bounding boxes overlap when widened by a margin

    @param lo1 Lower corner of the first box [3]
    @param hi1 Upper corner of the first box [3]
    @param lo2 Lower corner of the second box [3]
    @param hi2 Upper corner of the second box [3]
    @param margin Distance by which the boxes are widened
    @result True if the widened boxes overlap
    """
    return bool(np.all(lo1 - margin <= hi2) and np.all(lo2 - margin <= hi1))


def _polyline_distance(pts, poly, closed):
    """! Distance from each point to a polyline

    @param pts Points [n,3]
    @param poly Polyline vertices [m,3]
    @param closed True if the polyline is a closed loop (last vertex joined to the first)
    @result Distance from each point to the polyline [n]
    """
    a = poly
    b = np.roll(poly, -1, axis=0) if closed else poly[1:]
    a = a if closed else poly[:-1]
    ab = b - a
    t = np.einsum('psk,sk->ps', pts[:, None, :] - a[None, :, :], ab)/np.maximum(np.einsum('sk,sk->s', ab, ab), 1.E-300)
    t = np.clip(t, 0.0, 1.0)
    d = pts[:, None, :] - (a[None, :, :] + t[:, :, None]*ab[None, :, :])
    return np.sqrt(np.einsum('psk,psk->ps', d, d)).min(axis=1)


def _zip_strip(P, Q, r):
    """! Triangulate the strip between two vertex chains joined at both ends (advancing on the shorter diagonal)

    @param P First chain (vertex indices)
    @param Q Second chain, with Q[0] joined to P[0] and Q[-1] joined to P[-1]
    @param r Vertex positions
    @result Triangles [n,3] (degenerate triangles at shared end vertices are skipped)

    When the chains share their end vertices (an open seam, Q being the seam), a shared end vertex is never the apex
    of triangles over Q: every such triangle would have all three vertices on the seam (zero area). P therefore
    leaves the first shared vertex at once, and reaches the last one only after Q has.
    """
    tris = []
    i, j, m, n = 0, 0, len(P) - 1, len(Q) - 1
    shared = (P[0] == Q[0]) and (P[-1] == Q[-1])
    while (i < m) or (j < n):
        if shared and (i == m - 1) and (j < n - 1):
            advance_p = False
        elif shared and (i == 0):
            advance_p = True
        else:
            advance_p = (i < m) and ((j == n) or (np.linalg.norm(r[P[i + 1]] - r[Q[j]])
                                                  <= np.linalg.norm(r[P[i]] - r[Q[j + 1]])))
        if advance_p:
            tri = (P[i], P[i + 1], Q[j])
            i += 1
        else:
            tri = (P[i], Q[j + 1], Q[j])
            j += 1
        if len(set(tri)) == 3:
            tris.append(tri)
    return np.array(tris, dtype=np.int64).reshape(-1, 3)


_SIDE = 1 << 20  # region offset marking the second side of a cut (removed again before merging)


def _point_tri_distance(p, a, b, c):
    """! Distance from points to triangles, pairwise

    @param p Points [n,3]
    @param a First vertex of each triangle [n,3]
    @param b Second vertex of each triangle [n,3]
    @param c Third vertex of each triangle [n,3]
    @result Distance from each point to its triangle [n]
    """
    ab, ac = b - a, c - a
    nrm = np.cross(ab, ac)
    nn = np.maximum(np.einsum('ij,ij->i', nrm, nrm), 1.E-300)
    d = np.einsum('ij,ij->i', p - a, nrm)/nn
    q = p - d[:, None]*nrm
    v2 = q - a
    d00, d01, d11 = np.einsum('ij,ij->i', ab, ab), np.einsum('ij,ij->i', ab, ac), np.einsum('ij,ij->i', ac, ac)
    d20, d21 = np.einsum('ij,ij->i', v2, ab), np.einsum('ij,ij->i', v2, ac)
    den = np.maximum(d00*d11 - d01*d01, 1.E-300)
    v = (d11*d20 - d01*d21)/den
    w = (d00*d21 - d01*d20)/den
    inside = (v >= 0.0) & (w >= 0.0) & (v + w <= 1.0)
    dist = np.where(inside, np.abs(d)*np.sqrt(nn), np.inf)
    for s0, s1 in ((a, b), (b, c), (c, a)):
        e = s1 - s0
        t = np.clip(np.einsum('ij,ij->i', p - s0, e)/np.maximum(np.einsum('ij,ij->i', e, e), 1.E-300), 0.0, 1.0)
        dist = np.minimum(dist, np.linalg.norm(p - (s0 + t[:, None]*e), axis=1))
    return dist


def _surface_distance(mesh, tree, vcells, pts, k=8):
    """! Distance from points to a mesh surface (searching the cells around the k nearest vertices)

    @param mesh @ref ThinCurrMesh
    @param tree KD-tree of the mesh vertices
    @param vcells Cells around each vertex of the mesh (dict or defaultdict of lists)
    @param pts Points [n,3]
    @param k Number of nearest vertices whose cells are searched
    @result Distance from each point to the mesh surface [n]
    """
    _, near = tree.query(pts, k=min(k, mesh.np))
    near = np.atleast_2d(near)
    pi, ci = [], []
    for i in range(pts.shape[0]):
        cells = set()
        for v in near[i]:
            cells.update(vcells[int(v)])
        pi += [i]*len(cells)
        ci += list(cells)
    pi, ci = np.array(pi), np.array(ci)
    d = _point_tri_distance(pts[pi], mesh.r[mesh.lc[ci, 0]], mesh.r[mesh.lc[ci, 1]], mesh.r[mesh.lc[ci, 2]])
    out = np.full(pts.shape[0], np.inf)
    np.minimum.at(out, pi, d)
    return out


def _imprint_loop(mesh, loop, h):
    """! Cut a mesh along a path of its edges following a closed polyline that lies on its surface

    The path is found among the vertices near the polyline (two shortest paths, one for each half of the loop) and
    its vertices are moved onto the polyline. The path vertices are then duplicated: the cells on one side of the
    path (marked by adding _SIDE to their region) get the copies, so the mesh has a boundary loop on each side of
    the polyline, to be stitched to it like any other seam.

    @param mesh @ref ThinCurrMesh to cut (modified in place)
    @param loop Closed polyline lying on the surface of the mesh [n,3]
    @param h Typical edge length of the mesh near the polyline
    @result Path vertices; their copies are appended to the vertex list in this order
    """
    r = mesh.r
    ploop = np.vstack((loop, loop[:1]))
    s_loop = np.concatenate(([0.0], np.cumsum(np.linalg.norm(np.diff(ploop, axis=0), axis=1))))
    length = s_loop[-1]
    edges = np.unique(np.sort(np.vstack((mesh.lc[:, [0, 1]], mesh.lc[:, [1, 2]], mesh.lc[:, [2, 0]])), axis=1), axis=0)
    # Band of vertices near the polyline, their distance and position along it
    tree = scipy.spatial.cKDTree(r)
    band = set()
    for idx in tree.query_ball_point(np.vstack((loop, 0.5*(loop + np.roll(loop, -1, axis=0)))), 1.5*h):
        band.update(idx)
    band = np.array(sorted(band))
    if band.size == 0:
        raise ValueError("no vertices near the edge to imprint")
    dist = _polyline_distance(r[band], loop, True)
    band = band[dist < 1.2*h]
    dist = dist[dist < 1.2*h]
    spos = np.array(_project_s(r[band], ploop, s_loop)) % length
    dmap = np.full(mesh.np, np.inf)
    dmap[band] = dist
    smap = np.zeros(mesh.np)
    smap[band] = spos
    inband = np.isfinite(dmap)
    bnd = np.zeros(mesh.np, dtype=bool)
    for ch, _ in _boundary_chains(mesh.lc):
        bnd[ch] = True
    def shortest(src, dst, allowed):
        ok = allowed[edges[:, 0]] & allowed[edges[:, 1]]
        e = edges[ok]
        w = np.linalg.norm(r[e[:, 0]] - r[e[:, 1]], axis=1)*(1.0 + 4.0*(dmap[e[:, 0]] + dmap[e[:, 1]])/h)
        g = scipy.sparse.coo_matrix((w, (e[:, 0], e[:, 1])), shape=(mesh.np, mesh.np)).tocsr()
        _, pred = scipy.sparse.csgraph.dijkstra(g, directed=False, indices=src, return_predecessors=True)
        if pred[dst] < 0:
            raise ValueError("no path of edges along the edge to imprint; refine the mesh near it")
        path = [dst]
        while path[-1] != src:
            path.append(int(pred[path[-1]]))
        return path[::-1]
    cand = np.where(inband & ~bnd)[0]
    v0 = int(cand[np.argmin(np.linalg.norm(r[cand] - loop[0], axis=1))])
    pmid = np.array([np.interp(0.5*length, s_loop, ploop[:, k]) for k in range(3)])
    v1 = int(cand[np.argmin(np.linalg.norm(r[cand] - pmid, axis=1))])
    def window(lo, hi):
        sw = (smap - lo) % length
        return inband & ~bnd & (sw <= (hi - lo) % length)
    path1 = shortest(v0, v1, window(smap[v0] - 0.1*length, smap[v1] + 0.1*length))
    allowed2 = window(smap[v1] - 0.1*length, smap[v0] + 0.1*length)
    allowed2[path1[1:-1]] = False
    path2 = shortest(v1, v0, allowed2)
    path = path1 + path2[1:-1]
    if len(set(path)) != len(path) or len(path) < 3:
        raise ValueError("could not find a simple path along the edge to imprint; refine the mesh near it")
    # Move the path vertices onto the polyline (closest points), checking that no cell folds over
    cells_of = collections.defaultdict(list)
    for c, cell in enumerate(mesh.lc):
        for v in cell:
            cells_of[int(v)].append(c)
    moved = sorted({c for v in path for c in cells_of[v]})
    nrm0 = np.cross(r[mesh.lc[moved, 1]] - r[mesh.lc[moved, 0]], r[mesh.lc[moved, 2]] - r[mesh.lc[moved, 0]])
    for v in path:
        r[v] = _project_point(r[v], loop, True)
    nrm1 = np.cross(r[mesh.lc[moved, 1]] - r[mesh.lc[moved, 0]], r[mesh.lc[moved, 2]] - r[mesh.lc[moved, 0]])
    if np.any(np.einsum('ij,ij->i', nrm0, nrm1) <= 0.0):
        raise ValueError("imprinting the edge folds cells; refine the mesh near it")
    # Cells on each side of every path edge (left: the edge appears in the cell's order)
    n = len(path)
    pedges = {(min(path[i], path[(i + 1) % n]), max(path[i], path[(i + 1) % n])) for i in range(n)}
    right = set()
    for i in range(n):
        u, v = path[i], path[(i + 1) % n]
        cs = [c for c in cells_of[u] if v in mesh.lc[c]]
        if len(cs) != 2:
            raise ValueError("the edge to imprint must cross the interior of the surface")
        for c in cs:
            cell = list(mesh.lc[c])
            k = cell.index(u)
            if cell[(k + 1) % 3] != v:
                right.add(c)
    # Duplicate each path vertex for the cells on the right side (around the vertex, without crossing the path)
    new_r, lc = [], mesh.lc.copy()
    side = np.zeros(mesh.nc, dtype=bool)
    for v in path:
        seeds = [c for c in cells_of[v] if c in right]
        sector, todo = set(seeds), list(seeds)
        while todo:
            c = todo.pop()
            for w in mesh.lc[c]:
                w = int(w)
                if w == v or (min(v, w), max(v, w)) in pedges:
                    continue
                for c2 in cells_of[v]:
                    if c2 not in sector and w in mesh.lc[c2]:
                        sector.add(c2)
                        todo.append(c2)
        if len(sector) == len(cells_of[v]):
            raise ValueError("the edge to imprint does not separate the surface locally")
        vnew = mesh.np + len(new_r)
        new_r.append(r[v].copy())
        for c in sector:
            lc[c][lc[c] == v] = vnew
            side[c] = True
    mesh.r = np.vstack((r, np.array(new_r)))
    mesh.lc = lc
    mesh.reg = np.where(side, mesh.reg + _SIDE, mesh.reg).astype(np.int32)
    if (mesh.holes is not None) or (mesh.closures is not None):
        print("  Note: dropping holes and closures of a mesh cut for an edge-on-face connection")
        mesh.holes = None
        mesh.closures = None
    return path


def imprint_meshes(meshes, rel_tol=0.1, exclude=None):
    """! Prepare edge-on-face (T) connections: boundary loops of one mesh that lie across the surface of another

    Each such loop is imprinted on the other mesh (@ref _imprint_loop): that mesh is cut along a path of its edges
    following the loop, leaving a boundary on each side of it. @ref stitch_meshes then joins the loop and both
    sides as a three-way seam, and merging the points gives edges shared by three cells. Loops whose vertices
    already coincide with vertices of the other mesh are left to the point merge. Only closed loops are imprinted;
    an open edge lying on a surface (e.g. ending inside it) is reported and left unconnected.

    @param meshes List of @ref ThinCurrMesh (modified in place)
    @param rel_tol Matching tolerance relative to the local edge length of the loop
    @param exclude Vertices of each mesh that are never imprinted or imprinted on (list of boolean arrays, optional;
    the array of a cut mesh is replaced by one extended to its new vertices, which inherit their originals' flags)
    @result Number of loops imprinted
    """
    nimprint = 0
    cache = {}

    def info(jm):
        # Search structures of a mesh (rebuilt after it is cut)
        if jm not in cache:
            mj = meshes[jm]
            vcells = collections.defaultdict(list)
            for c, cell in enumerate(mj.lc):
                for v in cell:
                    vcells[int(v)].append(c)
            cache[jm] = {'tree': scipy.spatial.cKDTree(mj.r), 'vcells': vcells,
                         'bchains': [(mj.r[ch], closed) for ch, closed in _boundary_chains(mj.lc)],
                         'lo': mj.r.min(axis=0), 'hi': mj.r.max(axis=0)}
        return cache[jm]
    for im, mi in enumerate(meshes):
        for chain, closed in _boundary_chains(mi.lc):
            if (exclude is not None) and np.any(exclude[im][chain]):
                continue
            pts = mi.r[chain]
            seg, h = _chain_lengths(pts, closed)
            mids = 0.5*(pts + np.roll(pts, -1, axis=0)) if closed else 0.5*(pts[:-1] + pts[1:])
            lo, hi = pts.min(axis=0), pts.max(axis=0)
            for jm, mj in enumerate(meshes):
                if jm == im:
                    continue
                inf = info(jm)
                if not _boxes_overlap(lo, hi, inf['lo'], inf['hi'], rel_tol*h.max()):
                    continue
                tree, vcells = inf['tree'], inf['vcells']
                # Already conforming (vertices of the other mesh at every loop vertex): left to the point merge
                dv, _ = tree.query(pts)
                if np.all(dv <= 1.E-9*max(np.linalg.norm(hi - lo), 1.E-300)):
                    continue
                # Vertex k and the segment that follows it are both on the surface (one fewer segment if open)
                on = _surface_distance(mj, tree, vcells, pts) < rel_tol*h
                on[:seg.size] &= _surface_distance(mj, tree, vcells, mids) < rel_tol*seg
                if not on.any():
                    continue
                # On the other mesh's boundary: an ordinary seam
                bdist = np.full(len(chain), np.inf)
                for bp, bclosed in inf['bchains']:
                    if _boxes_overlap(lo, hi, bp.min(axis=0), bp.max(axis=0), rel_tol*h.max()):
                        bdist = np.minimum(bdist, _polyline_distance(pts, bp, bclosed))
                on &= bdist >= rel_tol*h
                if not on.any():
                    continue
                if not (closed and on.all()):
                    print("  Warning: an edge of input {0} lies across the surface of input {1} but is not a closed "
                          "loop; only closed loops are joined edge-on-face, this one is left unconnected".format(im, jm))
                    continue
                if exclude is not None:
                    near = set().union(*tree.query_ball_point(pts, 2.0*h.max()))
                    if np.any(exclude[jm][list(near)]):
                        continue
                hj = np.median(np.linalg.norm(mj.r[mj.lc[:, 0]] - mj.r[mj.lc[:, 1]], axis=1))
                path = _imprint_loop(mj, pts, hj)
                if exclude is not None:
                    exclude[jm] = np.concatenate((exclude[jm], exclude[jm][path]))
                cache.pop(jm, None)
                nimprint += 1
                print("  Imprinted a boundary loop of input {0} ({1} points) on input {2} ({3} path points)".format(
                    im, len(chain), jm, len(path)))
                break
    return nimprint


def stitch_meshes(meshes, rel_tol=0.1, keep=None, exclude=None):
    """! Make the shared edges (seams) of separate meshes conforming, in place

    A seam is a boundary run of one mesh that lies on the boundary of other meshes (within `rel_tol` times the
    local edge length, so that curved seams approximated by different chords are matched). A seam may cover only
    part of another (e.g. a stem along part of a plate edge, or an arc of a circle); the ends of the shorter seams
    are kept as vertices of the longer one. Each stretch between those ends gets new vertices with the average
    point density of the meshes along it, distributed as the average of their vertex distributions (so that a
    common grading is kept) and placed on the finest of them; each mesh is reconnected to the new
    vertices by re-triangulating its row of cells along the seam. The seam vertices are then identical in every
    mesh and are joined by @ref ThinCurrMesh.merge_points. Holes and closures of stitched meshes are dropped, as
    are jumpers on removed seam vertices. Seams whose vertices already coincide in every mesh are left unchanged.

    With `keep`, that mesh is left unchanged: along its seams the new vertices are its own seam vertices (ends
    of shorter seams are moved to the nearest of them), and only the other meshes are reconnected.

    @param meshes List of @ref ThinCurrMesh (modified in place)
    @param rel_tol Seam matching tolerance relative to the local boundary edge length
    @param keep Index of a mesh whose seam vertices are kept unchanged (optional)
    @param exclude Vertices of each mesh that are never part of a seam (list of boolean arrays, optional)
    @result Number of seams stitched
    """
    if (keep is not None) and not (0 <= keep < len(meshes)):
        raise ValueError("stitch_keep index {0} is out of range for {1} inputs".format(keep, len(meshes)))
    # Boundary chains and their local edge lengths
    chains = []
    for im, mesh in enumerate(meshes):
        for chain, closed in _boundary_chains(mesh.lc):
            pts = mesh.r[chain]
            _, h = _chain_lengths(pts, closed)
            chains.append({'mesh': im, 'v': chain, 'closed': closed, 'pts': pts, 'h': h,
                           'lo': pts.min(axis=0), 'hi': pts.max(axis=0)})
    # Seam runs: consecutive chain vertices on another mesh's boundary
    runs = []
    for c in chains:
        on = np.zeros(len(c['v']), dtype=bool)
        margin = rel_tol*c['h'].max()
        for d in chains:
            if (d['mesh'] != c['mesh']) and _boxes_overlap(c['lo'], c['hi'], d['lo'], d['hi'], margin):
                on |= _polyline_distance(c['pts'], d['pts'], d['closed']) < rel_tol*c['h']
        if exclude is not None:
            on &= ~exclude[c['mesh']][c['v']]
        if on.all():
            runs.append({'mesh': c['mesh'], 'v': list(c['v']), 'closed': c['closed']})
            continue
        if not on.any():
            continue
        if c['closed']:
            k0 = int(np.argmin(on))  # start scanning just after an off-seam vertex, and end on it
            order = [(k0 + k) % len(on) for k in range(len(on))] + [k0]
        else:
            order = list(range(len(on))) + [-1]  # -1: past the end (off the seam)
        cur = []
        for k in order:
            if k >= 0 and on[k]:
                cur.append(c['v'][k])
            else:
                if len(cur) >= 2:
                    runs.append({'mesh': c['mesh'], 'v': cur, 'closed': False})
                cur = []
    # Group runs of different meshes that lie on each other (a run may cover only part of another)
    parent = list(range(len(runs)))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for run in runs:
        run['pts'] = meshes[run['mesh']].r[run['v']]
        loop = np.vstack((run['pts'], run['pts'][:1])) if run['closed'] else run['pts']
        run['len'] = np.linalg.norm(np.diff(loop, axis=0), axis=1).sum()
        run['nseg'] = len(run['v']) if run['closed'] else len(run['v']) - 1
        run['h'] = run['len']/run['nseg']
    for a in range(len(runs)):
        for b in range(a + 1, len(runs)):
            ra, rb = runs[a], runs[b]
            if ra['mesh'] == rb['mesh']:
                continue
            for r1, r2 in ((ra, rb), (rb, ra)):
                p1 = np.vstack((r1['pts'], r1['pts'][:1])) if r1['closed'] else r1['pts']
                mid = 0.5*(p1[:-1] + p1[1:])
                if np.median(_polyline_distance(mid, r2['pts'], r2['closed'])) < rel_tol*r1['h']:
                    parent[find(a)] = find(b)
    groups = {}
    for a in range(len(runs)):
        groups.setdefault(find(a), []).append(runs[a])
    nstitched = 0
    for group in groups.values():
        if len(group) < 2:
            continue
        # Reference: the longest run (closed if any), parametrized by arc length s
        base = max(group, key=lambda g: (g['closed'], g['len'], g['nseg']))
        closed = base['closed']
        bpts = np.vstack((base['pts'], base['pts'][:1])) if closed else base['pts']
        bs = np.concatenate(([0.0], np.cumsum(np.linalg.norm(np.diff(bpts, axis=0), axis=1))))
        length = bs[-1]
        for g in group:
            if g['closed']:
                g['span'] = None
            else:
                sa, sb = _project_s(g['pts'][[0, -1]], bpts, bs)
                if closed and (sb - sa) % length > (sa - sb) % length:
                    sa, sb = sb, sa
                elif (not closed) and sb < sa:
                    sa, sb = sb, sa
                g['span'] = (sa, sb)
        for g in group:
            g['s'] = np.array(_project_s(g['pts'], bpts, bs))
            if closed:
                g['s'] = g['s'] % length
        # Seams whose vertices already coincide are left for the point merge
        aligned = True
        for g in group:
            for o in group:
                if o is g:
                    continue
                inside = [p for p, so in zip(o['pts'], o['s']) if _covers(g['span'], so, length, closed)]
                if inside:
                    d = np.linalg.norm(np.array(inside)[:, None, :] - g['pts'][None, :, :], axis=2).min(axis=1)
                    aligned &= bool(np.all(d < rel_tol*min(g['h'], o['h'])))
        if aligned:
            print("  Seam shared by {0} meshes already conforming, left unchanged".format(len(group)))
            continue
        # Seam vertices of the kept mesh (if any), as arc-length positions
        kept = [g for g in group if g['mesh'] == keep]
        sk, pk = [], []
        for g in kept:
            sk += list(np.array(_project_s(g['pts'], bpts, bs)) % length if closed else _project_s(g['pts'], bpts, bs))
            pk += list(g['pts'])
        sk, pk = np.array(sk), np.array(pk).reshape(-1, 3)
        # Loop variables are bound as defaults: both closures are only ever called within
        # the iteration that defines them, but a late-binding closure over a loop variable
        # is flagged by ruff (B023) and is a trap if either is ever hoisted out.
        def in_kept(sv, kept=kept, length=length, closed=closed):
            return any(_covers(g['span'], sv, length, closed) for g in kept)

        def nearest_kept(sv, sk=sk, length=length, closed=closed):
            d = np.abs(sk - sv)
            d = np.minimum(d, length - d) if closed else d
            return int(np.argmin(d))
        # Breakpoints: the ends of the base (if open) and of every open run (on a kept vertex inside a kept seam)
        brk = [0.0, length] if not closed else []
        for g in group:
            if g['span'] is not None:
                brk += list(g['span'])
        for i, b in enumerate(brk):
            if closed:
                b = b % length
            if len(kept) > 0 and in_kept(b):
                b = sk[nearest_kept(b)]
            brk[i] = b
        brk = np.unique(np.round(np.array(brk), 12))
        if closed and brk.size == 0:
            brk = np.array([sk[0]]) if len(kept) > 0 else np.array([0.0])
        ends = np.append(brk[1:], brk[0] + length) if closed else brk[1:]
        starts = brk if closed else brk[:-1]
        s_new, p_new = [], []
        for s0, s1 in zip(starts, ends):
            sm = 0.5*(s0 + s1) % length if closed else 0.5*(s0 + s1)
            if len(kept) > 0 and in_kept(sm):
                rel = (sk - s0) % length if closed else sk - s0
                idx = np.where((rel > -1.E-9*length) & (rel < (s1 - s0) - 1.E-9*length))[0]
                idx = idx[np.argsort(rel[idx])]
                s_new += list(s0 + rel[idx])
                p_new += [pk[j] for j in idx]
                continue
            cover = [g for g in group if _covers(g['span'], sm, length, closed)]
            n = max(1, int(round((s1 - s0)*np.mean([g['nseg']/g['len'] for g in cover]))))
            # Average of the meshes' vertex distributions along the stretch (keeps a common grading)
            tg = np.linspace(0.0, 1.0, 401)
            dist = []
            for g in cover:
                # Continuous vertex index along the mesh's seam (counts partial cells at the stretch ends)
                if closed:
                    rel = np.sort((g['s'] - s0) % length)
                    if g['closed']:
                        rel = np.concatenate(([rel[-1] - length], rel, [rel[0] + length]))
                else:
                    rel = np.sort(g['s'] - s0)
                idx = np.interp(tg*(s1 - s0), rel, np.arange(rel.size, dtype=np.float64))
                dist.append((idx - idx[0])/(idx[-1] - idx[0]))
            t_new = np.interp(np.arange(n)/n, np.mean(dist, axis=0), tg)
            s_new += list(s0 + t_new*(s1 - s0))
            p_new += [None]*n
        if not closed:
            s_new.append(length)
            p_new.append(pk[nearest_kept(length)] if (len(kept) > 0 and in_kept(length)) else None)
        s_new = np.array(s_new)
        pts = np.array([np.interp(s_new % length if closed else s_new, bs, bpts[:, k]) for k in range(3)]).T
        # Kept vertices as they are; others projected onto the finest run covering them (closest to a curved seam)
        for ip, sp in enumerate(s_new):
            if p_new[ip] is not None:
                pts[ip] = p_new[ip]
                continue
            cover = [g for g in group if _covers(g['span'], sp % length if closed else sp, length, closed)]
            fine = max(cover, key=lambda g: g['nseg']/g['len'])
            pts[ip] = _project_point(pts[ip], fine['pts'], fine['closed'])
        end_tol = np.max(np.linalg.norm(np.diff(pk, axis=0), axis=1)) if len(pk) > 1 else 0.0
        for g in group:
            if g['mesh'] == keep:
                continue
            if g['span'] is None:
                sel = np.arange(len(s_new))
            else:
                sa, sb = g['span']
                if len(kept) > 0:
                    sa = sk[nearest_kept(sa)] if in_kept(sa) else sa
                    sb = sk[nearest_kept(sb)] if in_kept(sb) else sb
                sv = s_new % length if closed else s_new
                if closed and sb < sa:
                    sel = np.concatenate((np.where(sv >= sa - 1.E-9*length)[0], np.where(sv <= sb + 1.E-9*length)[0]))
                else:
                    sel = np.where((sv >= sa - 1.E-9*length) & (sv <= sb + 1.E-9*length))[0]
            new_of_old = _restitch(meshes[g['mesh']], g['v'], g['closed'], pts[sel], rel_tol, end_tol)
            g['done'] = True
            # Renumber the seams of this mesh still to be stitched (re-triangulation drops and renumbers vertices)
            for run in runs:
                if (run['mesh'] == g['mesh']) and not run.get('done', False):
                    v = new_of_old[run['v']]
                    if np.any(v < 0):
                        raise ValueError("seams of one mesh overlap; they cannot be stitched separately")
                    run['v'] = [int(x) for x in v]
        nstitched += 1
        print("  Stitched seam shared by {0} meshes: {1} -> {2} segments".format(
            len(group), [g['nseg'] for g in group], len(s_new) if closed else len(s_new) - 1))
    return nstitched


def _project_s(pts, poly, s):
    """! Arc-length position of the closest point on a polyline

    @param pts Points to project [n,3]
    @param poly Polyline vertices, with the first vertex repeated at the end if it is closed [m,3]
    @param s Cumulative arc length at each polyline vertex [m]
    @result Arc-length position of the closest point on the polyline to each point (list of n floats)
    """
    a, b = poly[:-1], poly[1:]
    ab = b - a
    out = []
    for p in pts:
        t = np.clip(np.einsum('sk,sk->s', p - a, ab)/np.maximum(np.einsum('sk,sk->s', ab, ab), 1.E-300), 0.0, 1.0)
        d = np.linalg.norm(a + t[:, None]*ab - p, axis=1)
        k = int(np.argmin(d))
        out.append(s[k] + t[k]*(s[k + 1] - s[k]))
    return out


def _project_point(p, poly, closed):
    """! Closest point on a polyline

    @param p Point [3]
    @param poly Polyline vertices [m,3]
    @param closed True if the polyline is a closed loop (last vertex joined to the first)
    @result Closest point on the polyline [3]
    """
    a = poly
    b = np.roll(poly, -1, axis=0) if closed else poly[1:]
    a = a if closed else poly[:-1]
    ab = b - a
    t = np.clip(np.einsum('sk,sk->s', p - a, ab)/np.maximum(np.einsum('sk,sk->s', ab, ab), 1.E-300), 0.0, 1.0)
    q = a + t[:, None]*ab
    return q[int(np.argmin(np.linalg.norm(q - p, axis=1)))]


def _covers(span, sm, length, closed):
    """! Check whether an arc-length span along a seam contains a position

    @param span `(start, end)` arc-length positions, or None for the whole seam
    @param sm Arc-length position to test
    @param length Length of the seam
    @param closed True if the seam is a closed loop (a span may then wrap past the end)
    @result True if the span contains `sm`
    """
    if span is None:
        return True
    sa, sb = span
    if closed and sb < sa:
        return (sm >= sa) or (sm <= sb)
    return sa <= sm <= sb


def _restitch(mesh, seam, closed, new_pts, rel_tol, end_tol=0.0):
    """! Replace the seam of one mesh by new seam points, re-triangulating its row of cells along the seam

    @param mesh @ref ThinCurrMesh to reconnect (modified in place)
    @param seam Seam vertices of the mesh, in order along the seam
    @param closed True if the seam is a closed loop
    @param new_pts New seam vertex positions, in order along the seam (including both end points if open) [n,3]
    @param rel_tol Tolerance for matching the end points of an open seam, relative to its mean edge length
    @param end_tol Absolute tolerance for matching the end points (the larger of the two is used)
    @result New index of each vertex of the mesh before the call (-1: dropped old seam vertex)
    """
    r = mesh.r
    seam = list(seam)
    if not closed:
        # Orient the new points along the seam and snap the shared end points
        if np.linalg.norm(r[seam[0]] - new_pts[0]) > np.linalg.norm(r[seam[0]] - new_pts[-1]):
            new_pts = new_pts[::-1]
        h = np.linalg.norm(np.diff(r[seam], axis=0), axis=1).mean()
        for v, p in ((seam[0], new_pts[0]), (seam[-1], new_pts[-1])):
            if np.linalg.norm(r[v] - p) > max(rel_tol*h, end_tol):
                raise ValueError("seams must share their end points to be stitched")
            r[v] = p
        interior = seam[1:-1]
    else:
        interior = seam
    interior_set = set(interior)
    remove = np.array([bool(interior_set & set(int(v) for v in cell)) for cell in mesh.lc])
    # Boundary of the removed cells, without the seam edges: the inner chain
    seam_edges = set()
    pairs = zip(seam, seam[1:] + seam[:1]) if closed else zip(seam[:-1], seam[1:])
    for a, b in pairs:
        seam_edges.add((min(a, b), max(a, b)))
    count = {}
    for cell in mesh.lc[remove]:
        for k in range(3):
            e = (min(int(cell[k]), int(cell[(k + 1) % 3])), max(int(cell[k]), int(cell[(k + 1) % 3])))
            count[e] = count.get(e, 0) + 1
    adj = {}
    for e, n in count.items():
        if n == 1 and e not in seam_edges:
            adj.setdefault(e[0], []).append(e[1])
            adj.setdefault(e[1], []).append(e[0])
    if any(len(n) != 2 for v, n in adj.items() if closed or v not in (seam[0], seam[-1])):
        raise ValueError("cells along the seam do not form a simple strip; refine the mesh near the seam")
    start = seam[0] if not closed else min(adj, key=lambda v: np.linalg.norm(r[v] - new_pts[0]))
    inner, prev = [start], None
    while True:
        nxt = [w for w in adj[inner[-1]] if w != prev]
        if not nxt or (closed and nxt[0] == start):
            break
        prev = inner[-1]
        inner.append(nxt[0])
        if (not closed) and (inner[-1] == seam[-1]):
            break
    # New seam vertices
    if closed:
        new_ids = list(range(mesh.np, mesh.np + len(new_pts)))
        mesh.r = np.vstack((r, new_pts))
        if np.linalg.norm(mesh.r[inner[1]] - mesh.r[new_ids[1]]) > np.linalg.norm(mesh.r[inner[-1]] - mesh.r[new_ids[1]]):
            inner = [inner[0]] + inner[1:][::-1]
        P, Q = inner + [inner[0]], new_ids + [new_ids[0]]
    else:
        new_ids = list(range(mesh.np, mesh.np + len(new_pts) - 2))
        mesh.r = np.vstack((r, new_pts[1:-1]))
        P, Q = inner, [seam[0]] + new_ids + [seam[-1]]
    tris = _zip_strip(P, Q, mesh.r)
    # Orientation and region from the nearest removed cell
    old = mesh.lc[remove]
    old_c = mesh.r[old].mean(axis=1)
    old_n = np.cross(mesh.r[old[:, 1]] - mesh.r[old[:, 0]], mesh.r[old[:, 2]] - mesh.r[old[:, 0]])
    near = np.argmin(np.linalg.norm(mesh.r[tris].mean(axis=1)[:, None, :] - old_c[None, :, :], axis=2), axis=1)
    new_n = np.cross(mesh.r[tris[:, 1]] - mesh.r[tris[:, 0]], mesh.r[tris[:, 2]] - mesh.r[tris[:, 0]])
    flip = np.einsum('ik,ik->i', new_n, old_n[near]) < 0.0
    tris[flip] = tris[flip][:, ::-1]
    mesh.lc = np.vstack((mesh.lc[~remove], tris)).astype(np.int32)
    mesh.reg = np.concatenate((mesh.reg[~remove], mesh.reg[remove][near])).astype(np.int32)
    # Drop the old seam vertices
    used = np.zeros((mesh.np,), dtype=bool)
    used[mesh.lc.reshape(-1)] = True
    new_of_old = -np.ones((mesh.np,), dtype=np.int64)
    new_of_old[used] = np.arange(int(used.sum()))
    mesh.r = mesh.r[used]
    mesh.lc = new_of_old[mesh.lc].astype(np.int32)
    if mesh.jumpers is not None:
        jumpers = []
        for i, ns in enumerate(mesh.jumpers):
            mapped = new_of_old[ns]
            if np.any(mapped < 0):
                print("  Warning: dropping jumper {0}, which uses seam vertices replaced by stitching".format(i + 1))
                continue
            jumpers.append(mapped.astype(np.int32))
        mesh.jumpers = jumpers if jumpers else None
    if (mesh.holes is not None) or (mesh.closures is not None):
        print("  Note: dropping holes and closures of a stitched mesh; run OFT_ThinCurr_holes on the result")
        mesh.holes = None
        mesh.closures = None
    return new_of_old


def close_gaps(meshes, gap_tol, exclude=None):
    """! Close small gaps between the edges of separate meshes, in place, by extending each edge to where the
    surfaces meet

    Boundary vertices of a mesh within `gap_tol` of another mesh's boundary are moved within their own surface,
    perpendicular to their edge and away from the mesh, onto the other mesh's surface extended (the plane of its
    nearest cell). Meshes at an angle then meet on the line where their surfaces intersect; nearly coplanar meshes
    meet half way. Only vertices whose extension points towards the other mesh are moved, and only the boundary
    row of each mesh changes, so gaps should be smaller than the cells. Run @ref stitch_meshes afterwards.

    @param meshes List of @ref ThinCurrMesh (modified in place)
    @param gap_tol Largest gap to close (distance)
    @param exclude Vertices of each mesh that are neither moved nor used as targets (list of boolean arrays, optional)
    @result Number of vertices moved
    """
    info = []
    for mesh in meshes:
        p = mesh.r[mesh.lc]
        normals = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
        normals /= np.linalg.norm(normals, axis=1)[:, None]
        vcells, ecell = {}, {}
        for c, cell in enumerate(mesh.lc):
            for k in range(3):
                vcells.setdefault(int(cell[k]), []).append(c)
                ecell[(min(int(cell[k]), int(cell[(k + 1) % 3])), max(int(cell[k]), int(cell[(k + 1) % 3])))] = c
        info.append({'normals': normals, 'vcells': vcells, 'ecell': ecell, 'chains': _boundary_chains(mesh.lc)})
    # Boundary segments of each chain: start, end, normal of the cell on the edge, excluded flag
    for jm, other in enumerate(meshes):
        segs = []
        for ochain, oclosed in info[jm]['chains']:
            nxt = np.roll(ochain, -1) if oclosed else np.array(ochain[1:])
            ochain = np.array(ochain) if oclosed else np.array(ochain[:-1])
            a = other.r[ochain]
            nrm = np.array([info[jm]['normals'][info[jm]['ecell'][(min(u, w), max(u, w))]]
                            for u, w in zip(ochain, nxt)])
            ex = np.zeros(len(ochain), dtype=bool)
            if exclude is not None:
                ex = exclude[jm][ochain] | exclude[jm][nxt]
            pts_all = np.vstack((a, other.r[nxt]))  # both segment ends, so an open chain's last vertex is in the box
            segs.append({'a': a, 'b': other.r[nxt], 'n': nrm, 'ex': ex, 'lo': pts_all.min(axis=0),
                         'hi': pts_all.max(axis=0)})
        info[jm]['segs'] = segs
    moves = []
    for im, mesh in enumerate(meshes):
        for chain, closed in info[im]['chains']:
            pts = mesh.r[chain]
            best = np.full(len(chain), np.inf)
            target = [None]*len(chain)
            # Segments of the other meshes' chains near this one (same order as a search over all of them)
            lo, hi = pts.min(axis=0), pts.max(axis=0)
            near_segs = [sg for jm in range(len(meshes)) if jm != im for sg in info[jm]['segs']
                         if _boxes_overlap(lo, hi, sg['lo'], sg['hi'], gap_tol)]
            if near_segs:
                a = np.vstack([sg['a'] for sg in near_segs])
                ab = np.vstack([sg['b'] for sg in near_segs]) - a
                nrm = np.vstack([sg['n'] for sg in near_segs])
                ex = np.concatenate([sg['ex'] for sg in near_segs])
                abab = np.maximum(np.einsum('sk,sk->s', ab, ab), 1.E-300)
                for i0 in range(0, len(chain), 256):  # chunks bound the memory of the point-segment arrays
                    pv = pts[i0:i0 + 256]
                    t = np.clip(np.einsum('psk,sk->ps', pv[:, None, :] - a[None, :, :], ab)/abab, 0.0, 1.0)
                    q = a[None, :, :] + t[:, :, None]*ab[None, :, :]
                    d = np.linalg.norm(q - pv[:, None, :], axis=2)
                    d[:, ex] = np.inf
                    k = np.argmin(d, axis=1)
                    for j in range(pv.shape[0]):
                        if d[j, k[j]] < np.inf:
                            best[i0 + j] = d[j, k[j]]
                            target[i0 + j] = (q[j, k[j]], nrm[k[j]])
            near = best < gap_tol
            if exclude is not None:
                near &= ~exclude[im][chain]
            n = len(chain)
            for iv in range(n):
                if not near[iv] or best[iv] < 1.E-12*gap_tol:
                    continue
                if not closed and iv in (0, n - 1):
                    continue  # Branching vertex (joins several sheets): not moved
                # Neighbours along the chain that are also near the other mesh
                nbr = [chain[(iv + s) % n] for s in (-1, 1) if near[(iv + s) % n]]
                if not nbr:
                    continue
                v = chain[iv]
                # Edge tangent along the gap and outward direction within the surface
                tan = mesh.r[nbr[-1]] - mesh.r[nbr[0]] if len(nbr) == 2 else mesh.r[nbr[0]] - mesh.r[v]
                cells = info[im]['vcells'][v]
                nrm = info[im]['normals'][cells].mean(axis=0)
                out = np.cross(tan, nrm)
                out /= np.linalg.norm(out)
                if np.dot(out, mesh.r[v] - mesh.r[mesh.lc[cells]].reshape(-1, 3).mean(axis=0)) < 0.0:
                    out = -out
                q, nq = target[iv]
                gap = q - mesh.r[v]
                if np.dot(out, gap) < 0.5*np.linalg.norm(gap):
                    continue
                denom = np.dot(out, nq)
                if abs(denom) < 0.2:
                    step = 0.5*np.dot(gap, out)
                else:
                    step = np.dot(gap, nq)/denom
                if 0.0 < step < 2.0*gap_tol:
                    moves.append((im, v, mesh.r[v] + step*out))
    for im, v, pos in moves:
        meshes[im].r[v] = pos
    print("  Closed gaps: moved {0} boundary vertices".format(len(moves)))
    return len(moves)


def combine_meshes(filenames, distinct_regions=True, merge_points=False, merge_tol=None, stitch=False, stitch_tol=0.1,
                   stitch_keep=None, close_gaps_tol=None, no_stitch_regions=None):
    '''! Combine multiple mesh files into a single mesh

    Aborts if any input file contains native `NODESET` entries, since such
    uncategorized loops cannot be meaningfully combined; run the `modify` workflow
    first to convert them into ThinCurr holes/jumpers.

    @param filenames List of input file paths
    @param distinct_regions Keep each input's regions distinct by offsetting IDs
    @param merge_points Merge coincident points, joining meshes that share edges (see @ref ThinCurrMesh.merge_points)
    @param merge_tol Distance below which points are merged (default: see @ref ThinCurrMesh.merge_points)
    @param stitch Make shared edges conforming before merging, for meshes whose vertices do not line up along
    them, including closed edges lying across another mesh's surface (see @ref imprint_meshes and
    @ref stitch_meshes; implies `merge_points`)
    @param stitch_tol Seam matching tolerance relative to the local edge length (see @ref stitch_meshes)
    @param stitch_keep Index of the input whose seam vertices are kept unchanged when stitching (see @ref stitch_meshes)
    @param close_gaps_tol Close gaps up to this distance between the inputs' edges before stitching (see
    @ref close_gaps; implies `stitch`)
    @param no_stitch_regions Regions (numbered as in the combined mesh) whose edges are never stitched, moved by
    gap closing or merged, e.g. sheets that must stay insulated from the others (optional)

    Merging only joins points of different inputs: coincident points within one input (e.g. an intended break
    between two of its sheets) are kept separate.
    @result Combined @ref ThinCurrMesh
    '''
    meshes = []
    for fn in filenames:
        mesh = ThinCurrMesh.load(fn)
        if mesh.nodesets is not None:
            raise ValueError(
                "'{0}' contains native NODESET entries; combine does not support "
                "uncategorized nodesets. Run 'modify' on it first to convert them "
                "into ThinCurr holes/jumpers.".format(fn))
        meshes.append(mesh)
    if stitch_keep is not None:
        if not (stitch or close_gaps_tol is not None):
            raise ValueError("stitch_keep has no effect without stitching (--stitch or --close_gaps)")
        if not (0 <= stitch_keep < len(meshes)):
            raise ValueError("stitch_keep index {0} is out of range for {1} inputs".format(stitch_keep, len(meshes)))
    offsets = np.cumsum([0] + [mesh.nregions for mesh in meshes[:-1]]) if distinct_regions else np.zeros(len(meshes))
    # Vertices of regions that must not be stitched or merged (regions numbered as in the combined mesh)
    def excluded_vertices():
        if not no_stitch_regions:
            return None
        out = []
        for mesh, offset in zip(meshes, offsets):
            ex = np.zeros((mesh.np,), dtype=bool)
            cells = np.isin(mesh.reg % _SIDE + offset, np.asarray(no_stitch_regions))
            ex[mesh.lc[cells].reshape(-1)] = True
            out.append(ex)
        return out
    if close_gaps_tol is not None:
        close_gaps(meshes, close_gaps_tol, exclude=excluded_vertices())
        stitch = True
    if stitch:
        imprint_meshes(meshes, stitch_tol, exclude=excluded_vertices())
        stitch_meshes(meshes, stitch_tol, keep=stitch_keep, exclude=excluded_vertices())
        merge_points = True
    exclude = excluded_vertices()
    # Merge groups: one per input, and one per side of an edge-on-face cut (side marks removed afterwards)
    groups = []
    for i, mesh in enumerate(meshes):
        side = np.zeros((mesh.np,), dtype=np.int32)
        side[mesh.lc[mesh.reg >= _SIDE].reshape(-1)] = 1
        groups.append(2*i + side)
        mesh.reg = (mesh.reg % _SIDE).astype(np.int32)
    groups = np.concatenate(groups)
    frozen = np.concatenate(exclude) if exclude is not None else None
    combined = meshes[0].copy()
    for mesh in meshes[1:]:
        combined.append(mesh, distinct_regions=distinct_regions)
        # Warn about uncombined coils
        if mesh.coil_sets is not None:
            print("  Warning: Multiple input meshes contain ThinCurr coil sets; "
                  "these are not combined and only the first mesh's coil sets are preserved.")
    if merge_points:
        combined.merge_points(merge_tol, groups=groups, frozen=frozen)
    return combined


def replicate_mesh(mesh, ncopies, shift=None, rotate=None, center=None,
                   distinct_regions=True):
    '''! Generate an output mesh consisting of the original plus transformed copies

    The untransformed original is always kept. Copy `k` (`k = 1..ncopies`) is
    the input mesh with the incremental transform applied `k` times: shifted by
    `k*shift` and/or rotated by `k*angle` about `center`. The output therefore
    contains `ncopies + 1` instances.

    @param mesh Input @ref ThinCurrMesh
    @param ncopies Number of transformed copies to add (excludes the original)
    @param shift Per-copy incremental translation [3] (optional)
    @param rotate Per-copy incremental rotation `(axis, angle_deg)` (optional)
    @param center Center of rotation [3] (default: origin)
    @param distinct_regions If True, offset region IDs so every copy is distinct
    @result Replicated @ref ThinCurrMesh
    '''
    if mesh.nodesets is not None:
        raise ValueError(
            "Mesh contains native NODESET entries; replication does not support "
            "uncategorized nodesets. Run 'modify' on it first to convert them "
            "into ThinCurr holes/jumpers.")
    if ncopies < 1:
        raise ValueError("Number of copies must be >= 1")
    if shift is None and rotate is None:
        raise ValueError("Replication requires a --shift or --rotate increment")
    out = None
    for i in range(ncopies + 1):  # i=0 is the untransformed original
        piece = mesh.copy()
        step_shift = None if shift is None else np.asarray(shift, dtype=np.float64) * i
        step_rotate = None if rotate is None else (rotate[0], float(rotate[1]) * i)
        piece.transform(shift=step_shift, rotate=step_rotate, center=center)
        if out is None:
            out = piece
        else:
            out.append(piece, distinct_regions=distinct_regions)
    return out


def build_parser():
    '''!Construct the command-line argument parser'''
    import argparse
    parser = argparse.ArgumentParser(
        description="Manipulate and combine native-format 3-node triangular ThinCurr meshes")
    sub = parser.add_subparsers(dest="command", required=True)

    # --- combine ---
    p_comb = sub.add_parser("combine", help="Combine two or more mesh files")
    p_comb.add_argument("--in_files", type=str, nargs='+', required=True,
                        help="Input mesh files (two or more)")
    p_comb.add_argument("--out_file", type=str, default=None, help="Output mesh file")
    p_comb.add_argument("--merge_regions", action="store_true", default=False,
                        help="Merge identical region IDs across inputs instead of "
                             "keeping them distinct (default: keep distinct)")
    p_comb.add_argument("--merge_points", action="store_true", default=False,
                        help="Merge coincident points, joining meshes that share edges (holes and closures "
                             "are dropped; run OFT_ThinCurr_holes on the result)")
    p_comb.add_argument("--stitch", action="store_true", default=False,
                        help="Make shared edges conforming before merging points, for meshes whose vertices do not "
                             "line up along them, including closed edges of one mesh lying across the surface of "
                             "another (T connections) (implies --merge_points)")
    p_comb.add_argument("--stitch_tol", type=float, default=0.1,
                        help="Seam matching tolerance for --stitch, relative to the local edge length (default: 0.1)")
    p_comb.add_argument("--close_gaps", type=float, default=None, metavar='TOL',
                        help="Close gaps up to TOL between the inputs' edges by extending them to where the surfaces "
                             "meet, then stitch (implies --stitch)")
    p_comb.add_argument("--stitch_keep", type=int, default=None, metavar='IDX',
                        help="Index (0-based) of the input file whose seam vertices are kept unchanged by --stitch "
                             "(default: new seam vertices with a resolution between the inputs')")
    p_comb.add_argument("--no_stitch_regions", type=int, nargs='+', default=None, metavar='REG',
                        help="Regions (numbered as in the combined mesh) whose edges are never stitched, moved by "
                             "--close_gaps or merged, e.g. sheets that must stay insulated from the others")
    p_comb.add_argument("--merge_tol", type=float, default=None,
                        help="Distance below which points are merged with --merge_points "
                             "(default: 1E-8 times the bounding-box diagonal)")

    # --- modify ---
    p_mod = sub.add_parser("modify", help="Remove regions, transform, and/or replicate a mesh")
    p_mod.add_argument("--in_file", type=str, required=True, help="Input mesh file")
    p_mod.add_argument("--out_file", type=str, default=None, help="Output mesh file")
    p_mod.add_argument("--remove_regions", type=int, nargs='+', default=None,
                       help="Region indices to remove")
    xform = p_mod.add_mutually_exclusive_group()
    xform.add_argument("--shift", type=float, nargs=3, default=None,
                       metavar=('X', 'Y', 'Z'),
                       help="Translation [X Y Z]. Applied once to the whole mesh, or as "
                            "the per-copy increment when --copies is given")
    xform.add_argument("--rotate", nargs=2, default=None, metavar=('AXIS', 'ANGLE'),
                       help="Rotation of ANGLE degrees about AXIS (x|y|z). Applied once to "
                            "the whole mesh, or as the per-copy increment when --copies is given")
    xform.add_argument("--scale", type=float, nargs=3, default=None,
                       metavar=('SX', 'SY', 'SZ'),
                       help="Scale factors along X, Y, Z about the origin. Cannot be "
                            "combined with --copies")
    p_mod.add_argument("--rotate_center", type=float, nargs=3, default=None,
                       metavar=('X', 'Y', 'Z'), help="Center of rotation (default: origin)")
    p_mod.add_argument("--copies", type=int, default=None,
                       help="Add this many transformed copies, not counting the original "
                            "(which is always kept), applying --shift or --rotate "
                            "incrementally to each (requires --shift or --rotate; not "
                            "valid with --scale)")
    p_mod.add_argument("--persist_regions", action="store_true", default=False,
                       help="Keep the original region IDs on every copy instead of "
                            "offsetting them so each copy is distinct (default: offset "
                            "so each copy gets its own distinct regions)")
    p_mod.add_argument("--eta_surf", type=float, nargs='+', default=None,
                       help="Surface resistivity per region (one value, or one per "
                            "region); thickness is optional")
    p_mod.add_argument("--eta_vol", type=float, nargs='+', default=None,
                       help="Volumetric resistivity per region (one value, or one per "
                            "region); requires --thickness")
    p_mod.add_argument("--thickness", type=float, nargs='+', default=None,
                       help="Region thickness (one value, or one per region)")
    p_mod.add_argument("--eta_from_xml", type=str, default=None,
                       help="Read eta/eta_surf, eta_vol, and thickness from an "
                            "<oft><thincurr> XML file instead of the flags above")
    p_mod.add_argument("--coils_from_xml", type=str, default=None,
                        help="Read coil sets from an "
                            "<oft><thincurr> XML file and add to the output mesh")
    p_mod.add_argument("--circular_coils", action="store_true", default=False,
                       help="Convert coils given as points that form circles about the Z axis to circular "
                            "coils (exact couplings in ThinCurr)")
    jumps = p_mod.add_mutually_exclusive_group()
    jumps.add_argument("--jumpers", type=int, nargs='+', default=None, metavar='IDX',
                       help="Nodeset indices to treat as jumpers instead of holes "
                            "(0-based; negative indices count from the end). All other "
                            "nodesets are holes")
    jumps.add_argument("--jumper_range", type=int, nargs='+', default=None,
                       metavar='N',
                       help="Range of nodeset indices to treat as jumpers, given as "
                            "START [STOP] with Python slice semantics [START:STOP) "
                            "(0-based; negative allowed; omit STOP to run to the end). "
                            "Use '0' to mark every nodeset as a jumper")
    return parser


def _parse_rotate(val):
    '''!Validate and normalize a (axis, angle) argument pair'''
    if val is None:
        return None
    axis, angle = val
    rotation_matrix(axis, angle)  # validates axis and angle
    return (str(axis).lower(), float(angle))


def script_entry(argv=None):
    '''!Command-line entry point

    See @ref thincurr_mesh_tool
    '''
    parser = build_parser()
    options = parser.parse_args(argv)

    if options.command == "combine":
        if len(options.in_files) < 2:
            parser.error("combine requires at least two --in_files")
        out_file = options.out_file
        if out_file is None:
            out_file = os.path.splitext(options.in_files[0])[0] + "-combined.h5"
        try:
            result = combine_meshes(options.in_files,
                                    distinct_regions=not options.merge_regions,
                                    merge_points=options.merge_points, merge_tol=options.merge_tol,
                                    stitch=options.stitch, stitch_tol=options.stitch_tol,
                                    stitch_keep=options.stitch_keep, close_gaps_tol=options.close_gaps,
                                    no_stitch_regions=options.no_stitch_regions)
        except ValueError as err:
            parser.error(str(err))
        result.save(out_file)

    elif options.command == "modify":
        try:
            rotate = _parse_rotate(options.rotate)
        except ValueError as err:
            parser.error(str(err))
        # --shift/--rotate/--scale are mutually exclusive via argparse; only the
        # additional constraints tied to --copies need checking here.
        if options.copies is not None:
            if options.scale is not None:
                parser.error("--scale cannot be combined with --copies")
            if options.shift is None and rotate is None:
                parser.error("--copies requires --shift or --rotate")
        if options.jumper_range is not None and not 1 <= len(options.jumper_range) <= 2:
            parser.error("--jumper_range takes START or START STOP (1 or 2 values)")
        # Resolve resistivity specification (direct flags or from an XML file)
        res_spec = (options.eta_surf, options.eta_vol, options.thickness)
        if options.eta_from_xml is not None:
            if any(v is not None for v in res_spec):
                parser.error("--eta_from_xml cannot be combined with "
                             "--eta_surf/--eta_vol/--thickness")
            try:
                xml_doc = ThinCurr_XML.load(options.eta_from_xml)
            except (ValueError, OSError, ET.ParseError) as err:
                parser.error("Failed to read resistivity from XML: {0}".format(err))
            if (xml_doc.eta is None) and (xml_doc.eta_vol is None):
                parser.error("No <eta>/<eta_surf> or <eta_vol> found in "
                             "'{0}'".format(options.eta_from_xml))
            res_spec = (xml_doc.eta, xml_doc.eta_vol, xml_doc.thickness)
        #
        coil_sets = None
        if options.coils_from_xml is not None:
            try:
                xml_doc = ThinCurr_XML.load(options.coils_from_xml)
                coil_sets = xml_doc.icoils+xml_doc.vcoils
            except (ValueError, OSError, ET.ParseError) as err:
                parser.error("Failed to read coils from XML: {0}".format(err))

        out_file = options.out_file
        if out_file is None:
            out_file = os.path.splitext(options.in_file)[0] + "-modified.h5"

        mesh = ThinCurrMesh.load(options.in_file)
        if options.remove_regions is not None:
            print()
            print("Removing regions...")
            mesh.remove_regions(options.remove_regions)
        if options.copies is not None:
            print()
            print("Replicating mesh...")
            mesh = replicate_mesh(mesh, options.copies,
                                  shift=options.shift, rotate=rotate,
                                  center=options.rotate_center,
                                  distinct_regions=not options.persist_regions)
        else:
            if options.shift is not None or rotate is not None or options.scale is not None:
                print()
                print("Applying transform...")
                mesh.transform(shift=options.shift, rotate=rotate,
                               scale=options.scale, center=options.rotate_center)
        # Categorize jumpers against the final nodeset list (default: all holes)
        if (options.jumpers is not None) or (options.jumper_range is not None):
            if mesh.nodesets is None:
                parser.error("Mesh contains no nodesets to categorize as jumpers")
            print()
            print("Categorizing jumpers...")
            try:
                jidx = resolve_jumper_indices(len(mesh.nodesets),
                                              explicit=options.jumpers,
                                              index_range=options.jumper_range)
                mesh.set_jumpers(jidx)
            except ValueError as err:
                parser.error(str(err))
            print("  {0} hole(s), {1} jumper(s)".format(mesh.nholes, mesh.njumpers))
        # Set resistivity last, matched against the final region count
        if any(value is not None for value in res_spec):
            print()
            print("Setting resistivity...")
            try:
                mesh.set_resistivity(eta_surf=res_spec[0], eta_vol=res_spec[1],
                                     thickness=res_spec[2])
            except ValueError as err:
                parser.error(str(err))
        # Set coils
        if coil_sets is not None:
            print()
            print("Adding coil sets...")
            mesh.coil_sets = mesh.coil_sets + coil_sets if mesh.coil_sets is not None else coil_sets
        if options.circular_coils:
            print()
            print("Converting circular coils...")
            nconverted = convert_circular_coils(mesh.coil_sets) if mesh.coil_sets is not None else 0
            print("  Converted {0} coils".format(nconverted))
        mesh.save(out_file)


## @page thincurr_mesh_tool `OFT_ThinCurr_mesh_tool`: ThinCurr mesh manipulation utility
#
# @tableofcontents
#
# @section thincurr_mesh_tool_desc Description
# This script supports a variety of operations to add/modify information about ThinCurr models
# as well as combining multiple models. It supports two top-level
# workflows via sub-commands:
#
# Modify a single mesh file by removing regions, applying a rigid transform, and/or
# generating multiple shifted/rotated copies:
#
#```shell
# # Convert every nodeset in the file to a jumper
# OFT_ThinCurr_mesh_tool modify --in_file input_model.h5 --jumper_range 0
#
# # Set a uniform surface resistivity on all regions
# OFT_ThinCurr_mesh_tool modify --in_file input_model.h5 --eta_surf 1.257E-5
#
# # Copy resistivity from a ThinCurr XML input file
# OFT_ThinCurr_mesh_tool modify --in_file input_model.h5 --eta_from_xml oft_in.xml
#
# # Set per-region volumetric resistivity with thickness (2 regions)
# OFT_ThinCurr_mesh_tool modify --in_file input_model.h5 --eta_vol 1.257E-5 2.5E-5 --thickness 1.0E-3 2.0E-3
#
# # Remove regions 2 and 3
# OFT_ThinCurr_mesh_tool modify --in_file input_model.h5 --remove_regions 2 3
#
# # Shift the whole mesh by (0,0,0.5)
# OFT_ThinCurr_mesh_tool modify --in_file input_model.h5 --shift 0 0 0.5
#
# # Stretch the mesh by 2x along x (scale about the origin)
# OFT_ThinCurr_mesh_tool modify --in_file input_model.h5 --scale 2 1 1
#
# # Build a 6-fold toroidal array (60 deg spacing about z):
# # the original plus 5 rotated copies at 60,120,180,240,300 deg
# OFT_ThinCurr_mesh_tool modify --in_file segment_model.h5 --copies 5 --rotate z 60
#```
#
# Combine two (or more) existing mesh files into a single mesh:
#
#```shell
#OFT_ThinCurr_mesh_tool combine --in_files model1.h5 model2.h5 --out_file combined_model.h5
#```
#
# The inputs are kept as separate sheets unless `--merge_points` is given, which merges coincident points so
# that meshes sharing edges are joined (e.g. a rib meeting a plate). Holes and closures are then dropped and
# should be recomputed with `OFT_ThinCurr_holes`. If the meshes' vertices do not line up along a shared edge, use
# `--stitch`: each shared edge gets a new set of vertices, with a resolution between those of the meshes, and each
# mesh is re-triangulated along it before the points are merged. Shared edges must be boundaries of each mesh; one
# mesh's edge may cover only part of another's (e.g. a stem along part of a plate edge). Shared edges whose vertices
# already coincide are left unchanged, and the new vertices follow the average grading of the inputs along each edge.
# With `--stitch_keep IDX`, input IDX is left unchanged and the other inputs are reconnected to its vertices along
# the shared edges; this keeps a reference mesh as made, but puts the whole resolution change into the other
# meshes' cells along the seam.
# With `--close_gaps TOL`, inputs whose edges stop up to TOL short of each other are first extended, within their own
# surface, to where the surfaces meet (the intersection line for sheets at an angle, half way for coplanar sheets),
# and then stitched. Only the boundary row of each input moves, so TOL should be smaller than the cells.
# With `--stitch`, a closed boundary loop of one input lying across the surface of another (e.g. the opening of a
# wall that a duct passes through) is also joined: the other input is cut along a path of its edges following the
# loop and both sides are stitched to it, giving a T connection (edges shared by three cells). Open edges ending
# inside another input's surface are reported and left unconnected.
# Points are only merged between different inputs: coincident points within one input (e.g. an intended break
# between two of its sheets) stay separate. With `--no_stitch_regions REG ...`, the edges of those regions (numbered
# as in the combined mesh) are never stitched, moved by `--close_gaps` or merged, so those sheets stay insulated from
# the others even where they touch.
#
# In general, the \ref thincurr_compute_holes "OFT_thincurr_holes" utility should be used on the final
# model to compute holes and colusures from the combined geometry. For compatibility with older models,
# this script treats all NODESETs as holes by default, which will be overriden by the `OFT_thincurr_holes`
# if run. For future meshes only NODESETs corresponding to jumpers should be specified, which can
# be converted to jumpers instead of holes using the `--jumpers` or `--jumper_range` options.
#
# Meshes that have already been split at junctions by `OFT_ThinCurr_holes` (with a `thincurr/junctions` group) are
# rejected, as their junction data cannot be carried through these operations. Edit or combine the unsplit meshes
# instead and run `OFT_ThinCurr_holes` on the result.
#
# Only one of `--shift`, `--rotate`, or `--scale` may be given at a time. When `--copies`
# is given, `--shift` or `--rotate` defines the per-copy increment (`--scale` is not
# allowed); otherwise the transform is applied once to the whole mesh.
#
# @section thincurr_mesh_tool_opts Script Options
# Script options for `modify` workflow:
#
#```shell
#usage: OFT_ThinCurr_mesh_tool modify [-h] --in_file IN_FILE [--out_file OUT_FILE] [--remove_regions REMOVE_REGIONS [REMOVE_REGIONS ...]] [--shift X Y Z |
#                                        --rotate AXIS ANGLE | --scale SX SY SZ] [--rotate_center X Y Z] [--copies COPIES] [--persist_regions]
#                                        [--eta_surf ETA_SURF [ETA_SURF ...]] [--eta_vol ETA_VOL [ETA_VOL ...]] [--thickness THICKNESS [THICKNESS ...]]
#                                        [--eta_from_xml ETA_FROM_XML] [--coils_from_xml COILS_FROM_XML] [--circular_coils]
#                                        [--jumpers IDX [IDX ...] | --jumper_range N [N ...]]
#
#options:
#  -h, --help            show this help message and exit
#  --in_file IN_FILE     Input mesh file
#  --out_file OUT_FILE   Output mesh file
#  --remove_regions REMOVE_REGIONS [REMOVE_REGIONS ...]
#                        Region indices to remove
#  --shift X Y Z         Translation [X Y Z]. Applied once to the whole mesh, or as the per-copy increment when --copies is given
#  --rotate AXIS ANGLE   Rotation of ANGLE degrees about AXIS (x|y|z). Applied once to the whole mesh, or as the per-copy increment when --copies is given
#  --scale SX SY SZ      Scale factors along X, Y, Z about the origin. Cannot be combined with --copies
#  --rotate_center X Y Z
#                        Center of rotation (default: origin)
#  --copies COPIES       Add this many transformed copies, not counting the original (which is always kept), applying --shift or --rotate incrementally to each
#                        (requires --shift or --rotate; not valid with --scale)
#  --persist_regions     Keep the original region IDs on every copy instead of offsetting them so each copy is distinct (default: offset so each copy gets its own
#                        distinct regions)
#  --eta_surf ETA_SURF [ETA_SURF ...]
#                        Surface resistivity per region (one value, or one per region); thickness is optional
#  --eta_vol ETA_VOL [ETA_VOL ...]
#                        Volumetric resistivity per region (one value, or one per region); requires --thickness
#  --thickness THICKNESS [THICKNESS ...]
#                        Region thickness (one value, or one per region)
#  --eta_from_xml ETA_FROM_XML
#                        Read eta/eta_surf, eta_vol, and thickness from an <oft><thincurr> XML file instead of the flags above
#  --coils_from_xml COILS_FROM_XML
#                        Read coil sets from an <oft><thincurr> XML file and add to the output mesh
#  --circular_coils      Convert coils given as points that form circles about the Z axis to circular coils (exact couplings in ThinCurr)
#  --jumpers IDX [IDX ...]
#                        Nodeset indices to treat as jumpers instead of holes (0-based; negative indices count from the end). All other nodesets are holes
#  --jumper_range N [N ...]
#                        Range of nodeset indices to treat as jumpers, given as START [STOP] with Python slice semantics [START:STOP) (0-based; negative allowed;
#                        omit STOP to run to the end). Use '0' to mark every nodeset as a jumper
#```
#
# Script options for `combine` workflow:
#
#```shell
#usage: OFT_ThinCurr_mesh_tool combine [-h] --in_files IN_FILES [IN_FILES ...] [--out_file OUT_FILE] [--merge_regions] [--merge_points]
#                                       [--stitch] [--stitch_tol STITCH_TOL] [--close_gaps TOL] [--stitch_keep IDX]
#                                       [--no_stitch_regions REG [REG ...]] [--merge_tol MERGE_TOL]
#
#options:
#  -h, --help            show this help message and exit
#  --in_files IN_FILES [IN_FILES ...]
#                        Input mesh files (two or more)
#  --out_file OUT_FILE   Output mesh file
#  --merge_regions       Merge identical region IDs across inputs instead of keeping them distinct (default: keep distinct)
#  --merge_points        Merge coincident points, joining meshes that share edges (holes and closures are dropped; run OFT_ThinCurr_holes on
#                        the result)
#  --stitch              Make shared edges conforming before merging points, for meshes whose vertices do not line up along them,
#                        including closed edges of one mesh lying across the surface of another (T connections) (implies
#                        --merge_points)
#  --stitch_tol STITCH_TOL
#                        Seam matching tolerance for --stitch, relative to the local edge length (default: 0.1)
#  --close_gaps TOL      Close gaps up to TOL between the inputs' edges by extending them to where the surfaces meet, then stitch
#                        (implies --stitch)
#  --stitch_keep IDX     Index (0-based) of the input file whose seam vertices are kept unchanged by --stitch (default: new seam
#                        vertices with a resolution between the inputs')
#  --no_stitch_regions REG [REG ...]
#                        Regions (numbered as in the combined mesh) whose edges are never stitched, moved by --close_gaps or merged,
#                        e.g. sheets that must stay insulated from the others
#  --merge_tol MERGE_TOL
#                        Distance below which points are merged with --merge_points (default: 1E-8 times the bounding-box diagonal)
#```