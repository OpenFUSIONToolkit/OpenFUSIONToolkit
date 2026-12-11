#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
'''! Python cli for GMSH to native Open FUSION Toolkit mesh conversion

See @ref convert_gmsh

@authors Chris Hansen
@date July 2026
@ingroup doxy_oft_python
'''
import os
import numpy as np
from .meshing import write_native_mesh

ed_map_tri = np.array([
    [0,1],
    [1,2],
    [2,0]
])

## Quadratic tetrahedron edge ordering used by the MEDIT (`.mesh`) format
ed_map_tet_medit = np.array([
    [0,1],
    [1,2],
    [0,2],
    [0,3],
    [1,3],
    [2,3]
])

## Quadratic tetrahedron edge ordering used by the GMSH (`.msh`) formats
ed_map_tet_msh = np.array([
    [0,1],
    [1,2],
    [0,2],
    [0,3],
    [2,3],
    [1,3]
])

## Number of nodes for the supported GMSH cell types (3-node and 6-node triangles, 4-node and 10-node tetrahedra)
msh_elem_nnodes = {2: 3, 9: 6, 4: 4, 11: 10}


def check_tag_line(fid, tag):
    '''! Read the next line and check that it matches the expected GMSH section tag

    @param fid Open file handle
    @param tag Expected section tag (without the leading "$")
    '''
    line = fid.readline().strip()
    tag = "$" + tag
    if line.lower() != tag.lower():
        raise ValueError('Expected line tag "{0}" not found "{1}"'.format(tag,line))
    return line


def read_node_block(fid, end_tag):
    '''! Read a GMSH node block, whose section tag has already been consumed

    @param fid Open file handle
    @param end_tag Section tag terminating the node block (without the leading "$")
    @result Point list [np,3]
    '''
    mesh_np = int(fid.readline())
    mesh_dim = 3
    r = np.zeros((mesh_np,mesh_dim))
    for i in range(mesh_np):
        line_split = fid.readline().split()
        if int(line_split[0]) != i+1:
            raise ValueError('Unexpected point index {0} (expected {1}), contiguous numbering is required'.format(int(line_split[0]),i+1))
        r[i,:] = [float(val) for val in line_split[1:mesh_dim+1]]
    check_tag_line(fid, end_tag)
    return r


def read_element_block(fid, end_tag, version=1, physical_regions=None, physical_names=None, entity_physicals=None):
    '''! Read a GMSH element block, whose section tag has already been consumed

    Triangles are only used as cells if no tetrahedra are present (surface mesh). Lower dimensional
    elements (eg. lines on a surface mesh) are ignored. Cells written more than once (once for each physical
    group they belong to) are only kept once, see @ref remove_duplicate_cells.

    @param fid Open file handle
    @param end_tag Section tag terminating the element block (without the leading "$")
    @param version Format version (1, 2 or 3)
    @param physical_regions Make each physical group of the cells its own region (True) or place all cells in
    region 1 (False). If `None` (default) all cells are placed in region 1, with a warning if the cells belong to
    physical groups, as physical regions will become the default in the future. If any cell does not belong to a
    physical group all cells are placed in region 1.
    @param physical_names Physical group names keyed by (dimension, tag) (optional)
    @param entity_physicals Physical tags of each geometric entity keyed by (dimension, tag), used by version 3
    @result Cell list, region list, number of linear points per cell, and region names (or `None`)
    '''
    mesh_nelems = int(fid.readline())
    lf = []
    lc = []
    lf_reg = []
    lc_reg = []
    for i in range(mesh_nelems):
        line_vals = [int(val) for val in fid.readline().split()]
        elem_type = line_vals[1]
        if elem_type in (2,9):
            cell_list, cell_reg = lf, lf_reg
        elif elem_type in (4,11):
            cell_list, cell_reg = lc, lc_reg
        else: # Lower dimensional or unsupported elements are ignored
            continue
        if version == 1:
            phys_list, nodes = [line_vals[2],], line_vals[5:]
        elif version == 2:
            ntags = line_vals[2]
            phys_list, nodes = [(line_vals[3] if ntags > 0 else 0),], line_vals[3+ntags:]
        else:
            # Element line: number, type, entity, number of data values, data values (nodes)
            nnodes = msh_elem_nnodes[elem_type]
            if line_vals[3] != nnodes:
                raise ValueError("Unsupported element data in MSH version 3 file (partitioned meshes are not supported)")
            nodes = line_vals[4:4+nnodes]
            elem_dim = 2 if elem_type in (2,9) else 3
            phys_list = entity_physicals.get((elem_dim, line_vals[2]), []) if entity_physicals else []
            if len(phys_list) == 0:
                phys_list = [0,]
        # Elements in more than one physical group are stored once per group (duplicates removed below)
        for phys in phys_list:
            cell_list.append(nodes)
            cell_reg.append(phys)
    check_tag_line(fid, end_tag)
    if len(lc) == 0:
        lc = np.array(lf, dtype=np.int32)
        reg = np.array(lf_reg, dtype=np.int32)
        ncp_lin = 3
    else:
        lc = np.array(lc, dtype=np.int32)
        reg = np.array(lc_reg, dtype=np.int32)
        ncp_lin = 4
    cell_dim = ncp_lin-1
    lc, reg = remove_duplicate_cells(lc, reg, ncp_lin, physical_regions is True, cell_dim, physical_names)
    has_groups = np.any(reg > 0)
    if physical_regions is None:
        physical_regions = False
        if has_groups:
            print("  Warning: The cells belong to physical groups, but all cells are placed in region 1.")
            print("           In a future version each physical group will become its own region by default. Use")
            print("           --physical_regions (physical_regions=True) to use physical groups as regions now, or")
            print("           --single_region (physical_regions=False) to keep a single region.")
    if physical_regions and np.any(reg <= 0):
        if has_groups:
            print("  Warning: {0} of {1} cells do not belong to a physical group. Physical groups are ignored and all".format(np.count_nonzero(reg <= 0), reg.shape[0]))
            print("           cells are placed in region 1, so region names and the separation of the mesh into")
            print("           regions (eg. sheets and junctions for ThinCurr) are lost.")
        else:
            print("  Note: No physical groups found for the cells, all cells are placed in region 1")
        physical_regions = False
    reg_names = None
    if physical_regions:
        reg, reg_names = map_physical_regions(reg, cell_dim, physical_names)
    else:
        reg = np.ones((lc.shape[0],), dtype=np.int32)
    return lc, reg, ncp_lin, reg_names


def _physical_group_label(tag, cell_dim, physical_names=None):
    '''! Format a physical group for printing as its tag, followed by its name if available

    @param tag Physical tag
    @param cell_dim Dimension of the physical group
    @param physical_names Physical group names keyed by (dimension, tag) (optional)
    @result Label string
    '''
    name = ""
    if physical_names:
        name = physical_names.get((cell_dim, int(tag)), "")
    if name == "":
        return "{0}".format(tag)
    return "{0} \"{1}\"".format(tag, name)


def remove_duplicate_cells(lc, phys_tags, ncp_lin, physical_regions, cell_dim, physical_names=None):
    '''! Remove duplicate cells, which GMSH writes once for each physical group a cell belongs to

    Cells are compared by their (linear) vertices and only the first copy is kept.

    @param lc Cell list [nc,ncp] (1-based)
    @param phys_tags Physical tag of each cell [nc]
    @param ncp_lin Number of linear points per cell
    @param physical_regions Physical groups will be used as regions, in which case a cell that belongs to more
    than one physical group raises an error as its region is ambiguous
    @param cell_dim Dimension of the cells (2 or 3), used to match physical names
    @param physical_names Physical group names keyed by (dimension, tag) (optional)
    @result Cell list and physical tags without duplicate cells
    '''
    if lc.shape[0] == 0:
        return lc, phys_tags
    cell_keys = np.sort(lc[:,:ncp_lin], axis=1)
    _, first_ind, cell_map = np.unique(cell_keys, axis=0, return_index=True, return_inverse=True)
    if first_ind.shape[0] == lc.shape[0]:
        return lc, phys_tags
    cell_map = np.asarray(cell_map).reshape(-1)
    tag_min = np.full(first_ind.shape, np.iinfo(np.int32).max, dtype=np.int32)
    tag_max = np.full(first_ind.shape, np.iinfo(np.int32).min, dtype=np.int32)
    np.minimum.at(tag_min, cell_map, phys_tags)
    np.maximum.at(tag_max, cell_map, phys_tags)
    conflict = (tag_min != tag_max)
    if physical_regions and np.any(conflict):
        conflict_tags = np.unique(phys_tags[conflict[cell_map]])
        group_list = ", ".join([_physical_group_label(tag, cell_dim, physical_names) for tag in conflict_tags])
        raise ValueError("{0} cells belong to more than one physical group, so their region is ambiguous (physical groups: {1}). "
                         "Remove the overlapping physical groups, or convert without physical regions.".format(np.count_nonzero(conflict), group_list))
    keep = np.sort(first_ind)
    print("  Note: Removed {0} duplicate cells (cells written once for each physical group they belong to)".format(lc.shape[0]-keep.shape[0]))
    return lc[keep], phys_tags[keep]


def map_physical_regions(phys_tags, cell_dim, physical_names=None):
    '''! Map the physical group tags of the cells to contiguous regions

    Each physical group becomes one region, numbered from 1 in order of increasing physical tag. A warning is
    printed if the physical tags are not already contiguous from 1, as the region numbers then differ from them.

    @param phys_tags Physical tag of each cell [nc]
    @param cell_dim Dimension of the cells (2 or 3), used to match physical names
    @param physical_names Physical group names keyed by (dimension, tag) (optional)
    @result Region list [nc] and region names (`None` if no physical names are available)
    '''
    unique_tags, reg = np.unique(phys_tags, return_inverse=True)
    reg = np.asarray(reg, dtype=np.int32).reshape(-1) + 1
    if not np.array_equal(unique_tags, np.arange(1, unique_tags.shape[0]+1)):
        print("  Warning: Physical tags are not numbered contiguously from 1, regions are renumbered (1-{0}) in order".format(unique_tags.shape[0]))
        print("           of physical tag, so region numbers differ from the physical tags (see below)")
    reg_names = None
    if physical_names:
        reg_names = [physical_names.get((cell_dim, int(tag)), "") for tag in unique_tags]
    for i, tag in enumerate(unique_tags):
        print("  Region {0:4d}: physical tag {1}".format(i+1, _physical_group_label(tag, cell_dim, physical_names)))
    if (reg_names is not None) and all(name == "" for name in reg_names):
        reg_names = None
    return reg, reg_names


def read_physical_names(fid):
    '''! Read a GMSH `$PhysicalNames` block, whose section tag has already been consumed

    @param fid Open file handle
    @result Dictionary of physical group names keyed by (dimension, tag)
    '''
    physical_names = {}
    nnames = int(fid.readline())
    for i in range(nnames):
        line = fid.readline().strip()
        line_split = line.split(maxsplit=2)
        try:
            if len(line_split) != 3:
                raise ValueError()
            physical_names[(int(line_split[0]), int(line_split[1]))] = line_split[2].strip().strip('"')
        except ValueError:
            raise ValueError('Invalid $PhysicalNames entry "{0}" (expected: dimension tag "name")'.format(line)) from None
    check_tag_line(fid, "EndPhysicalNames")
    return physical_names


def read_entities_msh3(fid):
    '''! Read the physical tags of each geometric entity from a version 3 `$Entities` block, whose section tag
    has already been consumed

    @param fid Open file handle
    @result Dictionary of physical tag lists keyed by entity (dimension, tag)
    '''
    entity_physicals = {}
    nentities = [int(val) for val in fid.readline().split()] # Number of points, curves, surfaces and volumes
    for dim, nentity in enumerate(nentities):
        for i in range(nentity):
            line_vals = [int(val) for val in fid.readline().split()]
            if dim == 0: # Point: tag, number of physicals, physicals
                nbound = -1
            else: # Curve/Surface/Volume: tag, number of bounding entities, bounding entities, number of physicals, physicals
                nbound = line_vals[1]
            nphys = line_vals[2+nbound]
            entity_physicals[(dim, line_vals[0])] = line_vals[3+nbound:3+nbound+nphys]
    check_tag_line(fid, "EndEntities")
    return entity_physicals


def read_medit(fid):
    fid.readline() # Should be "Dimension"
    mesh_dim = int(fid.readline())
    # Read in vertices
    fid.readline() # Should be "Vertices"
    mesh_np = int(fid.readline())
    r = np.zeros((mesh_np,mesh_dim))
    for i in range(mesh_np):
        line_split = fid.readline().split()
        r[i,:] = [float(val) for val in line_split[:mesh_dim]]
    # Read in edges
    edge_type = fid.readline().strip() # Should be "Edges" or "EdgesP2"
    if edge_type == "Edges":
        nep = 2
        nfp = 3
        ncp = 4
    elif edge_type == "EdgesP2":
        nep = 3
        nfp = 6
        ncp = 10
    else:
        raise ValueError("Invalid edge element type")
    mesh_ne = int(fid.readline())
    le = np.zeros((mesh_np,nep), dtype=np.int32)
    for i in range(mesh_ne):
        line_split = fid.readline().split()
        le[i,:] = [int(val) for val in line_split[:nep]]
    # Read in faces
    fid.readline() # Should be "Triangles" or "TrianglesP2"
    mesh_nf = int(fid.readline())
    lf = np.zeros((mesh_nf,nfp), dtype=np.int32)
    lf_reg = np.zeros((mesh_nf,), dtype=np.int32)
    for i in range(mesh_nf):
        line_split = fid.readline().split()
        lf[i,:] = [int(val) for val in line_split[:nfp]]
        lf_reg[i] = int(line_split[nfp])
    # Read in cells
    line = fid.readline() # Should be "Tetrahedra" or "TetrahedraP2" or "End"
    if line.strip() == "End": # No tets, this is a surface mesh
        ncp_lin = 3
        mesh_nc = mesh_nf
        lc = lf
        reg = lf_reg
    else:
        ncp_lin = 4
        mesh_nc = int(fid.readline())
        lc = np.zeros((mesh_nc,ncp), dtype=np.int32)
        reg = np.zeros((mesh_nc,), dtype=np.int32)
        for i in range(mesh_nc):
            line_split = fid.readline().split()
            lc[i,:] = [int(val) for val in line_split[:ncp]]
            reg[i] = int(line_split[ncp])
        fid.readline() # Should be "End"
    return r, lc, reg, ncp_lin


def read_msh1(fid, physical_regions=None):
    '''! Read a GMSH mesh in the version 1 (`$NOD`/`$ELM`) format

    The leading "$NOD" tag is consumed by @ref read_mesh before this is called. This format does not
    support physical group names.

    @param fid Open file handle
    @param physical_regions Make each physical group its own region (see @ref read_element_block)
    @result Point list, cell list, region list, number of linear points per cell, and region names (`None`)
    '''
    # Read in vertices
    r = read_node_block(fid, "ENDNOD")
    # Read in cells
    check_tag_line(fid, "ELM")
    lc, reg, ncp_lin, reg_names = read_element_block(fid, "ENDELM", 1, physical_regions)
    return r, lc, reg, ncp_lin, reg_names


def read_msh2(fid, physical_regions=None):
    '''! Read a GMSH mesh in the version 2 or 3 (`$Nodes`/`$Elements`) format

    The leading "$MeshFormat" tag is consumed by @ref read_mesh before this is called. Names of physical
    groups are read from the `$PhysicalNames` section if present. For version 3 the physical groups of the
    elements are read from the `$Entities` section.

    @param fid Open file handle
    @param physical_regions Make each physical group its own region (see @ref read_element_block)
    @result Point list, cell list, region list, number of linear points per cell, and region names (or `None`)
    '''
    format_split = fid.readline().split() # Mesh format numbers
    version = int(float(format_split[0]))
    if (version not in (2, 3)) or (int(format_split[1]) != 0):
        raise ValueError('Unsupported GMSH format "{0}", only ASCII versions 1, 2 and 3 are supported'.format(" ".join(format_split)))
    check_tag_line(fid, "EndMeshFormat")
    # Read optional physical group names and entities (skipping other sections) until vertices are found
    physical_names = None
    entity_physicals = None
    while True:
        line = fid.readline()
        if line == "":
            raise ValueError('Expected line tag "$Nodes" not found before end of file')
        line = line.strip()
        if line.lower() == "$nodes":
            break
        elif line.lower() == "$physicalnames":
            physical_names = read_physical_names(fid)
        elif (line.lower() == "$entities") and (version == 3):
            entity_physicals = read_entities_msh3(fid)
        elif line.startswith("$"):
            end_tag = "$End" + line[1:]
            while True:
                skip_line = fid.readline()
                if skip_line == "":
                    raise ValueError('Expected line tag "{0}" not found before end of file'.format(end_tag))
                if skip_line.strip().lower() == end_tag.lower():
                    break
    # Read in vertices
    r = read_node_block(fid, "EndNodes")
    # Read in cells
    check_tag_line(fid, "Elements")
    lc, reg, ncp_lin, reg_names = read_element_block(fid, "EndElements", version, physical_regions, physical_names, entity_physicals)
    return r, lc, reg, ncp_lin, reg_names


def read_mesh(filename, physical_regions=None):
    '''! Read a GMSH (version 1, 2 or 3 `.msh`) or MEDIT (`.mesh`) mesh file

    @param filename Input mesh file
    @param physical_regions Make each physical group its own region (True), or place all cells in region 1
    (False). If `None` (default) all cells are placed in region 1, with a warning if physical groups are defined
    as this will change in the future (GMSH formats only, see @ref read_element_block)
    @result Mesh type, point list, cell list (0-based), region list, high-order information, and region names (or `None`)
    '''
    print()
    print("Reading mesh: {0}".format(filename))
    with open(filename,'r') as fid:
        mesh_format_line = fid.readline().strip()
        if mesh_format_line == '$MeshFormat': # GMSH version 2 or 3 format
            r, lc, reg, ncp_lin, reg_names = read_msh2(fid, physical_regions)
            ed_map_tet = ed_map_tet_msh
        elif mesh_format_line == '$NOD': # GMSH version 1 format
            r, lc, reg, ncp_lin, reg_names = read_msh1(fid, physical_regions)
            ed_map_tet = ed_map_tet_msh
        else: # MEDIT format
            r, lc, reg, ncp_lin = read_medit(fid)
            reg_names = None
            ed_map_tet = ed_map_tet_medit
    #
    mesh_np = r.shape[0]
    mesh_nc = lc.shape[0]
    nReg = reg.max()
    mesh_order = 1
    if lc.shape[1] != ncp_lin:
        mesh_order = 2
    if ncp_lin == 3:
        mesh_dim = 2
        ed_map = ed_map_tri
    elif ncp_lin == 4:
        mesh_dim = 3
        ed_map = ed_map_tet
    # Reindex points and remove unreferenced points
    if mesh_order > 1: # Handle high-order if present
        reindex_flag_ho = np.zeros((mesh_np+1,), dtype=np.int32)
        reindex_flag_ho[lc[:,ncp_lin:].flatten()] = 1
        r_ho = r[reindex_flag_ho[1:] == 1].copy()
        rindexed_pts_ho = np.cumsum(reindex_flag_ho)
    else:
        r_ho = np.zeros((0,3))
    # Handle linear elements
    reindex_flag = np.zeros((mesh_np+1,), dtype=np.int32)
    reindex_flag[lc[:,:ncp_lin].flatten()] = 1
    r_new = r[reindex_flag[1:] == 1]
    rindexed_pts = np.cumsum(reindex_flag)
    lc_new = rindexed_pts[lc[:,:ncp_lin]] - 1 # Convert back to 0-based indexing
    # Build high-order information
    if mesh_order > 1: # Handle high-order if present
        le_ho = np.zeros((r_ho.shape[0],2), dtype=np.int32)
        nce = ed_map.shape[0]
        for i in range(lc.shape[0]):
            for j in range(nce):
                le_ho[rindexed_pts_ho[lc[i,ncp_lin+j]]-1,:] = lc_new[i,ed_map[j,:]]
        ho_info = (r_ho, le_ho, None)
    else:
        ho_info = None
    mesh_type = 'TRI' if mesh_dim == 2 else 'TET'
    if mesh_order == 1:
        mesh_type += '_P1'
    else:
        mesh_type += '_P2'
    print("  Mesh type: {0}".format(mesh_type))
    print("  Dimension: {0}D".format(mesh_dim))
    print("  # of points  = {0} ({1})".format(r_new.shape[0],r_ho.shape[0]))
    print("  # of cells   = {0}".format(mesh_nc))
    print("  # of regions = {0}".format(nReg))
    #
    return mesh_type, r_new, lc_new, reg, ho_info, reg_names


def convert_gmsh_to_native(in_file, out_file=None, physical_regions=None):
    '''! Convert GMSH mesh to native Open FUSION Toolkit mesh

    @param in_file Input mesh file
    @param out_file Output mesh file (optional, default is `in_file` with `.h5` extension)
    @param physical_regions Make each physical group its own region, named after the physical group if
    available (True), or place all cells in region 1 (False). If `None` (default) all cells are placed in
    region 1, with a warning if physical groups are defined, as physical regions will become the default
    '''
    if out_file is None:
        out_file = os.path.splitext(in_file)[0] + ".h5"

    # Read input GMSH file
    mesh_type, r, lc, reg, ho_info, reg_names = read_mesh(in_file, physical_regions)

    # Write output file
    write_native_mesh(out_file, mesh_type.split('_')[0], r, lc, reg, ho_info=ho_info, reg_names=reg_names)


def script_entry():
    '''! Command line interface for GMSH to native Open FUSION Toolkit mesh conversion

    See @ref @convert_gmsh
    '''
    import argparse
    parser = argparse.ArgumentParser()
    parser.description = "Convert a GMSH mesh file to native Open FUSION Toolkit mesh format"
    parser.add_argument("--in_file", type=str, required=True, help="Input mesh file")
    parser.add_argument("--out_file", type=str, default=None, help="Ouput mesh file")
    region_group = parser.add_mutually_exclusive_group()
    region_group.add_argument("--physical_regions", dest="physical_regions", action="store_true", default=None,
                              help="Make each physical group its own region (future default)")
    region_group.add_argument("--single_region", dest="physical_regions", action="store_false",
                              help="Place all cells in region 1 (current default)")
    options = parser.parse_args()

    convert_gmsh_to_native(options.in_file, options.out_file, physical_regions=options.physical_regions)


## @page convert_gmsh `OFT_convert_gmsh`: GMSH to native Open FUSION Toolkit mesh conversion
#
# @section convert_gmsh_desc Description and options
# This script converts a GMSH mesh file (MSH versions 1, 2 and 3, ASCII only, or MEDIT) to native Open FUSION
# Toolkit mesh format.
#
#```shell
# usage: OFT_convert_gmsh [-h] --in_file IN_FILE [--out_file OUT_FILE] [--physical_regions | --single_region]
#
# Convert a GMSH mesh file to native Open FUSION Toolkit mesh format
#
# options:
#   -h, --help           show this help message and exit
#   --in_file IN_FILE    Input mesh file
#   --out_file OUT_FILE  Ouput mesh file
#   --physical_regions   Make each physical group its own region (future default)
#   --single_region      Place all cells in region 1 (current default)
#```
#
# @section convert_gmsh_regions Regions from physical groups
# With `--physical_regions` each physical group of the cells (physical surfaces for a surface mesh, physical
# volumes for a volume mesh) becomes its own region, which is needed for example to define the sheets of a ThinCurr
# mesh with junctions. Regions are numbered contiguously from 1 in order of increasing physical tag, so if the physical
# tags are not already numbered 1, 2, ... the region numbers differ from them (a warning is printed, along with the
# region number of each physical group). If the file defines names for the physical groups (`$PhysicalNames`) they are
# stored as the region names. Physical groups of lower dimensional elements (eg. curves on a surface mesh) are ignored.
#
# By default all cells are placed in region 1. If the cells belong to physical groups a warning is printed, as
# `--physical_regions` will become the default in a future version. Use `--single_region` to keep a single region
# without the warning.
#
# If some cells do not belong to a physical group, all cells are placed in region 1 (with a warning). GMSH writes a
# cell once for each physical group it belongs to, so these copies are removed. With `--physical_regions` a cell in
# more than one physical group is an error, as its region would be ambiguous.
