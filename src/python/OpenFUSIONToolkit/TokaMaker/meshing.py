#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
'''! TokaMaker utilities for mesh generation and manipulation

@authors Chris Hansen
@date May 2023
@ingroup doxy_oft_python
'''
import json
import numpy
import h5py
from .._interface import *
from ..util import oft_warning, run_shell_command

## @cond
class triangle_struct(c_struct):
    r'''! Triangle library I/O structure
    '''
    _fields_ = [
        ("pointlist", c_double_ptr),
        ("pointattributelist", c_double_ptr),
        ("pointmarkerlist", c_int_ptr),
        ("numberofpoints", c_int),
        ("numberofpointattributes", c_int),
        ("trianglelist", c_int_ptr),
        ("triangleattributelist", c_double_ptr),
        ("trianglearealist", c_double_ptr),
        ("neighborlist", c_int_ptr),
        ("numberoftriangles", c_int),
        ("numberofcorners", c_int),
        ("numberoftriangleattributes", c_int),
        ("segmentlist", c_int_ptr),
        ("segmentmarkerlist", c_int_ptr),
        ("numberofsegments", c_int),
        ("holelist", c_double_ptr),
        ("numberofholes", c_int),
        ("regionlist", c_double_ptr),
        ("numberofregions", c_int),
        ("edgelist", c_int_ptr),
        ("edgemarkerlist", c_int_ptr),
        ("normlist", c_double_ptr),
        ("numberofedges", c_int)
    ]

oft_triangulate = ctypes_subroutine(oft_triangle_lib.triangulate,
    [c_char_p, ctypes.POINTER(triangle_struct), ctypes.POINTER(triangle_struct), ctypes.POINTER(triangle_struct)], c_int)
## @endcond

def run_triangle(alpha,switches='pqaAzQ'):
    # # Old version using Python "triangle" package
    # try:
    #     import triangle as tr
    # except ImportError:
    #     print('Meshing requires "triangle" python library')
    #     return None
    # return tr.triangulate(alpha,'pqaA')

    # New version using internal interface
    in_struct = triangle_struct()
    point_list = numpy.ascontiguousarray(alpha['vertices'], dtype=numpy.float64)
    in_struct.pointlist = point_list.ctypes.data_as(c_double_ptr)
    in_struct.numberofpoints = point_list.shape[0]
    segments = numpy.ascontiguousarray(alpha['segments'], dtype=numpy.int32)
    in_struct.segmentlist = segments.ctypes.data_as(c_int_ptr)
    in_struct.numberofsegments = segments.shape[0]
    regions = numpy.ascontiguousarray(alpha['regions'], dtype=numpy.float64)
    in_struct.regionlist = regions.ctypes.data_as(c_double_ptr)
    in_struct.numberofregions = regions.shape[0]
    out_struct = triangle_struct()
    vor_struct = triangle_struct()
    setting_string = c_char_p(switches.encode())
    errval = oft_triangulate(setting_string, ctypes.byref(in_struct), ctypes.byref(out_struct), ctypes.byref(vor_struct))
    if errval != 0:
        raise ValueError("Meshing failed!")
    vertices = numpy.ctypeslib.as_array(out_struct.pointlist,shape=(out_struct.numberofpoints,2))
    triangles = numpy.ctypeslib.as_array(out_struct.trianglelist,shape=(out_struct.numberoftriangles,3))
    result = {'vertices': vertices, 'triangles': triangles}
    if out_struct.numberoftriangleattributes > 0:
        result['triangle_attributes'] = numpy.ctypeslib.as_array(out_struct.triangleattributelist,shape=(out_struct.numberoftriangles,))
    if 'n' in switches:
        result['neighbors'] = numpy.ctypeslib.as_array(out_struct.neighborlist,shape=(out_struct.numberoftriangles,3))
    if 'p' in switches:
        result['segments'] = numpy.ctypeslib.as_array(out_struct.segmentlist,shape=(out_struct.numberofsegments,2))
    return result


def run_cubit(cubit_path):
    '''! Run Cubit to generate 2D mesh

    @param region_list List of @ref oftpy.Region objects that define mesh
    @result `r[np,2]` Mesh vertices, `lc[nc,3]` Cell list, `reg[nc]` Region IDs
    '''
    jou_template = """#!python
cubit.cmd('reset')
cubit.cmd('undo off')
import json
import numpy as np

with open('tMaker_cubit.json','r') as fid:
    mesh_dict = json.load(fid)
mesh_geom = mesh_dict['regions']

pts_offset = 0
reg_pts = []
for i,  region in enumerate(mesh_geom):
    pts_tmp = 0
    for j,  pt in enumerate(region['points']):
        cubit.cmd("create vertex location {0} {1} 0.0".format(pt[0],pt[1]))
        pts_tmp += 1
    reg_segments = []
    for j,  segment in enumerate(region['segments']):
        reg_segments.append([pts_offset+1+vertex for vertex in segment])
    reg_pts.append(reg_segments)
    pts_offset += pts_tmp

ed_offset = 0
reg_ed = []
for i,  pts in enumerate(reg_pts):
    for j, segment in enumerate(pts):
        if len(segment) > 2:
            cubit.cmd("create Curve spline vertex {0} delete".format(' '.join([str(vertex) for vertex in segment])))
        else:
            cubit.cmd("create Curve polyline vertex {0} {1}".format(*segment))
    reg_ed.append([ed_offset+1,ed_offset+len(pts)])
    ed_offset += len(pts)

surf_pts = []
for i,  eds in enumerate(reg_ed):
    cubit.cmd("create surface curve {0} to {1}".format(*eds))
    surf_last = cubit.surface(cubit.get_last_id("surface"))
    U_range = surf_last.get_param_range_U()
    V_range = surf_last.get_param_range_V()
    surf_corners = []
    for U_ratio in (0.025,0.975):
        U_tmp = U_range[0]*U_ratio + U_range[1]*(1.0-U_ratio)
        for V_ratio in (0.025,0.975):
            V_tmp = V_range[0]*V_ratio + V_range[1]*(1.0-V_ratio)
            surf_corners.append(surf_last.position_from_u_v(U_tmp,V_tmp))
    surf_pts.append(np.asarray(surf_corners))
    # surf_pts.append(np.asarray(surf_last.position_from_u_v(0.0,0.0)))

cubit.cmd('imprint all')
cubit.cmd('merge all')

cubit.cmd("set trimesher coarse off")
cubit.cmd("set trimesher geometry sizing off")
cubit.cmd('set trimesher surface gradation {0}'.format(mesh_dict['tri_gradation']))
cubit.cmd("surface all scheme trimesh")


cubit.cmd("set duplicate block elements off")
nblocks = 0
matches = [-1 for _ in cubit.get_entities( "surface" )]
for sid in cubit.get_entities( "surface" ):
    surf_test = cubit.surface(sid)
    nmax = 0
    imax = -1
    for i, surf_corners in enumerate(surf_pts):
        ncount = 0
        for surf_pt in surf_corners:
            proj_pt = np.asarray(surf_test.closest_point_trimmed(surf_pt))
            if np.linalg.norm(proj_pt-surf_pt) < 1.E-10:
                ncount += 1
        if ncount > nmax:
            nmax = ncount
            imax = i
    if imax < 0:
        raise ValueError('No matches')
    if matches[imax] != -1:
        raise ValueError('Multiple matches')
    matches[imax] = sid
    cubit.cmd("surface {0} size {1}".format(sid,mesh_geom[imax]['dx_vol']))
    cubit.cmd("block {0} add surface {1}".format(mesh_geom[imax]['id'],sid))

cubit.cmd("mesh surface all")

cubit.cmd("set large exodus file on")
cubit.cmd('export Genesis "tMaker_cubit.g" overwrite block all')
"""
    # Generate mesh using Cubit with standardized script
    print('Generating mesh with Cubit:')
    oft_warning("CUBIT python wrapper is experimental, please use with care and report bugs.")
    with open('tMaker_cubit.jou', 'w+') as jou_file:
        jou_file.write(jou_template)
    try:
        os.remove('tMaker_cubit.g')
    except FileNotFoundError:
        pass
    result, _ = run_shell_command(cubit_path + ' -nographics -nojournal -input tMaker_cubit.jou', timeout=60)
    result_lines = result.splitlines()
    if not os.path.isfile('tMaker_cubit.g'):
        nlines = min(10,len(result_lines))
        print('\n'.join(result_lines[-nlines:]))
        raise RuntimeError('Cubit grid generation failed')
    info = False
    for line in result_lines:
        if line.lower().find('executive exodus summary') >= 0:
            info = True
        if info:
            print('    '+line)
            if line.strip() == '':
                info = False
    # Convert to native mesh format
    print('Converting mesh to native format:')
    try:
        os.remove('tMaker_cubit.h5')
    except FileNotFoundError:
        pass
    from .._cubit_cli import convert_cubit_to_native
    convert_cubit_to_native('tMaker_cubit.g')
    # Read mesh from file
    with h5py.File('tMaker_cubit.h5','r') as h5_file:
        r = numpy.asarray(h5_file['mesh']['R'])
        lc = numpy.asarray(h5_file['mesh']['LC'])-1
        reg = numpy.asarray(h5_file['mesh']['REG'])
    return r, lc, reg


class gs_Domain:
    '''! Grad-Sharvanov domain definitions for TokaMaker with Triangle library meshing'''
    def __init__(self,rextent=None,zextents=(None,None),rpad=1.2,zpad=(1.2,1.2),json_filename=None):
        '''! Create a new Grad-Shafranov domain

        @param region_list List of @ref oftpy.Region objects that define mesh
        @param merge_thresh Distance threshold for merging nearby points
        '''
        self._r = None
        self._lc = None
        self._reg = None
        if json_filename is not None:
            with open(json_filename, 'r') as fid:
                input_dict = json.load(fid)
            self.rextent = input_dict['rextent']
            self.zextents = input_dict['zextents']
            self.rpad = input_dict['rpad']
            self.zpad = input_dict['zpad']
            self.rmax = input_dict['rmax']
            self.zmin = input_dict['zmin']
            self.zmax = input_dict['zmax']
            self.boundary_reg = input_dict['boundary_reg']
            self.reg_type_counts = input_dict['reg_type_counts']
            self.region_info = input_dict['region_info']
            self.regions = []
            for region in input_dict['regions']:
                self.regions.append(Region(None,load_dict=region))
            self._extra_reg_defs = input_dict.get('extra_reg_defs', [])
        else:
            self.rextent = rextent
            self.zextents = list(zextents)
            self.rpad = None
            if self.rextent is None:
                self.rpad = rpad
            self.zpad = [None,None]
            if self.zextents[0] is None:
                self.zpad[0] = zpad[0]
            if self.zextents[1] is None:
                self.zpad[1] = zpad[1]
            self.rmax = 0.0
            self.zmin = 0.0
            self.zmax = 0.0
            self.boundary_reg = None
            self.regions = []
            self.reg_type_counts = {
                'plasma': 0,
                'vacuum': 0,
                'boundary': 0,
                'conductor': 0,
                'coil': 0,
            }
            self.region_info = {}
            self._extra_reg_defs = []

    def define_region(self,name,dx,reg_type,eta=None,noncontinuous=None,nTurns=None,coil_set=None,allow_xpoints=False,inner_limiter=False):
        '''! Define a new region and its properties (geometry is given in a separate call)

        @param name Name of region
        @param dx Target mesh size for region
        @param reg_type Type of region ("plasma", "vacuum", "boundary", "conductor", or "coil")
        @param eta Resistivity for "conductor" regions (raises error if region is other type)
        @param nTurns Number of turns for "coil" regions (raises error if region is other type)
        @param allow_xpoints Allow X-points in this region (for non-plasma regions only)
        @param inner_limiter This region forms the inner limiter (valid for non-plasma regions in Dipole mode only)
        '''
        if (dx is None) or (dx < 0.0):
            raise ValueError('"dx" must have a non-negative value')
        name = name.upper()
        if name[0] == '#':
            raise ValueError('Invalid value for "name", cannot start with "#"')
        if (name in self.region_info):
            raise KeyError('Region already exists!')
        next_id = -1
        if reg_type == 'plasma':
            next_id = 1
            allow_xpoints = True
        elif reg_type == 'vacuum':
            pass
        elif reg_type == 'boundary':
            self.boundary_reg = name
        elif reg_type in ('conductor', 'coil'):
            pass
        else:
            raise ValueError("Unknown region type")
        if next_id < 0:
            next_id = len(self.region_info) - self.reg_type_counts['plasma'] + 2
        self.reg_type_counts[reg_type] += 1
        self.region_info[name] = {
            'id': next_id,
            'dx': dx,
            'count': 0,
            'type': reg_type,
            'allow_xpoints': allow_xpoints
        }
        if inner_limiter:
            if reg_type == 'plasma':
                raise ValueError('The plasma region cannot be used as the inner limiter')
            else:
                self.region_info[name]['inner_limiter'] = inner_limiter
        if eta is not None:
            if reg_type != 'conductor':
                raise ValueError('Resistivity specification only valid for "conductor" regions')
            else:
                self.region_info[name]['eta'] = eta
        else:
            if reg_type == 'conductor':
                raise ValueError('Resistivity not specified for "conductor" region')
        if noncontinuous is not None:
            if reg_type != 'conductor':
                raise ValueError('Non-contiguous specification only valid for "conductor" regions')
            else:
                self.region_info[name]['noncontinuous'] = noncontinuous
        if nTurns is not None:
            if reg_type != 'coil':
                raise ValueError('"nTurns" specification only valid for "coil" regions')
            else:
                self.region_info[name]['nturns'] = nTurns
        if coil_set is not None:
            if reg_type != 'coil':
                raise ValueError('"coil_set" specification only valid for "coil" regions')
            else:
                if coil_set[0] == '#':
                    raise ValueError('Invalid value for "coil_set", cannot start with "#"')
                self.region_info[name]['coil_set'] = coil_set


    def add_annulus(self,inner_countour,inner_name,outer_contour,annulus_name,parent_name=None,angle_tol=30.0,sliver_tol=120.0,small_thresh=None):
        '''! Add annular geometry defining region boundaries to the mesh

        @param inner_contour Curve defining inner boundary
        @param inner_name Name of region enclosed by the inner boundary
        @param outer_contour Curve defining outer boundary
        @param annulus_name Name of annular region between inner and outer boundaries
        @param parent_name Name of region beyond the outer boundary
        @param angle_tol Corner tolerance used when resampling curve at desired resolution
        @param sliver_tol Tolerance used for "sliver" region warnings
        @param small_thresh Tolerance used for "small" curve warnings (default: dx/2)
        '''
        inner_countour = numpy.array(inner_countour)
        outer_contour = numpy.array(outer_contour)
        inner_name = inner_name.upper()
        annulus_name = annulus_name.upper()
        inner_reg = self.region_info.get(inner_name, None)
        annulus_reg = self.region_info.get(annulus_name, None)
        if inner_reg is None:
            raise KeyError('Region "{0}" not defined'.format(inner_name))
        else:
            inner_dx = inner_reg.get('dx', None)
            inner_dx_curve = inner_dx
            if inner_dx is None:
                raise ValueError('Resolution for region "{0}" not defined'.format(inner_name))
            if inner_countour[:,0].min() < 0.0:
                raise ValueError('Negative radial value detected in "inner_countour"')
        if annulus_reg is None:
            raise KeyError('Region "{0}" not defined'.format(annulus_name))
        else:
            annulus_dx = annulus_reg.get('dx', None)
            outer_dx_curve = annulus_dx
            if annulus_dx is None:
                raise ValueError('Resolution for region "{0}" not defined'.format(annulus_name))
            else:
                inner_dx_curve = min(inner_dx_curve,annulus_dx)
            if outer_contour[:,0].min() < 0.0:
                raise ValueError('Negative radial value detected in "outer_contour"')
        if parent_name is not None:
            parent_name = parent_name.upper()
            parent_reg = self.region_info.get(parent_name, None)
            if parent_reg is None:
                raise KeyError('Region "{0}" not defined'.format(parent_name))
            else:
                parent_dx = parent_reg.get('dx', None)
                if parent_dx is None:
                    raise ValueError('Resolution for region "{0}" not defined'.format(parent_name))
                else:
                    outer_dx_curve = min(outer_dx_curve,parent_dx)
        # Add inner region
        maxes = inner_countour.max(axis=0)
        self.rmax = max(self.rmax,maxes[0])
        self.zmax = max(self.zmax,maxes[1])
        self.zmin = min(self.zmin,inner_countour[:,1].min())
        self.regions.append(Region(inner_countour,inner_dx,inner_dx_curve,angle_tol,sliver_tol,small_thresh,inner_reg["id"]))
        inner_reg["count"] += 1
        # Add outer region
        maxes = outer_contour.max(axis=0)
        self.rmax = max(self.rmax,maxes[0])
        self.zmax = max(self.zmax,maxes[1])
        self.zmin = min(self.zmin,outer_contour[:,1].min())
        self.regions.append(Region(outer_contour,annulus_dx,outer_dx_curve,angle_tol,sliver_tol,small_thresh,annulus_reg["id"]))
        annulus_reg["count"] += 1

    def add_polygon(self,contour,name,parent_name=None,angle_tol=30.0,sliver_tol=120.0,small_thresh=None):
        '''! Add polygon geometry defining region boundaries to the mesh

        @param contour Curve defining polygon
        @param name Name of region enclosed by the polygon
        @param parent_name Name of region outside the polygon
        @param angle_tol Corner tolerance used when resampling curve at desired resolution
        @param sliver_tol Tolerance used for "sliver" region warnings
        @param small_thresh Tolerance used for "small" curve warnings (default: dx/2)
        '''
        contour = numpy.array(contour)
        name = name.upper()
        reg = self.region_info.get(name, None)
        if reg is None:
            raise KeyError('Region "{0}" not defined'.format(name))
        else:
            dx = reg.get('dx', None)
            dx_curve = dx
            if dx is None:
                raise ValueError('Resolution for region "{0}" not defined'.format(name))
            if contour[:,0].min() < 0.0:
                raise ValueError('Negative radial value detected in "inner_countour"')
        if parent_name is not None:
            parent_name = parent_name.upper()
            parent_reg = self.region_info.get(parent_name, None)
            if parent_reg is None:
                raise KeyError('Region "{0}" not defined'.format(parent_name))
            else:
                parent_dx = parent_reg.get('dx', None)
                if parent_dx is None:
                    raise ValueError('Resolution for region "{0}" not defined'.format(parent_name))
                else:
                    dx_curve = min(dx,parent_dx)
        # Add region
        maxes = contour.max(axis=0)
        self.rmax = max(self.rmax,maxes[0])
        self.zmax = max(self.zmax,maxes[1])
        self.zmin = min(self.zmin,contour[:,1].min())
        self.regions.append(Region(contour,dx,dx_curve,angle_tol,sliver_tol,small_thresh,reg["id"]))
        reg["count"] += 1

    def add_rectangle(self,rc,zc,w,h,name,parent_name=None, rot=None):
        '''! Add rectangular geometry defining region boundaries to the mesh

        @param rc Radial center of rectangle
        @param zc Vertical center of rectangle
        @param w Width of rectangle (radial direction)
        @param h Height of the rectangle (vertical direction)
        @param name Name of region enclosed by the polygon
        @param parent_name Name of region outside the polygon
        @param rot Rotation of rectangle (degrees)
        '''
        contour = numpy.asarray([
            [-w/2.0, -h/2.0],
            [+w/2.0, -h/2.0],
            [+w/2.0, +h/2.0],
            [-w/2.0, +h/2.0]
        ])

        if rot is not None:
            rot = numpy.deg2rad(rot)
            rotmat = numpy.asarray([numpy.cos(rot), -numpy.sin(rot), numpy.sin(rot), numpy.cos(rot)]).reshape((2,2))

            contour = numpy.dot(contour,rotmat.T)

        contour[:,0] += rc
        contour[:,1] += zc

        self.add_polygon(contour,name,parent_name)

    def add_enclosed(self,in_point,name):
        name = name.upper()
        reg = self.region_info.get(name, None)
        if reg is None:
            raise KeyError('Region "{0}" not defined'.format(name))
        else:
            dx = reg['dx']
            id = reg['id']
            self._extra_reg_defs.append([in_point[0], in_point[1], id, dx*dx/2.0])
            reg["count"] += 1

    def get_coils(self):
        '''! Get dictionary describing coil regions in domain

        @result Dictionary of coil regions and attributes
        '''
        coil_list = {}
        coil_id = 0
        for key in self.region_info:
            if self.region_info[key]['type'] == 'coil':
                coil_list[key] = {
                    'reg_id': self.region_info[key]['id'],
                    'coil_id': coil_id,
                    'nturns': self.region_info[key].get('nturns',1),
                    'coil_set': self.region_info[key].get('coil_set',key),
                    'allow_xpoints': self.region_info[key].get('allow_xpoints',False)
                }
                coil_id += 1
        return coil_list

    def get_conductors(self):
        '''! Get dictionary describing conducting regions in domain

        @result Dictionary of conducting regions and attributes
        '''
        cond_list = {}
        cond_id = 0
        vac_id = 0
        for key in self.region_info:
            if self.region_info[key]['type'] == 'conductor':
                cond_list[key] = {
                    'reg_id': self.region_info[key]['id'],
                    'cond_id': cond_id,
                    'eta': self.region_info[key]['eta'],
                    'noncontinuous': self.region_info[key].get('noncontinuous',False),
                    'allow_xpoints': self.region_info[key].get('allow_xpoints',False)
                }
                if 'inner_limiter' in self.region_info[key]:
                    cond_list[key]['inner_limiter'] = self.region_info[key]['inner_limiter']
                cond_id += 1
            elif self.region_info[key]['type'] in ('vacuum','boundary'):
                cond_list[key] = {
                    'reg_id': self.region_info[key]['id'],
                    'vac_id': vac_id,
                    'allow_xpoints': self.region_info[key].get('allow_xpoints',False)
                }
                if 'inner_limiter' in self.region_info[key]:
                    cond_list[key]['inner_limiter'] = self.region_info[key]['inner_limiter']
                vac_id += 1
        return cond_list

    def _get_boundary_contour(self,merge_thresh):
        '''! Get the contour of the automatically generated boundary region

        The contour is the rectangle [0,rextent] x [zextents[0],zextents[1]], with an extra point wherever
        another region has a point on one of its edges (eg. where the plasma meets the axis, R = 0). This way
        any region edge that lies along the rectangle shares its end points with it and is merged when meshing.

        @param merge_thresh Distance threshold for treating points as on an edge and as distinct from each other
        @result Contour points, counter-clockwise from (0,zextents[0]) [n,2]
        '''
        corners = numpy.asarray([
            [0.0,          self.zextents[0]],
            [self.rextent, self.zextents[0]],
            [self.rextent, self.zextents[1]],
            [0.0,          self.zextents[1]]
        ])
        contour = []
        for i in range(4):
            start = corners[i,:]
            end = corners[(i+1) % 4,:]
            length = numpy.linalg.norm(end-start)
            that = (end-start)/length
            edge_pts = []
            for region in self.regions:
                for pt in region._points:
                    dist_along = numpy.dot(pt-start,that)
                    dist_normal = abs(that[0]*(pt[1]-start[1]) - that[1]*(pt[0]-start[0]))
                    if (dist_normal < merge_thresh) and (dist_along > merge_thresh) and (dist_along < length-merge_thresh):
                        edge_pts.append([dist_along, pt[0], pt[1]])
            edge_pts.sort()
            contour.append([start[0], start[1]])
            last_kept = None
            for edge_pt in edge_pts:
                if (last_kept is None) or (edge_pt[0]-last_kept > merge_thresh):
                    contour.append(edge_pt[1:])
                    last_kept = edge_pt[0]
        return numpy.asarray(contour)

    def build_mesh(self,debug=False,merge_thresh=1.E-4,require_boundary=True,setup_only=False,cubit_path=None,cubit_gradation=1.05):
        '''! Build mesh for specified domains

        @result Meshed representation (pts[np,2], tris[nc,3], regions[nc])
        '''
        # Check for single plasma region
        if self.reg_type_counts['plasma'] == 0:
            raise ValueError('No plasma region specified')
        else:
            # Make sure a boundary exists if we have regions other than plasma
            if ((self.reg_type_counts['vacuum'] > 0) or (self.reg_type_counts['coil'] > 0) or (self.reg_type_counts['conductor'] > 0)) and require_boundary:
                if self.boundary_reg is None:
                    raise ValueError('No boundary region specified')
                if self.region_info[self.boundary_reg].get('count',0) == 0:
                    # Check or set extents
                    if self.rextent is None:
                        self.rextent = self.rpad*self.rmax
                    else:
                        if self.rmax > self.rextent:
                            raise ValueError('User specified "rextent" does not enclose all regions')
                    if self.zextents[0] is None:
                        self.zextents[0] = self.zpad[0]*self.zmin
                    else:
                        if self.zmin < self.zextents[0]:
                            raise ValueError('User specified "zextents[0]" does not enclose all regions')
                    if self.zextents[1] is None:
                        self.zextents[1] = self.zpad[1]*self.zmax
                    else:
                        if self.zmax > self.zextents[1]:
                            raise ValueError('User specified "zextents[1]" does not enclose all regions')
                    # Create boundary region
                    vac_dx = self.region_info[self.boundary_reg]['dx']
                    if vac_dx is None:
                        raise ValueError('Resolution for region "vacuum" not defined')
                    vac_contour = self._get_boundary_contour(merge_thresh)
                    nvac = vac_contour.shape[0]
                    self.regions.append(Region(None,load_dict={
                        'points': vac_contour,
                        'segments': [[i, (i+1) % nvac] for i in range(nvac)],
                        'id': self.region_info[self.boundary_reg]['id'],
                        'dx_curve': vac_dx,
                        'dx_vol': vac_dx
                    }))
                    self.region_info[self.boundary_reg]['count'] += 1
        # Check for undefined regions
        for key in self.region_info:
            if self.region_info[key]['count'] == 0:
                raise KeyError('Region "{0}" defined but never created'.format(key))
        # Re-index regions
        reg_reorder = [-1 for _ in self.region_info]
        reg_reorder[0] = 1
        reg_id = 1
        for reg_type in ('boundary', 'vacuum','conductor','coil'):
            for key in self.region_info:
                if self.region_info[key]['type'] == reg_type:
                    reg_id += 1
                    reg_reorder[self.region_info[key]['id']-1] = reg_id
                    self.region_info[key]['id'] = reg_id
        for region in self.regions:
            region._id = reg_reorder[region._id-1]
        for point_def in self._extra_reg_defs:
            point_def[2] = reg_reorder[point_def[2]-1]
        # Generate mesh
        if cubit_path is not None:
            regions_full = []
            for region in self.regions:
                json_tmp = region.get_json()
                for field in json_tmp:
                    try:
                        json_tmp[field] = json_tmp[field].tolist()
                    except:
                        pass
                regions_full.append(json_tmp)
            with open('tMaker_cubit.json', 'w') as json_file:
                json.dump({'regions': regions_full, 'tri_gradation': cubit_gradation}, json_file)
            if not setup_only:
                self._r, self._lc, self._reg = run_cubit(cubit_path)
                if self._reg.min() <= 0:
                    raise ValueError('Meshing error: unclaimed region detected!')
                return self._r, self._lc, self._reg
        else:
            self.mesh = Mesh(self.regions,debug=debug,extra_reg_defs=self._extra_reg_defs,merge_thresh=merge_thresh)
            if not setup_only:
                self._r, self._lc, self._reg = self.mesh.get_mesh()
                if self._reg.min() <= 0:
                    raise ValueError('Meshing error: unclaimed region detected!')
                return self._r, self._lc, self._reg
        return None, None, None

    def save_json(self,filename):
        '''! Create a JSON file containing a description of the mesh

        @param filename Path to create JSON file
        '''
        output_dict = {
            'rextent': self.rextent,
            'zextents': self.zextents,
            'rpad': self.rpad,
            'zpad': self.zpad,
            'rmax': self.rmax,
            'zmin': self.zmin,
            'zmax': self.zmax,
            'boundary_reg': self.boundary_reg,
            'reg_type_counts': self.reg_type_counts,
            'regions': [],
            'region_info': self.region_info,
            'extra_reg_defs': [[float(val) for val in point_def[:2]] + [int(point_def[2]), float(point_def[3])] for point_def in self._extra_reg_defs]
        }
        for region in self.regions:
            region_dict = region.get_json()
            region_dict['points'] = numpy.asarray(region_dict['points']).tolist()
            output_dict['regions'].append(region_dict)
        with open(filename, 'w+') as fid:
            fid.write(json.dumps(output_dict))

    def plot_topology(self,fig,ax,linewidth=None,rotate=False):
        '''! Plot mesh topology

        @param fig Figure to add to (unused)
        @param ax Axes to add to (must be scalar)
        @param linewidth Line width for plots
        '''
        for region in self.regions:
            region.plot_segments(fig,ax,linewidth=linewidth,rotate=rotate)
        # Format plot
        ax.set_aspect('equal','box')
        if rotate:
            ax.set_xlabel('Z (m)')
            ax.set_ylabel('R (m)')
        else:
            ax.set_xlabel('R (m)')
            ax.set_ylabel('Z (m)')

    def plot_mesh(self,fig,ax,lw=0.5,show_legends=True,col_max=10,split_coil_sets=False,rotate=False):
        '''! Plot machine geometry

        @param fig Figure to add to (unused)
        @param ax Axes to add to (must be scalar, [2], or [2,2])
        @param lw Width of lines in calls to "triplot()"
        @param show_legends Show legends for plots with more than one region?
        @param col_max Maximum number of entries per column in each legend
        @param split_coil_sets Split coil sets into sub-coils when plotting
        @param rotate Flip horizontal and vertical axes as for mirror/FRC configurations
        '''
        if self._r is None:
            raise ValueError('"plot_mesh()" can only be called after "build_mesh()"')
        # Get format type from shape of axis object
        format_type = -1
        try:
            if (ax.shape[0] == 2):
                format_type = 1
                try:
                    if (ax.shape[1] == 2):
                        format_type = 2
                    else:
                        format_type = -1
                except:
                    pass
            else:
                format_type = -1
        except:
            format_type = 0
        if format_type < 0:
            raise ValueError("Axes for plotting must be scalar, [2], or [2,2]")
        # Set appropriate axes based on format type
        if format_type == 0:
            plasma_axis = ax
            cond_axis = ax
            coil_axis = ax
            vac_axis = ax
            ax_flat = [ax]
        elif format_type == 1:
            plasma_axis = ax[0]
            vac_axis = ax[0]
            cond_axis = ax[1]
            coil_axis = ax[1]
            ax_flat = ax.flatten()
        else:
            plasma_axis = ax[1,0]
            cond_axis = ax[0,1]
            coil_axis = ax[1,1]
            vac_axis = ax[0,0]
            ax_flat = ax.flatten()
        #
        if rotate:
            r_plot = self._r[:,1]
            z_plot = self._r[:,0]
        else:
            r_plot = self._r[:,0]
            z_plot = self._r[:,1]
        # Get region count
        nregs = self._reg.max()
        reg_mark = numpy.zeros((nregs,))
        reg_mark[0] = 1
        # Plot the plasma region
        plasma_axis.triplot(r_plot,z_plot,self._lc[self._reg==1,:],lw=lw,label='Plasma')
        # Plot conductor regions
        nCond = 0
        for key, cond in self.get_conductors().items():
            if 'vac_id' in cond:
                continue
            nCond += 1
            reg_mark[cond['reg_id']-1] = 1
            cond_axis.triplot(r_plot,z_plot,self._lc[self._reg==cond['reg_id'],:],lw=lw,label=key)
        # Plot coil regions
        coil_colors = {}
        for key, coil in self.get_coils().items():
            reg_mark[coil['reg_id']-1] = 1
            if split_coil_sets:
                leg_key = key
            else:
                leg_key = coil.get('coil_set',key)
            if leg_key not in coil_colors:
                lines, _ = coil_axis.triplot(r_plot,z_plot,self._lc[self._reg==coil['reg_id'],:],lw=lw,label=leg_key)
                coil_colors[leg_key] = lines.get_color()
            else:
                coil_axis.triplot(r_plot,z_plot,self._lc[self._reg==coil['reg_id'],:],lw=lw,color=coil_colors[leg_key])
        nCoil = len(coil_colors)
        # Plot the vacuum regions
        nVac = 0
        for i in range(nregs):
            if reg_mark[i] == 0:
                nVac += 1
                vac_axis.triplot(r_plot,z_plot,self._lc[self._reg==i+1,:],lw=lw,label='Vacuum_{0}'.format(nVac))
        # Format plots
        for ax_tmp in ax_flat:
            ax_tmp.set_aspect('equal','box')
            if rotate:
                ax_tmp.set_xlabel('Z (m)')
                ax_tmp.set_ylabel('R (m)')
            else:
                ax_tmp.set_xlabel('R (m)')
                ax_tmp.set_ylabel('Z (m)')
        if show_legends:
            if format_type == 0:
                ncols = max(1,(1+nCond+nCoil+nVac)//col_max)
                plasma_axis.legend(bbox_to_anchor=(1.05,0.5), loc='center left', ncol=ncols)
            elif format_type == 1:
                ncols = max(1,(1+nVac)//col_max)
                plasma_axis.legend(bbox_to_anchor=(1.05,0.5), loc='center left', ncol=ncols)
                ncols = max(1,(nCond+nCoil)//col_max)
                cond_axis.legend(bbox_to_anchor=(1.05,0.5), loc='center left', ncol=ncols)
            elif format_type == 2:
                ncols = max(1,(nCond)//col_max)
                cond_axis.legend(bbox_to_anchor=(1.05,0.5), loc='center left', ncol=ncols)
                ncols = max(1,(nCoil)//col_max)
                coil_axis.legend(bbox_to_anchor=(1.05,0.5), loc='center left', ncol=ncols)


def save_gs_mesh(pts,tris,regions,coil_dict,cond_dict,filename,use_hdf5=True):
        '''! Save G-S mesh to file in HDF5 format

        @param pts[np,2] Vertex list
        @param tris[nc,3] Cell list
        @param regions[nc] Region list
        @param coil_dict Coil region dictionary
        @param cond_dict Conducting region dictionary
        @param filename Path to create HDF5 mesh file
        '''
        if use_hdf5:
            coil_json = json.dumps(coil_dict)
            cond_json = json.dumps(cond_dict)
            with h5py.File(filename, 'w') as h5_file:
                h5_file.create_dataset('mesh/r', data=pts, dtype='f8')
                h5_file.create_dataset('mesh/lc', data=tris, dtype='i4')
                h5_file.create_dataset('mesh/reg', data=regions, dtype='i4')
                string_datatype = h5py.string_dtype('ascii')
                h5_file.create_dataset('mesh/coil_dict', data=coil_json, dtype=string_datatype)
                h5_file.create_dataset('mesh/cond_dict', data=cond_json, dtype=string_datatype)
        else:
            with open(filename, 'w+') as fid:
                fid.write(json.dumps({
                    'mesh': {
                        'r': pts.tolist(),
                        'lc': tris.tolist(),
                        'reg': regions.tolist(),
                        'coil_dict': coil_dict,
                        'cond_dict': cond_dict
                    }
                }))


def load_gs_mesh(filename,use_hdf5=True):
        '''! Load G-S mesh to file in HDF5 format

        @param filename Path to HDF5 mesh file
        @result pts[np,2], tris[nc,3], regions[nc], coil_dict, cond_dict
        '''
        if use_hdf5:
            with h5py.File(filename, 'r') as h5_file:
                pts = numpy.asarray(h5_file['mesh/r'])
                tris = numpy.asarray(h5_file['mesh/lc'])
                regions = numpy.asarray(h5_file['mesh/reg'])
                coil_dict = json.loads(h5_file['mesh/coil_dict'][()])
                cond_dict = json.loads(h5_file['mesh/cond_dict'][()])
        else:
            with open(filename, 'r') as fid:
                input_dict = json.load(fid)
            pts = numpy.asarray(input_dict['mesh']['r'])
            tris = numpy.asarray(input_dict['mesh']['lc'])
            regions = numpy.asarray(input_dict['mesh']['reg'])
            coil_dict = input_dict['mesh']['coil_dict']
            cond_dict = input_dict['mesh']['cond_dict']
        return pts, tris, regions, coil_dict, cond_dict


def _point_in_edges(edge_pts,pt):
    '''! Check if a point is inside the closed curve(s) formed by a set of edges (even-odd rule)

    The edges may be in any order and direction.

    @param edge_pts Edge end points [n,2,2]
    @param pt Point to check [2]
    @result Is `pt` inside?
    '''
    pts = edge_pts[:,0,:]
    pts_next = edge_pts[:,1,:]
    crosses = (pts[:,1] > pt[1]) != (pts_next[:,1] > pt[1])
    with numpy.errstate(divide='ignore', invalid='ignore'):
        r_cross = pts[:,0] + (pt[1]-pts[:,1])*(pts_next[:,0]-pts[:,0])/(pts_next[:,1]-pts[:,1])
    return (numpy.count_nonzero(crosses & (pt[0] < r_cross)) % 2) == 1


def _find_triangle(tri_pts,pt):
    '''! Find a triangle containing a point

    @param tri_pts Triangle vertices [nc,3,2]
    @param pt Point to locate [2]
    @result Index of a triangle containing `pt` (-1 if none does)
    '''
    v0 = tri_pts[:,1,:] - tri_pts[:,0,:]
    v1 = tri_pts[:,2,:] - tri_pts[:,0,:]
    v2 = numpy.asarray(pt) - tri_pts[:,0,:]
    det = v0[:,0]*v1[:,1] - v0[:,1]*v1[:,0]
    with numpy.errstate(divide='ignore', invalid='ignore'):
        b1 = (v2[:,0]*v1[:,1] - v2[:,1]*v1[:,0])/det
        b2 = (v0[:,0]*v2[:,1] - v0[:,1]*v2[:,0])/det
    tol = -1.E-12
    inside = numpy.nonzero((b1 >= tol) & (b2 >= tol) & (b1+b2 <= 1.0-tol))[0]
    if len(inside) == 0:
        return -1
    return inside[0]


def _get_shared_run(seg_pts,new_pts):
    '''! Find the first run of consecutive edges of one segment that are also consecutive edges of another

    @param seg_pts Point indices of the first segment
    @param new_pts Point indices of the second segment
    @result `(seg_start, seg_end, new_start, new_end, forward)`, the first and last point of the run in each
    segment and whether both segments run the same way along it, or `None` if they share no edge
    '''
    new_edges = {}
    for j in range(len(new_pts)-1):
        new_edges.setdefault((new_pts[j], new_pts[j+1]), (j, 1))
        new_edges.setdefault((new_pts[j+1], new_pts[j]), (j+1, -1))
    for i in range(len(seg_pts)-1):
        if (seg_pts[i], seg_pts[i+1]) in new_edges:
            break
    else:
        return None
    seg_start = i
    new_first, step = new_edges[(seg_pts[i], seg_pts[i+1])]
    j = new_first
    while (i < len(seg_pts)-1) and (0 <= j+step < len(new_pts)) and (new_pts[j+step] == seg_pts[i+1]):
        i += 1
        j += step
    return seg_start, i, min(new_first,j), max(new_first,j), (step > 0)


class Mesh:
    '''! Mesh builder class for triangle library'''
    def __init__(self,region_list,merge_thresh=1.E-4,debug=False,extra_reg_defs=None):
        '''! Initialize Mesh builder object

        @param region_list List of @ref oftpy.Region objects that define mesh
        @param merge_thresh Distance threshold for merging nearby points
        '''
        self._merge_thresh = merge_thresh
        self._unique_points = []
        self._reg_seg_map = []
        self._segments = []
        print('Assembling regions:')
        # Build list of unique points
        for ireg, region in enumerate(region_list):
            local_seg_map = []
            reg_pt_map = [i+len(self._unique_points) for i in range(region._points.shape[0])]
            ilocal = len(self._unique_points)-1
            own_segs = set() # Segments added for this region
            for reg_seg, tmp_pts in enumerate(region._segments):
                tmp_pt_map = [reg_pt_map[i] for i in tmp_pts]
                for ipt, reg_id in enumerate(tmp_pts):
                    reg_pt = region._points[reg_id,:]
                    if reg_pt_map[reg_id] > len(self._unique_points)-1:
                        for jpt, unique_pt in enumerate(self._unique_points):
                            if numpy.linalg.norm(reg_pt-unique_pt) < merge_thresh:
                                if debug:
                                    print('  Merging points:',ireg,reg_pt_map[reg_id],jpt,reg_pt,unique_pt)
                                tmp_pt_map[ipt] = jpt
                                reg_pt_map[reg_id] = jpt
                                break
                        else:
                            ilocal += 1
                            tmp_pt_map[ipt] = ilocal
                            reg_pt_map[reg_id] = ilocal
                            self._unique_points.append(reg_pt)
                # Match the segment, and any parts of it left over after a partial match, to existing segments
                new_pieces = [tmp_pt_map]
                while len(new_pieces) > 0:
                    tmp_pt_map = new_pieces.pop()
                    for iseg, segment in enumerate(self._segments):
                        nOverlap = 0
                        for i in range(len(segment[0])):
                            test_pt = segment[0][i-1]
                            matches = [j for j,x in enumerate(tmp_pt_map) if x==test_pt]
                            if len(matches) > 0:
                                test_pt2 = segment[0][i]
                                for match in [j for j,x in enumerate(tmp_pt_map) if x==test_pt2]:
                                    if (match-1 in matches) or (match+1 in matches):
                                        nOverlap += 1
                        if (nOverlap == len(tmp_pt_map)-1) and (len(tmp_pt_map) == len(segment[0])): # Full overlap
                            # Look forward
                            for i,test_pt in enumerate(segment[0]):
                                if tmp_pt_map[i] != test_pt:
                                    break
                            else: # Matched segment
                                if debug:
                                    print('  Merging curve segments:',ireg,iseg)
                                segment[1] = min(segment[1],region._dx_curve)
                                segment[2] = min(segment[2],region._small_thresh)
                                local_seg_map.append(iseg)
                                break
                            # Look backward
                            for i,test_pt in enumerate(segment[0]):
                                if tmp_pt_map[-i-1] != test_pt:
                                    break
                            else: # Matched segment
                                if debug:
                                    print('  Merging curve segments:',ireg,iseg)
                                segment[1] = min(segment[1],region._dx_curve)
                                segment[2] = min(segment[2],region._small_thresh)
                                local_seg_map.append(-iseg)
                                break
                        elif (nOverlap >= 1) and (iseg not in own_segs): # Partial match (ignore if same region)
                            shared_run = _get_shared_run(segment[0],tmp_pt_map)
                            if shared_run is None:
                                continue
                            if debug:
                                print('  Merging partially overlapping curve segments:',nOverlap,ireg,reg_seg,iseg)
                            seg_start, seg_end, new_start, new_end, forward = shared_run
                            # Split off the parts of the existing segment outside the shared run
                            pieces = []
                            if seg_start > 0:
                                self._segments.append([segment[0][:seg_start+1], segment[1], segment[2]])
                                pieces.append(len(self._segments)-1)
                            pieces.append(iseg)
                            if seg_end < len(segment[0])-1:
                                self._segments.append([segment[0][seg_end:], segment[1], segment[2]])
                                pieces.append(len(self._segments)-1)
                            if len(pieces) > 1:
                                self._split_segment_maps(iseg,pieces,[local_seg_map])
                            segment[0] = segment[0][seg_start:seg_end+1]
                            segment[1] = min(segment[1],region._dx_curve)
                            segment[2] = min(segment[2],region._small_thresh)
                            local_seg_map.append(iseg if forward else -iseg)
                            # Match the parts of the new segment outside the shared run in turn
                            if new_start > 0:
                                new_pieces.append(tmp_pt_map[:new_start+1])
                            if new_end < len(tmp_pt_map)-1:
                                new_pieces.append(tmp_pt_map[new_end:])
                            break
                    else:
                        self._segments.append([tmp_pt_map, region._dx_curve, region._small_thresh])
                        own_segs.add(len(self._segments)-1)
                        local_seg_map.append(len(self._segments)-1)
            self._reg_seg_map.append(local_seg_map)
        # Split segments at interior points that other segments also use, so resampling keeps them
        pt_use = {}
        for segment in self._segments:
            for pt in set(segment[0]):
                pt_use[pt] = pt_use.get(pt,0) + 1
        for iseg in range(len(self._segments)):
            seg_pts = self._segments[iseg][0]
            splits = [i for i in range(1,len(seg_pts)-1) if pt_use[seg_pts[i]] > 1]
            if len(splits) == 0:
                continue
            if debug:
                print('  Splitting curve segment at shared points:',iseg,[seg_pts[i] for i in splits])
            pieces = [iseg,]
            for i, j in zip(splits, splits[1:] + [len(seg_pts)-1]):
                self._segments.append([seg_pts[i:j+1], self._segments[iseg][1], self._segments[iseg][2]])
                pieces.append(len(self._segments)-1)
            self._segments[iseg][0] = seg_pts[:splits[0]+1]
            self._split_segment_maps(iseg,pieces)
        # Resample segments
        pts_out = self._unique_points
        self._unique_points = numpy.array(self._unique_points)
        self._resampled_segments = []
        for segment in self._segments:
            dx = segment[1]
            pts_tmp = self._unique_points[segment[0],:]
            seg_tmp = [segment[0][0],]
            dl = numpy.zeros(len(segment[0]))
            for i in range(len(segment[0])-1):
                dl[i+1] = dl[i] + numpy.linalg.norm(pts_tmp[i+1,:]-pts_tmp[i,:])
            if int(dl[-1]/dx) >= 2:
                for dl_samp in numpy.linspace(0.0,dl[-1],int(dl[-1]/dx)+1)[1:-1]:
                    pts_out.append([
                        numpy.interp(dl_samp,dl,pts_tmp[:,0]),
                        numpy.interp(dl_samp,dl,pts_tmp[:,1])
                    ])
                    seg_tmp.append(len(pts_out)-1)
            elif dl[-1] < segment[2]:
                oft_warning("Small feature (dl={0:.2E}) detected at point {1} ({2}, {3})".format(dl[-1], segment[0][0], *pts_tmp[0,:]))
            seg_tmp.append(segment[0][-1])
            self._resampled_segments.append(seg_tmp)
        # Reindex points
        reindex = -numpy.ones((len(pts_out),),dtype=numpy.int32)
        pt_count = 0
        for segment in self._resampled_segments:
            for i in range(len(segment)-1):
                if reindex[segment[i]] < 0:
                    pt_count += 1
                    reindex[segment[i]] = pt_count-1
                if reindex[segment[i+1]] < 0:
                    pt_count += 1
                    reindex[segment[i+1]] = pt_count-1
                segment[i]=reindex[segment[i]]
            segment[-1]=reindex[segment[-1]]
        self._resampled_points = numpy.zeros((pt_count,2))
        for i in range(len(pts_out)):
            if reindex[i] >= 0:
                self._resampled_points[reindex[i],:] = pts_out[i]
        #
        print('  # of unique points    = {0}'.format(self._resampled_points.shape[0]))
        print('  # of unique segments  = {0}'.format(len(self._segments)))
        # Build list of region definitions
        self._reg_defs = [] if extra_reg_defs is None else list(extra_reg_defs)
        self._reg_defs += self._get_face_markers(region_list,self._reg_defs)

    def _split_segment_maps(self,iseg,pieces,extra_maps=()):
        '''! Replace a segment that was split with its pieces in the region segment maps

        @param iseg Index of the segment that was split (the first piece may reuse it)
        @param pieces Indices of the segments that replace it, in order along the original segment
        @param extra_maps Other segment maps to update (eg. the map of the region being added)
        '''
        for reg_seg_map in self._reg_seg_map + list(extra_maps):
            new_map = []
            for jseg in reg_seg_map:
                if abs(jseg) != iseg:
                    new_map.append(jseg)
                elif jseg >= 0: # Segment 0 has no sign, so its direction is not kept
                    new_map += pieces
                else:
                    new_map += [-kseg for kseg in reversed(pieces)]
            reg_seg_map[:] = new_map

    def _get_face_markers(self,region_list,point_defs):
        '''! Get one region marker point for every face of the domain not already marked

        The segments are triangulated once without refinement and the triangles are grouped into faces,
        the connected areas not separated by a segment. A face that contains one of `point_defs`
        (eg. from `gs_Domain.add_enclosed()`) is left to that point. Every other face
        belongs to the innermost region contour that encloses it, the one enclosing the smallest area, and
        is marked at the centroid of its largest triangle, which is always strictly inside the face.
        Containment is tested against each region's resampled segments, so it matches the mesh exactly.
        A face is only given to that region if part of its boundary is the region's own contour. A face cut off
        from it by other regions (eg. a gap left between the plasma and a vessel) is left unmarked, so meshing
        reports an unclaimed region instead of filling the gap with the enclosing region.

        @param region_list List of `Region` objects that define the mesh
        @param point_defs Existing region definitions [x, y, id, area] to leave in place
        @result List of region definitions [x, y, id, area], one per unmarked face
        '''
        resampled_flat = []
        for segment in self._resampled_segments:
            resampled_flat += [[segment[i], segment[i+1]] for i in range(len(segment)-1)]
        beta = run_triangle(dict(vertices=self._resampled_points, segments=resampled_flat, regions=numpy.zeros((0,4))),'pznQ')
        pts = beta['vertices']
        tris = beta['triangles']
        neighbors = beta['neighbors']
        seg_edges = set()
        for seg in beta['segments']:
            seg_edges.add((min(seg), max(seg)))
        # Group triangles into faces bounded by segments, keeping the segment edges around each face
        face = -numpy.ones((tris.shape[0],), dtype=numpy.int32)
        face_edges = []
        nfaces = 0
        for i in range(tris.shape[0]):
            if face[i] >= 0:
                continue
            face[i] = nfaces
            face_edges.append(set())
            stack = [i]
            while len(stack) > 0:
                j = stack.pop()
                for k in range(3):
                    edge = (tris[j,(k+1) % 3], tris[j,(k+2) % 3])
                    edge = (min(edge), max(edge))
                    if edge in seg_edges:
                        face_edges[nfaces].add(edge)
                        continue
                    jn = neighbors[j,k]
                    if (jn < 0) or (face[jn] >= 0):
                        continue
                    face[jn] = nfaces
                    stack.append(jn)
            nfaces += 1
        # Find the largest triangle in each face
        tri_pts = pts[tris,:]
        tri_area = 0.5*numpy.abs((tri_pts[:,1,0]-tri_pts[:,0,0])*(tri_pts[:,2,1]-tri_pts[:,0,1])
            - (tri_pts[:,2,0]-tri_pts[:,0,0])*(tri_pts[:,1,1]-tri_pts[:,0,1]))
        face_tri = -numpy.ones((nfaces,), dtype=numpy.int32)
        for i in range(tris.shape[0]):
            if (face_tri[face[i]] < 0) or (tri_area[i] > tri_area[face_tri[face[i]]]):
                face_tri[face[i]] = i
        # Skip faces that already contain a region definition point
        face_marked = numpy.zeros((nfaces,), dtype=bool)
        for point_def in point_defs:
            itri = _find_triangle(tri_pts,point_def[:2])
            if itri >= 0:
                face_marked[face[itri]] = True
        # Find the faces enclosed by each region's resampled contour and the area it encloses
        face_area = numpy.zeros((nfaces,))
        numpy.add.at(face_area,face,tri_area)
        face_pts = tri_pts[face_tri,:,:].mean(axis=1)
        face_in_region = numpy.zeros((len(region_list),nfaces), dtype=bool)
        face_on_region = numpy.zeros((len(region_list),nfaces), dtype=bool)
        for ireg in range(len(region_list)):
            edges = []
            for iseg in self._reg_seg_map[ireg]:
                seg_pts = self._resampled_segments[abs(iseg)]
                edges += [[seg_pts[i], seg_pts[i+1]] for i in range(len(seg_pts)-1)]
            edge_pts = self._resampled_points[numpy.asarray(edges),:]
            edge_set = set([(min(edge), max(edge)) for edge in edges])
            for iface in range(nfaces):
                face_in_region[ireg,iface] = _point_in_edges(edge_pts,face_pts[iface,:])
                face_on_region[ireg,iface] = not edge_set.isdisjoint(face_edges[iface])
        region_areas = numpy.dot(face_in_region,face_area)
        # Assign remaining faces to their innermost enclosing region contour, if the face touches that contour
        reg_defs = []
        for iface in range(nfaces):
            if face_marked[iface]:
                continue
            pt = face_pts[iface,:]
            owner = None
            for ireg in range(len(region_list)):
                if face_in_region[ireg,iface]:
                    if (owner is None) or (region_areas[ireg] < region_areas[owner]):
                        owner = ireg
            if (owner is None) or (not face_on_region[owner,iface]):
                oft_warning("No region defined for the area around ({0:.4E}, {1:.4E})".format(*pt))
                continue
            region = region_list[owner]
            reg_defs.append([pt[0], pt[1], region._id, region._dx_vol*region._dx_vol/2.0])
        return reg_defs

    def get_mesh(self):
        '''! Generate mesh using triangle

        @result pts[np,2], tris[nc,3], regions[nc]
        '''
        print('Generating mesh with Triangle:')
        resampled_flat = []
        for segment in self._resampled_segments:
            resampled_flat += [[segment[i], segment[i+1]] for i in range(len(segment)-1)]
        alpha = dict(vertices=self._resampled_points, segments=resampled_flat, regions=self._reg_defs)
        beta = run_triangle(alpha)
        regions = beta['triangle_attributes'].astype('int32').ravel()
        print('  # of points  = {0}'.format(len(beta['vertices'])))
        print('  # of cells   = {0}'.format(len(beta['triangles'])))
        print('  # of regions = {0}'.format(regions.max()))
        return beta['vertices'], beta['triangles'], regions


class Region:
    '''! Region class for @ref oftpy.Mesh class'''
    def __init__(self,points,dx=None,dx_curve=None,angle_tol=30.0,sliver_tol=120.0,small_thresh=None,id=0,load_dict=None):
        '''! Create Region object from a closed bounding curve

        @param points List of points forming region boundary [:,2]
        @param dx Target mesh resolution inside region
        @param angle_tol Corner tolerance used when resampling curve at desired resolution
        @param sliver_tol Tolerance used for "sliver" region warnings
        @param small_thresh Tolerance used for "small" curve warnings (default: dx/2)
        @param id Region id number (default: 0)
        @param load_dict Dictionary from `get_json()` to restore region from (optional, `points` is ignored when set)
        '''
        if load_dict is not None:
            self._points = numpy.asarray(load_dict['points'])
            self._segments = load_dict['segments']
            self._id = load_dict['id']
            self._dx_curve = load_dict['dx_curve']
            self._dx_vol = load_dict['dx_vol']
            if small_thresh is None:
                small_thresh = load_dict.get('small_thresh')
        else:
            if numpy.any(points[:,0] < 0):
                raise ValueError("Point with negative radial position detected!")
            self._points = points
            self._id = id
            if dx is None:
                raise ValueError('No target mesh size set')
            else:
                self._dx_vol = dx
                if dx_curve is not None:
                    self._dx_curve = dx_curve
                else:
                    self._dx_curve = dx
            if numpy.linalg.norm(self._points[0,:]-self._points[-1,:]) < dx/1.E3:
                self._points = self._points[:-1,:]
            nv = self._points.shape[0]
            # Detect corner points and split contour
            keep_tol = numpy.cos(numpy.pi*angle_tol/180)
            sliver_tol = numpy.cos(numpy.pi*sliver_tol/180)
            keep_points = [0]
            tangp = self._points[1,:] - self._points[0,:]
            tangp /= numpy.linalg.norm(tangp)
            for i in range(nv):
                if (i == nv-1):
                    tang = self._points[0,:] - self._points[i,:]
                else:
                    tang = self._points[i+1,:] - self._points[i,:]
                tang_norm = numpy.linalg.norm(tang)
                if tang_norm < self._dx_curve/1.E3:
                    oft_warning("Repeated points detected at point {0} ({1}, {2})".format(i, *self._points[i,:]))
                    continue
                tang /= tang_norm
                if i > 0:
                    angle = numpy.dot(tang,tangp)
                    if angle < keep_tol:
                        keep_points.append(i)
                        if angle < sliver_tol:
                            oft_warning("Sliver (angle={0:.1F}) detected at point {1} ({2}, {3})".format(180.-numpy.arccos(angle)*180./numpy.pi, i, *self._points[i,:]))
                tangp = tang
            keep_points.append(nv+1)
            # Index segments
            k=1
            self._segments = []
            seg_tmp = []
            for i in range(nv):
                if i >= keep_points[k]:
                    self._segments.append(seg_tmp + [i,])
                    seg_tmp = [i,]
                    k += 1
                else:
                    seg_tmp.append(i)
            self._segments.append(seg_tmp + [0,])
        # Get small feature threshold
        if small_thresh is None:
            small_thresh = self._dx_curve/2.0
        self._small_thresh = small_thresh
        self._resampled_points = None

    def get_resampled_points(self):
        '''! Get resampled points for bounding curve

        @result Point list [np,2]
        '''
        # Resample curves to approximate target dx
        if self._resampled_points is None:
            pts_out = []
            for segment in self._segments:
                pts_tmp = self._points[segment,:]
                dl = numpy.zeros(len(segment))
                for i in range(len(segment)-1):
                    dl[i+1] = dl[i] + numpy.linalg.norm(pts_tmp[i+1,:]-pts_tmp[i,:])
                pts_out.append(pts_tmp[0,:])
                if int(dl[-1]/self._dx_curve) >= 2:
                    for dl_samp in numpy.linspace(0.0,dl[-1],int(dl[-1]/self._dx_curve)+1)[1:-1]:
                        pts_out.append([
                            numpy.interp(dl_samp,dl,pts_tmp[:,0]),
                            numpy.interp(dl_samp,dl,pts_tmp[:,1])
                        ])
                elif dl[-1] < self._small_thresh:
                    oft_warning("Small feature (dl={0:.2E}) detected at point {1} ({2}, {3})".format(dl[-1], segment[0], *pts_tmp[0,:]))
            self._resampled_points = numpy.asarray(pts_out)
        return self._resampled_points

    def check_in_poly(self,pt):
        '''! Check if point is inside region (polygon-based approach)

        @param pt Point to check [2]
        @result Is pt inside the region?
        '''
        self.get_resampled_points()
        ncuts = 0
        for j in range(self._resampled_points.shape[0]-1):
            if (pt[1]-self._resampled_points[j,1])*(pt[1]-self._resampled_points[j+1,1]) <= 0.0:
                if (pt[1]-self._resampled_points[j,1]) == 0.0:
                    continue
                xInter = (self._resampled_points[j+1,0]-self._resampled_points[j,0])* \
                    (pt[1]-self._resampled_points[j,1])/(self._resampled_points[j+1,1]-self._resampled_points[j,1]) \
                    + self._resampled_points[j,0]
                if pt[0] <= xInter:
                    ncuts +=1
        if (pt[1]-self._resampled_points[-1,1])*(pt[1]-self._resampled_points[0,1]) <= 0.0:
            if (pt[1]-self._resampled_points[-1,1]) == 0.0:
                return (ncuts % 2 == 1)
            xInter = (self._resampled_points[0,0]-self._resampled_points[-1,0])* \
                (pt[1]-self._resampled_points[-1,1])/(self._resampled_points[0,1]-self._resampled_points[-1,1]) \
                + self._resampled_points[-1,0]
            if pt[0] <= xInter:
                ncuts +=1
        return (ncuts % 2 == 1)

    def get_segments(self):
        segments = []
        for i in range(len(self._segments)):
            segments.append(self._points[self._segments[i],:])
        return segments

    def plot_segments(self,fig,ax,linewidth=None,rotate=False):
        '''! Plot boundary curve

        @param fig Figure to add curves to
        @param ax Axis to add curves to
        @param linewidth Line width for plots
        '''
        for i in range(len(self._segments)):
            if rotate:
                ax.plot(self._points[self._segments[i],1],self._points[self._segments[i],0],linewidth=linewidth)
            else:
                ax.plot(self._points[self._segments[i],0],self._points[self._segments[i],1],linewidth=linewidth)

    def get_json(self):
        return {
            'points': self._points,
            'segments': self._segments,
            'id': self._id,
            'dx_curve': self._dx_curve,
            'dx_vol': self._dx_vol,
            'small_thresh': self._small_thresh
        }