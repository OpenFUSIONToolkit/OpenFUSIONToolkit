#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
'''! Core definitions for ThinCurr thin-wall E-M functionality

@authors Chris Hansen
@date March 2024
@ingroup doxy_oft_python
'''
import os
import ctypes
import tempfile
import numpy
import h5py
import scipy
from ._interface import *
from ._homology_cli import compute_homology
from .junctions import insulate_junction_file
from ..io import build_XDMF
from warnings import warn


class ThinCurr():
    '''! ThinCurr thin-wall E-M model class'''
    def __init__(self,OFT_env):
        '''! Initialize ThinCurr object

        @param OFT_env OFT runtime environment object (See @ref OpenFUSIONToolkit._core.OFT_env "OFT_env")
        '''
        ## OFT execution environment
        self._oft_env = OFT_env
        # Setup necessary option groups
        self._oft_env.oft_in_groups['mesh_options'] = {'cad_type': "0"}
        self._oft_env.oft_in_groups['thincurr_hodlr_options'] = {
            'target_size': '1200',
            'aca_min_its': '20',
            'aca_sep_thresh': '1.0,1.1',
            'L_svd_tol': '-1.E-5',
            'L_aca_rel_tol': '0.05',
            'B_svd_tol': '-1.E-5',
            'B_aca_rel_tol': '0.05',
            'pre_single': 'F',
            'pre_coarse': 'F',
            'pre_neigs': '0'
        }
        self._oft_env.update_oft_in()
        ## Thin-wall model object
        self.tw_obj = c_void_p()
        ## Number of regions in mesh
        self.nregs = -1
        ## Number of points in mesh
        self.np = -1
        ## Number of edges in mesh
        self.ne = -1
        ## Number of cells in mesh
        self.nc = -1
        ## Number of vertices that are active in the thin-wall model
        self.np_active = -1
        ## Number of hole elements in the thin-wall model
        self.nholes = -1
        ## Number of V-coil elements in the thin-wall model
        self.n_vcoils = -1
        ## Total number of active DOFs in the thin-wall model
        self.nelems = -1
        ## Number of V-coil elements in the thin-wall model
        self.n_icoils = -1
        ## Model inductance matrix (dense)
        self.Lmat = None
        ## Model inductance matrix (HODLR)
        self.Lmat_hodlr = c_void_p()
        ## Have the B-field reconstruction operators been computed (compute_Bmat)?
        self._Bmat_computed = False
        ## Model resistance matrix
        self.Rmat = None
        ## Mesh vertices [np,3] (last column should be all zeros)
        self.r = None
        ## Mesh triangles [nc,3]
        self.lc = None
        ## Mesh regions [nc]
        self.reg = None
        ## Pointer to XML element in Fortran (FoX)
        self._xml_ptr = c_void_p()
        ## I/O basepath for plotting/XDMF output
        self._io_basepath = "."

    def print_ascii_logo(self, italic=True):
        '''! Print ThinCurr ASCII logo

        @param italic Print italicized logo?'''
        if italic:
            print(r'''
  ________    _       ______
 /_  __/ /_  (_)___  / ____/_  ____________
  / / / __ \/ / __ \/ /   / / / / ___/ ___/
 / / / / / / / / / / /___/ /_/ / /  / /
/_/ /_/ /_/_/_/ /_/\____/\__,_/_/  /_/
''')
        else:
            print(r'''
 _____ _     _        ____
|_   _| |__ (_)_ __  / ___|   _ _ __ _ __
  | | | '_ \| | '_ \| |  | | | | '__| '__|
  | | | | | | | | | | |__| |_| | |  | |
  |_| |_| |_|_|_| |_|\____\__,_|_|  |_|
''')

    def setup_model(self,r=None,lc=None,reg=None,mesh_file=None,pmap=None,xml_filename=None,jumper_start=0,no_verify_holes=False,
                    insulated_junctions=None):
        '''! Setup ThinCurr model

        @param r Point list `(np,3)`
        @param lc Cell list `(nc,3)`
        @param reg Region tag `(nc,)`
        @param mesh_file File containing model in native mesh format
        @param pmap Vertex to unknown map `(np,)`, only needed for periodic grids: 0 for inactive vertices,
        otherwise the 1-based unknown index
        @param xml_filename Path to XML file for model
        @param jumper_start Index of first jumper nodeset in meshfile (positive values Fortran style, negative values Python style)
        @param no_verify_holes Skip verification of mesh and model
        @param insulated_junctions Junction insulation (mesh files split at junctions only): regions, insulated at every
        junction they touch, and/or pairs of regions, insulated from each other only (e.g. `[3, (1,2)]`)
        '''
        if self.nregs != -1:
            raise ValueError('Mesh already setup, delete or create new instance for new model')
        if xml_filename is not None:
            cfilename = self._oft_env.path2c(xml_filename)
            oftpy_load_xml(cfilename,ctypes.byref(self._xml_ptr))
        if mesh_file is not None:
            if (r is not None) or (lc is not None) or (reg is not None):
                raise ValueError('Specification of "mesh_file" is incompatible with specification of "r", "lc", and "reg"')
            if (jumper_start != 0) or (pmap is not None):
                with h5py.File(mesh_file, 'r') as h5_file:
                    if 'thincurr/junctions' in h5_file:
                        if jumper_start != 0:
                            raise ValueError('"jumper_start" is not supported for meshes split at junctions, define '
                                             'jumpers in the unsplit mesh before running "OFT_ThinCurr_holes"')
                        raise ValueError('"pmap" is not supported for meshes split at junctions')
            if insulated_junctions is not None:
                if pmap is not None:
                    raise ValueError('"insulated_junctions" is incompatible with "pmap"')
                self._junction_tmp = tempfile.TemporaryDirectory()
                insulated_file = os.path.join(self._junction_tmp.name, os.path.basename(mesh_file))
                insulate_junction_file(mesh_file, tuple(insulated_junctions), insulated_file)
                mesh_file = insulated_file
            if no_verify_holes:
                print('Skipping mesh hole and closure verification...')
            else:
                print('Verifying mesh holes and closures...')
                compute_homology(mesh_file, verify_only=True)
                print()
            idummy = c_int(-1)
            rfake = numpy.ones((1,1),dtype=numpy.float64)
            lcfake = numpy.ones((1,1),dtype=numpy.int32)
            regfake = numpy.ones((1,),dtype=numpy.int32)
            if pmap is None:
                pmap = -numpy.ones((1,),dtype=numpy.int32)
            else:
                with h5py.File(mesh_file,'r') as fid:
                    pmap = self._check_pmap(pmap,fid['mesh/R'].shape[0])
            sizes = numpy.zeros((9,),dtype=numpy.int32)
            cfilename = self._oft_env.path2c(mesh_file)
            error_string = self._oft_env.get_c_errorbuff()
            thincurr_setup(cfilename,idummy,rfake,idummy,lcfake,regfake,pmap,c_int(jumper_start),ctypes.byref(self.tw_obj),sizes,error_string,self._xml_ptr)
            if error_string.value != b'':
                raise Exception(error_string.value.decode())
        elif r is not None:
            if lc is None:
                raise ValueError('"r" and "lc" must be both be specified')
            if jumper_start != 0:
                raise ValueError('"jumper_start" not supported with manual mesh specification')
            np = c_int(r.shape[0])
            nc = c_int(lc.shape[0])
            r = numpy.ascontiguousarray(r, dtype=numpy.float64)
            lc = numpy.ascontiguousarray(lc, dtype=numpy.int32)
            if reg is None:
                reg = numpy.ones((nc.value,),dtype=numpy.int32)
            else:
                reg = numpy.ascontiguousarray(reg, dtype=numpy.int32)
            if pmap is None:
                pmap = -numpy.ones((1,),dtype=numpy.int32)
            else:
                pmap = self._check_pmap(pmap,np.value)
            sizes = numpy.zeros((9,),dtype=numpy.int32)
            cfilename = self._oft_env.path2c('')
            error_string = self._oft_env.get_c_errorbuff()
            thincurr_setup(cfilename,np,r,nc,lc+1,reg,pmap,c_int(jumper_start),ctypes.byref(self.tw_obj),sizes,error_string,self._xml_ptr)
            if error_string.value != b'':
                raise Exception(error_string.value.decode())
        else:
            raise ValueError('Mesh filename (native format) or mesh values (r, lc) required')
        self.np = sizes[0]
        self.ne = sizes[1]
        self.nc = sizes[2]
        self.nregs = sizes[3]
        self.np_active = sizes[4]
        self.nholes = sizes[5]
        self.n_vcoils = sizes[6]
        self.nelems = sizes[7]
        self.n_icoils = sizes[8]
        #
        self.n_coils = self.n_vcoils + self.n_icoils
        self.coils = {}
        for i in range(self.n_coils):
            coil_name = ctypes.create_string_buffer(b"",41)
            vcoil_flag = c_bool()
            error_string = self._oft_env.get_c_errorbuff()
            thincurr_get_coil_name(self.tw_obj,c_int(i+1),coil_name,ctypes.byref(vcoil_flag),error_string)
            if error_string.value != b'':
                raise Exception(error_string.value.decode())
            coil_name = coil_name.value.decode()
            if coil_name in self.coils:
                raise ValueError('Duplicate coil name "{0}" in model'.format(coil_name))
            self.coils[coil_name] = {
                'id': i+1,
                'type': 'vcoil' if vcoil_flag.value else 'icoil'
            }

    @staticmethod
    def _check_pmap(pmap,npts):
        '''! Check a periodic point map (shape and non-negative entries) and convert it for the Fortran interface

        @param pmap Point map `(npts,)`
        @param npts Number of mesh points
        @result Contiguous `int32` copy of `pmap`
        '''
        pmap = numpy.ascontiguousarray(pmap, dtype=numpy.int32)
        if pmap.shape != (npts,):
            raise ValueError('"pmap" must have shape ({0},), got {1}'.format(npts,pmap.shape))
        if pmap.min() < 0:
            raise ValueError('"pmap" entries must be non-negative')
        return pmap

    def update_coil_types(self,vcoils=(),icoils=()):
        '''! Update coil types for ThinCurr model

        @note Any coil names not specified in `vcoils` or `icoils` will be left unchanged.

        @note Must be called after `setup_model()` and before `compute_Mcoil()` to be effective.

        @param vcoils List of names of voltage-specified coils
        @param icoils List of names of current-specified coils
        '''
        vcoil_flags = numpy.array([self.coils[coil_name]['type'] == 'vcoil' for coil_name in self.coils], dtype=numpy.int32)
        for coil_name in vcoils:
            if coil_name not in self.coils:
                raise ValueError('Coil name "{0}" not found in model'.format(coil_name))
            vcoil_flags[self.coils[coil_name]['id']-1] = 1
        for coil_name in icoils:
            if coil_name not in self.coils:
                raise ValueError('Coil name "{0}" not found in model'.format(coil_name))
            vcoil_flags[self.coils[coil_name]['id']-1] = 0
        error_string = self._oft_env.get_c_errorbuff()
        thincurr_set_coil_types(self.tw_obj,vcoil_flags,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value.decode())
        self.nelems += numpy.sum(vcoil_flags) - self.n_vcoils
        self.n_vcoils = numpy.sum(vcoil_flags)
        self.n_icoils = self.n_coils - self.n_vcoils
        # Resync with Fortran model
        for i in range(self.n_coils):
            coil_name = ctypes.create_string_buffer(b"",41)
            vcoil_flag = c_bool()
            error_string = self._oft_env.get_c_errorbuff()
            thincurr_get_coil_name(self.tw_obj,i+1,coil_name,ctypes.byref(vcoil_flag),error_string)
            if error_string.value != b'':
                raise Exception(error_string.value.decode())
            self.coils[coil_name.value.decode()]['type'] = 'vcoil' if vcoil_flag.value else 'icoil'

    def setup_io(self,basepath=None,save_debug=False,legacy_hdf5=False):
        '''! Setup XDMF+HDF5 I/O for 3D visualization

        @param basepath Path to root directory to use for I/O. When set, all output files
          produced by run_td() and plot_td() (.rst, .hist, XDMF, HDF5) are written to this
          directory. The directory is created if it does not already exist.
        @param save_debug Save model debug information?
        @param legacy_hdf5 Use legacy HDF5 format (required for VisIt)
        '''
        # tw_ptr,basepath,save_debug,error_str
        if basepath is None:
            basepath_c = self._oft_env.path2c('')
            self._io_basepath = "."
        else:
            if basepath[-1] != '/':
                basepath += '/'
            self._io_basepath = basepath[:-1]
            basepath_c = self._oft_env.path2c(basepath)
        error_string = self._oft_env.get_c_errorbuff()
        thincurr_setup_io(self.tw_obj,basepath_c,c_bool(save_debug),c_bool(legacy_hdf5),error_string)
        if error_string.value != b'':
            raise Exception(error_string.value.decode())

    def reconstruct_current(self,potential,centering='cell'):
        '''! Reconstruct current field on mesh

        @param potential Current potential
        @param centering Desired field centering ('cell', 'vertex')
        @result Current field on selected centering `(:,3)`
        '''
        if centering == 'cell':
            curr = numpy.zeros((self.nc,3), dtype=numpy.float64)
            cent_key = 1
        elif centering == 'vertex':
            curr = numpy.zeros((self.np,3), dtype=numpy.float64)
            cent_key = 2
        else:
            raise ValueError('Unknown centering, should be "cell" or "vertex"')
        potential = numpy.ascontiguousarray(potential, dtype=numpy.float64)
        thincurr_recon_curr(self.tw_obj,potential,curr,cent_key)
        return curr/mu0

    def reconstruct_Bfield(self,potential,coil_currs=None):
        '''! Reconstruct magnetic field on original grid

        @note The B-field reconstruction operators must be computed first with
        \ref OpenFUSIONToolkit.ThinCurr.ThinCurr.compute_Bmat "compute_Bmat()".

        @param potential Current potential on the full model `(nelems,)`
        @param coil_currs Icoil currents [A] (`n_icoils`, zero if not specified)
        @result Magnetic field on original grid `(:,3)`
        '''
        if not self._Bmat_computed:
            raise ValueError('B-field reconstruction operators not computed, call "compute_Bmat()" first')
        potential = numpy.ascontiguousarray(potential, dtype=numpy.float64).reshape(-1)
        if potential.shape[0] != self.nelems:
            raise ValueError('Size of "potential" does not match number of elements')
        if coil_currs is None:
            coil_currs = numpy.zeros((self.n_icoils,), dtype=numpy.float64)
        coil_currs = numpy.ascontiguousarray(coil_currs, dtype=numpy.float64).reshape(-1)
        if coil_currs.shape[0] != self.n_icoils:
            raise ValueError('Size of "coil_currs" does not match number of Icoils')
        field = numpy.zeros((self.np,3), dtype=numpy.float64)
        if self.Lmat_hodlr:
            thincurr_recon_field(self.tw_obj,potential,coil_currs,field,self.Lmat_hodlr)
        else:
            thincurr_recon_field(self.tw_obj,potential,coil_currs,field,c_void_p())
        return field/mu0

    def save_current(self,potential,tag):
        '''! Save current field from ThinCurr to plot files

        @param potential Current potential to save
        @param tag Name of field in plot files
        '''
        if potential.shape[0] != self.nelems:
            raise IndexError('Incorrect shape of "potential", should be [nelems]')
        potential = numpy.ascontiguousarray(potential, dtype=numpy.float64)
        ctag = self._oft_env.path2c(tag)
        thincurr_save_field(self.tw_obj,potential,ctag)

    def save_scalar(self,field,tag):
        '''! Save scalar field to plot files

        @param field Pointwise data to save
        @param tag Name of field in plot files
        '''
        if field.shape[0] != self.np:
            raise IndexError('Incorrect shape of "field", should be [np]')
        field = numpy.ascontiguousarray(field, dtype=numpy.float64)
        ctag = self._oft_env.path2c(tag)
        thincurr_save_scalar(self.tw_obj,field,ctag)

    def build_XDMF(self,repeat_static=False,pretty=False):
        '''! Build XDMF plot metadata files for model

        @param repeat_static Repeat static fields (0-th timestep) in all timesteps?
        @param pretty Use pretty printing (indentation) in XDMF files?
        '''
        return build_XDMF(path=self._io_basepath,repeat_static=repeat_static,pretty=pretty)

    def scale_va(self,data,div_flag=False):
        '''! Scale a vertex array by vertex areas (eg. B_n -> flux)

        @param data Data to scale
        @param div_flag Divide by vertex areas instead?
        @result Scaled data `(:)`
        '''
        data_in = numpy.ascontiguousarray(data.copy(), dtype=numpy.float64)
        thincurr_scale_va(self.tw_obj,data_in,div_flag)
        return data_in

    def set_hodlr_options(self,target_size=None,aca_min_its=None,aca_sep_thresh=None,L_svd_tol=None,
                          L_aca_rel_tol=None,B_svd_tol=None,B_aca_rel_tol=None,pre_single=None,pre_coarse=None,
                          pre_neigs=None):
        '''! Set HODLR options for ThinCurr model

        @param target_size Target size for HODLR blocks
        @param aca_min_its Minimum number of ACA iterations
        @param aca_sep_thresh Separation threshold for ACA vs SVD (tuple of 2 values: [lowest level, all other levels])
        @param L_svd_tol Tolerance for SVD compression of L-matrix blocks
        @param L_aca_rel_tol Relative tolerance for ACA compression of L-matrix blocks
        @param B_svd_tol Tolerance for SVD compression of B-matrix blocks
        @param B_aca_rel_tol Relative tolerance for ACA compression of B-matrix blocks
        @param pre_single Compute, store, and apply HODLR block-Jacobi preconditioners in single precision?
        @param pre_coarse Add a global coarse correction to HODLR block-Jacobi preconditioners (two-level preconditioner)?
        @param pre_neigs Number of slowest L/R eigenmodes added to the coarse space (time-dependent runs only; requires
        `pre_coarse` and ARPACK; computed once and reused by later `run_td` calls on the same model while the
        resistivity is unchanged)
        '''
        if target_size is not None:
            self._oft_env.oft_in_groups['thincurr_hodlr_options']['target_size'] = '{0:d}'.format(target_size)
        if aca_min_its is not None:
            self._oft_env.oft_in_groups['thincurr_hodlr_options']['aca_min_its'] = '{0:d}'.format(aca_min_its)
        if aca_sep_thresh is not None:
            if len(aca_sep_thresh) != 2:
                raise ValueError('"aca_sep_thresh" must be a tuple of 2 values')
            self._oft_env.oft_in_groups['thincurr_hodlr_options']['aca_sep_thresh'] = '{0:.4E}, {1:.4E}'.format(aca_sep_thresh[0],aca_sep_thresh[1])
        if L_svd_tol is not None:
            self._oft_env.oft_in_groups['thincurr_hodlr_options']['L_svd_tol'] = '{0:.4E}'.format(L_svd_tol)
        if L_aca_rel_tol is not None:
            self._oft_env.oft_in_groups['thincurr_hodlr_options']['L_aca_rel_tol'] = '{0:.4E}'.format(L_aca_rel_tol)
        if B_svd_tol is not None:
            self._oft_env.oft_in_groups['thincurr_hodlr_options']['B_svd_tol'] = '{0:.4E}'.format(B_svd_tol)
        if B_aca_rel_tol is not None:
            self._oft_env.oft_in_groups['thincurr_hodlr_options']['B_aca_rel_tol'] = '{0:.4E}'.format(B_aca_rel_tol)
        if pre_single is not None:
            self._oft_env.oft_in_groups['thincurr_hodlr_options']['pre_single'] = 'T' if pre_single else 'F'
        if pre_coarse is not None:
            self._oft_env.oft_in_groups['thincurr_hodlr_options']['pre_coarse'] = 'T' if pre_coarse else 'F'
        if pre_neigs is not None:
            self._oft_env.oft_in_groups['thincurr_hodlr_options']['pre_neigs'] = '{0:d}'.format(pre_neigs)
        self._oft_env.update_oft_in()

    def compute_Lmat(self,cache_file=None,use_hodlr=False):
        '''! Compute the self-inductance matrix for this model

        @param cache_file Path to cache file to store/load matrix
        @param use_hodlr Use HODLR compression for the matrix
        @result Self-inductance matrix (`(:,:)` if `use_hodlr=False` else reference to HODLR object)
        '''
        if cache_file is None:
            cache_string = self._oft_env.path2c("")
        else:
            cache_string = self._oft_env.path2c(cache_file)
        Lmat_loc = c_void_p()
        error_string = self._oft_env.get_c_errorbuff()
        thincurr_Lmat(self.tw_obj,use_hodlr,ctypes.byref(Lmat_loc),cache_string,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value.decode())
        if use_hodlr:
            self.Lmat_hodlr = Lmat_loc
        else:
            self.Lmat = numpy.ctypeslib.as_array(ctypes.cast(Lmat_loc, c_double_ptr),shape=(self.nelems,self.nelems))

    def apply_Lmat(self,field):
        '''! Apply inductance matrix to a ThinCurr field

        @param field Field to apply matrix to
        @result Result of matrix application
        '''
        if field.shape[0] != self.nelems:
            raise IndexError('Incorrect shape of "field", should be [nelems]')
        field_in = numpy.ascontiguousarray(field.copy(), dtype=numpy.float64)
        if self.Lmat_hodlr:
            thincurr_apply_Lmat(self.tw_obj,field_in,self.Lmat_hodlr)
        else:
            if self.Lmat is None:
                raise ValueError('Lmat not computed, call `compute_Lmat()` first')
            thincurr_apply_Lmat(self.tw_obj,field_in,c_void_p())
        return field_in

    def compute_Bmat(self,cache_file=None,B_dx=-1.E-2):
        '''! Compute magnetic field reconstruction operators for this model

        @note To reconstruct the magnetic field from a current potential and coil currents use
        \ref OpenFUSIONToolkit.ThinCurr.ThinCurr.reconstruct_Bfield "reconstruct_Bfield()".

        @param cache_file Path to cache file to store/load matrix
        @param B_dx Spatial step size for finite difference evaluation of B-field (negative values for relative sizing)
        @result Element B-field reconstruction matrix `(3,nelems,np)` (`None` if HODLR is used)
        @result Icoil B-field reconstruction matrix `(3,n_icoils,np)`
        '''
        if cache_file is None:
            cache_string = self._oft_env.path2c("")
        else:
            cache_string = self._oft_env.path2c(cache_file)
        Bmat_loc = c_void_p()
        Bdr_ptr = c_void_p()
        error_string = self._oft_env.get_c_errorbuff()
        if self.Lmat_hodlr:
            thincurr_Bmat(self.tw_obj,self.Lmat_hodlr,B_dx,ctypes.byref(Bmat_loc),ctypes.byref(Bdr_ptr),cache_string,error_string)
        else:
            thincurr_Bmat(self.tw_obj,c_void_p(),B_dx,ctypes.byref(Bmat_loc),ctypes.byref(Bdr_ptr),cache_string,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value.decode())
        self._Bmat_computed = True
        if self.n_icoils > 0:
            Bdr = numpy.ctypeslib.as_array(ctypes.cast(Bdr_ptr, c_double_ptr),shape=(3,self.n_icoils,self.np))
        else:
            Bdr = numpy.zeros((3,0,self.np), dtype=numpy.float64)  # No Icoil operator is allocated
        if self.Lmat_hodlr:
            return None, Bdr
        else:
            return numpy.ctypeslib.as_array(ctypes.cast(Bmat_loc, c_double_ptr),shape=(3,self.nelems,self.np)), Bdr

    def compute_Mcoil(self,cache_file=None):
        '''! Compute the mutual inductance between passive (mesh+Vcoils) and active elements (Icoils)

        @param cache_file Path to cache file to store/load matrix
        @result Mutual inductance matrix `(:,:)`
        '''
        if cache_file is None:
            cache_string = self._oft_env.path2c("")
        else:
            cache_string = self._oft_env.path2c(cache_file)
        Mc_loc = c_void_p()
        error_string = self._oft_env.get_c_errorbuff()
        thincurr_Mcoil(self.tw_obj,ctypes.byref(Mc_loc),cache_string,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value.decode())
        return numpy.ctypeslib.as_array(ctypes.cast(Mc_loc, c_double_ptr),shape=(self.n_icoils,self.nelems))

    def compute_Msensor(self,sensor_file=None,cache_file=None):
        '''! Compute the mutual inductance between model and sensors

        @param sensor_file Path to file contatining flux loop definitions
        @param cache_file Path to cache file to store/load matrix
        @result Mutual inductance matrix between model and sensors `(:,:)`
        @result Mutual inductance matrix between icoils and sensors `(:,:)`
        @result Internal ThinCurr sensor object
        '''
        if cache_file is None:
            cache_string = self._oft_env.path2c("")
        else:
            cache_string = self._oft_env.path2c(cache_file)
        if sensor_file is None:
            sensor_string = self._oft_env.path2c("none")
        else:
            sensor_string = self._oft_env.path2c(sensor_file)
        Ms_loc = c_void_p()
        Msc_loc = c_void_p()
        nsensors = c_int()
        njumpers = c_int()
        sensor_loc = c_void_p()
        error_string = self._oft_env.get_c_errorbuff()
        thincurr_Msensor(self.tw_obj,sensor_string,ctypes.byref(Ms_loc),ctypes.byref(Msc_loc),
                         ctypes.byref(nsensors),ctypes.byref(njumpers),ctypes.byref(sensor_loc),cache_string,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value.decode())
        sensor_names = []
        for i in range(nsensors.value):
            sensor_name = ctypes.create_string_buffer(b"",40)
            error_string = self._oft_env.get_c_errorbuff()
            thincurr_get_sensor_name(sensor_loc,c_int(i+1),sensor_name,error_string)
            if error_string.value != b'':
                raise Exception(error_string.value.decode())
            sensor_names.append(sensor_name.value.decode().strip())
        return numpy.ctypeslib.as_array(ctypes.cast(Ms_loc, c_double_ptr),shape=(self.nelems,nsensors.value)), \
               numpy.ctypeslib.as_array(ctypes.cast(Msc_loc, c_double_ptr),shape=(self.n_icoils,nsensors.value)), \
               {'names': sensor_names, 'ptr': sensor_loc}

    def get_eta_values(self,include_eta_vol=False):
        '''! Get model resistivity values.

        @param include_eta_vol Include volumetric resistivity in the return value.
        @returns If `include_eta_vol=False` (default): `eta_surf` array [nregs].
        @returns If `include_eta_vol=True`: `(eta_surf, eta_vol)` where eta_vol is [nregs] or `None`.
        '''
        eta_surf = numpy.zeros((self.nregs,), dtype=numpy.float64)
        eta_vol = numpy.zeros((self.nregs,), dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        thincurr_get_eta(self.tw_obj,eta_surf,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value.decode())

        error_string = self._oft_env.get_c_errorbuff()
        thincurr_get_eta_vol(self.tw_obj,eta_vol,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value.decode())

        eta_vol_out = eta_vol if numpy.all(eta_vol > 0.0) else None
        if include_eta_vol:
            return (eta_surf,eta_vol_out)

        warn("Default behavior of get_eta_values() returning only eta_surf is deprecated; pass include_eta_vol=True to retrieve (eta_surf, eta_vol).", DeprecationWarning, stacklevel=2)
        return eta_surf

    def set_eta_values(self,eta_values=None,eta_surf=None,eta_vol=None,thickness=None):
        '''! Set resistivity and thickness values for model.

        @param eta_values Deprecated alias for `eta_surf`. May only be used as a surface resistivity input.
        @param eta_surf New surface resistivity values for model [nregs].
        @param eta_vol New volumetric (bulk) resistivity values for model [nregs]. Units: Ohm*m.
        @param thickness New thickness values for model [nregs]. Units: m

        Accepts `eta_surf` alone, any two of `eta_surf`, `eta_vol`, and `thickness`,
        or all three with `eta_surf` recomputed from `eta_vol` and `thickness`.
        '''
        if eta_values is not None:
            warn("Argument `eta_values` is deprecated, use `eta_surf` instead. This argument will be removed in a future version.", DeprecationWarning, stacklevel=2)
            eta_surf = eta_values

        provided_count = sum([eta_surf is not None, eta_vol is not None, thickness is not None])
        if provided_count == 0:
            raise ValueError('At least one of "eta_surf" or two of "eta_surf", "eta_vol", and "thickness" must be specified')
        if (provided_count == 1) and (eta_surf is None):
            raise ValueError('"eta_surf" must be provided alone or with one of "eta_vol" or "thickness"')
        if provided_count == 3:
            warn('All three of "eta_surf", "eta_vol", and "thickness" were provided; eta_surf will be recomputed from eta_vol and thickness.', UserWarning, stacklevel=2)

        def _validate_vector(name, values):
            if values.shape[0] != self.nregs:
                raise IndexError('Incorrect shape of "{0}", should be [nregs]'.format(name))
            if numpy.any(values <= 0.0):
                raise ValueError('All values in "{0}" must be > 0'.format(name))
            return numpy.ascontiguousarray(values, dtype=numpy.float64)

        eta_surf_input = None
        eta_vol_input = None
        thickness_input = None

        if eta_surf is not None:
            if provided_count == 3:
                if eta_surf.shape[0] != self.nregs:
                    raise IndexError('Incorrect shape of "eta_surf", should be [nregs]')
                eta_surf_input = numpy.ascontiguousarray(eta_surf, dtype=numpy.float64)
            else:
                eta_surf_input = _validate_vector('eta_surf', eta_surf)
        if eta_vol is not None:
            eta_vol_input = _validate_vector('eta_vol', eta_vol)
        if thickness is not None:
            thickness_input = _validate_vector('thickness', thickness)

        # Construct pointers for Fortran function
        eta_surf_ptr = c_void_p()
        eta_vol_ptr = c_void_p()
        thickness_ptr = c_void_p()

        if eta_surf_input is not None:
            eta_surf_ptr = eta_surf_input.ctypes.data_as(c_void_p)
        if eta_vol_input is not None:
            eta_vol_ptr = eta_vol_input.ctypes.data_as(c_void_p)
        if thickness_input is not None:
            thickness_ptr = thickness_input.ctypes.data_as(c_void_p)

        # Call consolidated Fortran function with all three parameters
        error_string = self._oft_env.get_c_errorbuff()
        thincurr_set_eta(self.tw_obj, eta_surf_ptr, eta_vol_ptr, thickness_ptr, error_string)
        if error_string.value != b'':
            raise Exception(error_string.value.decode())

    def get_thickness(self):
        '''! Get thickness values for model

        @returns `thickness` Thickness values for model [nregs]. Units: m
        '''
        thickness = numpy.zeros((self.nregs,), dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        thincurr_get_thickness(self.tw_obj,thickness,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value.decode())
        return thickness

    def compute_Rmat(self,copy_out=None):
        '''! Compute the resistance matrix for this model

        @param copy_out DEPRECATED: Copy matrix to python and store in `self.Rmat`?
        '''
        if copy_out is not None:
            warn(
                "`copy_out` argument is deprecated, as the matrix is now always constructed. This function will be removed in a future version.",
                DeprecationWarning,
                stacklevel=2
            )
        kr_loc = c_int_ptr()
        lc_loc = c_int_ptr()
        mat_loc = c_double_ptr()
        error_string = self._oft_env.get_c_errorbuff()
        thincurr_Rmat(self.tw_obj,ctypes.byref(kr_loc),ctypes.byref(lc_loc),ctypes.byref(mat_loc),error_string)
        if error_string.value != b'':
            raise Exception(error_string.value.decode())
        kr = numpy.ctypeslib.as_array(kr_loc,shape=(self.nelems+1,))
        nnz = kr[-1]-1
        lc = numpy.ctypeslib.as_array(lc_loc,shape=(nnz,))
        data = numpy.ctypeslib.as_array(mat_loc,shape=(nnz,))
        self.Rmat = scipy.sparse.csr_array((data.copy(), lc-1, kr-1))

    def cross_coupling(self,model2,cache_file=None):
        '''! Compute the mutual inductance between this and another ThinCurr model

        @param model2 The second model for mutual calculation
        @param cache_file Path to cache file to store/load matrix
        @result Mutual inductance matrix `(:,:)`
        '''
        Mmat = numpy.zeros((self.nelems,model2.nelems), dtype=numpy.float64)
        if cache_file is None:
            cache_string = self._oft_env.path2c("")
        else:
            cache_string = self._oft_env.path2c(cache_file)
        error_string = self._oft_env.get_c_errorbuff()
        thincurr_cross_coupling(self.tw_obj,model2.tw_obj,Mmat,cache_string,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value.decode())
        return Mmat

    def cross_eval(self,model2,field):
        '''! Compute the voltage/flux induced on another ThinCurr model from a current structure on this model

        @param model2 The second model for mutual calculation
        @param field One or more current fields
        @result Flux on `model2` from `field` on `self` `[field.shape[0],model2.nelems]`
        '''
        nrhs = field.shape[0]
        if field.shape[1] != self.nelems:
            raise IndexError('Incorrect shape of "field", should be [:,nelems]')
        vec_out = numpy.zeros((nrhs,model2.nelems), dtype=numpy.float64)
        vec_in = numpy.ascontiguousarray(field.copy(), dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        thincurr_cross_eval(self.tw_obj,model2.tw_obj,c_int(nrhs),vec_in,vec_out,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value.decode())
        return vec_out

    def get_regmat(self):
        '''! Compute the current regularization matrix for this model

        @result Regularization matrix `(:,:)`
        '''
        Rmat = numpy.zeros((self.nelems,3*self.nc), dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        thincurr_curr_regmat(self.tw_obj,Rmat,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value.decode())
        return Rmat

    def get_eigs(self,neigs,direct=False):
        '''! Compute eigenmodes of this model

        @param neigs Number of eigenvalues to compute
        @param direct Use direct solver?
        @result Eigenvalues `(neigs)`
        @result Eigenvectors `(neigs,:)`
        '''
        eig_vals = numpy.zeros((neigs,), dtype=numpy.float64)
        eig_vecs = numpy.zeros((neigs,self.nelems), dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        if self.Lmat_hodlr:
            thincurr_eigenvalues(self.tw_obj,c_bool(direct),c_int(neigs),eig_vals,eig_vecs,self.Lmat_hodlr,error_string)
        else:
            thincurr_eigenvalues(self.tw_obj,c_bool(direct),c_int(neigs),eig_vals,eig_vecs,c_void_p(),error_string)
        if error_string.value != b'':
            raise Exception(error_string.value.decode())
        return eig_vals, eig_vecs

    def compute_freq_response(self,fdriver=None,vdriver=None,freq=0.0,fr_limit=0,direct=False):
        '''! Compute frequence response of the current model to given driver voltages

        @param fdriver Real/Imaginary driver flux pair (M*I)
        @param vdriver Real/Imaginary driver voltage pair
        @param freq Frequency for response calculation [Hz] (unused if `fr_limit!=0`)
        @param fr_limit Frequency limit for calculation (0: none, 1: inductive, 2: resistive)
        @param direct Use direct solver?
        @result Real/Imaginary eddy current response
        '''
        if fdriver is not None:
            if vdriver is not None:
                raise ValueError('"fdriver" and "vdriver" cannot be specified simultaneously')
            # Assume fixed current V = -i*omega*M*I
            if fr_limit == 0:
                omega = 2.0*numpy.pi*freq
            else:
                omega = 1.0
            vdriver = fdriver.copy()
            vdriver[0,:] = omega*fdriver[1,:]
            vdriver[1,:] = -omega*fdriver[0,:]
        result = numpy.ascontiguousarray(vdriver.copy(), dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        if self.Lmat_hodlr:
            thincurr_freq_response(self.tw_obj,c_bool(direct),c_int(fr_limit),c_double(freq),result,self.Lmat_hodlr,error_string)
        else:
            thincurr_freq_response(self.tw_obj,c_bool(direct),c_int(fr_limit),c_double(freq),result,c_void_p(),error_string)
        if error_string.value != b'':
            raise Exception(error_string.value.decode())
        return result

    def run_td(self,dt=None,nsteps=None,times=None,coil_currs=None,coil_volts=None,full_volts=None,direct=False,
               status_freq=10,plot_freq=10,sensor_obj=None,sensor_values=None,lin_tol=1.E-6,lin_rtol=1.E-4,timestep_cn=True):
        '''! Perform a time-domain simulation

        @param dt Time step for simulation
        @param nsteps Number of steps to take
        @param times Simulation time array [s]
        @param coil_currs Current vs time array for Icoils `(:,n_icoils+1)` (first column is time)
        @param coil_volts Voltage vs time array for Vcoils `(:,n_vcoils+1)` (first column is time)
        @param full_volts Voltage vs time array for Vcoils `(:,nelems+1)` (first column is time)
        @param direct Use direct solver?
        @param status_freq Frequency to print status information
        @param plot_freq Frequency to save plot files (.rst restart files are written at this frequency)
        @param sensor_obj Sensor object to use
        @param lin_tol Tolerance for linear solver when `direct=False`
        @param lin_rtol Relative tolerance for linear solver when `direct=False`
        @param timestep_cn Use Crank-Nicolson timestep?

        @note Output files (.rst, floops.hist, jumpers.hist) are written to the directory
          specified by setup_io(basepath=...). By default they are written to the current
          working directory.
        '''
        vec_ic = numpy.zeros((self.nelems,), dtype=numpy.float64)
        if coil_currs is None:
            ncurr = c_int(0)
            coil_currs = numpy.zeros((1,1), dtype=numpy.float64)
        else:
            if coil_currs.shape[1]-1 != self.n_icoils:
                raise ValueError("# of currents in waveform does not match # of icoils")
            ncurr = c_int(coil_currs.shape[0])
            coil_currs = numpy.ascontiguousarray(coil_currs.transpose(), dtype=numpy.float64)
        volts_full = c_bool(False)
        sensor_ptr = c_void_p()
        if sensor_obj is not None:
            sensor_ptr = sensor_obj['ptr']
        sensor_values_ptr = c_void_p()
        if coil_volts is None:
            if full_volts is not None:
                if full_volts.shape[1]-1 != self.nelems:
                    raise ValueError("# of voltages in waveform does not match # of elements")
                nvolt = c_int(full_volts.shape[0])
                coil_volts = numpy.ascontiguousarray(full_volts.transpose(), dtype=numpy.float64)
                volts_full = c_bool(True)
                if sensor_values is not None:
                    if sensor_values.shape[0] != full_volts.shape[0]:
                        raise ValueError("# of timepoints in sensor waveform must match voltage waveform")
                    if sensor_values.shape[1]-1 != len(sensor_obj['names']):
                        raise ValueError("# of values in sensor waveform does not match number of sensors")
                    sensor_values = numpy.ascontiguousarray(sensor_values.transpose(), dtype=numpy.float64)
                    sensor_values_ptr = sensor_values.ctypes.data_as(c_double_ptr)
            else:
                nvolt = c_int(0)
                coil_volts = numpy.zeros((1,1), dtype=numpy.float64)
        else:
            if full_volts is not None:
                raise ValueError('"full_volts" and "coil_volts" cannot be used simultaneously, include coil voltages in "full_volts"')
            if coil_volts.shape[1]-1 != self.n_vcoils:
                raise ValueError("# of voltages in waveform does not match # of vcoils")
            nvolt = c_int(coil_volts.shape[0])
            coil_volts = numpy.ascontiguousarray(coil_volts.transpose(), dtype=numpy.float64)
        if times is not None:
            times = numpy.asarray(times, dtype=numpy.float64)
            if (times.ndim != 1) or (times.size < 2) or not numpy.all(numpy.isfinite(times)) or numpy.any(numpy.diff(times) <= 0.0):
                raise ValueError('"times" must be a finite, strictly increasing 1D array with at least two entries')
            times = numpy.ascontiguousarray(times)
            if nsteps is not None:
                raise ValueError('"nsteps" should not be specified if "times" is specified')
            if dt is not None:
                raise ValueError('"dt" should not be specified if "times" is specified')
            nsteps = times.shape[0]-1
        else:
            if dt is not None:
                if nsteps is None:
                    raise ValueError('"nsteps" must be specified if "dt" is specified')
                times = numpy.arange(0.0,dt*(nsteps+1),dt,dtype=numpy.float64)
            else:
                raise ValueError('Either "dt" or "times" must be specified')
        error_string = self._oft_env.get_c_errorbuff()
        if self.Lmat_hodlr:
            thincurr_time_domain(self.tw_obj,c_bool(direct),times,c_int(nsteps),c_double(lin_tol),c_double(lin_rtol),c_bool(timestep_cn),
                                 c_int(status_freq),c_int(plot_freq),vec_ic,sensor_ptr,ncurr,coil_currs,nvolt,coil_volts,volts_full,
                                 sensor_values_ptr,self.Lmat_hodlr,error_string)
        else:
            thincurr_time_domain(self.tw_obj,c_bool(direct),times,c_int(nsteps),c_double(lin_tol),c_double(lin_rtol),c_bool(timestep_cn),
                                 c_int(status_freq),c_int(plot_freq),vec_ic,sensor_ptr,ncurr,coil_currs,nvolt,coil_volts,volts_full,
                                 sensor_values_ptr,c_void_p(),error_string)
        if error_string.value != b'':
            raise Exception(error_string.value.decode())

    def plot_td(self,nsteps,compute_B=False,rebuild_sensors=False,plot_freq=10,sensor_obj=None,sensor_values=None):
        '''! Generate plot files for a time domain simulation that has already been run.

        @param nsteps Number of steps to take
        @param compute_B Compute B-field on grid vertices
        @param rebuild_sensors Recompute sensor signals (overwriting if present)
        @param plot_freq Frequency to load plot files (must match plot_freq used in run_td())
        @param sensor_obj Sensor object to use

        @note Reads .rst files from the directory specified by setup_io(basepath=...). Must
          match the basepath used when run_td() was called.
        '''
        sensor_ptr = c_void_p()
        if sensor_obj is not None:
            sensor_ptr = sensor_obj['ptr']
            if sensor_values is not None:
                if sensor_values.shape[1]-1 != len(sensor_obj['names']):
                    raise ValueError("# of values in sensor waveform does not match number of sensors")
                nsensor = c_int(sensor_values.shape[0])
                sensor_values = numpy.ascontiguousarray(sensor_values.transpose(), dtype=numpy.float64)
        if sensor_values is None:
            nsensor = c_int(0)
            sensor_values = numpy.zeros((1,1), dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        if self.Lmat_hodlr:
            thincurr_time_domain_plot(self.tw_obj,c_bool(compute_B),c_bool(rebuild_sensors),c_int(nsteps),c_int(plot_freq),sensor_ptr,
                                      sensor_values,nsensor,self.Lmat_hodlr,error_string)
        else:
            thincurr_time_domain_plot(self.tw_obj,c_bool(compute_B),c_bool(rebuild_sensors),c_int(nsteps),c_int(plot_freq),sensor_ptr,
                                      sensor_values,nsensor,c_void_p(),error_string)
        if error_string.value != b'':
            raise Exception(error_string.value.decode())

    def build_reduced_model(self,basis_set,filename='tCurr_reduced.h5',compute_B=False,sensor_obj=None):
        r'''! Build reduced model by projecting full model onto defined basis set of currents

        @param basis_set Basis set for projection `(nBasis,:)`
        @param filename Filename for saving reduced model
        @param compute_B Compute B-field reconstruction operators for reduced model?
        @param sensor_obj Sensor object to use
        @result Reduced model (see \ref ThinCurr_reduced)
        '''
        basis_set = numpy.ascontiguousarray(basis_set, dtype=numpy.float64)
        nbasis = c_int(basis_set.shape[0])
        sensor_ptr = c_void_p()
        if sensor_obj is not None:
            sensor_ptr = sensor_obj['ptr']
        cfilename = self._oft_env.path2c(filename)
        error_string = self._oft_env.get_c_errorbuff()
        if self.Lmat_hodlr:
            thincurr_reduce_model(self.tw_obj,cfilename,nbasis,basis_set,c_bool(compute_B),sensor_ptr,self.Lmat_hodlr,error_string)
        else:
            thincurr_reduce_model(self.tw_obj,cfilename,nbasis,basis_set,c_bool(compute_B),sensor_ptr,c_void_p(),error_string)
        if error_string.value != b'':
            raise Exception(error_string.value.decode())
        return ThinCurr_reduced(filename)


class ThinCurr_reduced:
    '''! Reduced ThinCurr thin-wall eddy current model class'''
    def __init__(self, filename):
        '''! Initialize Reduced ThinCurr object

        @param filename File containing reduced model
        '''
        with h5py.File(filename,'r') as file:
            mu0_scale = mu0 # Prior to addition of version flag magnetic units were saved for coils
            if 'ThinCurr_Version' in file:
                mu0_scale = 1.0
            ## Current potential basis set
            self.Basis = numpy.asarray(file['Basis'])
            ## Self-inductance matrix for reduced model
            self.L = numpy.asarray(file['L'])
            ## Resistance matrix for reduced model
            self.R = numpy.asarray(file['R'])
            ## B-field reconstruction operator
            self.B = None
            if 'Bx' in file:
                self.B = [numpy.asarray(file['Bx']), numpy.asarray(file['By']), numpy.asarray(file['Bz'])]
            ## Model-sensor mutual inductance matrix
            self.Ms = None
            if 'Ms' in file:
                self.Ms = numpy.asarray(file['Ms'])
            ## Model-coil mutual inductance matrix
            self.Mc = None
            ## B-field coil reconstruction operator
            self.Bc = None
            if 'Mc' in file:
                self.Mc = mu0_scale*numpy.asarray(file['Mc'])
                if 'Bx_c' in file:
                    self.Bc = mu0_scale*numpy.asarray([file['Bx_c'], file['By_c'], file['Bz_c']])
            ## Coil-sensor mutual inductance matrix
            self.Msc = None
            if 'Msc' in file:
                self.Msc = mu0_scale*numpy.asarray(file['Msc'])

    def reconstruct_potential(self,weights):
        r'''! Reconstruct full current potential on original grid

        @note To reconstruct the full current pass the output to @ref ThinCurr.reconstruct_current "reconstruct_current()"
        with the original model

        @param weights Reduced model basis weights
        @result Full current potential on original grid `(:)`
        '''
        return numpy.dot(weights,self.Basis)

    def reconstruct_Bfield(self,weights,coil_currs=None):
        '''! Reconstruct magnetic field on original grid

        @param weights Reduced model basis weights
        @param coil_currs Coil currents [A] (zero if not specified)
        @result Magnetic field on original grid `(:,3)`
        '''
        if (self.B is None):
            raise ValueError('Magnetic field reconstruction operator not part of this model')
        if coil_currs is not None:
            if (self.Bc is None):
                raise ValueError('Coil magnetic field reconstruction operator not part of this model')
            coil_currs = numpy.ascontiguousarray(coil_currs, dtype=numpy.float64).reshape(-1)
            if coil_currs.shape[0] != self.Bc[0].shape[0]:
                raise ValueError('Size of "coil_currs" does not match number of coils in reduced model')
        Bfield = numpy.zeros((self.B[0].shape[1],3))
        for i in range(3):
            Bfield[:,i] = numpy.dot(weights,self.B[i])
            if (self.Bc is not None) and (coil_currs is not None):
                Bfield[:,i] += numpy.dot(coil_currs,self.Bc[i])
        return Bfield

    def get_eigs(self):
        '''! Compute eigenmodes for reduced model

        @result Eigenvalues `(:)`
        @result Eigenvectors `(:,:)`
        '''
        eig_vals, eig_vecs = numpy.linalg.eig(numpy.dot(numpy.linalg.inv(self.R),self.L))
        sort_inds = (-eig_vals).argsort()
        return eig_vals[sort_inds], eig_vecs[sort_inds,:]

    def run_td(self,dt,nsteps,coil_currs,status_freq=10,plot_freq=10):
        r'''! Perform a time-domain simulation

        @param dt Time step for simulation
        @param nsteps Number of steps to take
        @param coil_currs Current vs time array for Icoils `(:,n_icoils+1)` (first index is time)
        @param status_freq Frequency to print status information
        @param plot_freq Frequency to save plot files
        @result Sensor signals dictionary
          - `time` Timebase [s] `(:)`,
          - `sensors` Sensor signals `(:,:)`
        @result Current history dictionary
          - `time` Timebase [s] `(:)`
          - `curr` Reduced model basis weights `(:,:)`,
          - `coil_curr` Coil currents [A / \f$ \mu_0 \f$ ] `(:,:)`
        '''
        Lforward = self.L - (dt/2.0)*self.R
        Lbackward = numpy.linalg.inv(self.L + (dt/2.0)*self.R)
        #
        vec_time = []
        vec_hist = []
        coil_hist = []
        sen_time = []
        sen_hist = []
        pot_tmp = numpy.zeros((self.L.shape[0],))
        t = 0.0
        print('Timestep {0} {1:12.4E} {2:12.4E}'.format(0,t,numpy.linalg.norm(pot_tmp)))
        vec_time.append(t)
        curr_tmp = numpy.zeros((coil_currs.shape[1]-1,))
        for j in range(coil_currs.shape[1]-1):
            curr_tmp[j] = numpy.interp(t,coil_currs[:,0],coil_currs[:,j+1],left=coil_currs[0,j+1],right=coil_currs[-1,j+1])
        coil_hist.append(curr_tmp)
        vec_hist.append(pot_tmp)
        if self.Ms is not None:
            sen_tmp = numpy.dot(pot_tmp,self.Ms)
            if self.Msc is not None:
                sen_tmp += numpy.dot(curr_tmp,self.Msc)
            sen_time.append(t)
            sen_hist.append(sen_tmp)
        #
        for i in range(nsteps):
            rhs = numpy.dot(pot_tmp,Lforward)
            if self.Mc is not None:
                dcurr_tmp = numpy.zeros((coil_currs.shape[1]-1,))
                for j in range(coil_currs.shape[1]-1):
                    dcurr_tmp[j] = numpy.interp(t+dt/4.0,coil_currs[:,0],coil_currs[:,j+1],left=coil_currs[0,j+1],right=coil_currs[-1,j+1])
                    dcurr_tmp[j] -= numpy.interp(t-dt/4.0,coil_currs[:,0],coil_currs[:,j+1],left=coil_currs[0,j+1],right=coil_currs[-1,j+1])
                    dcurr_tmp[j] += numpy.interp(t+dt*5.0/4.0,coil_currs[:,0],coil_currs[:,j+1],left=coil_currs[0,j+1],right=coil_currs[-1,j+1])
                    dcurr_tmp[j] -= numpy.interp(t+dt*3.0/4.0,coil_currs[:,0],coil_currs[:,j+1],left=coil_currs[0,j+1],right=coil_currs[-1,j+1])
                rhs -= numpy.dot(dcurr_tmp,self.Mc)
            pot_tmp = numpy.dot(rhs,Lbackward)
            t += dt
            if ((i+1) % status_freq) == 0:
                print('Timestep {0} {1:12.4E} {2:12.4E}'.format(i+1,t,numpy.linalg.norm(pot_tmp)))
            curr_tmp = numpy.zeros((coil_currs.shape[1]-1,))
            for j in range(coil_currs.shape[1]-1):
                curr_tmp[j] = numpy.interp(t,coil_currs[:,0],coil_currs[:,j+1],left=coil_currs[0,j+1],right=coil_currs[-1,j+1])
            if ((i+1) % plot_freq) == 0:
                vec_time.append(t)
                coil_hist.append(curr_tmp)
                vec_hist.append(pot_tmp)
            if self.Ms is not None:
                sen_tmp = numpy.dot(pot_tmp,self.Ms)
                if self.Msc is not None:
                    sen_tmp += numpy.dot(curr_tmp,self.Msc)
                sen_time.append(t)
                sen_hist.append(sen_tmp)
        #
        sensor_obj = {
            'time': numpy.array(sen_time),
            'sensors': numpy.array(sen_hist)
        }
        curr_obj = {
            'time': numpy.array(vec_time),
            'curr': numpy.array(vec_hist),
            'coil_curr': numpy.array(coil_hist)
        }
        return sensor_obj, curr_obj


class ThinCurr_RWM:

    def __init__(self, wall_model, plasma_model, plasma_h5, floops=None):
        '''
        Paramters:
            wall_model: ThinCurr class model of wall and coils
            plasma_model: ThinCurr class RWM plasma
            plasma_h5: plasma model hdf5 file
            floops: file path for flux loops sensors
        '''


        # walls
        self.tw_wall = wall_model
        # plasma
        self.tw_plasma = plasma_model
        self.plasma_h5=plasma_h5
        self.floops = floops

        self.rho = None
        self.R_inv = None
        self.tau = None
        self.mat_li = None
        self.sL_tot = None
        self.eig_vals = None
        self.eig_vecs = None
        self.sM_s = None

    def build_model_R_L_Mcoil(self):
        '''
        Compute the Resistance, Inductance, and coil mutual inductance matrices of the wall and plasma models
        '''

        # wall calcs
        self.tw_wall.compute_Mcoil()
        self.tw_wall.compute_Lmat()
        self.tw_wall.compute_Rmat(copy_out=True)


        # plasma calcs _____ can redo this...
        with h5py.File(self.plasma_h5, 'r+') as h5_file:
            self.mode_drive = np.asarray(h5_file['thincurr/driver'])      # specific from DCON generation and conversion? Specific for RWM. What was the DCON to this process?*****
        self.mode_drive_full = np.zeros((2,self.tw_plasma.nelems))


        # print(self.tw_plasma.n_vcoils, self.tw_plasma.nelems, self.mode_drive.shape)
        # mode drive which is read directly from plasma_h5
        # 1 13411 (2, 3201)

        if self.tw_plasma.n_vcoils > 0:
            self.mode_drive_full[:,:-self.tw_plasma.n_vcoils] = self.mode_drive
        else:
            self.mode_drive_full = self.mode_drive

        self.tw_plasma.compute_Mcoil()
        self.tw_plasma.compute_Lmat()
        self.tw_plasma.compute_Rmat(copy_out=True)  # _____


    def compute_rho(self, alpha, s):
        '''
        compute plasma reluctance matrix rho. Modifies vacuum mutual inductance matrices

        Parameters:
            alpha: Boozer torque parameter
            s: Boozer stability parameter
        Returns:
            rho: plasma reluctance matrix
        '''

        if self.mat_li is None:
            raise ValueError('L_p not calculated: use get matrices')

        L_w, L_c, L_p, M_wp, M_pw, M_wc, M_cw, M_pc, M_cp, R = self.mat_li

        P = np.zeros(L_p.shape, dtype=np.complex128)
        for j in range(L_p.shape[0]):
            if s!=0 or alpha!=0:
                P[j,j] = -1/complex(s,alpha)
            else:
                print('/0,0 :  s,alpha =', s, alpha)
                P[j,j] = 1E20
        self.rho = np.linalg.inv(L_p) @ (P-np.identity(L_p.shape[0]))

        return self.rho


    def compute_sL(self, alpha=None, s=None):
        '''
        Computes and returns plasma+wall total effective inductance matrix.
        Optionally intakes alpha and s, so rho can be automatically calculated.
        '''
        if self.rho is None:
            if alpha is None or s is None:
                raise ValueError('Alpha or S not defined')
            self.rho = self.compute_rho(alpha, s)

        rho=self.rho

        L_w, L_c, L_p, M_wp, M_pw, M_wc, M_cw, M_pc, M_cp, R = self.mat_li

        sL_w  = L_w  + M_wp @ (rho @ M_pw)   # parenthesis around last two terms for speed
        sL_wc = M_wc + M_wp @ (rho @ M_pc)
        sL_wd = M_wp + M_wp @ (rho @ L_p)
        sL_cw = M_cw + M_cp @ (rho @ M_pw)
        sL_c  = L_c  + M_cp @ (rho @ M_pc)
        sL_cd = M_cp + M_cp @ (rho @ L_p)
        sL_dw = M_pw + L_p  @ (rho @ M_pw)
        sL_dc = M_pc + L_p  @ (rho @ M_pc)
        rho_by_L_p  =  rho @ L_p
        sL_d  = L_p @ (np.identity(L_p.shape[0]) + rho_by_L_p)

        row1 = np.hstack((sL_w, sL_wc, sL_wd))
        row2 = np.hstack((sL_cw, sL_c, sL_cd))
        row3 = np.hstack((sL_dw, sL_dc, sL_d))
        self.sL_tot = np.vstack((row1, row2, row3))

        self.tau = None

        return self.sL_tot


    def _compute_R(self, R_w,R_c,R_p):
        '''
        combine the resistance matrices
        '''

        R = scipy.linalg.block_diag(R_w, R_c, R_p)
        self.R_inv = None
        self.tau = None
        return R

    # voltage _____

    def get_R_sL_submat(self):
        '''
        Compute,store,and return the 9 submatrices that compose the effective inductance matrix L. Also resistance matrix.
        Stores and returns these matrices in a list.
        #_____***** To-do: change to dictionary
        '''

        tw_wall = self.tw_wall
        tw_plasma = self.tw_plasma
        mode_drive_full = self.mode_drive_full
        mode_drive = self.mode_drive

        # wall matrices
        L_w = tw_wall.Lmat[:-tw_wall.n_vcoils,:-tw_wall.n_vcoils]
        R_w = tw_wall.Rmat[:-tw_wall.n_vcoils,:-tw_wall.n_vcoils]
        # Coil matrices
        L_c = tw_wall.Lmat[-tw_wall.n_vcoils:,-tw_wall.n_vcoils:]
        R_c = tw_wall.Rmat[-tw_wall.n_vcoils:,-tw_wall.n_vcoils:]
        # Wall,Coil Matrix
        M_cw = tw_wall.Lmat[-tw_wall.n_vcoils:,:-tw_wall.n_vcoils]
        #M_wc2 = tw_wall.Lmat[:-tw_wall.n_vcoils,-tw_wall.n_vcoils:]
        M_wc = M_cw.T  # check M_cw = tw_wall.Lmat[:-tw_wall.n_vcoils,-tw_wall.n_vcoils:].T


        # Plasma matrices
        if tw_plasma.n_vcoils==0:
            L_p_full = tw_plasma.Lmat                                # changed
            R_p_full = tw_plasma.Rmat                                # changed
            M_cp_full = tw_plasma.Lmat                               # changed
            qwerty = L_p_full @ mode_drive.T
            L_p = mode_drive @  qwerty
            R_p = mode_drive @ (R_p_full @ mode_drive.T)
            M_cp = M_cp_full @ mode_drive.T
            M_pc = M_cp.T
            M_pw_full = tw_plasma.cross_eval(tw_wall,mode_drive_full)
            M_pw = M_pw_full                                          # changed
            M_wp = M_pw.T
        else:
            L_p_full = tw_plasma.Lmat[:-tw_plasma.n_vcoils,:-tw_plasma.n_vcoils]
            R_p_full = tw_plasma.Rmat[:-tw_plasma.n_vcoils,:-tw_plasma.n_vcoils]
            # Plasma,Coil Matrix
            M_cp_full = tw_plasma.Lmat[-tw_plasma.n_vcoils:,:-tw_plasma.n_vcoils]

            # print(L_p_full.shape, tw_plasma.Lmat.shape, tw_plasma.n_vcoils, mode_drive.shape)

            qwerty = L_p_full @ mode_drive.T
            L_p = mode_drive @  qwerty
            R_p = mode_drive @ (R_p_full @ mode_drive.T)
            M_cp = M_cp_full @ mode_drive.T
            M_pc = M_cp.T
            #M_pc_full = tw_plasma.Lmat[:-tw_plasma.n_vcoils,-tw_plasma.n_vcoils:]
            #M_pc2 = np.dot(mode_drive,M_pc_full)
            M_pw_full = tw_plasma.cross_eval(tw_wall,mode_drive_full) # M_wp = M_w_p_full * modes^T
            M_pw = M_pw_full[:,0:-tw_wall.n_vcoils]
            M_wp = M_pw.T

        R = self._compute_R(R_w,R_c,R_p)
        self.mat_li = [L_w, L_c, L_p, M_wp, M_pw, M_wc, M_cw, M_pc, M_cp, R]
        return self.mat_li


    def compute_tau(self):
        '''
        Calculates and returns tau = -np.dot(self.R_inv, self.sL_tot)
        I' = tau I
        '''
        if self.sL_tot is None:
            print('calculating sL...')
            self.sL_tot = self.compute_sL()
        if self.R_inv is None:
            print('calculating R_inv...')
            self.R_inv = np.linalg.inv(self.mat_li[-1])

        self.tau = -np.dot(self.R_inv, self.sL_tot)
        return self.tau

    def compute_current_eigs(self, k=1, which='LR'):#, which_2='SR'):  #_____
        '''
        Computes, returns, and stores eigenvalues and eigenvectors
        Parameters:
            k: number of eigs
            which: scipy.eigs paramater to determine which eigs are calculated
        '''
        if self.R_inv is None:
            self.R_inv = np.linalg.inv(self.mat_li[-1])
        if self.tau is None:
            self.tau = -np.dot(self.R_inv, self.sL_tot)

        self.eig_vals, self.eig_vecs = eigs(self.tau, k=k, which=which )

        return self.eig_vals, self.eig_vecs


    def save_curr_eigs(self, save_eigs_num):
        '''
        saves eigs with build_xdmf
        '''
        if self.eig_vecs is None:
            print('no eig_vecs stored')
            return
        eig_vecs = self.eig_vecs
        if save_eigs_num > eig_vecs.shape[1]:
            print(f'only {eig_vecs.shape[1]} eigs are stored')
            return

        eig_vecs2 = eig_vecs.T[:,0:self.tw_wall.nelems] #np vs nelems
        r_evs = np.real(eig_vecs2)
        i_evs = np.imag(eig_vecs2)

        for n in range(save_eigs_num):
            self.tw_wall.save_current(r_evs[n,:], f'Jr_{n}_wall')
            self.tw_wall.save_current(i_evs[n,:], f'Ji_{n}_wall')
        build_XDMF(path='.') #_____
