#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
'''! Core definitions for TokaMaker Grad-Shafranov functionality

@authors Chris Hansen
@date May 2023
@ingroup doxy_oft_python
'''
import copy
import collections
import ctypes
import numbers
import sys
import weakref
from warnings import warn
import numpy
from scipy.linalg import lu_factor, lu_solve
from ._interface import *
from .util import eval_green_matrix
from scipy.spatial import cKDTree
from .cocos import _writer_plan, _rewrite_native_geqdsk
from ..fe import Lagrange_2D_field_interpolator


## Bootstrap current profiles of get_boot_profs, in the Fortran `boot_prof_names` order
_BOOT_PROF_NAMES = ('psi_n', 'jdotB_bs_raw', 'jphi_bs_raw', 'jphi_pd_raw', 'jphi_total', 'jphi_bs',
                    'jphi_pd', 'jphi_ind', 'jphi_saw', 'jphi_fixed')

def _read_only_copy(array):
    '''! Copy an array and mark the copy as read-only

    Used for values that follow the Fortran solution, so that writing to a returned array raises an exception
    instead of only changing the copy

    @param array Array to copy
    @result Read-only copy of `array`
    '''
    array = array.copy()
    array.flags.writeable = False
    return array


def create_prof_file(self, filename, profile_dict, name):
    '''! Create profile input file to be read by load_profiles()

    @param filename Name of input file, see options in set_profiles()
    @param profile_dict Dictionary object containing profile values ['y'] and sampled locations ['x'],
    in normalized Psi unless ['coord'] is 'phi_n' (normalized toroidal flux)
    @param filename Name of input quantity, see options in set_profiles()
    '''
    coord = profile_dict.get('coord','psi_n')
    if coord not in ('psi_n','phi_n'):
        raise ValueError('Invalid coord "{0}" for {1} profile, must be "psi_n" or "phi_n"'.format(coord, name))
    if coord == 'phi_n':  # Value profiles keep their values, derivative profiles are derivatives w.r.t. toroidal flux
        value = profile_dict['type'].startswith('jphi') or name in ('Te','Ti','ne','ni','Zeff','eta','jphi_fixed','jphi_saw')
        coord = 'phi_n_val' if value else 'phi_n_deriv'
    file_lines = [profile_dict['type'] if coord == 'psi_n' else '{0} {1}'.format(profile_dict['type'], coord)]
    if profile_dict['type'] == 'flat':
        pass
    elif (profile_dict['type'] == 'linterp') or (profile_dict['type'] == 'jphi-linterp') \
            or (profile_dict['type'] == 'jphi-split-bootstrap'):
        x = profile_dict.get('x',None)
        if x is None:
            raise KeyError('No array "x" for piecewise linear profile.')
        else:
            x = numpy.array(x.copy())
        y = profile_dict.get('y',None)
        if y is None:
            raise KeyError('No array "y" for piecewise linear profile.')
        else:
            y = numpy.array(y.copy())
        if numpy.min(numpy.diff(x)) < 0.0:
            raise ValueError("psi values in {0} profile must be monotonically increasing".format(name))
        if (x[0] < 0.0) or (x[-1] > 1.0):
            raise ValueError("Invalid psi values in {0} profile ({1}, {2})".format(name, x[0], x[-1]))
        if self.psi_convention == 0:
            x = 1.0 - x
            sort_inds = x.argsort()
            x = x[sort_inds]
            y = y[sort_inds]
        elif self.psi_convention == 1:
            pass
        else:
            raise ValueError('Unknown convention type, must be 0 (tokamak) or 1 (spheromak)')
        file_lines += [
            "{0} {1}".format(x.shape[0]-1, y[0]),
            "{0}".format(" ".join(["{0}".format(val) for val in x[1:]])),
            "{0}".format(" ".join(["{0}".format(val) for val in y[1:]]))
        ]
    elif (profile_dict['type'] == 'mlinterp') or (profile_dict['type'] == 'jphi-mlinterp'):
        if profile_dict['type'] == 'jphi-mlinterp':
            raise NotImplementedError('jphi-mlinterp profile type not currently implemented')
        x = profile_dict.get('x',None)
        if x is None:
            raise KeyError('No array "x" for piecewise linear profile.')
        else:
            x = numpy.array(x).copy()
        y_basis = profile_dict.get('y_basis',None)
        if y_basis is None:
            raise KeyError('No array "y_basis" for multi-linear profile.')
        else:
            y_basis = numpy.array(y_basis).copy()
        if y_basis.shape[1] != x.shape[0]:
            raise ValueError('Dimension 1 of "y_basis" must match length of "x" for multi-linear profile.')
        weights = profile_dict.get('weights',None)
        if weights is None:
            raise KeyError('No array "weights" for multi-linear profile.')
        else:
            weights = numpy.array(weights).copy()
        if y_basis.shape[0] != weights.shape[0]+1:
            raise ValueError('Dimension 0 of "y_basis" must be 1 larger than the length of "weights" for multi-linear profile.')
        if numpy.min(numpy.diff(x)) < 0.0:
            raise ValueError("psi values in {0} profile must be monotonically increasing".format(name))
        if (x[0] < 0.0) or (x[-1] > 1.0):
            raise ValueError("Invalid psi values in {0} profile ({1}, {2})".format(name, x[0], x[-1]))
        if self.psi_convention == 0:
            x = 1.0 - x
            sort_inds = x.argsort()
            x = x[sort_inds]
            ynew = []
            for y in y_basis:
                ynew.append(y[sort_inds])
            y_basis = numpy.array(ynew)
        elif self.psi_convention == 1:
            pass
        else:
            raise ValueError('Unknown convention type, must be 0 (tokamak) or 1 (spheromak)')
        file_lines += [
            "{0}".format(x.shape[0]-1),
            "{0}".format(" ".join(["{0}".format(val) for val in x[1:]])),
            "{0}".format(y_basis.shape[0]),
            "{0}".format(" ".join(["{0}".format(val) for val in weights]))
        ]
        for y in y_basis:
            file_lines += ["{0}".format(" ".join(["{0}".format(val) for val in y]))]
    else:
        raise KeyError('Invalid profile type ("flat", "linterp", "jphi-linterp", "jphi-split-bootstrap", "mlinterp", "jphi-mlinterp")')
    with open(filename, 'w+') as fid:
        fid.write("\n".join(file_lines))


## Bootstrap options and their defaults (as in the Fortran `boot_ops` type); value types set the conversions
_BOOT_OPS_DEFAULTS = {
    'isolate_edge_jbs': False,
    'scale_jbs': 1.0,
    'djbs_tol': 1.0e-4,
    'diagnose_bs': False,
    'taper_edge_jphi': False,
    'taper_edge_psi0': 0.999,
    'taper_edge_shape': 2,
    'saw_q_s': 0.0,
    'saw_dq': 0.03,
    'saw_tol': 1.0e-4,
    'saw_relax': 1.0,
    'saw_ramp': 0.01,
    'saw_rule': 2,
}


## Keyword inputs of @ref TokaMaker.TokaMaker.solve_bootstrap "solve_bootstrap" kept between calls and in saved files
_BOOT_INPUT_KEYS = ('F0', 'pres_prof', 'p_fixed_prof', 'jphi_fixed_prof', 'jphi_saw_prof', 'coord')


def _save_boot_inputs(filename, inputs):
    '''! Write the kept `solve_bootstrap` keyword inputs to group `tokamaker/BOOT_INPUTS` of a saved equilibrium

    @param filename Saved equilibrium file (HDF5, opened for appending)
    @param inputs Dictionary of kept keyword inputs (keys `_BOOT_INPUT_KEYS`; `None` values are skipped)
    '''
    import h5py
    with h5py.File(filename, 'a') as fid:
        tok = fid.require_group('tokamaker')
        if 'BOOT_INPUTS' in tok:
            del tok['BOOT_INPUTS']
        grp = tok.create_group('BOOT_INPUTS')
        for key, val in inputs.items():
            if val is None:
                continue
            if isinstance(val, dict):
                sub = grp.create_group(key)
                for k, v in val.items():
                    if isinstance(v, str):
                        sub.attrs[k] = v
                    else:
                        sub.create_dataset(k, data=numpy.asarray(v, dtype=numpy.float64))
            else:
                grp.attrs[key] = val if isinstance(val, str) else float(val)


def _load_boot_inputs(filename):
    '''! Read the kept `solve_bootstrap` keyword inputs from a saved equilibrium

    @param filename Saved equilibrium file (HDF5)
    @result Dictionary of kept keyword inputs (keys `_BOOT_INPUT_KEYS`), or `None` if the file has none
    '''
    import h5py
    def _str(v):
        return v.decode() if isinstance(v, bytes) else v
    with h5py.File(filename, 'r') as fid:
        if 'tokamaker/BOOT_INPUTS' not in fid:
            return None
        grp = fid['tokamaker/BOOT_INPUTS']
        inputs = dict.fromkeys(_BOOT_INPUT_KEYS)
        for key, val in grp.attrs.items():
            val = _str(val)
            inputs[key] = val if isinstance(val, str) else float(val)
        for key, sub in grp.items():
            prof = {k: numpy.array(sub[k]) for k in sub}
            prof.update({k: _str(v) for k, v in sub.attrs.items()})
            inputs[key] = prof
    return inputs


def _boot_state_message(boot_ops, inputs):
    '''! One-line summary of a loaded bootstrap state (options and kept keyword inputs)

    @param boot_ops Dictionary of `solve_bootstrap` options
    @param inputs Dictionary of kept keyword inputs, or `None`
    @result Summary string
    '''
    opts = ', '.join(f'{k}={v!r}' for k, v in boot_ops.items())
    kept = []
    for key, val in (inputs or {}).items():
        if val is None:
            continue
        kept.append(key if isinstance(val, dict) else f'{key}={val!r}')
    return ('Bootstrap state loaded with its solve_bootstrap options and keyword inputs retained. '
            'Options: ' + opts + '. Keyword inputs: '
            + (', '.join(kept) if kept else 'none') + '. Run boot_reset() to return them to their defaults.')


def _user_stacklevel():
    r'''! Get the `stacklevel` that attributes a warning raised by the caller to the code outside this module, for
    methods that are called directly or through a wrapper (Python hides a `DeprecationWarning` attributed to a library)

    @result Value of `stacklevel` for `warn()`
    '''
    level = 1
    frame = sys._getframe(1)
    while (frame.f_back is not None) and (frame.f_globals.get('__name__') == __name__):
        frame = frame.f_back
        level += 1
    return level


def _warn_unconverged_modes(nmissing, nmodes):
    r'''! Warn if an eigenvalue solve did not converge all of the requested modes

    @param nmissing Number of modes that did not converge
    @param nmodes Number of modes requested
    '''
    if nmissing > 0:
        warn("Only {0} of {1} modes converged: the others are returned last, with zero eigenvectors".format(nmodes-nmissing,nmodes),
             stacklevel=_user_stacklevel())


class tokamaker_settings:
    r'''! TokaMaker settings class'''
    def __init__(self):
        ## Print 'performance' information (eg. iteration count) during run?
        self.pm = True
        ## Perform free-boundary calculation? (see \ref doc_tokamaker_model_options_bc)
        self.free_boundary = True
        ## Do not search for X-points when determining LCFS?
        self.limited_only = False
        ## Use dipole mode (see \ref doc_tokamaker_model_options_dipole)
        self.dipole_mode = False
        ## Use mirror mode, which requires limiter points (see \ref doc_tokamaker_model_options_mirror)
        self.mirror_mode = False
        ## Maximum NL iteration count for G-S solver
        self.maxits = 40
        ## Parallel current source formulation used (0 -> define \f$F'\f$, 1 -> define \f$F*F'\f$;
        ## see \ref doc_tokamaker_model_options_source)
        self.mode = 1
        ## Field-line tracer for flux surfaces not handled by the contour method (1 -> LSODE, 3 -> Runge-Kutta with steps limited at cell boundaries)
        self.trace_type = 3
        ## Rule for the plasma source and the plasma integrals in cells crossed by the LCFS (1 -> cut-cell quadrature:
        ## integrate over the part of each cell inside the LCFS, continuous in \f$ \psi \f$; 0 -> test each
        ## quadrature point, the rule before cut cells; see \ref doc_gs_main_lcfs)
        self.lcfs_rule = 1
        ## Under-relaxation factor for NL fixed-point iteration
        self.urf = 0.2
        ## Convergence tolerance for NL solver
        self.nl_tol = 1.E-6
        ## Minimum magnetic axis major radius, used to catch 'lost' equilibria (see \ref doc_tokamaker_model_options_lim)
        self.rmin = 0.0
        ## Maximum vertical range for limiter points, can be used to exclude complex diverter regions
        ## (see \ref doc_tokamaker_model_options_lim)
        self.lim_zmax = 1.E99
        ## Weight for global F*F' targets when treated as soft constraints (negative for hard constraints)
        self.ffp_target_weight = -1.0
        ## Weight for global P' targets when treated as soft constraints (negative for hard constraints)
        self.pp_target_weight = -1.0
        ## Weight for global O-point targets when treated as soft constraints (negative for hard constraints)
        self.opoint_target_weight = -1.0
        ## File containing additional limiter points not included in mesh (default: 'none'). These points
        ## can be replaced after setup using \ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.set_limiter_points "set_limiter_points()"
        ## (see \ref doc_tokamaker_model_options_lim)
        self.limiter_file = None
        # Must be added last
        self._initialized = True

    def __setattr__(self, name, value):
        # Check if the attribute is being created for the first time after initialization
        if (name not in self.__dict__) and hasattr(self, '_initialized'):
            raise AttributeError(f"Cannot add new attribute '{name}' to tokamaker_settings")
        super().__setattr__(name, value)

    def get_c_struct(self,oft_env):
        r'''! Get C struct representation of settings for passing to TokaMaker Fortran API'''
        if self.ffp_target_weight*self.pp_target_weight <= 0.0:
            raise ValueError("Both `ffp_target_weight` and `pp_target_weight` must be negative (hard constraint) or positive (soft constraint)")
        if (self.ffp_target_weight <= 0.0) and (self.opoint_target_weight > 0.0):
            raise ValueError("If `opoint_target_weight` is positive, both `ffp_target_weight` and `pp_target_weight` must be positive as well (soft constraint)")
        if self.trace_type not in (1, 3):
            raise ValueError("`trace_type` must be 1 (LSODE) or 3 (Runge-Kutta)")
        if (not isinstance(self.lcfs_rule, numbers.Integral)) or isinstance(self.lcfs_rule, (bool, numpy.bool_)) \
                or (self.lcfs_rule not in (0, 1)):
            raise ValueError("`lcfs_rule` must be 0 (point test) or 1 (cut-cell quadrature)")
        c_struct_instance = tokamaker_settings_cstruct()
        c_struct_instance.pm = self.pm
        c_struct_instance.free_boundary = self.free_boundary
        c_struct_instance.limited_only = self.limited_only
        c_struct_instance.dipole_mode = self.dipole_mode
        c_struct_instance.mirror_mode = self.mirror_mode
        c_struct_instance.maxits = self.maxits
        c_struct_instance.mode = self.mode
        c_struct_instance.trace_type = self.trace_type
        c_struct_instance.lcfs_rule = int(self.lcfs_rule)
        c_struct_instance.urf = self.urf
        c_struct_instance.nl_tol = self.nl_tol
        c_struct_instance.rmin = self.rmin
        c_struct_instance.lim_zmax = self.lim_zmax
        c_struct_instance.ffp_target_weight = self.ffp_target_weight
        c_struct_instance.pp_target_weight = self.pp_target_weight
        c_struct_instance.opoint_target_weight = self.opoint_target_weight
        c_struct_instance.limiter_file = oft_env.path2c(self.limiter_file) if self.limiter_file else None
        return c_struct_instance


class TokaMaker():
    '''! TokaMaker G-S solver class'''
    def __init__(self,OFT_env):
        '''! Initialize TokaMaker object

        @param OFT_env OFT runtime environment object (See @ref OpenFUSIONToolkit._core.OFT_env "OFT_env")
        '''
        ## OFT execution environment
        self._oft_env = OFT_env
        ## Internal Grad-Shafranov object (@ref psi_grad_shaf.gs_factory "gs_factory")
        self._tMaker_ptr = c_void_p()
        ## Internal FE representation object
        self._fe_ptr = c_void_p()
        ## Internal Grad-Shafranov object (@ref psi_grad_shaf.gs_equil "gs_equil")
        self._tMaker_equil = None
        ## All existing equilibrium objects for this model, including copies (weak references, see `reset()`)
        self._equilibria = weakref.WeakSet()
        ## Internal mesh object
        self._mesh_ptr = c_void_p()
        ## General settings object
        self.settings = tokamaker_settings()
        ## Conductor definition dictionary
        self._cond_dict = {}
        ## Vacuum definition dictionary
        self._vac_dict = {}
        ## Coil definition dictionary
        self._coil_dict = {}
        ## Coil set definitions, including sub-coils
        self.coil_sets = {}
        ## Virtual coils, if present (currently only `'#VSC'`)
        self._virtual_coils = {'#VSC': {'id': -1 ,'facs': {}}}
        ## Voltage coils dictionary. Currently only used for plotting on python side.
        self._vcoils = {}
        ## Coil set names in order of id number
        self.coil_set_names = []
        ## Distribution coils, only (currently) saved for plotting utility
        self.dist_coils = {}
        ## Vacuum F value
        self._F0 = 0.0
        ## Normalized flux convention (0 -> tokamak, 1 -> spheromak)
        self.psi_convention = 0
        ## Number of regions in mesh
        self.nregs = -1
        ## Number of coils in mesh
        self.ncoils = -1
        ## Number of points in mesh
        self.np = -1
        ## Number of cells in mesh
        self.nc = -1
        ## Mesh vertices [np,3] (last column should be all zeros)
        self.r = None
        ## Mesh triangles [nc,3]
        self.lc = None
        ## Mesh regions [nc]
        self.reg = None
        ## Number of vacuum regions in mesh
        self.nvac = 0
        ## Limiting contour
        self.lim_contour = None
        ## Limiting contours (if multiple)
        self.lim_contours = None
        ## Coil mutual inductance matrix [ncoils,ncoils]
        self.Lcoils = None
        ## View of the Fortran array that `Lcoils` is copied from
        self._Lcoils_ref = None

    def __del__(self):
        '''! Free Fortran-side objects by calling `reset()` before object is deleted or GC'd'''
        self.reset()

    def reset(self):
        '''! Reset G-S object to enable loading a new mesh and coil configuration

        @note Equilibrium objects from this model (eg. from `solve()` or `copy_eq()`) and field interpolators use
        its mesh, so they cannot be used after this call and raise an exception instead
        '''
        if not self._tMaker_ptr:
            return # Nothing to do
        for equil in list(self._equilibria):
            equil._invalidate()
        if self._tMaker_equil is not None:
            # Weak references may already be cleared when this object is GC'd
            self._tMaker_equil._invalidate()
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_destroy(self._tMaker_ptr,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        # Existing interpolators share this pointer object, so they can detect that the FE representation is gone
        self._fe_ptr.value = None
        self.nregs = -1
        self.np = -1
        # Reset defaults
        self._tMaker_ptr = c_void_p()
        self._fe_ptr = c_void_p()
        self._tMaker_equil = None
        self._mesh_ptr = c_void_p()
        self.settings = tokamaker_settings()
        self._cond_dict = {}
        self._vac_dict = {}
        self._coil_dict = {}
        self._vcoils = {}
        self.coil_sets = {}
        self._virtual_coils = {'#VSC': {'id': -1 ,'facs': {}}}
        self._F0 = 0.0
        self.nregs = -1
        self.ncoils = -1
        self.np = -1
        self.nc = -1
        self.r = None
        self.lc = None
        self.reg = None
        self.nvac = 0
        self.lim_contour = None
        self.lim_contours = None
        self.Lcoils = None
        self._Lcoils_ref = None
        self.dist_coils = {}

    def print_ascii_logo(self, italic=True):
        '''! Print TokaMaker ASCII logo

        @param italic Print italicized logo?'''
        if italic:
            print(r'''
  ______      __         __  ___      __
 /_  __/___  / /______ _/  |/  /___ _/ /_____  _____
  / / / __ \/ //_/ __ `/ /|_/ / __ `/ //_/ _ \/ ___/
 / / / /_/ / ,< / /_/ / /  / / /_/ / ,< /  __/ /
/_/  \____/_/|_|\__,_/_/  /_/\__,_/_/|_|\___/_/
''')
        else:
            print(r'''
 _____     _         __  __       _
|_   _|__ | | ____ _|  \/  | __ _| | _____ _ __
  | |/ _ \| |/ / _` | |\/| |/ _` | |/ / _ \ '__|
  | | (_) |   < (_| | |  | | (_| |   <  __/ |
  |_|\___/|_|\_\__,_|_|  |_|\__,_|_|\_\___|_|
''')
    def setup_model(self,r=None,lc=None,reg=None,mesh_file=None,cond_dict=None,coil_dict=None,order=2,F0=0.0,full_domain=False):
        r'''! Setup full G-S solver (mesh, regions, and finite element space)

        A mesh should be specified by passing "r", "lc", and optionally "reg" or using a "mesh_file".
        When a region is specified the following ordering should apply:
          - 1: Plasma region
          - 2: Vacuum/air regions
          - 3+: Conducting regions and coils

        @note `cond_dict` and `coil_dict` are modified in place: vacuum entries (those with
        a `vac_id`) are removed from `cond_dict` and a `name` field is added to each entry of
        `coil_dict`. Pass copies if the originals are needed unchanged.

        @note If setup fails part way (eg. due to an invalid `reg_id`), the object is reset with
        \ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.reset "reset()" before the exception is
        re-raised, so this method can be called again directly once the issue is fixed. Any
        modified `settings` are retained through this reset.

        @param r Mesh point list [np,2]
        @param lc Mesh cell list [nc,3] (base zero)
        @param reg Mesh region list [nc] (base one)
        @param mesh_file Filename containing mesh to load (native format only)
        @param cond_dict Dictionary specifying conducting regions
        @param coil_dict Dictionary specifying coil regions
        @param order Order of FE representation to use
        @param F0 Vacuum \f$F(\psi)\f$ value (B0*R0)
        @param full_domain If `True` the full domain will be used for the G-S solve (only one region is allowed)
        '''
        # Check before setup so an existing model is not reset below
        if (self.nregs != -1) or (self.np != -1):
            raise ValueError('Model already setup, must call "reset" before calling "setup_model" again')
        try:
            self._setup_mesh(r=r,lc=lc,reg=reg,mesh_file=mesh_file)
            self._setup_regions(cond_dict=cond_dict,coil_dict=coil_dict)
            self._setup_fe(order=order,F0=F0,full_domain=full_domain)
        except Exception:
            # Return to a clean state (keeping user settings) so setup can be retried
            settings = self.settings
            try:
                self.reset()
            except Exception as reset_err:
                # Do not replace the original error with one from cleanup
                warn(
                    "Failed to reset TokaMaker object after setup error, call `reset()` before retrying: {0}".format(reset_err),
                    RuntimeWarning,
                    stacklevel=2
                )
            self.settings = settings
            raise

    def setup_mesh(self,r=None,lc=None,reg=None,mesh_file=None):
        '''! Setup mesh for static and time-dependent G-S calculations

        @deprecated Use `setup_model()` instead.

        A mesh should be specified by passing "r", "lc", and optionally "reg" or using a "mesh_file".
        When a region is specified the following ordering should apply:
          - 1: Plasma region
          - 2: Vacuum/air regions
          - 3+: Conducting regions and coils

        @param r Mesh point list [np,2]
        @param lc Mesh cell list [nc,3] (base zero)
        @param reg Mesh region list [nc] (base one)
        @param mesh_file Filename containing mesh to load (native format only)
        '''
        warn(
            "`setup_mesh()` is deprecated, use `setup_model()` to perform mesh, region, and FE setup in one call instead. This function will be removed in a future version.",
            DeprecationWarning,
            stacklevel=2
        )
        self._setup_mesh(r=r,lc=lc,reg=reg,mesh_file=mesh_file)

    def _setup_mesh(self,r=None,lc=None,reg=None,mesh_file=None):
        '''! Setup mesh for static and time-dependent G-S calculations

        A mesh should be specified by passing "r", "lc", and optionally "reg" or using a "mesh_file".
        When a region is specified the following ordering should apply:
          - 1: Plasma region
          - 2: Vacuum/air regions
          - 3+: Conducting regions and coils

        @param r Mesh point list [np,2]
        @param lc Mesh cell list [nc,3] (base zero)
        @param reg Mesh region list [nc] (base one)
        @param mesh_file Filename containing mesh to load (native format only)
        '''
        if self.nregs != -1:
            raise ValueError('Mesh already setup, must call "reset" before loading new mesh')
        nregs = c_int()
        if mesh_file is not None:
            ndim = c_int(-1)
            rfake = numpy.ones((1,1),dtype=numpy.float64)
            lcfake = numpy.ones((1,1),dtype=numpy.int32)
            regfake = numpy.ones((1,),dtype=numpy.int32)
            self._oft_env.oft_in_groups['mesh_options'] = {'cad_type': "0"}
            self._oft_env.oft_in_groups['native_mesh_options'] = {'filename': '"{0}"'.format(mesh_file)}
            self._oft_env.update_oft_in()
            oft_setup_smesh(ndim,ndim,rfake,ndim,ndim,lcfake,regfake,ctypes.byref(nregs),ctypes.byref(self._mesh_ptr))
        elif r is not None:
            r = numpy.ascontiguousarray(r, dtype=numpy.float64)
            lc = numpy.ascontiguousarray(lc, dtype=numpy.int32)
            ndim = c_int(r.shape[1])
            np = c_int(r.shape[0])
            npc = c_int(lc.shape[1])
            nc = c_int(lc.shape[0])
            if reg is None:
                reg = numpy.ones((nc.value,),dtype=numpy.int32)
            else:
                if reg.min() <= 0:
                    raise ValueError('Invalid "reg" array, values must be >= 0')
                reg = numpy.ascontiguousarray(reg, dtype=numpy.int32)
            oft_setup_smesh(ndim,np,r,npc,nc,lc+1,reg,ctypes.byref(nregs),ctypes.byref(self._mesh_ptr))
        else:
            raise ValueError('Mesh filename (native format) or mesh values required')
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_alloc(ctypes.byref(self._tMaker_ptr),self._mesh_ptr,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        self.update_settings()
        self.nregs = nregs.value

    def setup_regions(self,cond_dict=None,coil_dict=None):
        '''! Define mesh regions (coils and conductors)

        @deprecated Use `setup_model()` instead.

        @param cond_dict Dictionary specifying conducting regions
        @param coil_dict Dictionary specifying coil regions
        '''
        warn(
            "`setup_regions()` is deprecated, use `setup_model()` to perform mesh, region, and FE setup in one call instead. This function will be removed in a future version.",
            DeprecationWarning,
            stacklevel=2
        )
        self._setup_regions(cond_dict=cond_dict,coil_dict=coil_dict)

    def _setup_regions(self,cond_dict=None,coil_dict=None):
        r'''! Define mesh regions (coils and conductors)

        @note `cond_dict` and `coil_dict` are modified in place (see \ref setup_model "setup_model()")

        @param cond_dict Dictionary specifying conducting regions
        @param coil_dict Dictionary specifying coil regions
        '''
        if cond_dict is None:
            cond_dict = {}
        if coil_dict is None:
            coil_dict = {}
        xpoint_mask = numpy.zeros((self.nregs,),dtype=numpy.int32)
        xpoint_mask[0] = 1
        eta_vals = -2.0*numpy.ones((self.nregs,),dtype=numpy.float64)
        eta_vals[0] = -1.0
        contig_flag = numpy.ones((self.nregs,),dtype=numpy.int32)
        # Process conductors and vacuum regions
        self._vac_dict = {}
        for key in cond_dict:
            if 'vac_id' in cond_dict[key]:
                self._vac_dict[key] = cond_dict[key]
            else:
                eta_vals[cond_dict[key]['reg_id']-1] = cond_dict[key]['eta']/mu0
                if cond_dict[key].get('noncontinuous',False):
                    contig_flag[cond_dict[key]['reg_id']-1] = 0
            xpoint_mask[cond_dict[key]['reg_id']-1] = int(cond_dict[key].get('allow_xpoints',False))
            if cond_dict[key].get('inner_limiter',False):
                contig_flag[cond_dict[key]['reg_id']-1] = -1
        # Remove vacuum regions
        for key in self._vac_dict:
            del cond_dict[key]
        self._cond_dict = cond_dict
        # Process coils
        nCoils = 0
        self.coil_sets = {}
        for key in coil_dict:
            xpoint_mask[coil_dict[key]['reg_id']-1] = int(coil_dict[key].get('allow_xpoints',False))
            eta_vals[coil_dict[key]['reg_id']-1] = -1.0
            coil_set = coil_dict[key].get('coil_set',key)
            if coil_set not in self.coil_sets:
                self.coil_sets[coil_set] = {
                    'id': nCoils,
                    'net_turns': 0.0,
                    'sub_coils': []
                }
                nCoils += 1
            coil_dict[key]['name'] = key
            self.coil_sets[coil_set]['sub_coils'].append(coil_dict[key])
            self.coil_sets[coil_set]['sub_coils'][-1]['name'] = key
            self.coil_sets[coil_set]['net_turns'] += coil_dict[key].get('nturns',1.0)
        self._coil_dict = coil_dict
        # Mark vacuum regions
        self.nvac = 0
        for i in range(self.nregs):
            if eta_vals[i] < -1.5:
                eta_vals[i] = 1.E10
                self.nvac += 1
        self.coil_set_names = ['' for _ in range(nCoils)]
        coil_nturns = numpy.zeros((nCoils, self.nregs))
        for key in self.coil_sets:
            self.coil_set_names[self.coil_sets[key]['id']] = key
            for sub_coil in self.coil_sets[key]['sub_coils']:
                coil_nturns[self.coil_sets[key]['id'],sub_coil['reg_id']-1] = sub_coil.get('nturns',1.0)
        cstring = self._oft_env.path2c('none')
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_setup_regions(self._tMaker_ptr,cstring,eta_vals,contig_flag,xpoint_mask,coil_nturns,nCoils,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)

    def setup(self,order=2,F0=0.0,full_domain=False):
        r'''! Setup G-S solver

        @deprecated Use `setup_model()` instead.

        @param order Order of FE representation to use
        @param F0 Vacuum \f$F(\psi)\f$ value (B0*R0)
        @param full_domain If `True` the full domain will be used for the G-S solve (only one region is allowed)
        '''
        warn(
            "`setup()` is deprecated, use `setup_model()` to perform mesh, region, and FE setup in one call instead. This function will be removed in a future version.",
            DeprecationWarning,
            stacklevel=2
        )
        self._setup_fe(order=order,F0=F0,full_domain=full_domain)

    def _setup_fe(self,order=2,F0=0.0,full_domain=False):
        r'''! Setup G-S solver

        @param order Order of FE representation to use
        @param F0 Vacuum \f$F(\psi)\f$ value (B0*R0)
        @param full_domain If `True` the full domain will be used for the G-S solve (only one region is allowed)
        '''
        if self.np != -1:
            raise ValueError('G-S instance already setup')
        self.update_settings()
        #
        ncoils = c_int()
        Lmat_loc = c_double_ptr()
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_setup(self._tMaker_ptr,ctypes.byref(self._fe_ptr),order,full_domain,ctypes.byref(ncoils),ctypes.byref(Lmat_loc),error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        # Update vacuum flux
        self._F0 = F0
        # Get coil count and coil mutual inductance matrix
        self.ncoils = ncoils.value
        self._Lcoils_ref = numpy.ctypeslib.as_array(Lmat_loc,shape=(self.ncoils,self.ncoils))
        self.Lcoils = self._Lcoils_ref.copy()
        # Create equilibirum object
        self._tMaker_equil = TokaMaker_equilibrium(self)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_equil_set(self._tMaker_ptr,self._tMaker_equil.c_ptr,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        # Get limiter contour (first call only gets the sizes)
        npts = c_int(0)
        nloops = c_int(0)
        lim_pts = numpy.zeros((1,2),dtype=numpy.float64) # Placeholders, not used by Fortran when npts=0
        loop_ptr = numpy.zeros((1,),dtype=numpy.int32)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_get_limiter(self._tMaker_ptr,ctypes.byref(npts),lim_pts,ctypes.byref(nloops),loop_ptr,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        lim_pts = numpy.zeros((npts.value,2),dtype=numpy.float64)
        loop_ptr = numpy.zeros((nloops.value+1,),dtype=numpy.int32)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_get_limiter(self._tMaker_ptr,ctypes.byref(npts),lim_pts,ctypes.byref(nloops),loop_ptr,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        self.lim_contours = []
        for i in range(nloops.value):
            lim_contour = numpy.vstack((lim_pts[loop_ptr[i]-1:loop_ptr[i+1]-1,:],lim_pts[loop_ptr[i]-1,:]))
            self.lim_contours.append(lim_contour)
        self.lim_contour = numpy.zeros((0,2))
        for lim_countour in self.lim_contours:
            if lim_countour.shape[0] > self.lim_contour.shape[0]:
                self.lim_contour = lim_countour
        # Get plotting mesh
        np_loc = c_int()
        nc_loc = c_int()
        r_loc = c_double_ptr()
        lc_loc = c_int_ptr()
        reg_loc = c_int_ptr()
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_get_mesh(self._tMaker_ptr,ctypes.byref(np_loc),ctypes.byref(r_loc),ctypes.byref(nc_loc),ctypes.byref(lc_loc),ctypes.byref(reg_loc),error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        # Copy mesh arrays, as `reset()` frees the Fortran arrays
        ## Number of points in mesh
        self.np = np_loc.value
        ## Number of cells in mesh
        self.nc = nc_loc.value
        ## Mesh vertices [np,3] (last column should be all zeros)
        self.r = numpy.ctypeslib.as_array(r_loc,shape=(self.np, 3)).copy()
        ## Mesh triangles [nc,3]
        self.lc = numpy.ctypeslib.as_array(lc_loc,shape=(self.nc, 3)).copy()
        ## Mesh regions [nc]
        self.reg = numpy.ctypeslib.as_array(reg_loc,shape=(self.nc,)).copy()

    @property
    def c_ptr(self):
        r'''! C pointer to Fortran-side TokaMaker object'''
        return self._tMaker_ptr

    @property
    def ffp_scale(self):
        r'''! F*F' scale value'''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.ffp_scale

    @ffp_scale.setter
    def ffp_scale(self,value):
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        self._tMaker_equil.ffp_scale = value

    @property
    def p_scale(self):
        r'''! Pressure scale value'''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.p_scale

    @p_scale.setter
    def p_scale(self,value):
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        self._tMaker_equil.p_scale = value

    @property
    def alam(self):
        r'''! F*F' normalization value

        @deprecated Use `ffp_scale` property instead.'''
        return self.ffp_scale

    @alam.setter
    def alam(self,value):
        self.ffp_scale = value

    @property
    def pnorm(self):
        r'''! Pressure normalization value

        @deprecated Use `p_scale` property instead.'''
        return self.p_scale

    @pnorm.setter
    def pnorm(self,value):
        self.p_scale = value

    @property
    def diverted(self):
        r'''! Diverted flag (limited if `False`)'''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.diverted

    @property
    def o_point(self):
        r'''! Location of O-point (magnetic axis) [2] (read-only copy)'''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.o_point

    @property
    def lim_point(self):
        r'''! Limiting point (limter or active X-point) [2] (read-only copy)'''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.lim_point

    @property
    def psi_bounds(self):
        r'''! Bounding values for \f$\psi\f$ (\f$\psi_a\f$,\f$\psi_0\f$) [2] (read-only copy)

        Assign two values to the property to change the bounds, see
        @ref TokaMaker.TokaMaker_equilibrium.psi_bounds "psi_bounds"'''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.psi_bounds

    @psi_bounds.setter
    def psi_bounds(self,value):
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        self._tMaker_equil.psi_bounds = value

    def coil_dict2vec(self,coil_dict=None,keep_virtual=False,default_value=0.0):
        '''! Create coil vector from dictionary of values

        @param coil_dict Input dictionary
        @param keep_virtual Keep virtual coils in vector instead of mapping to component coils
        @param default_value Fill value for unspecified entries
        @returns Ouput vector
        '''
        if coil_dict is None:
            coil_dict = {}
        vector = default_value*numpy.ones((self.ncoils+len(self._virtual_coils),))
        removal_vector = numpy.zeros((self.ncoils+len(self._virtual_coils),))
        for coil_key, value in coil_dict.items():
            if coil_key in self.coil_sets:
                vector[self.coil_sets[coil_key]['id']] += value
                removal_vector[self.coil_sets[coil_key]['id']] = default_value
            elif coil_key in self._virtual_coils:
                if keep_virtual:
                    vector[self._virtual_coils[coil_key]['id']] += value
                    removal_vector[self._virtual_coils[coil_key]['id']] = default_value
                else:
                    for map_key, map_val in self._virtual_coils[coil_key].get('facs',{}).items():
                        vector[self.coil_sets[map_key]['id']] += map_val*value
                        removal_vector[self.coil_sets[map_key]['id']] = default_value
            else:
                raise KeyError('Unknown coil "{0}"'.format(coil_key))
        vector -= removal_vector
        if keep_virtual:
            return vector
        else:
            return vector[:self.ncoils]

    def coil_vec2dict(self,coil_vec,always_virtual=False):
        '''! Create coil value dictionary of from vector values

        @param coil_vec Input vector
        @param always_virtual Always include virtual coils even if not present in vector
        @returns Ouput dictionary
        '''
        if (coil_vec.shape[0] != self.ncoils) and (coil_vec.shape[0] != self.ncoils+len(self._virtual_coils)):
            raise ValueError('Input vector has incorrect length, should be {0} or {1}'.format(self.ncoils, self.ncoils+len(self._virtual_coils)))
        coil_dict = {}
        for coil_key in self.coil_sets:
            coil_dict[coil_key] = coil_vec[self.coil_sets[coil_key]['id']]
        if coil_vec.shape[0] > self.ncoils:
            for coil_key in self._virtual_coils:
                coil_dict[coil_key] = coil_vec[self._virtual_coils[coil_key]['id']]
        elif always_virtual:
            for coil_key in self._virtual_coils:
                coil_dict[coil_key] = 0.0
        return coil_dict

    def abspsi_to_normalized(self,psi_in):
        r'''! Convert unnormalized \f$ \psi \f$ values to normalized \f$ \hat{\psi} \f$ values

        @param psi_in Input \f$ \psi \f$ values
        @returns Normalized \f$ \hat{\psi} \f$ values
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.abspsi_to_normalized(psi_in)

    def psinorm_to_absolute(self,psi_in):
        r'''! Convert normalized \f$ \hat{\psi} \f$ values to unnormalized values \f$ \psi \f$

        @param psi_in Input \f$ \hat{\psi} \f$ values
        @returns Unnormalized \f$ \psi \f$ values
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.psinorm_to_absolute(psi_in)

    def coil_reg_term(self,coffs,target=0.0,weight=1.0):
        r'''! Define coil current regularization term for the form \f$ target = \Sigma_i \alpha_i I_i \f$
        to be used in @ref set_coil_reg.

        @param coffs Dictionary of coefficients \f$ \alpha \f$ (zero for unspecified coils)
        @param target Regularization target (default: 0.0)
        @param weight Weight for regularization term (default: 1.0)
        '''
        coil_reg_term = collections.namedtuple('coil_reg_term', ['coffs', 'target', 'weight'])
        for key in coffs:
            if (key not in self.coil_sets) and (key not in self._virtual_coils):
                raise KeyError('Unknown coil "{0}"'.format(key))
        return coil_reg_term(coffs,target,weight)

    def set_coil_reg(self,reg_mat=None,reg_targets=None,reg_weights=None,reg_terms=None):
        '''! Set regularization matrix for coil currents when isoflux and/or saddle constraints are used

        Can be used to enforce "soft" constraints on coil currents. For hard constraints see
        @ref TokaMaker.TokaMaker.set_coil_bounds "set_coil_bounds".

        @param reg_mat Regularization matrix [nregularize,ncoils+1]
        @param reg_targets Regularization targets [nregularize] (default: 0)
        @param reg_weights Weights for regularization terms [nregularize] (default: 1)
        @param reg_terms List of regularization terms created with @ref coil_reg_term
        '''
        if reg_terms is not None:
            if reg_mat is not None:
                raise ValueError('"reg_terms" and "reg_mat" cannot be specified simultaneously')
            if reg_targets is not None:
                raise ValueError('"reg_terms" and "reg_targets" cannot be specified simultaneously')
            if reg_weights is not None:
                raise ValueError('"reg_terms" and "reg_weights" cannot be specified simultaneously')
            nregularize = len(reg_terms)
            reg_mat = numpy.zeros((self.ncoils+1,nregularize), dtype=numpy.float64)
            reg_targets = numpy.zeros((nregularize,), dtype=numpy.float64)
            reg_weights = numpy.ones((nregularize,), dtype=numpy.float64)
            for i, reg_term in enumerate(reg_terms):
                reg_targets[i] = reg_term.target
                reg_weights[i] = reg_term.weight
                for key, value in reg_term.coffs.items():
                    if key in self.coil_sets:
                        reg_mat[self.coil_sets[key]['id'],i] = value
                    elif key in self._virtual_coils:
                        reg_mat[self._virtual_coils[key]['id'],i] = value
                    else:
                        raise KeyError('Unknown coil "{0}"'.format(key))
        elif reg_mat is not None:
            if reg_mat.shape[1] != self.ncoils+1:
                raise IndexError('Incorrect shape of "reg_mat", should be [nregularize,ncoils+1]')
            nregularize = reg_mat.shape[0]
            reg_mat = numpy.ascontiguousarray(reg_mat.transpose(), dtype=numpy.float64)
            if reg_targets is None:
                reg_targets = numpy.zeros((nregularize,), dtype=numpy.float64)
            if reg_weights is None:
                reg_weights = numpy.ones((nregularize,), dtype=numpy.float64)
            if reg_targets.shape[0] != nregularize:
                raise IndexError('Incorrect shape of "reg_targets", should be [nregularize]')
            if reg_weights.shape[0] != nregularize:
                raise IndexError('Incorrect shape of "reg_weights", should be [nregularize]')
        else:
            raise ValueError('Either "reg_terms" or "reg_mat" is required')
        # Ensure VSC is constrained
        if (not self._virtual_coils.get('#VSC',{}).get('facs',{})) and ((abs(reg_mat[-1,:])).max() < 1.E-8):
            new_row = numpy.zeros((self.ncoils+1,), dtype=numpy.float64)
            new_row[-1] = 1.0
            reg_mat = numpy.hstack((reg_mat,new_row.reshape([self.ncoils+1,1])))
            reg_targets = numpy.append(reg_targets, 0.0)
            reg_weights = numpy.append(reg_weights, 1.0)
            nregularize += 1

        reg_targets = numpy.ascontiguousarray(reg_targets, dtype=numpy.float64)
        reg_weights = numpy.ascontiguousarray(reg_weights, dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_set_coil_regmat(self._tMaker_ptr,nregularize,reg_mat,reg_targets,reg_weights,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)

    def set_coil_bounds(self,coil_bounds=None):
        '''! Set hard constraints on coil currents

        Can be used with or without regularization terms (see
        @ref TokaMaker.TokaMaker.set_coil_reg "set_coil_reg").

        @param coil_bounds Minimum and maximum allowable coil currents (dictionary of form `{coil_name: coil_bound[2]}`)
        '''
        bounds_array = numpy.zeros((self.ncoils+len(self._virtual_coils),2), dtype=numpy.float64)
        bounds_array[:,0] = -1.E98
        bounds_array[:,1] = 1.E98
        if coil_bounds is not None:
            for coil_key, coil_bound in coil_bounds.items():
                if coil_key in self.coil_sets:
                    bounds_array[self.coil_sets[coil_key]['id'],:] = coil_bound
                elif coil_key in self._virtual_coils:
                    bounds_array[self._virtual_coils[coil_key]['id'],:] = coil_bound
                else:
                    raise KeyError('Unknown coil "{0}"'.format(coil_key))
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_set_coil_bounds(self._tMaker_ptr,bounds_array,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)

    def set_coil_vsc(self,coil_gains):
        '''! Define a vertical stability coil set from one or more coils

        @param coil_gains Gains for each coil (absolute scale is arbitrary)
        '''
        gains_array = numpy.ascontiguousarray(self.coil_dict2vec(coil_gains), dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_set_coil_vsc(self._tMaker_ptr,gains_array,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        self._virtual_coils['#VSC']['facs'] = coil_gains.copy()

    def set_vcoils(self,coil_resistances):
        '''! Set or unset one or more coils as Vcoils by defining their lumped resistances

        @param coil_resistances Lumped coil resistances for Vcoils [Ohms] (dictionary of form `{coil_name: coil_res}`)
        '''
        res_array = numpy.ascontiguousarray(self.coil_dict2vec(coil_resistances,default_value=-1.0), dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_set_vcoil(self._tMaker_ptr,res_array,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        self._vcoils = copy.deepcopy(coil_resistances)

    def init_psi(self, r0=-1.0, z0=0.0, a=0.0, kappa=0.0, delta=0.0, curr_source=None):
        r'''! Initialize \f$\psi\f$ using uniform current distributions

        If r0>0 then a uniform current density inside a surface bounded by
        a curve of the form defined in @ref oftpy.create_isoflux is used.
        If r0<0 then a uniform current density over the entire plasma region is used.

        @param r0 Major radial position for flux surface-based approach
        @param z0 Vertical position for flux surface-based approach
        @param a Minor radius for flux surface-based approach
        @param kappa Elongation for flux surface-based approach
        @param delta Triangularity for flux surface-based approach
        @param curr_source Current source for arbitrary current distribution
        '''
        curr_ptr = None
        if curr_source is not None:
            if curr_source.shape[0] != self.np:
                raise IndexError('Incorrect shape of "curr_source", should be [np]')
            curr_source = numpy.ascontiguousarray(curr_source, dtype=numpy.float64)
            curr_ptr = curr_source.ctypes.data_as(c_double_ptr)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_init_psi(self._tMaker_ptr,c_double(r0),c_double(z0),c_double(a),c_double(kappa),c_double(delta),curr_ptr,error_string)
        if error_string.value != b'':
            raise ValueError("Error in initialization: {0}".format(error_string.value.decode()))

    def load_profiles(self, f_file='none', foffset=None, p_file='none', eta_file='none', f_NI_file='none'):
        r'''! Load flux function profiles (\f$F*F'\f$ and \f$P'\f$) from files

        @param f_file File containing \f$F*F'\f$ (or \f$F'\f$ if `mode=0`) definition
        @param foffset Value of \f$F0=R0*B0\f$
        @param p_file File containing \f$P'\f$ definition
        @param eta_file File containing $\eta$ definition
        @param f_NI_file File containing non-inductive \f$F*F'\f$ definition
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.load_profiles(f_file,foffset,p_file,eta_file,f_NI_file)

    def set_profiles(self, ffp_prof=None, foffset=None, pp_prof=None, ffp_NI_prof=None, keep_files=False):
        r'''! Set flux function profiles (\f$F*F'\f$ and \f$P'\f$) using a piecewise linear definition

        @param ffp_prof Dictionary object containing FF' profile ['y'] and sampled locations in normalized Psi ['x']
        @param foffset Value of \f$F0=R0*B0\f$
        @param pp_prof Dictionary object containing P' profile ['y'] and sampled locations in normalized Psi ['x']
        @param ffp_NI_prof Dictionary object containing non-inductive FF' profile ['y'] and sampled locations in normalized Psi ['x']
        @param keep_files Retain temporary profile files

        Optional profile key ['coord'] sets the coordinate of ['x']: 'psi_n' (default) or 'phi_n' (normalized
        toroidal flux, ['y'] is then the derivative w.r.t. toroidal flux, eg. \f$dP/d\hat{\Phi}\f$, except for
        jphi profiles, whose ['y'] is \f$j_\phi\f$ as usual).
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.set_profiles(ffp_prof,foffset,pp_prof,ffp_NI_prof,keep_files)

    def get_profile_dofs(self, prof_type):
        r'''! Retrieve degrees of freedom for desired flux profile

        @param prof_type Profile type ('ffp' or 'pp')
        @returns Values for profile degrees of freedom
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.get_profile_dofs(prof_type)

    def set_profile_dofs(self, prof_type, values):
        r'''! Set degrees of freedom for desired flux profile

        @param prof_type Profile type ('ffp' or 'pp')
        @param values New values for profile degrees of freedom
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.set_profile_dofs(prof_type, values)

    def load_kinetic_profiles(self, te_file='none', ti_file='none', ne_file='none', ni_file='none', zeff_file='none', jphi_fixed_file='none', jphi_saw_file='none'):
        r'''! Load kinetic profiles (electron and ion temperature and density) from files

        @param te_file File containing electron temperature profile in KeV
        @param ti_file File containing ion temperature profile in KeV
        @param ne_file File containing electron density profile in m^-3
        @param ni_file File containing ion density profile in m^-3
        @param zeff_file File containing effective charge profile
        @param jphi_fixed_file File containing fixed toroidal current density profile in A/m^2
        @param jphi_saw_file File containing the input sawtooth toroidal current density profile in A/m^2
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.load_kinetic_profiles(te_file,ti_file,ne_file,ni_file,zeff_file,jphi_fixed_file,jphi_saw_file)

    def set_kinetic_profiles(self, te_prof=None, ti_prof=None, ne_prof=None, ni_prof=None, Zeff=None, keep_files=False, jphi_fixed_prof=None, jphi_saw_prof=None):
        r'''! Set kinetic profiles (electron and ion temperature and density) using a piecewise linear definition

        @param te_prof Dictionary object containing electron temperature profile in KeV ['y'] and sampled locations in normalized Psi ['x']
        @param ti_prof Dictionary object containing ion temperature profile in KeV ['y'] and sampled locations in normalized Psi ['x']
        @param ne_prof Dictionary object containing electron density profile in m^-3 ['y'] and sampled locations in normalized Psi ['x']
        @param ni_prof Dictionary object containing ion density profile in m^-3 ['y'] and sampled locations in normalized Psi ['x']
        @param Zeff Scalar effective charge or Dictionary object containing effective charge profile ['y'] and sampled locations in normalized Psi ['x']
        @param keep_files Retain temporary profile files
        @param jphi_fixed_prof Dictionary object containing fixed toroidal current density profile in A/m^2 ['y'] and sampled locations in normalized Psi ['x']
        @param jphi_saw_prof Dictionary object containing the input sawtooth toroidal current density profile in A/m^2 ['y'] and sampled locations in normalized Psi ['x']

        Optional profile key ['coord'] sets the coordinate of ['x']: 'psi_n' (default) or 'phi_n' (normalized toroidal flux).
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.set_kinetic_profiles(te_prof,ti_prof,ne_prof,ni_prof,Zeff,keep_files,jphi_fixed_prof,jphi_saw_prof)

    def boot_reset(self):
        r'''! Return the bootstrap options and the keyword inputs that @ref solve_bootstrap keeps between calls
        (`F0`, `pres_prof`, `p_fixed_prof`, `jphi_fixed_prof`, `jphi_saw_prof`, `coord`) to their defaults

        Loaded equilibria keep the state they were solved with; call this to start the next
        @ref solve_bootstrap from the defaults instead.
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        self._tMaker_equil._boot_inputs = None
        if self._tMaker_equil._boot_ops is not None:
            self._tMaker_equil._boot_ops = None
            self._tMaker_equil.set_boot_ops()

    def set_boot_ops(self, isolate_edge_jbs=None, scale_jbs=None, djbs_tol=None,
                     diagnose_bs=None, taper_edge_jphi=None, taper_edge_psi0=None, taper_edge_shape=None,
                     saw_q_s=None, saw_dq=None, saw_tol=None, saw_relax=None, saw_ramp=None, saw_rule=None):
        r'''! Set bootstrap current options for the jphi-split-bootstrap current profile update

        See @ref TokaMaker.TokaMaker_equilibrium.set_boot_ops "set_boot_ops"
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.set_boot_ops(isolate_edge_jbs, scale_jbs, djbs_tol,
                                               diagnose_bs,
                                               taper_edge_jphi, taper_edge_psi0, taper_edge_shape,
                                               saw_q_s, saw_dq, saw_tol, saw_relax, saw_ramp, saw_rule)

    def get_boot_profs(self):
        r'''! Get the current profiles of the last G-S solve with a `jphi-split-bootstrap` current profile
        (see TokaMaker_equilibrium.get_boot_profs)
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.get_boot_profs()

    def set_resistivity(self, eta_prof=None):
        r'''! Set flux function profile $\eta$ using a piecewise linear definition

        Arrays should have the form array[i,:] = (\f$\hat{\psi}_i\f$, \f$f(\hat{\psi}_i)\f$) and span
        \f$\hat{\psi}_i = [0,1]\f$.

        @param eta_prof Values defining $\eta$ [:,2]
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.set_resistivity(eta_prof)

    def solve(self, vacuum=False, return_its=False):
        '''! Solve G-S equation with specified constraints, profiles, etc.

        @param vacuum Perform vacuum solve? Plasma-related targets (eg. `Ip`) will be ignored.
        @param return_its Return the number of nonlinear iterations?
        @result Equilibrium object
        '''
        nl_its = c_int()
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_solve(self._tMaker_ptr,c_bool(vacuum),ctypes.byref(nl_its),error_string)
        if error_string.value != b'':
            raise ValueError("Error in solve: {0}".format(error_string.value.decode()))
        if return_its:
            return self.copy_eq(), nl_its.value
        else:
            return self.copy_eq()

    def lin_solve(self):
        r'''! Take one frozen-source step of the nonlinear G-S solve from the current equilibrium

        The plasma source (\f$ F F' \f$ and \f$ P' \f$ terms) is evaluated once from the current \f$ \psi \f$,
        profiles, scale factors and coil currents. The step then applies every target and constraint as one
        iteration of @ref solve does, but without under-relaxation or the \f$ R_0 \f$/\f$ Z_0 \f$ target
        ramp, and updates the plasma bounds and flux functions from the new \f$ \psi \f$.

        Starting from a converged equilibrium with unchanged inputs the step returns the same equilibrium (to
        the nonlinear tolerance). Its change when profiles, scale factors, targets or coil currents are
        perturbed is the frozen-source linearization of the solve, which is cheaper than a full solve for
        derivatives such as reconstruction Jacobians. It is not the exact derivative of the converged
        equilibrium, as the plasma source is held fixed.

        @result Equilibrium object
        '''
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_lin_solve(self._tMaker_ptr,error_string)
        if error_string.value != b'':
            raise ValueError("Error in lin_solve: {0}".format(error_string.value.decode()))
        return self.copy_eq()

    def vac_solve(self,psi=None,rhs_source=None):
        '''! Solve for vacuum solution (no plasma), with present coil currents
        and optional other currents

        @note If isoflux, flux, or saddle constraints are desired use @ref solve instead.

        @param psi Boundary values for vacuum solve
        @param rhs_source Current source [A/m^2] (optional)
        @result Equilibrium object
        '''
        if psi is None:
            psi = numpy.zeros((self.np,),dtype=numpy.float64)
        else:
            if psi.shape[0] != self.np:
                raise IndexError('Incorrect shape of "psi", should be [np]')
            psi = numpy.ascontiguousarray(psi, dtype=numpy.float64)
        rhs_ptr = None
        if rhs_source is not None:
            if rhs_source.shape[0] != self.np:
                raise IndexError('Incorrect shape of "rhs_source", should be [np]')
            rhs_source = numpy.ascontiguousarray(rhs_source, dtype=numpy.float64)
            rhs_ptr = rhs_source.ctypes.data_as(c_double_ptr)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_vac_solve(self._tMaker_ptr,psi,rhs_ptr,error_string)
        if error_string.value != b'':
            raise ValueError("Error in solve: {0}".format(error_string.value.decode()))
        equil_out = self.copy_eq(skip_targets=True,skip_constraints=True)
        equil_out.set_psi(psi)
        return equil_out

    def get_stats(self,lcfs_pad=None,axis_pad=0.02,li_normalization='std',geom_type='max',beta_Ip=None):
        r'''! Get information (Ip, q, kappa, etc.) about current G-S equilbirium

        See eq. 1 for `li_normalization='std'` and eq 2. for `li_normalization='iter'`
        in [Jackson et al.](https://dx.doi.org/10.1088/0029-5515/48/12/125002)

        @param lcfs_pad Padding at LCFS for boundary calculations (default: 1.0 for limited; 0.99 for diverted)
        @param li_normalization Form of normalized \f$ l_i \f$ returned as `l_i` ('std', 'ITER'); both forms are also returned as `l_i_std` and `l_i_iter`
        @param geom_type Method for computing geometric major/minor radius ('max': Use LCFS extrema, 'mid': Use axis plane extrema)
        @param beta_Ip Override \f$ I_p \f$ used for beta calculations
        @result Dictionary of equilibrium parameters
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.get_stats(lcfs_pad,axis_pad,li_normalization,geom_type,beta_Ip)

    def print_info(self,lcfs_pad=None,axis_pad=0.02,li_normalization='std',geom_type='max',beta_Ip=None):
        r'''! Print information (Ip, q, etc.) about current G-S equilbirium

        @param lcfs_pad Padding at LCFS for boundary calculations (default: 1.0 for limited; 0.99 for diverted)
        @param li_normalization Form of normalized \f$ l_i \f$ to print ('std', 'ITER', or 'all' for both)
        @param geom_type Method for computing geometric major/minor radius ('max': Use LCFS extrema, 'mid': Use axis plane extrema)
        @param beta_Ip Override \f$ I_p \f$ used for beta calculations
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.print_info(lcfs_pad,axis_pad,li_normalization,geom_type,beta_Ip)

    def set_isoflux(self,isoflux,weights=None,grad_wt_lim=-1.0,ref_points=None):
        r'''! Set isoflux constraint points (all points lie on a flux surface)

        To constraint points more uniformly in space additional weighting based on
        the gradient of $\psi$ at each point can also be included by setting
        `grad_wt_lim>0`. When set the actual weight will be
        $w_i * min(grad_wt_lim,|\nabla \psi|_{max} / |\nabla \psi|_i)$

        @deprecated Use `set_isoflux_constraints` instead.

        @param isoflux List of points defining constraints [:,2]
        @param weights Weight to be applied to each constraint point [:] (default: 1)
        @param grad_wt_lim Limit on gradient-based weighting (negative to disable)
        @param ref_points Reference points for each isoflux point [:,2] (default: `isoflux[0,:]` is used for all points)
        '''
        warn(
            "`set_isoflux()` is deprecated, use `set_isoflux_constraints()` instead. This function will be removed in a future version.",
            DeprecationWarning,
            stacklevel=2
        )
        self.set_isoflux_constraints(isoflux,weights,grad_wt_lim,ref_points)

    def set_isoflux_constraints(self,isoflux,weights=None,grad_wt_lim=-1.0,ref_points=None):
        r'''! Set isoflux constraint points (all points lie on a flux surface)

        To constraint points more uniformly in space additional weighting based on
        the gradient of $\psi$ at each point can also be included by setting
        `grad_wt_lim>0`. When set the actual weight will be
        $w_i * min(grad_wt_lim,|\nabla \psi|_{max} / |\nabla \psi|_i)$

        @param isoflux List of points defining constraints [:,2]
        @param weights Weight to be applied to each constraint point [:] (default: 1)
        @param grad_wt_lim Limit on gradient-based weighting (negative to disable)
        @param ref_points Reference points for each isoflux point [:,2] (default: `isoflux[0,:]` is used for all points)
        '''
        if isoflux is None:
            error_string = self._oft_env.get_c_errorbuff()
            tokamaker_set_isoflux(self._tMaker_ptr,numpy.zeros((1,1)),numpy.zeros((1,1)),numpy.zeros((1,)),0,grad_wt_lim,error_string)
            if error_string.value != b'':
                raise Exception(error_string.value)
            self._tMaker_equil._isoflux_constraints = None
        else:
            if ref_points is None:
                ref_points = numpy.zeros((isoflux.shape[0]-1,2), dtype=numpy.float64)
                ref_points[:,0] = isoflux[0,0]
                ref_points[:,1] = isoflux[0,1]
                isoflux = isoflux[1:,:]
                if weights is not None:
                    weights = weights[1:]
            if ref_points.shape[0] != isoflux.shape[0]:
                raise ValueError('Shape of "ref_points" does not match first dimension of "isoflux"')
            if weights is None:
                weights = numpy.ones((isoflux.shape[0],), dtype=numpy.float64)
            if weights.shape[0] != isoflux.shape[0]:
                raise ValueError('Shape of "weights" does not match first dimension of "isoflux"')
            isoflux = numpy.ascontiguousarray(isoflux, dtype=numpy.float64)
            weights = numpy.ascontiguousarray(weights, dtype=numpy.float64)
            ref_points = numpy.ascontiguousarray(ref_points, dtype=numpy.float64)
            error_string = self._oft_env.get_c_errorbuff()
            tokamaker_set_isoflux(self._tMaker_ptr,isoflux,ref_points,weights,isoflux.shape[0],grad_wt_lim,error_string)
            if error_string.value != b'':
                raise Exception(error_string.value)
            self._tMaker_equil._isoflux_constraints = isoflux.copy()

    def set_flux(self,locations,targets,weights=None):
        r'''! Set explicit flux constraint points \f$ \psi(x_i) \f$ [Wb/rad]

        @deprecated Use `set_psi_constraints` or `set_flux_constraints` instead.

        @param locations List of points defining constraints [:,2]
        @param targets Target \f$ \psi \f$ value in Wb/rad at each point [:]
        @param weights Weight to be applied to each constraint point [:] (default: 1)
        '''
        warn(
            "`set_flux()` is deprecated, use `set_psi_constraints()` instead. This function will be removed in a future version.",
            DeprecationWarning,
            stacklevel=2
        )
        self.set_psi_constraints(locations,targets,weights)

    def set_flux_constraints(self,locations,targets,weights=None):
        r'''! Set explicit flux constraint points \f$ \psi(x_i) \f$ [Wb]

        @param locations List of points defining constraints [:,2]
        @param targets Target \f$ \psi \f$ value in Wb at each point [:]
        @param weights Weight to be applied to each constraint point [:] (default: 1)
        '''
        if (weights is None) and (locations is not None):
            weights = numpy.ones((locations.shape[0],), dtype=numpy.float64)
        weights = weights*(2.0*numpy.pi) if weights is not None else None
        self.set_psi_constraints(locations,targets/(2.0*numpy.pi),weights)

    def set_psi_constraints(self,locations,targets,weights=None):
        r'''! Set explicit flux constraint points \f$ \psi(x_i) \f$ [Wb/rad]

        @param locations List of points defining constraints [:,2]
        @param targets Target \f$ \psi \f$ value in Wb/rad at each point [:]
        @param weights Weight to be applied to each constraint point [:] (default: 1)
        '''
        if locations is None:
            error_string = self._oft_env.get_c_errorbuff()
            tokamaker_set_flux(self._tMaker_ptr,numpy.zeros((1,1)),numpy.zeros((1,)),numpy.zeros((1,)),0,-1.0,error_string)
            if error_string.value != b'':
                raise Exception(error_string.value)
            self._tMaker_equil._psi_constraints = None
        else:
            if targets.shape[0] != locations.shape[0]:
                raise ValueError('Shape of "targets" does not match first dimension of "locations"')
            if weights is None:
                weights = numpy.ones((locations.shape[0],), dtype=numpy.float64)
            if weights.shape[0] != locations.shape[0]:
                raise ValueError('Shape of "weights" does not match first dimension of "locations"')
            locations = numpy.ascontiguousarray(locations, dtype=numpy.float64)
            targets = numpy.ascontiguousarray(targets, dtype=numpy.float64)
            weights = numpy.ascontiguousarray(weights, dtype=numpy.float64)
            error_string = self._oft_env.get_c_errorbuff()
            tokamaker_set_flux(self._tMaker_ptr,locations,targets,weights,locations.shape[0],-1.0,error_string)
            if error_string.value != b'':
                raise Exception(error_string.value)
            self._tMaker_equil._psi_constraints = (locations.copy(), targets.copy())

    def set_saddles(self,saddles,weights=None):
        '''! Set saddle constraint points (poloidal field should vanish at each point)

        @deprecated Use `set_saddle_constraints` instead.

        @param saddles List of points defining constraints [:,2]
        @param weights Weight to be applied to each constraint point [:] (default: 1)
        '''
        warn(
            "`set_saddles()` is deprecated, use `set_saddle_constraints()` instead. This function will be removed in a future version.",
            DeprecationWarning,
            stacklevel=2
        )
        self.set_saddle_constraints(saddles,weights)

    def set_saddle_constraints(self,saddles,weights=None):
        '''! Set saddle constraint points (poloidal field should vanish at each point)

        @param saddles List of points defining constraints [:,2]
        @param weights Weight to be applied to each constraint point [:] (default: 1)
        '''
        if saddles is None:
            error_string = self._oft_env.get_c_errorbuff()
            tokamaker_set_saddles(self._tMaker_ptr,numpy.zeros((1,1)),numpy.zeros((1,)),0,error_string)
            if error_string.value != b'':
                raise Exception(error_string.value)
            self._tMaker_equil._saddle_targets = None
        else:
            if weights is None:
                weights = numpy.ones((saddles.shape[0],), dtype=numpy.float64)
            if weights.shape[0] != saddles.shape[0]:
                raise ValueError('Shape of "weights" does not match first dimension of "saddles"')
            saddles = numpy.ascontiguousarray(saddles, dtype=numpy.float64)
            weights = numpy.ascontiguousarray(weights, dtype=numpy.float64)
            error_string = self._oft_env.get_c_errorbuff()
            tokamaker_set_saddles(self._tMaker_ptr,saddles,weights,saddles.shape[0],error_string)
            if error_string.value != b'':
                raise Exception(error_string.value)
            self._tMaker_equil._saddle_targets = saddles.copy()

    def set_mirnov_constraints(self,locations,norms,targets,weights=None):
        r'''! Set explicit mirnov constraint points \f$ B \cdot \hat{n} \f$ [T]

        @param locations List of points defining constraints [:,2]
        @param norms List of normal vectors (\f$ \hat{n} \f$) at each constraint point [:,2]
        @param targets Target \f$ B \cdot \hat{n} \f$ value in T at each point [:]
        @param weights Weight to be applied to each constraint point [:] (default: 1)
        '''
        if locations is None:
            error_string = self._oft_env.get_c_errorbuff()
            tokamaker_set_mirnov(self._tMaker_ptr,numpy.zeros((1,1)),numpy.zeros((1,1)),numpy.zeros((1,)),numpy.zeros((1,)),0,error_string)
            if error_string.value != b'':
                raise Exception(error_string.value)
            self._tMaker_equil._mirnov_constraints = None
        else:
            if norms.shape[0] != locations.shape[0]:
                raise ValueError('Shape of "norms" does not match first dimension of "locations"')
            if targets.shape[0] != locations.shape[0]:
                raise ValueError('Shape of "targets" does not match first dimension of "locations"')
            if weights is None:
                weights = numpy.ones((locations.shape[0],), dtype=numpy.float64)
            if weights.shape[0] != locations.shape[0]:
                raise ValueError('Shape of "weights" does not match first dimension of "locations"')
            locations = numpy.ascontiguousarray(locations, dtype=numpy.float64)
            norms = numpy.ascontiguousarray(norms, dtype=numpy.float64)
            targets = numpy.ascontiguousarray(targets, dtype=numpy.float64)
            weights = numpy.ascontiguousarray(weights, dtype=numpy.float64)
            error_string = self._oft_env.get_c_errorbuff()
            tokamaker_set_mirnov(self._tMaker_ptr,locations,norms,targets,weights,locations.shape[0],error_string)
            if error_string.value != b'':
                raise Exception(error_string.value)
            self._tMaker_equil._mirnov_constraints = (locations.copy(), norms.copy(), targets.copy())

    def set_targets(self,Ip=None,Ip_ratio=None,pax=None,estore=None,Dflux=None,R0=None,V0=None,Z0=None,retain_previous=False):
        r'''! Set global target values

        @note Values that are not specified are reset to their defaults on each call unless `retain_previous=True`.

        @param Ip Target plasma current [A]
        @param Ip_ratio Amplitude of net plasma current contribution from FF' compared to P'
        @param pax Target axis pressure [Pa]
        @param estore Target sotred energy [J]
        @param Dflux Target diamagnetic flux [Wb]
        @param R0 Target major radius for magnetic axis
        @param V0 Target vertical position for magnetic axis
        @param Z0 Target vertical position for magnetic axis
        @param retain_previous Keep previously set targets unless explicitly updated? (default: False)
        '''
        def float_to_c(value):
            if value is None:
                return c_double(self._oft_env.float_disable_flag)
            else:
                return c_double(value)
        # Reset all targets unless specified
        if not retain_previous:
            self._tMaker_equil._Ip_target = None
            self._tMaker_equil._estored_target = None
            self._tMaker_equil._dflux_target = None
            self._tMaker_equil._pax_target = None
            self._tMaker_equil._Ip_ratio_target = None
            self._tMaker_equil._R0_target = None
            self._tMaker_equil._Z0_target = None
        # Set new targets
        if Ip is not None:
            if (Ip <= 0.0) and (not self._oft_env.float_is_disabled(Ip)):
                raise ValueError("`Ip_target` must be positive or set to `OFT_env.float_disable_flag` to disable")
            self._tMaker_equil._Ip_target = copy.copy(Ip)
        if estore is not None:
            if (estore <= 0.0) and (not self._oft_env.float_is_disabled(estore)):
                raise ValueError("`estore` must be positive or set to `OFT_env.float_disable_flag` to disable")
            self._tMaker_equil._estored_target = copy.copy(estore)
        if Dflux is not None:
            self._tMaker_equil._dflux_target = copy.copy(Dflux)
        if pax is not None:
            if (pax <= 0.0) and (not self._oft_env.float_is_disabled(pax)):
                raise ValueError("`pax` must be positive or set to `OFT_env.float_disable_flag` to disable")
            self._tMaker_equil._pax_target = copy.copy(pax)
        if Ip_ratio is not None:
            self._tMaker_equil._Ip_ratio_target = copy.copy(Ip_ratio)
        if R0 is not None:
            if (R0 <= 0.0) and (not self._oft_env.float_is_disabled(R0)):
                raise ValueError("`R0` must be positive or set to `OFT_env.float_disable_flag` to disable")
            self._tMaker_equil._R0_target = copy.copy(R0)
        if V0 is not None:
            warn(
                "`V0` is deprecated, use `Z0` instead. This argument will be removed in a future version.",
                DeprecationWarning,
                stacklevel=2
            )
            Z0 = V0
        if Z0 is not None:
            self._tMaker_equil._Z0_target = copy.copy(Z0)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_set_targets(self._tMaker_ptr,
                              float_to_c(self._tMaker_equil._Ip_target),
                              float_to_c(self._tMaker_equil._Ip_ratio_target),
                              float_to_c(self._tMaker_equil._pax_target),
                              float_to_c(self._tMaker_equil._estored_target),
                              float_to_c(self._tMaker_equil._dflux_target),
                              float_to_c(self._tMaker_equil._R0_target),
                              float_to_c(self._tMaker_equil._Z0_target),
                              error_string
        )
        if error_string.value != b'':
            raise Exception(error_string.value)

    def _sync_targets(self):
        r'''! Update the cached global targets from the Fortran object

        The reconstruction fit changes targets on the Fortran side (fitted values, and targets disabled when
        they conflict with fitted quantities), so the cache is refreshed afterwards to keep `get_targets`,
        `set_targets(...,retain_previous=True)` and equilibrium copies consistent with the solver.
        '''
        targets = numpy.zeros((7,), dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_get_targets(self._tMaker_ptr,targets,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        values = [None if val < -1.E98 else float(val) for val in targets]
        (self._tMaker_equil._Ip_target, self._tMaker_equil._Ip_ratio_target, self._tMaker_equil._pax_target,
         self._tMaker_equil._estored_target, self._tMaker_equil._dflux_target, self._tMaker_equil._R0_target,
         self._tMaker_equil._Z0_target) = values

    def get_targets(self):
        r'''! Get global target values

        @result Dictionary of global target values
        '''
        # Get targets
        target_dict = {}
        if self._tMaker_equil.Ip_target is not None:
            target_dict['Ip'] = self._tMaker_equil.Ip_target
        if self._tMaker_equil.Estored_target is not None:
            target_dict['estore'] = self._tMaker_equil.Estored_target
        if self._tMaker_equil.Pax_target is not None:
            target_dict['pax'] = self._tMaker_equil.Pax_target
        if self._tMaker_equil.Ip_ratio_target is not None:
            target_dict['Ip_ratio'] = self._tMaker_equil.Ip_ratio_target
        if self._tMaker_equil.R0_target is not None:
            target_dict['R0'] = self._tMaker_equil.R0_target
        if self._tMaker_equil.Z0_target is not None:
            target_dict['V0'] = self._tMaker_equil.Z0_target
            target_dict['Z0'] = self._tMaker_equil.Z0_target
        return target_dict

    def get_delstar_curr(self,psi):
        r'''! Get toroidal current density from \f$ \psi \f$ through \f$ \Delta^{*} \f$ operator

        @deprecated Use `calc_delstar_curr` instead.

        @param psi \f$ \psi \f$ corresponding to desired current density
        @result \f$ J_{\phi} = \textrm{M}^{-1} \Delta^{*} \psi \f$ [A/m^2]
        '''
        warn(
            "`get_delstar_curr()` is deprecated, use `calc_delstar_curr()` instead. This function will be removed in a future version.",
            DeprecationWarning,
            stacklevel=2
        )
        return self.calc_delstar_curr(psi)

    def calc_delstar_curr(self,psi):
        r'''! Get toroidal current density from \f$ \psi \f$ through \f$ \Delta^{*} \f$ operator

        @param psi \f$ \psi \f$ corresponding to desired current density
        @result \f$ J_{\phi} = \textrm{M}^{-1} \Delta^{*} \psi \f$ [A/m^2]
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.calc_delstar_curr(psi)

    def get_jtor_plasma(self):
        r'''! Get plasma toroidal current density for current equilibrium

        @deprecated Use `calc_jtor_plasma` instead.

        @result \f$ J_{\phi} \f$ by evalutating RHS source terms
        '''
        warn(
            "`get_jtor_plasma()` is deprecated, use `calc_jtor_plasma()` instead. This function will be removed in a future version.",
            DeprecationWarning,
            stacklevel=2
        )
        return self.calc_jtor_plasma()

    def calc_jtor_plasma(self):
        r'''! Get plasma toroidal current density for current equilibrium

        @result \f$ J_{\phi} \f$ by evalutating RHS source terms
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.calc_jtor_plasma()

    def get_nodal_field(self,field_name):
        r'''! Get specified field on all node points

        @param field_name Field to return, must be one of ("B", "PSI", "F", "P", "P_PERP", "P_PAR", or "dPSI")
        @result Desired field on FE nodes
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.get_nodal_field(field_name)

    def calc_local_shear(self):
        r'''! Compute local magnetic shear for current equilibrium

        \f$ S = - s \cdot \nabla \times s \f$
        \f$ s = \frac{\nabla \psi}{|\nabla \psi|} \times \frac{B}{|\nabla \psi|} \f$

        [R. Dewar et al. (1983)]

        @result \f$ S \f$ on grid points (only valid in plasma region)
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.calc_local_shear()

    def copy_eq(self,skip_targets=False,skip_constraints=False):
        '''! Create a copy of the current equilibrium object

        @param skip_targets When copying, skip copying target values
        @param skip_constraints When copying, skip copying constraint values
        @result New `TokaMaker_equilibrium` object with copied values
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return TokaMaker_equilibrium(source_eq=self._tMaker_equil,skip_targets=skip_targets,skip_constraints=skip_constraints)

    def replace_eq(self,source_eq=None,source_file=None,skip_targets=False,skip_constraints=False):
        '''! Replace the current equilibrium object with a copy of another equilibrium object or one loaded from file

        @note The time-dependent solver is removed, as it was set up from the previous equilibrium. @ref setup_td must
        be called again before using @ref step_td. Existing @ref OpenFUSIONToolkit.TokaMaker.mug_tok.MUGToksim "MUGToksim"
        objects cannot be used after this call.

        @param source_eq `TokaMaker_equilibrium` object to copy from
        @param source_file Path to a file containing a TokaMaker equilibrium
        @param skip_targets When copying, skip copying target values
        @param skip_constraints When copying, skip copying constraint values
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        if source_eq is not None:
            if source_file is not None:
                raise ValueError("Cannot specify both `source_eq` and `source_file`")
            tmp_eq = TokaMaker_equilibrium(source_eq=source_eq,skip_targets=skip_targets,skip_constraints=skip_constraints)
        elif source_file is not None:
            tmp_eq = TokaMaker_equilibrium(source_eq=self._tMaker_equil,skip_targets=skip_targets,skip_constraints=skip_constraints)
            cfilename = self._oft_env.path2c(source_file)
            error_string = self._oft_env.get_c_errorbuff()
            tokamaker_load_tokamaker(tmp_eq.c_ptr,cfilename,error_string)
            if error_string.value != b'':
                raise Exception(error_string.value)
            # Sync the Python bootstrap options shadow dict from the newly loaded Fortran-side boot_ops.
            bops = tokamaker_boot_ops_struct()
            initialized = c_bool(False)
            error_string = self._oft_env.get_c_errorbuff()
            tokamaker_get_boot_ops(tmp_eq.c_ptr, ctypes.byref(bops), ctypes.byref(initialized), error_string)
            if error_string.value != b'':
                raise Exception(error_string.value)
            if initialized.value:
                tmp_eq._boot_ops = {k: type(v)(getattr(bops, k)) for k, v in _BOOT_OPS_DEFAULTS.items()}
            else:
                tmp_eq._boot_ops = None
            tmp_eq._boot_inputs = _load_boot_inputs(source_file)
            if tmp_eq._boot_ops is not None:
                print(_boot_state_message(tmp_eq._boot_ops, tmp_eq._boot_inputs))
        else:
            raise ValueError("Must specify either `source_eq` or `source_file`")
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_equil_set(self._tMaker_ptr,tmp_eq.c_ptr,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        self._tMaker_equil = tmp_eq

    def get_psi(self,normalized=True):
        r'''! Get poloidal flux values on node points

        @param normalized Normalize (and offset) poloidal flux
        @result \f$\hat{\psi} = \frac{\psi-\psi_0}{\psi_a-\psi_0} \f$ or \f$\psi\f$
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.get_psi(normalized)

    def set_psi(self,psi,update_bounds=False):
        '''! Set poloidal flux values on node points

        @param psi Poloidal flux values (should not be normalized!)
        @param update_bounds Update plasma bounds by determining new limiting points
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.set_psi(psi,update_bounds)

    def set_psi_dt(self,psi0,dt,coil_currents=None,coil_voltages=None):
        '''! Set reference poloidal flux and time step for eddy currents in .solve()

        @note A positive `dt` requires a free-boundary model (`settings.free_boundary=True`), otherwise an
        exception is raised

        @param psi0 Reference poloidal flux at t-dt (unnormalized)
        @param dt Time since reference poloidal flux
        @param coil_currents Currents for Vcoils [A] (dictionary of form `{coil_name: coil_curr}`, defaults to current solution)
        @param coil_voltages Voltages for Vcoils [V] (dictionary of form `{coil_name: coil_volt}`)
        '''
        if psi0.shape[0] != self.np:
            raise IndexError('Incorrect shape of "psi0", should be [np]')
        psi0 = numpy.ascontiguousarray(psi0, dtype=numpy.float64)
        if coil_currents is None:
            coil_currents, _ = self.get_coil_currents()
        curr_array = numpy.ascontiguousarray(self.coil_dict2vec(coil_currents,keep_virtual=True), dtype=numpy.float64)
        if coil_voltages is not None:
            volt_array = numpy.ascontiguousarray(self.coil_dict2vec(coil_voltages,keep_virtual=True), dtype=numpy.float64)
        else:
            volt_array = numpy.ascontiguousarray(self.coil_dict2vec(None,keep_virtual=True), dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_set_psi_dt(self._tMaker_ptr,psi0,curr_array,volt_array,c_double(dt),error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)

    def get_field_eval(self,field_type,values=None):
        r'''! Create field interpolator for vector potential

        @param field_type Field to interpolate, must be one of ("B", "psi", "F", "P", "dPSI", "dBr", "dBt", or "dBz")
        or ('eval', 'grad') if `Values` is specified
        @param values Optional field values to use for interpolation instead of TokaMaker options
        @result Field interpolation object
        '''
        if values is not None:
            if values.shape[0] != self.np:
                raise IndexError('Incorrect shape of "values", should be [np]')
            if field_type not in ("eval","grad"):
                raise ValueError('When specifying "values", field_type must be one of ("eval","grad")')
            field_type = {"eval": 1, "grad": 2}[field_type]
            return Lagrange_2D_field_interpolator(self._oft_env,self._fe_ptr,values,field_type)
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        if field_type in ("eval","grad"):
            raise ValueError('field_type must be one of ("B","psi","F","P","dPSI","dBr","dBt","dBz") when `values=None`')
        return self._tMaker_equil.get_field_eval(field_type)

    def get_coil_currents(self):
        '''! Get currents in each coil [A] and coil region [A-turns]

        @result Coil currents [ncoils], Coil currents by region [nregs]
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.get_coil_currents()

    def get_coil_Lmat(self):
        r'''! Get mutual inductance matrix between coils

        @note This is the inductance in terms of A-turns. To get in terms of
        current in a single of the \f$n\f$ windings you must multiply by \f$n_i*n_j\f$.

        @result L[ncoils+1,ncoils+1]
        '''
        Lmat = numpy.zeros((self.ncoils+1,self.ncoils+1),dtype=numpy.float64)
        Lmat[:-1,:-1] = self.Lcoils
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        L_p, M_p_c = self._tMaker_equil.calc_inductance()
        Lmat[-1,-1] = L_p
        Lmat[-1,:-1] = M_p_c
        Lmat[:-1,-1] = M_p_c
        return Lmat

    def trace_surf(self,psi,nresample=None):
        r'''! Points on the surface of a given poloidal flux (contour, uniform polar angle about the O-point; tracer as fallback)

        @param psi Flux surface to trace \f$\hat{\psi}\f$
        @param nresample Number of points to resample uniformly in arc length (default: None, return all points)
        @result \f$r(\hat{\psi})\f$
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.trace_surf(psi,nresample)

    def trace_open_surf(self,psi=None,pt=None,direction='both',maxsteps=100000,full_output=False):
        r'''! Trace a field line outside the LCFS until it leaves the plasma region (region 1)

        See @ref TokaMaker.TokaMaker_equilibrium.trace_open_surf "trace_open_surf"
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.trace_open_surf(psi,pt,direction,maxsteps,full_output)

    def get_q(self,psi=None,psi_pad=0.02,npsi=50,compute_geo=False):
        r'''! Get q-profile at specified or uniformly spaced points

        @param psi Explicit sampling locations in \f$\hat{\psi}\f$
        @param psi_pad End padding (axis and edge) for uniform sampling (ignored if `psi` is not None)
        @param npsi Number of points for uniform sampling (ignored if `psi` is not None)
        @param compute_geo Compute geometric values for LCFS
        @result \f$\hat{\psi}\f$, \f$q(\hat{\psi})\f$, \f${<R>,<1/R>,dV/dPsi}\f$, length of last surface,
        [r(R_min),r(R_max)], [r(z_min),r(z_max)]
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.get_q(psi,psi_pad,npsi,compute_geo)

    def get_torflux_map(self,x,inverse=False):
        r'''! Evaluate the solver's poloidal/toroidal flux map

        See @ref TokaMaker.TokaMaker_equilibrium.get_torflux_map "get_torflux_map"
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.get_torflux_map(x,inverse)

    def get_fsa(self,psi=None,psi_pad=0.02,npsi=50):
        r'''! Get flux surface averages and per-surface shape parameters

        See @ref TokaMaker.TokaMaker_equilibrium.get_fsa "get_fsa"

        @param psi Explicit sampling locations in \f$\hat{\psi}\f$
        @param psi_pad End padding (axis and edge) for uniform sampling (ignored if `psi` is not None)
        @param npsi Number of points for uniform sampling (ignored if `psi` is not None)
        @result Dictionary of flux surface profiles and scalars
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.get_fsa(psi,psi_pad,npsi)

    def sauter_fc(self,psi=None,psi_pad=0.02,npsi=50,return_eps=False):
        r'''! Evaluate the Sauter circulating fraction and flux-surface geometry

        See @ref TokaMaker.TokaMaker_equilibrium.calc_sauter_fc "calc_sauter_fc"
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.calc_sauter_fc(psi,psi_pad,npsi,return_eps)

    def get_globals(self):
        r'''! Get global plasma parameters

        @result Ip, [R_Ip, Z_Ip], \f$\int dV\f$, \f$\int P dV\f$, diamagnetic flux,
        enclosed toroidal flux
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.get_globals()

    def calc_loopvoltage(self):
        r'''! Get plasma loop voltage

        @result Vloop [Volts]
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.calc_loopvoltage()

    def get_profiles(self,psi=None,psi_pad=1.E-8,npsi=50):
        r'''! Get G-S source profiles

        @param psi Explicit sampling locations in \f$\hat{\psi}\f$
        @param psi_pad End padding (axis and edge) for uniform sampling (ignored if `psi` is not None)
        @param npsi Number of points for uniform sampling (ignored if `psi` is not None)
        @result \f$\hat{\psi}\f$, \f$F(\hat{\psi})\f$, \f$F'(\hat{\psi})\f$,
        \f$P(\hat{\psi})\f$, \f$P'(\hat{\psi})\f$
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.get_profiles(psi,psi_pad,npsi)

    def get_xpoints(self):
        '''! Get X-points

        @result X-points, is diverted?
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.get_xpoints()

    def set_coil_currents(self, currents=None):
        '''! Set coil currents

        @param currents Current in each coil [A]
        '''
        if currents is None:
            currents = {}
        current_array = numpy.ascontiguousarray(self.coil_dict2vec(currents), dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_set_coil_currents(self._tMaker_ptr,current_array,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)

    def update_settings(self):
        '''! Update settings after changes to values in python

        @note Setup-only settings (`free_boundary`, `lim_zmax`, `limiter_file`, `dipole_mode` and `mirror_mode`)
        cannot be changed after \ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.setup_model "setup_model()". If any
        of them differs from its value at setup an exception is raised and no settings are updated (see
        \ref doc_tokamaker_model_options).
        '''
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_set_settings(self._tMaker_ptr,ctypes.byref(self.settings.get_c_struct(self._oft_env)),error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)

    def set_dipole_a(self,a_exp=None):
        r'''! Update anisotropy exponent `a` when dipole mode is used, calling with no argument
        will disable pressure anisotropy.

        @param a_exp New value for `a` exponent
        '''
        error_string = self._oft_env.get_c_errorbuff()
        if a_exp is None:
            a_exp = -1.0
        tokamaker_set_dipole_a(self._tMaker_ptr,a_exp,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)

    def set_limiter_points(self,lim_pts):
        r'''! Set limiter points that are not part of the mesh

        The plasma boundary is set by the limiting point (largest \f$ \psi \f$) found over these points and
        the mesh-based limiters (eg. the boundary of the plasma region), unless the plasma is diverted.
        In mirror mode (`settings.mirror_mode = True`) mesh-based limiters are disabled, so at least one
        point must be set before initializing, solving for, or loading an equilibrium
        (see \ref doc_tokamaker_model_options_mirror).

        Each call replaces any points set previously, including those loaded from `settings.limiter_file`.
        Points can be changed between solves.

        @note Must be called after \ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.setup_model "setup_model()"
        and again after any \ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.reset "reset()".

        @param lim_pts Limiter point locations as (R,Z) pairs [n,2] (a single point may be given as [2]),
        each must lie within the plasma region (region 1); pass `None` or an empty array to remove all points
        '''
        if self.np == -1:
            raise ValueError('Model not setup, "set_limiter_points" must be called after "setup_model"')
        if lim_pts is None:
            lim_pts = numpy.zeros((0,2))
        lim_pts = numpy.array(lim_pts, dtype=numpy.float64)
        if lim_pts.size == 0:
            lim_pts = numpy.zeros((0,2))
        lim_pts = numpy.ascontiguousarray(numpy.atleast_2d(lim_pts))
        if (lim_pts.ndim != 2) or (lim_pts.shape[1] != 2):
            raise IndexError('Incorrect shape of "lim_pts", should be [n,2]')
        if not numpy.all(numpy.isfinite(lim_pts)):
            raise ValueError('Limiter points must be finite')
        npts = lim_pts.shape[0]
        if npts == 0:
            lim_pts = numpy.zeros((1,2)) # Placeholder, not used by Fortran when npts=0
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_set_limiter_pts(self._tMaker_ptr,npts,lim_pts,error_string)
        if error_string.value != b'':
            raise ValueError(error_string.value.decode())

    def set_mirror_slosh(self,n_exp=None,b_turn=None,z_throat=None):
        r'''! Update anisotropy exponent `a` when dipole mode is used, calling with no arguments
        will disable pressure anisotropy.

        @param n_exp New value for `n` exponent
        @param b_turn Relative B-field at ion turning point (b_turn = B/B_0)
        @param z_throat Location of mirror throat
        '''
        error_string = self._oft_env.get_c_errorbuff()
        if (n_exp or b_turn or z_throat) and (not (n_exp and b_turn and z_throat)):
            raise ValueError('All (or no) arguments must be passed.')
        if n_exp is None:
            n_exp = -1.0
            b_turn = -1.0
            z_throat = -1.0
        tokamaker_set_mirror_slosh(self._tMaker_ptr,n_exp,b_turn,z_throat,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)

    def area_integral(self,field,reg_mask=-1):
        r'''! Compute area integral of field over a specified region

        @deprecated Use `compute_area_integral` instead.

        @param field Field to integrate [np]
        @param reg_mask ID of region for integration (negative for whole mesh)
        @result \f$ \int f dA \f$
        '''
        warn(
            "`area_integral()` is deprecated, use `compute_area_integral()` instead. This function will be removed in a future version.",
            DeprecationWarning,
            stacklevel=2
        )
        return self.compute_area_integral(field,reg_mask)

    def compute_area_integral(self,field,reg_mask=-1):
        r'''! Compute area integral of field over a specified region

        @param field Field to integrate [np,]
        @param reg_mask ID of region for integration (negative for whole mesh)
        @result \f$ \int f dA \f$
        '''
        result = c_double(0.0)
        field = numpy.ascontiguousarray(field, dtype=numpy.float64)
        #
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_area_int(self._tMaker_ptr,field,c_int(reg_mask),ctypes.byref(result),error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        return result.value

    def flux_integral(self,psi_vals,field_vals):
        r'''! Compute area integral of flux function over the plasma

        @deprecated Use `compute_flux_integral` instead.

        @param psi_vals \f$ \hat{\psi} \f$ values defining flux function [:]
        @param field_vals Flux function values at each \f$ \hat{\psi} \f$ value [:]
        @result \f$ \int f dA \f$
        '''
        warn(
            "`flux_integral()` is deprecated, use `compute_flux_integral()` instead. This function will be removed in a future version.",
            DeprecationWarning,
            stacklevel=2
        )
        return self.compute_flux_integral(psi_vals,field_vals)

    def compute_flux_integral(self,psi_vals,field_vals):
        r'''! Compute area integral of flux function over the plasma

        For a current, integrate `util.get_dIdA_from_jphi` of the \f$ j_\phi \f$ profile: the integral of
        \f$ j_\phi \f$ itself is not the current.

        @param psi_vals \f$ \hat{\psi} \f$ values defining flux function [:]
        @param field_vals Flux function values at each \f$ \hat{\psi} \f$ value [:]
        @result \f$ \int f dA \f$
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.compute_flux_integral(psi_vals,field_vals)

    def plot_machine(self,fig,ax,equilibrium=None,vacuum_color='whitesmoke',cond_color='gray',limiter_color='k',
                     coil_color='gray',coil_colormap=None,coil_symmap=False,coil_scale=1.0,coil_clabel=r'$I_C$ [A]',colorbar=None):
        '''! Plot machine geometry

        @param fig Figure to add to
        @param ax Axis to add to
        @param equilibrium Equilibrium object (if `None`, current equilibrium is used)
        @param vacuum_color Color to shade vacuum region (`None` to disable)
        @param cond_color Color for conducting regions (`None` to disable)
        @param limiter_color Color for limiter contour (`None` to disable)
        @param coil_color Color for coil regions (`None` to disable)
        @param coil_colormap Colormap for coil current values
        @param coil_symmap Make coil current colorscale symmetric
        @param coil_scale Scale for coil currents when plotting
        @param coil_clabel Label for coil current colorbar (`None` to disable colorbar)
        @param colorbar Colorbar instance to overwrite (`None` to add)
        @result Colorbar instance for coil colors or `None`
        '''
        # Get equilibrium object if not set
        if equilibrium is None:
            equilibrium = self._tMaker_equil
        mask_vals = numpy.ones((self.np,))
        if self.settings.mirror_mode:
            r_plot = self.r[:,1]
            z_plot = self.r[:,0]
        else:
            r_plot = self.r[:,0]
            z_plot = self.r[:,1]
        # Shade vacuum region
        if vacuum_color is not None:
            mask = numpy.logical_and(self.reg > 1, self.reg <= self.nvac+1)
            if mask.sum() > 0.0:
                ax.tricontourf(r_plot, z_plot, self.lc[mask,:], mask_vals, colors=vacuum_color)
        # Shade coils
        if coil_colormap is not None:
            _, region_currents = equilibrium.get_coil_currents()
            mesh_currents = numpy.zeros((self.lc.shape[0],))
            if self.ncoils >0:
                mesh_currents = region_currents[self.reg-1]
            # Adjust current in coils with non-uniform distribution
            if len(self.dist_coils)>0:
                for _, coil_obj in self.coil_sets.items():
                    if coil_obj["id"] in self.dist_coils.keys():
                        for sub_coil in coil_obj["sub_coils"]:
                            mask = (self.reg==sub_coil["reg_id"])
                            face_currents = numpy.mean(self.dist_coils[coil_obj["id"]][self.lc],axis=1)
                            mesh_currents[mask] *= face_currents[mask]
            mask = (abs(mesh_currents) > 0.0)
            if mask.sum() > 0.0:
                mesh_currents *= coil_scale
                if coil_symmap:
                    max_curr = abs(mesh_currents).max()
                    clf = ax.tripcolor(r_plot, z_plot, self.lc[mask,:], mesh_currents[mask], cmap=coil_colormap, vmin=-max_curr, vmax=max_curr)
                else:
                    clf = ax.tripcolor(r_plot, z_plot, self.lc[mask,:], mesh_currents[mask], cmap=coil_colormap)
                if coil_clabel is not None:
                    cax = None
                    if colorbar is not None:
                        cax = colorbar.ax
                    colorbar = fig.colorbar(clf,ax=ax,cax=cax,label=coil_clabel)
        elif coil_color is not None:
            for _, coil_reg in self._coil_dict.items():
                mask_tmp = (self.reg == coil_reg['reg_id'])
                ax.tricontourf(r_plot, z_plot, self.lc[mask_tmp,:], mask_vals, colors=coil_color, alpha=1)
        # Shade conductors
        if cond_color is not None:
            for _, cond_reg in self._cond_dict.items():
                mask_tmp = (self.reg == cond_reg['reg_id'])
                ax.tricontourf(r_plot, z_plot, self.lc[mask_tmp,:], mask_vals, colors=cond_color, alpha=1)
        # Show limiter
        if limiter_color and (self.lim_contour is not None):
            for lim_contour in self.lim_contours:
                if self.settings.mirror_mode:
                    ax.plot(lim_contour[:,1],lim_contour[:,0],color=limiter_color)
                else:
                    ax.plot(lim_contour[:,0],lim_contour[:,1],color=limiter_color)
        # Make 1:1 aspect ratio
        ax.set_aspect('equal','box')
        return colorbar

    def plot_mesh(self,fig,ax,lw=0.5,show_legends=True,col_max=10,split_coil_sets=False,plot_tessellated=False):
        '''! Plot computational mesh and regions

        @param fig Figure to add to (unused)
        @param ax Axes to add to (must be scalar, [2], or [2,2])
        @param lw Width of lines in calls to "triplot()"
        @param show_legends Show legends for plots with more than one region?
        @param col_max Maximum number of entries per column in each legend
        @param split_coil_sets Split coil sets into sub-coils when plotting
        @param plot_tessellated Plot mesh tessellated onto FE node points?
        '''
        if not plot_tessellated:
            if not self._mesh_ptr:
                raise ValueError('`plot_mesh()` can only be called after `setup_model()`')
            # Get "raw" mesh
            ndim_c = c_int()
            np_c = c_int()
            npc_c = c_int()
            nc_c = c_int()
            nreg_c = c_int()
            r_loc = c_double_ptr()
            lc_loc = c_int_ptr()
            reg_loc = c_int_ptr()
            error_string = self._oft_env.get_c_errorbuff()
            oft_smesh_get(self._mesh_ptr,ctypes.byref(ndim_c),ctypes.byref(np_c),ctypes.byref(r_loc),ctypes.byref(npc_c),
                          ctypes.byref(nc_c),ctypes.byref(lc_loc),ctypes.byref(reg_loc),ctypes.byref(nreg_c),error_string)
            if error_string.value != b'':
                raise Exception(error_string.value)
            rz_plot = numpy.ctypeslib.as_array(r_loc,shape=(np_c.value, 3))
            lc_plot = numpy.ctypeslib.as_array(lc_loc,shape=(nc_c.value, npc_c.value)) - 1
            reg_plot = numpy.ctypeslib.as_array(reg_loc,shape=(nc_c.value,))
        else:
            if self.r is None:
                raise ValueError('`plot_mesh(plot_tessellated=True)` can only be called after `setup_model()`')
            rz_plot = self.r
            lc_plot = self.lc
            reg_plot = self.reg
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
                except IndexError: # `ax` is a 1D array
                    pass
            else:
                format_type = -1
        except AttributeError: # `ax` is not an array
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
        if self.settings.mirror_mode:
            r_plot = rz_plot[:,1]
            z_plot = rz_plot[:,0]
        else:
            r_plot = rz_plot[:,0]
            z_plot = rz_plot[:,1]
        # Get region count
        nregs = reg_plot.max()
        reg_mark = numpy.zeros((nregs,))
        reg_mark[0] = 1
        # Plot the plasma region
        plasma_axis.triplot(r_plot,z_plot,lc_plot[reg_plot==1,:],lw=lw,label='Plasma')
        # Plot conductor regions
        nCond = 0
        for key, cond in self._cond_dict.items():
            if 'vac_id' in cond:
                continue
            nCond += 1
            reg_mark[cond['reg_id']-1] = 1
            cond_axis.triplot(r_plot,z_plot,lc_plot[reg_plot==cond['reg_id'],:],lw=lw,label=key)
        # Plot coil regions
        coil_colors = {}
        for key, coil in self._coil_dict.items():
            reg_mark[coil['reg_id']-1] = 1
            if split_coil_sets:
                leg_key = key
            else:
                leg_key = coil.get('coil_set',key)
            if leg_key not in coil_colors:
                lines, _ = coil_axis.triplot(r_plot,z_plot,lc_plot[reg_plot==coil['reg_id'],:],lw=lw,label=leg_key)
                coil_colors[leg_key] = lines.get_color()
            else:
                coil_axis.triplot(r_plot,z_plot,lc_plot[reg_plot==coil['reg_id'],:],lw=lw,color=coil_colors[leg_key])
        nCoil = len(coil_colors)
        # Plot the vacuum regions
        nVac = 0
        for i in range(nregs):
            if reg_mark[i] == 0:
                nVac += 1
                vac_axis.triplot(r_plot,z_plot,lc_plot[reg_plot==i+1,:],lw=lw,label='Vacuum_{0}'.format(nVac))
        # Format plots
        for ax_tmp in ax_flat:
            ax_tmp.set_aspect('equal','box')
            if self.settings.mirror_mode:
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

    def plot_psi(self,fig,ax,equilibrium=None,psi=None,normalized=True,
        plasma_color=None,plasma_nlevels=8,plasma_levels=None,plasma_colormap=None,plasma_linestyles=None,
        vacuum_color='darkgray',vacuum_nlevels=8,vacuum_levels=None,vacuum_colormap=None,vacuum_linestyles=None,
        xpoint_color='k',xpoint_marker='x',xpoint_inactive_alpha=0.5,opoint_color='k',opoint_marker='*'):
        r'''! Plot contours of \f$\hat{\psi}\f$

        @param fig Figure to add to
        @param ax Axis to add to
        @param equilibrium Equilibrium object (if `None`, current equilibrium is used)
        @param psi Flux values to plot (otherwise `equilibrium.get_psi()` is called)
        @param normalized Retreive normalized flux, or assume normalized psi if passed as argument
        @param plasma_color Color for plasma contours
        @param plasma_nlevels Number of plasma contours
        @param plasma_levels Explicit levels for plasma contours
        @param plasma_colormap Colormap for plasma contours (cannot be specified with `plasma_color`)
        @param plasma_linestyles Linestyle for plasma contours
        @param vacuum_color Color for vacuum contours
        @param vacuum_nlevels Number of vacuum contours
        @param vacuum_levels Explicit levels for vacuum contours (cannot be specified with `vacuum_color`)
        @param vacuum_colormap Colormap for vacuum contours
        @param vacuum_linestyles Linestyle for vacuum contours
        @param xpoint_color Color for X-point markers (`None` to disable)
        @param xpoint_marker Marker style for X-points
        @param xpoint_inactive_alpha Alpha value for inactive X-points
        @param opoint_color Color for O-point markers (`None` to disable)
        @param opoint_marker Marker style for O-points
        '''
        if self.settings.mirror_mode:
            r_plot = self.r[:,1]
            z_plot = self.r[:,0]
        else:
            r_plot = self.r[:,0]
            z_plot = self.r[:,1]
        # Get equilibrium object if not set
        if equilibrium is None:
            equilibrium = self._tMaker_equil
        # Plot poloidal flux
        if psi is None:
            psi = equilibrium.get_psi(normalized)
        if normalized and (self.psi_convention == 0):
            psi = 1.0-psi
        if plasma_levels is None:
            if normalized:
                plasma_levels = numpy.linspace(0.0,1.0,plasma_nlevels)
            else:
                plasma_levels = numpy.linspace(psi.min(),psi.max(),plasma_nlevels)
        else:
            if normalized:
                if self.psi_convention == 0:
                    plasma_levels = sorted(1.0-numpy.array(plasma_levels))
                else:
                    plasma_levels = sorted(numpy.array(plasma_levels))
        if vacuum_levels is None:
            if normalized:
                vacuum_levels1 = numpy.zeros((0,))
                vacuum_levels2 = numpy.zeros((0,))
                if psi.min() < -0.1:
                    vacuum_levels1 = numpy.linspace(psi.min(),0.0,vacuum_nlevels,endpoint=False)
                if psi.max() > 1.1:
                    vacuum_levels2 = numpy.linspace(1.0,psi.max(),vacuum_nlevels,endpoint=False)
                vacuum_levels = numpy.hstack((vacuum_levels1,vacuum_levels2))
        else:
            if normalized:
                if self.psi_convention == 0:
                    vacuum_levels = sorted(1.0-numpy.array(vacuum_levels))
                else:
                    vacuum_levels = sorted(numpy.array(vacuum_levels))
        if (plasma_color is None) and (plasma_colormap is None):
            plasma_colormap='viridis'
        if vacuum_levels is not None:
            ax.tricontour(r_plot,z_plot,self.lc,psi,levels=vacuum_levels,colors=vacuum_color,cmap=vacuum_colormap,linestyles=vacuum_linestyles)
        if plasma_levels is not None:
            ax.tricontour(r_plot,z_plot,self.lc,psi,levels=plasma_levels,colors=plasma_color,cmap=plasma_colormap,linestyles=plasma_linestyles)

        # Plot saddle points
        if xpoint_color is not None:
            x_points, diverted = equilibrium.get_xpoints()
            if x_points is not None:
                if diverted:
                    ax.plot(x_points[-1,0], x_points[-1,1], color=xpoint_color, marker=xpoint_marker, linestyle='none')
                    ax.plot(x_points[:-1,0], x_points[:-1,1], color=xpoint_color, marker=xpoint_marker, linestyle='none', alpha=xpoint_inactive_alpha)
                else:
                    ax.plot(x_points[:,0], x_points[:,1], color=xpoint_color, marker=xpoint_marker, linestyle='none', alpha=xpoint_inactive_alpha)
        if (opoint_color is not None) and (equilibrium.o_point[0] > 0.0):
            ax.plot(equilibrium.o_point[0], equilibrium.o_point[1], color=opoint_color, marker=opoint_marker)
        # Make 1:1 aspect ratio
        ax.set_aspect('equal','box')

    def plot_constraints(self,fig,ax,equilibrium=None,isoflux_color='tab:red',isoflux_marker='+',saddle_color='tab:green',saddle_marker='x'):
        '''! Plot geometry constraints

        @param fig Figure to add to
        @param ax Axis to add to
        @param equilibrium Equilibrium object (if `None`, current equilibrium is used)
        @param isoflux_color Color of isoflux points (`None` to disable)
        @param saddle_color Color of saddle points (`None` to disable)
        '''
        # Get equilibrium object if not set
        if equilibrium is None:
            equilibrium = self._tMaker_equil
        # Plot isoflux constraints
        if (isoflux_color is not None) and (equilibrium.Isoflux_constraints is not None):
            ax.plot(equilibrium.Isoflux_constraints[:,0],equilibrium.Isoflux_constraints[:,1],color=isoflux_color,marker=isoflux_marker,linestyle='none')
        # Plot saddle constraints
        if (saddle_color is not None) and (equilibrium.Saddle_constraints is not None):
            ax.plot(equilibrium.Saddle_constraints[:,0],equilibrium.Saddle_constraints[:,1],color=saddle_color,marker=saddle_marker,linestyle='none')

    def plot_eddy(self,fig,ax,psi=None,equilibrium=None,dpsi_dt=None,nlevels=40,colormap='jet',clabel=r'$J_w$ [$A/m^2$]',symmap=False,include_Vcoils=False):
        r'''! Plot contours of \f$\hat{\psi}\f$

        @param fig Figure to add to
        @param ax Axis to add to
        @param psi Psi corresponding to eddy currents (eg. from time-dependent simulation)
        @param equilibrium Equilibrium object (if `equilibrium=None`, `psi=None` and `dpsi_dt=None`, current equilibrium is used)
        @param dpsi_dt dPsi/dt source eddy currents (eg. from linear stability)
        @param nlevels Number contour lines used for shading (with "psi" only)
        @param colormap Colormap to use for shadings
        @param clabel Label for colorbar (`None` to disable colorbar)
        @param symmap Make colorscale symmetric around zero (only applies if `colormap` is specified)
        @param include_Vcoils Include V-coil regions when plotting eddy currents? (only applies if `dpsi_dt=None` is specified)
        @result Colorbar object
        '''
        if self.settings.mirror_mode:
            r_plot = self.r[:,1]
            z_plot = self.r[:,0]
        else:
            r_plot = self.r[:,0]
            z_plot = self.r[:,1]
        # Get equilibrium object if not set
        if dpsi_dt is not None:
            if (psi is not None) or (equilibrium is not None):
                raise ValueError('Only one of "psi", "equilibrium" or "dpsi_dt" can be specified')
            mask, plot_field = self.get_conductor_source(dpsi_dt)
        else:
            if psi is None:
                if equilibrium is None:
                    equilibrium = self._tMaker_equil
                psi = equilibrium.get_psi(False)
            else:
                if equilibrium is not None:
                    raise ValueError('Only one of "psi", "equilibrium" or "dpsi_dt" can be specified')
        if psi is not None:
            mask, plot_field = self.get_conductor_currents(psi,cell_centered=(nlevels < 0),include_Vcoils=include_Vcoils)
        elif dpsi_dt is not None:
            mask, plot_field = self.get_conductor_source(dpsi_dt)
        if mask.sum() == 0:
            print("Warning: No conducting regions to plot")
            return None
        if plot_field.shape[0] == self.nc:
            if symmap:
                max_curr = abs(plot_field).max()
                clf = ax.tripcolor(r_plot,z_plot,self.lc[mask,:],plot_field[mask],cmap=colormap,vmin=-max_curr,vmax=max_curr)
            else:
                clf = ax.tripcolor(r_plot,z_plot,self.lc[mask],plot_field[mask],cmap=colormap)
        else:
            if symmap:
                max_curr = abs(plot_field[self.lc[mask,:]]).max(axis=None)
                clf = ax.tricontourf(r_plot,z_plot,self.lc[mask],plot_field,nlevels,cmap=colormap,vmin=-max_curr,vmax=max_curr)
            else:
                clf = ax.tricontourf(r_plot,z_plot,self.lc[mask],plot_field,nlevels,cmap=colormap)
        if clabel is not None:
            cb = fig.colorbar(clf,ax=ax)
            cb.set_label(clabel)
        else:
            cb = None
        # Make 1:1 aspect ratio
        ax.set_aspect('equal','box')
        return cb

    def get_cell_geometry(self):
        r'''! Get the area and centroid of every cell of the (tessellated) mesh `lc`

        @result Cell areas [nc] (m^2), cell centroids [nc,2] (mesh coordinates, m)
        '''
        verts = self.r[self.lc,:2]
        v1, v2 = verts[:,1,:]-verts[:,0,:], verts[:,2,:]-verts[:,0,:]
        area = 0.5*numpy.abs(v1[:,0]*v2[:,1]-v1[:,1]*v2[:,0])
        return area, verts.mean(axis=1)

    def get_conductor_currents(self,psi,cell_centered=False,include_Vcoils=False):
        r'''! Get toroidal current density in conducting regions for a given \f$ \psi \f$

        @param psi Psi corresponding to field with conductor currents (eg. from time-dependent simulation)
        @param cell_centered Get currents at cell centers
        @param include_Vcoils Include voltage coils in the calculation?
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.calc_conductor_currents(psi,cell_centered,include_Vcoils)

    def get_conductor_source(self,dpsi_dt):
        r'''! Get toroidal current density in conducting regions for a \f$ d \psi / dt \f$ source

        @param dpsi_dt dPsi/dt source eddy currents (eg. from linear stability)
        '''
        # Apply 1/R scale (avoiding divide by zero)
        curr = dpsi_dt.copy()
        curr[self.r[:,0]>0.0] /= self.r[self.r[:,0]>0.0,0]
        # Compute cell areas
        have_noncontinuous = False
        for _, cond_reg in self._cond_dict.items():
            if 'noncontinuous' in cond_reg:
                have_noncontinuous = True
                break
        if have_noncontinuous:
            area, _ = self.get_cell_geometry()
        #
        mesh_currents = numpy.zeros((self.lc.shape[0],))
        # Loop over conducting regions and get mask/fields
        mask = numpy.zeros((self.lc.shape[0],), dtype=numpy.int32)
        for _, cond_reg in self._cond_dict.items():
            eta = cond_reg.get('eta',-1.0)
            if eta > 0:
                mask_tmp = (self.reg == cond_reg['reg_id'])
                field_tmp = -curr/eta
                mesh_currents[mask_tmp] = numpy.sum(field_tmp[self.lc[mask_tmp,:]],axis=1)/3.0
                if cond_reg.get('noncontinuous',False):
                    mesh_currents[mask_tmp] -= (mesh_currents[mask_tmp]*area[mask_tmp]).sum()/area[mask_tmp].sum()
                mask = numpy.logical_or(mask,mask_tmp)
        return mask, mesh_currents

    def get_vfixed(self):
        '''! Get required vacuum flux values to balance fixed boundary equilibrium

        @result sampling points [:,2], flux values [:]
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.calc_vfixed()

    def save_eqdsk(self,filename,nr=65,nz=65,rbounds=None,zbounds=None,run_info='',lcfs_pad=0.01,rcentr=None,truncate_eq=True,limiter_file='',lcfs_pressure=0.0, cocos=7, ip_sign=1, keep=None):
        r'''! Save current equilibrium to gEQDSK format

        @param filename Filename to save equilibrium to
        @param nr Number of radial sampling points
        @param nz Number of vertical sampling points
        @param rbounds Extents of grid in R
        @param zbounds Extents of grid in Z
        @param run_info Run information for gEQDSK file (maximum of 40 characters)
        @param lcfs_pad Padding in normalized flux at LCFS
        @param rcentr `RCENTR` value for gEQDSK file (if `None`, geometric axis is used)
        @param truncate_eq Truncate equilibrium at `lcfs_pad`, if `False` \f$ q(\hat{\psi} > 1-pad) = q(1-pad) \f$
        @param limiter_file File containing limiter contour to use instead of TokaMaker limiter
        @param lcfs_pressure Plasma pressure on the LCFS (zero by default)
        @param cocos COCOS index of the file (1-8 or 11-18; default 7, TokaMaker's native convention). The native
                     writer writes COCOS 7; any other index is converted from it in Python
                     (`cocos.convert_geqdsk`)
        @param ip_sign +1 (default), or -1 to write the mirror state with the plasma current reversed
                       (`cocos.reverse_ip`, applied before the conversion), since the solver requires
                       \f$I_p > 0\f$
        @param keep Conversion rule when \f$\phi\f$ changes direction (`cocos.transform_factors`): `"lab"`
                    keeps the physical directions of \f$I_p\f$ and \f$B_0\f$, `"numeric_signs"` keeps their
                    numerical signs. `None` (default) means `"lab"`, except for `cocos=2` with `ip_sign=+1`,
                    which keeps the earlier output of this option (\f$\psi\f$, \f$P'\f$ and \f$FF'\f$
                    negated; \f$F\f$, \f$B_0\f$, \f$I_p\f$ and \f$q\f$ kept), identical to
                    `keep="numeric_signs"`
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        self._tMaker_equil.save_eqdsk(filename,nr,nz,rbounds,zbounds,run_info,lcfs_pad,rcentr,truncate_eq,limiter_file,lcfs_pressure,cocos,ip_sign,keep)

    def save_ifile(self,filename,npsi=129,ntheta=257,lcfs_pad=0.01,lcfs_pressure=0.0,pack_lcfs=True,single_precision=False,profile_derivs=False,psi_bounds=False,axis_pack=0.0,
                   theta_sampling='uniform',psi_nodes=None,adaptive_weight=0.5):
        r'''! Save current equilibrium to iFile format

        @param filename Filename to save equilibrium to
        @param npsi Number of radial sampling points
        @param ntheta Number of poloidal sampling points
        @param lcfs_pad Padding in normalized flux at LCFS
        @param lcfs_pressure Plasma pressure on the LCFS (zero by default)
        @param pack_lcfs Pack toward LCFS with quadraturic sampling?
        @param single_precision Save single precision file? (default: double precision)
        @param profile_derivs Append \f$FF'\f$ and \f$P'\f$ records after Z? (extends the i-file format)
        @param psi_bounds Append the unpadded \f$[\psi_{axis}, \psi_{LCFS}]\f$ record last? (extends the i-file format)
        @param axis_pack Normalized flux of the innermost surface, with the spacing growing by about 1.5 per surface away from
        the axis (\f$\le 0\f$: off); this uses about \f$\log_{1.5}(f_1/\mathrm{axis\_pack})\f$ of the `npsi` surfaces, with
        \f$f_1 = 2/(n_\psi-1)\f$ if `pack_lcfs` and \f$1/(n_\psi-1)\f$ otherwise
        @param theta_sampling Poloidal sampling of each surface: `'uniform'` (default: uniform polar angle about the magnetic
        axis, as in earlier versions) or `'adaptive'` (point density per unit arc length of the outermost surface
        \f$\propto 1/L + c\,(|\kappa| + |d\ln|\nabla\psi|/dl|)/(\Theta + \Lambda)\f$, i.e. arc length equidistributed together
        with the turning angle of the surface, \f$\Theta = \oint|\kappa|dl\f$, and the variation of \f$\ln|\nabla\psi|\f$,
        \f$\Lambda = \oint|d\ln|\nabla\psi||\f$, the two quantities the integrand of \f$q\f$ varies with; near an X-point this
        grades the points like \f$\delta\sinh u\f$ about the point closest to it, \f$\delta\f$ the distance of the surface from
        the X-point; the polar angles found on the outermost surface, the one closest to any X-point, are used on every
        surface, so lines of constant poloidal index stay rays from the axis and vary smoothly from surface to surface, which
        codes that fit a spline in (\f$\psi\f$, label) across surfaces need (e.g. GPEC's bicubic spline; angles chosen
        surface by surface spoil it and are not offered). It needs no X-point or shape information, so it applies unchanged
        to diverted, double-null and limited plasmas). Points lie on their flux surfaces in both modes and the first point stays at
        \f$\theta=0\f$ (outboard midplane). `'adaptive'` needs the contour surface method and a solved equilibrium (it has no
        field-line tracer path; an error is raised otherwise). For codes that integrate along the file's poloidal label (e.g.
        GPEC), `ntheta` \f$\approx\f$ 513 with `'adaptive'` resolves \f$q\f$ near the separatrix that uniform angles need
        \f$\gtrsim\f$ 2049 points for. On a DIII-D-like equilibrium the relative error of \f$q\f$ computed from the file's points at
        normalized flux 0.9999 with `'adaptive'` levels off near \f$10^{-6}\f$ from `ntheta` \f$\approx\f$ 257 instead of
        falling further (cause not yet understood)
        @param psi_nodes Explicit radial nodes in normalized flux (0 at the axis, first node 0, strictly increasing, last node
        \f$< 1\f$; keep a small pad below 1, as for `lcfs_pad`). Overrides `npsi`, `lcfs_pad`, `pack_lcfs` and `axis_pack`;
        see @ref OpenFUSIONToolkit.TokaMaker.util.ifile_psi_nodes_geometric "ifile_psi_nodes_geometric" for nodes geometric in
        \f$1-\hat\psi\f$ toward the LCFS
        @param adaptive_weight Adaptive sampling only: weight \f$c \ge 0\f$ of the shape terms (default 0.5). A share
        \f$c/(1+c)\f$ of the points follows the turning angle and \f$\ln|\nabla\psi|\f$, so the spacing along smooth parts of a
        surface is at most \f$1+c\f$ times that of uniform arc length (1.5 for the default). Safeguards for extreme settings
        (reference surface within \f$\sim 10^{-6}\f$ of the separatrix in normalized flux, large \f$c\f$): no polar-angle spacing
        is smaller than 0.005 of the uniform spacing, and \f$|\nabla\psi|\f$ is floored at \f$10^{-6}\f$ of its surface mean;
        neither binds in normal use (smallest spacing 0.04 of uniform for the default \f$c\f$ with the last node at 0.9999)
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        self._tMaker_equil.save_ifile(filename,npsi,ntheta,lcfs_pad,lcfs_pressure,pack_lcfs,single_precision,profile_derivs,psi_bounds,axis_pack,
                                      theta_sampling,psi_nodes,adaptive_weight)

    def save_mug(self,filename):
        r'''! Save current equilibrium to MUG transfer format

        @param filename Filename to save equilibrium to
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        self._tMaker_equil.save_mug(filename)

    def set_coil_current_dist(self,coil_name,curr_dist=None,normalize=False):
        '''! Overwrite coil with non-uniform current distribution.

        @param coil_name Name of coil to modify
        @param curr_dist Relative current density [self.np] (None to disable non-uniform distribution and return to uniform current)
        @param normalize Normalize distribution to have unit current? (if this is not possible an exception is raised
        and the existing distribution is kept)
        '''
        if coil_name not in self.coil_sets:
            raise KeyError('Unknown coil "{0}"'.format(coil_name))
        iCoil = self.coil_sets[coil_name]['id']
        if curr_dist is None:
            curr_dist = numpy.ones((self.np,), dtype=numpy.float64)
            iCoil_c = c_int(-(iCoil+1))
        else:
            if curr_dist.shape != (self.np,):
                raise ValueError('curr_dist must be the same shape as the number of points in the mesh ({0})'.format(self.np))
            curr_dist = numpy.ascontiguousarray(curr_dist, dtype=numpy.float64)
            iCoil_c = c_int(iCoil+1)
        dist_coil_ptr = c_double_ptr()
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_set_coil_current_dist(self._tMaker_ptr,iCoil_c,curr_dist,ctypes.byref(dist_coil_ptr),c_bool(normalize),error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        # Update python side coil distribution and inductances if successful
        if iCoil_c.value > 0:
            self.dist_coils[iCoil] = numpy.ctypeslib.as_array(dist_coil_ptr,shape=(self.np,)).copy()
        else:
            self.dist_coils.pop(iCoil,None)
        self.Lcoils = self._Lcoils_ref.copy()

    def eig_wall(self,neigs=4,pm=False):
        r'''! Compute eigenvalues (\f$ 1 / \tau_{L/R} \f$) for conducting structures

        @deprecated Use `compute_wall_modes` method instead.

        @note Requires a free-boundary model (`settings.free_boundary=True`), otherwise an exception is raised

        @param neigs Number of eigenvalues to compute
        @param pm Print solver statistics and raw eigenvalues?
        @result eigenvalues[neigs,2], eigenvectors[neigs,self.np]
        '''
        warn(
            "`eig_wall()` is deprecated, use `compute_wall_modes()` instead. This function will be removed in a future version.",
            DeprecationWarning,
            stacklevel=2
        )
        eig_vals = numpy.zeros((neigs,2),dtype=numpy.float64)
        eig_vecs = numpy.zeros((neigs,self.np),dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_eig_wall(self._tMaker_ptr,c_int(neigs),eig_vals,eig_vecs,pm,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        return eig_vals, eig_vecs

    def compute_wall_modes(self,nmodes=4,pm=False):
        r'''! Compute wall current modes for conducting structures

        @note Requires a free-boundary model (`settings.free_boundary=True`), otherwise an exception is raised

        @param nmodes Number of modes to compute
        @param pm Print solver statistics and raw eigenvalues?
        @result L/R time constants \f$ \tau_{L/R} \f$ [nmodes] (1E-99 for modes that did not converge),
                eigenvectors [nmodes,self.np]
        '''
        eig_vals = numpy.zeros((nmodes,2),dtype=numpy.float64)
        eig_vecs = numpy.zeros((nmodes,self.np),dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_eig_wall(self._tMaker_ptr,c_int(nmodes),eig_vals,eig_vecs,pm,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        _warn_unconverged_modes(numpy.count_nonzero(eig_vals[:,0] > 1.E98),nmodes)
        return 1.0/eig_vals[:,0], eig_vecs

    def eig_td(self,omega=-1.E4,neigs=4,include_bounds=True,pm=False,damping_scale=-1.0):
        '''! Compute eigenvalues for the linearized time-dependent system

        @deprecated Use `compute_linear_stability` method instead.

        @note Requires a free-boundary model (`settings.free_boundary=True`), otherwise an exception is raised

        @param omega Growth rate localization point (eigenvalues closest to this value will be found)
        @param neigs Number of eigenvalues to compute
        @param include_bounds Include bounding flux terms for constant normalized profiles? (requires a plasma)
        @param pm Print solver statistics and raw eigenvalues?
        @param damping_scale Scale factor for damping term to artificially limit growth rate (negative to disable)?
        @result eigenvalues[neigs,2], eigenvectors[neigs,self.np]
        '''
        warn(
            "`eig_td()` is deprecated, use `compute_linear_stability()` with standard sign convention instead. This function will be removed in a future version.",
            DeprecationWarning,
            stacklevel=2
        )
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        if omega > 0.0:
            raise ValueError("Omega should be negative to search for unstable modes (negative eigenvalues; positive growth rates)")
        eig_vals = numpy.zeros((neigs,2),dtype=numpy.float64)
        eig_vecs = numpy.zeros((neigs,self.np),dtype=numpy.float64)
        damp_coeff = abs(omega)*damping_scale
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_eig_td(self._tMaker_equil.c_ptr,c_double(-omega),c_int(neigs),eig_vals,eig_vecs,c_bool(include_bounds),c_double(damp_coeff),
                         c_int(0),numpy.zeros((1,2),dtype=numpy.float64),c_double(-1.0),False,pm,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        _warn_unconverged_modes(numpy.count_nonzero(eig_vals[:,0] < -1.E98),neigs)
        eig_vals[:,0] *= -1.0
        return eig_vals, eig_vecs

    def compute_linear_stability(self,omega=1.E4,nmodes=4,include_bounds=True,pm=False,damping_scale=None,mass_density=None,grad_floor=1.E-2,flux_constraint=None):
        r'''! Compute a part of the stability spectrum for the linearized time-dependent system

        See `TokaMaker_equilibrium.compute_linear_stability` for the plasma inertia model enabled by `mass_density` and the
        flux constraint.

        @note Requires a free-boundary model (`settings.free_boundary=True`), otherwise an exception is raised

        @param omega Growth rate localization point (growth rates closest to this value will be found)
        @param nmodes Number of modes to compute
        @param include_bounds Include bounding flux terms for constant normalized profiles? (requires a plasma)
        @param pm Print solver statistics and raw eigenvalues?
        @param damping_scale Deprecated, use `mass_density` instead. Scale factor for damping term to artificially limit
                             growth rate (`None` or negative to disable)
        @param mass_density Plasma mass density [kg/m^3] for inertia inside the LCFS: `None` (massless, default), a
                            uniform value (recommended), or a piecewise linear profile [:,2] of
                            (\f$ \hat{\psi} \f$, \f$ \rho \f$ [kg/m^3]). This is not a number density [m^-3]:
                            multiply the ion number density by the ion mass. For example, about 4.2E-7 kg/m^3 for a
                            50/50 DT plasma with an ion density of 1E20 m^-3
        @param grad_floor Floor for \f$ |\nabla \psi| \f$ in the inertia term, relative to its maximum in the plasma
        @param flux_constraint Constrain \f$ \int_P \delta\psi / R \, dA = 0 \f$ over the plasma? (default: only with
                               `mass_density`)
        @result \f$ \gamma \f$ [nmodes] (complex if `mass_density` is set), eigenvectors [nmodes,self.np]
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.compute_linear_stability(omega,nmodes,include_bounds,pm,damping_scale,mass_density,grad_floor,
                                                           flux_constraint)

    def setup_td(self,dt,lin_tol,nl_tol,pre_plasma=False):
        '''! Setup the time-dependent G-S solver

        @note Requires a free-boundary model (`settings.free_boundary=True`) with at least one conducting region
        (finite `eta`) or Vcoil (see @ref set_vcoils), otherwise an exception is raised

        @note The solver starts from, and then updates, the current equilibrium. Call this method again if that
        equilibrium is replaced (see @ref replace_eq)

        @param dt Starting time step
        @param lin_tol Tolerance for linear solver
        @param nl_tol Tolerance for non-linear solver
        @param pre_plasma Use plasma contributions in preconditioner (default: False)
        '''
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_setup_td(self._tMaker_ptr,c_double(dt),c_double(lin_tol),c_double(nl_tol),c_bool(pre_plasma),error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)

    def step_td(self,time,dt,coil_currents=None,coil_voltages=None):
        '''! Advance time-dependent solution by one time step

        @param time Time at the start of the time step [s]
        @param dt Timestep size [s]
        @param coil_currents Coil currents at the end of the timestep (if `None`, current coil currents are used)
        @param coil_voltages Coil voltages to apply over the timestep (if `None`, zero voltages are assumed)
        @result new time, new dt, # of NL iterations, # of linear iterations, # of retries

        @note An exception is raised if @ref setup_td was not called for the current equilibrium

        @note If every attempt fails, # of retries is negative (-4), but the returned time is still advanced (by the
        last reduced timestep, `dt/16`) even though the solution is not advanced. Check that # of retries is
        non-negative after each step.
        '''
        dt = c_double(dt)
        time = c_double(time)
        nl_its = c_int()
        lin_its = c_int()
        nretry = c_int()
        error_string = self._oft_env.get_c_errorbuff()
        if coil_currents is None:
            coil_currents, _ = self.get_coil_currents()
        coil_currents = numpy.ascontiguousarray(self.coil_dict2vec(coil_currents), dtype=numpy.float64)
        if coil_voltages is None:
            coil_voltages = numpy.zeros((self.ncoils,), dtype=numpy.float64)
        else:
            coil_voltages = numpy.ascontiguousarray(self.coil_dict2vec(coil_voltages), dtype=numpy.float64)
        tokamaker_step_td(self._tMaker_ptr,coil_currents,coil_voltages,ctypes.byref(time),ctypes.byref(dt),
                          ctypes.byref(nl_its),ctypes.byref(lin_its),ctypes.byref(nretry),error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        return time.value, dt.value, nl_its.value, lin_its.value, nretry.value

    def _refine_triangles(self, p0, p1, p2, n_refine):
        r'''! Recursively subdivide each of N triangles (given by vertex arrays p0,p1,p2,
        each [N,2]) into 4**n_refine equal-area sub-triangles via edge-midpoint subdivision.

        @param p0, p1, p2 Triangle vertex coordinates [N,2].
        @param n_refine Number of subdivision levels (each level quadruples element count).
        @result Refined p0, p1, p2 arrays, each [N * 4**n_refine, 2].
        '''
        for _ in range(n_refine):
            m01 = (p0 + p1) / 2.0
            m12 = (p1 + p2) / 2.0
            m20 = (p2 + p0) / 2.0
            p0, p1, p2 = (
                numpy.concatenate([p0,  m01, m20, m01]),
                numpy.concatenate([m01, p1,  m12, m12]),
                numpy.concatenate([m20, m12, p2,  m20]),
            )
        return p0, p1, p2

    def _compute_vertical_stability_geometry(self, n_refine_vessel=1, proximity_frac=1):
        r'''! Compute geometry for Tobin filament model

        @param n_refine_vessel Subdivision levels applied to the near-plasma fraction of each
        passive conductor region (each level quadruples element count there).
        @param proximity_frac Fraction of each conductor region's elements (closest to the
        plasma) that get refined.
        @result Geometry for filament model
        '''
        cache_key = (n_refine_vessel, proximity_frac)
        if getattr(self, '_vertical_stability_geometry', None) is not None and self._vertical_stability_geometry_key == cache_key:
            return self._vertical_stability_geometry
        
        r, lc, reg = self.r, self.lc, self.reg
        plasma_tris = lc[reg == 1]
        p0p, p1p, p2p = r[plasma_tris[:, 0], :2], r[plasma_tris[:, 1], :2], r[plasma_tris[:, 2], :2]
        plasma_centroids = (p0p + p1p + p2p) / 3.0
        plasma_tree = cKDTree(plasma_centroids)

        R_s_list, Z_s_list, area_s_list = [], [], []
        for name, info in self._cond_dict.items():
            if 'eta' in info:
                tris = lc[reg == info['reg_id']]
                p0, p1, p2 = r[tris[:, 0], :2], r[tris[:, 1], :2], r[tris[:, 2], :2]
                centroid = (p0 + p1 + p2) / 3.0
                area = 0.5 * numpy.abs((p1[:, 0] - p0[:, 0]) * (p2[:, 1] - p0[:, 1]) - (p2[:, 0] - p0[:, 0]) * (p1[:, 1] - p0[:, 1]))

                dist, _ = plasma_tree.query(centroid)
                n_close = max(1, int(proximity_frac * len(dist)))
                close = numpy.zeros(len(dist), dtype=bool)
                close[numpy.argsort(dist)[:n_close]] = True

                # Break up passive conductors
                p0c, p1c, p2c = self._refine_triangles(p0[close], p1[close], p2[close], n_refine_vessel)
                area_c = 0.5 * numpy.abs((p1c[:, 0] - p0c[:, 0]) * (p2c[:, 1] - p0c[:, 1]) - (p2c[:, 0] - p0c[:, 0]) * (p1c[:, 1] - p0c[:, 1]))
                centroid_c = (p0c + p1c + p2c) / 3.0

                R_s_list.append(numpy.concatenate([centroid_c[:, 0], centroid[~close, 0]]))
                Z_s_list.append(numpy.concatenate([centroid_c[:, 1], centroid[~close, 1]]))
                area_s_list.append(numpy.concatenate([area_c, area[~close]]))
        R_s = numpy.concatenate(R_s_list)
        Z_s = numpy.concatenate(Z_s_list)
        area_s = numpy.concatenate(area_s_list)

        R_c_list, Z_c_list = [], []
        coil_expand_rows, coil_expand_cols, coil_expand_vals = [], [], []
        sub_idx = 0
        n_refine_coils = 1
        for c_idx, (name, info) in enumerate(self._coil_dict.items()):
            tris = lc[reg == info['reg_id']]
            p0, p1, p2 = r[tris[:, 0], :2], r[tris[:, 1], :2], r[tris[:, 2], :2]
            p0, p1, p2 = self._refine_triangles(p0, p1, p2, n_refine_coils)
            area_j = 0.5 * numpy.abs((p1[:, 0] - p0[:, 0]) * (p2[:, 1] - p0[:, 1]) - (p2[:, 0] - p0[:, 0]) * (p1[:, 1] - p0[:, 1]))
            centroid_j = (p0 + p1 + p2) / 3.0
            R_c_list.append(centroid_j[:, 0])
            Z_c_list.append(centroid_j[:, 1])
            w_j = area_j / numpy.sum(area_j)
            n_j = len(w_j)
            coil_expand_rows.append(numpy.arange(sub_idx, sub_idx + n_j))
            coil_expand_cols.append(numpy.full(n_j, c_idx))
            coil_expand_vals.append(w_j)
            sub_idx += n_j
        R_c = numpy.concatenate(R_c_list)
        Z_c = numpy.concatenate(Z_c_list)
        coil_expand = numpy.zeros((sub_idx, len(self._coil_dict)))
        coil_expand[numpy.concatenate(coil_expand_rows), numpy.concatenate(coil_expand_cols)] = numpy.concatenate(coil_expand_vals)
        
        M_ss = self._mutual_inductance(R_s[:, None], Z_s[:, None], R_s[None, :], Z_s[None, :])
        numpy.fill_diagonal(M_ss, self._self_inductance_ring(R_s, area_s))

        # RZ grid the plasma current is discretized on (every mesh triangle centroid),
        # fixed for whole device geometry. 
        # By reciprocity, differentiating the mutual inductance formula wrt fixed vessel/coil 
        # position gives same coupling that perturbing the time-varying plasma current would, 
        # so both derivative matrices only need to be built once.
        p0, p1, p2 = r[lc[:, 0], :2], r[lc[:, 1], :2], r[lc[:, 2], :2]
        R_grid = (p0[:, 0] + p1[:, 0] + p2[:, 0]) / 3.0
        Z_grid = (p0[:, 1] + p1[:, 1] + p2[:, 1]) / 3.0
        area_grid = 0.5 * numpy.abs((p1[:, 0] - p0[:, 0]) * (p2[:, 1] - p0[:, 1]) - (p2[:, 0] - p0[:, 0]) * (p1[:, 1] - p0[:, 1]))
        dM_grid_s = self._d_mutual_inductance_dZ1(R_grid[:, None], Z_grid[:, None], R_s[None, :], Z_s[None, :])
        d2M_grid_c = numpy.zeros((len(R_grid), coil_expand.shape[1]))
        for c_idx in range(coil_expand.shape[1]):
            sub = coil_expand[:, c_idx] != 0
            d2M_grid_c[:, c_idx] = self._d2_mutual_inductance_dZ1(R_grid[:, None], Z_grid[:, None], R_c[None, sub], Z_c[None, sub]) @ coil_expand[sub, c_idx]

        self._vertical_stability_geometry = {
            'R_s': R_s, 'Z_s': Z_s, 'R_c': R_c, 'Z_c': Z_c, 'M_ss_lu': lu_factor(M_ss),
            'R_grid': R_grid, 'Z_grid': Z_grid, 'area_grid': area_grid,
            'dM_grid_s': dM_grid_s, 'd2M_grid_c': d2M_grid_c,
        }
        self._vertical_stability_geometry_key = cache_key
        return self._vertical_stability_geometry
    
    def compute_vertical_stability_margin(self,return_gradient=False,use_filament=False,n_refine_vessel=1,proximity_frac=1):
        r'''! Compute the Tobin vertical force-gradient stability margin, -F'_z, for the
        current equilibrium.

        @param return_gradient If True, also return the gradient of the stability margin.
        Only supported with use_filament=True.
        @param use_filament Use the elliptic-integral filament coupling 
        @param n_refine_vessel, proximity_frac Passive-conductor mesh refinement, forwarded to
        _compute_vertical_stability_geometry.
        @result -F'_z [N/m], negative marks the instability threshold.
        '''
        if self._tMaker_equil is None:
            raise ValueError("Equilibrium object is `None`")
        return self._tMaker_equil.compute_vertical_stability_margin(return_gradient=return_gradient, use_filament=use_filament, n_refine_vessel=n_refine_vessel, proximity_frac=proximity_frac)

    def _mutual_inductance(self, R1, Z1, R2, Z2):
        r'''! Mutual inductance between two coaxial circular filaments.
        Use Green's-function evaluator (util.eval_green_matrix, Carlson elliptic integrals)
        
        @param R1, Z1 Major radius / vertical position of the first filament(s) [m], shape [n,1].
        @param R2, Z2 Major radius / vertical position of the second filament(s) [m], shape [1,m].
        @result Mutual inductance [H], shape [n,m].
        '''
        R1 = numpy.ravel(R1)
        Z1 = numpy.ravel(Z1)
        R2 = numpy.ravel(R2)
        Z2 = numpy.ravel(Z2)
        x1 = numpy.stack([R1, Z1], axis=1)
        x2 = numpy.stack([R2, Z2], axis=1)
        M = eval_green_matrix(x1, x2)
        M *= -2 * numpy.pi
        return M

    def _self_inductance_ring(self, R, area):
        r'''! Self-inductance of a circular ring with major radius R and cross-sectional area,
        using the finite-wire-radius formula (Maxwell's formula is singular at zero separation).
        
        @param R Major radius of the ring [m].
        @param area Cross-sectional area of the ring [m^2].
        @result Self-inductance [H].
        '''
        mu0 = 4 * numpy.pi * 1e-7
        a_eff = numpy.sqrt(area / numpy.pi)
        return mu0 * R * (numpy.log(8 * R / a_eff) - 2.00)

    def _d_mutual_inductance_dZ1(self, R1, Z1, R2, Z2):
        r'''! Central finite differences on the exact _mutual_inductance formula, wrt Z1 (the
        plasma side, since only the plasma is rigidly displaced). dz is small relative to
        the device scale, but large enough to avoid float64 roundoff noise.
        
        @param R1 Major radius of the first filament(s) [m].
        @param Z1 Vertical position of the first filament(s) [m].
        @param R2 Major radius of the second filament(s) [m].
        @param Z2 Vertical position of the second filament(s) [m].
        @result dM/dZ1 [H/m], broadcasting over array inputs.
        '''
        dz = 1.E-4
        dM = self._mutual_inductance(R1, Z1 + dz, R2, Z2)
        dM -= self._mutual_inductance(R1, Z1 - dz, R2, Z2)
        dM /= 2 * dz
        return dM

    def _d2_mutual_inductance_dZ1(self, R1, Z1, R2, Z2):
        r'''! Central finite differences on the exact _mutual_inductance formula, wrt Z1 (the
        plasma side, since only the plasma is rigidly displaced). dz is small relative to
        the device scale, but large enough to avoid float64 roundoff noise.

        @param R1 Major radius of the first filament(s) [m].
        @param Z1 Vertical position of the first filament(s) [m].
        @param R2 Major radius of the second filament(s) [m].
        @param Z2 Vertical position of the second filament(s) [m].
        @result d2M/dZ12 [H/m^2], broadcasting over array inputs.
        '''
        dz = 1.E-4
        d2M = self._mutual_inductance(R1, Z1 + dz, R2, Z2)
        d2M -= 2 * self._mutual_inductance(R1, Z1, R2, Z2)
        d2M += self._mutual_inductance(R1, Z1 - dz, R2, Z2)
        d2M /= dz**2
        return d2M

    def solve_bootstrap(self, ffp_prof, te_prof, ne_prof, ti_prof, ni_prof, Zeff, Ip_target, F0=None, pres_prof=None, jphi_fixed_prof=None, p_fixed_prof=None, coord=None, jphi_saw_prof=None, **kwargs):
        r'''! Solve G-S equilibrium with self-consistent bootstrap current from kinetic profiles

        Derives a pressure-gradient profile \f$P'(\hat{\psi})\f$ from the supplied kinetic
        profiles, then calls the internal Fortran solver to reach a self-consistent equilibrium.
        By default the pressure is computed from the kinetic profiles as
        \f$P = e_C(n_e T_e + n_i T_i) + P_{fixed}\f$; if ``pres_prof`` is supplied it overrides this,
        allowing additional contributions (e.g. fast-ion pressure) to be included provided the
        total pressure is nowhere less than the kinetic pressure.
        Temperature profiles are expected in keV; density profiles in m\f$^{-3}\f$.

        The keyword inputs (`F0`, `pres_prof`, `p_fixed_prof`, `jphi_fixed_prof`, `jphi_saw_prof`, `coord`)
        and the bootstrap options are kept between calls and in saved equilibria: any left as `None`
        take the value of the previous call (or of the loaded equilibrium), so repeating a call with the
        same positional arguments reproduces it. @ref boot_reset returns them to their defaults (shown below).

        @param ffp_prof Non-bootstrap toroidal current profile dict (``'x'``: in ``coord``, ``'y'``: jphi input shape, rescaled internally to match ``Ip_target``)
        @param te_prof Electron temperature profile dict (``'x'``: in ``coord``, ``'y'``: \f$T_e\f$ [keV])
        @param ne_prof Electron density profile dict (``'x'``: in ``coord``, ``'y'``: \f$n_e\f$ [m\f$^{-3}\f$])
        @param ti_prof Ion temperature profile dict (``'x'``: in ``coord``, ``'y'``: \f$T_i\f$ [keV])
        @param ni_prof Ion density profile dict (``'x'``: in ``coord``, ``'y'``: \f$n_i\f$ [m\f$^{-3}\f$])
        @param Zeff Effective charge \f$Z_{eff}\f$ (scalar or profile dict (``'x'``: in ``coord``, ``'y'``: \f$Z_{eff}\f$))
        @param Ip_target Target plasma current \f$I_p\f$ [A]
        @param F0 Vacuum \f$F = R_0 B_0\f$ (default: previous call / loaded equilibrium)
        @param pres_prof Optional total pressure profile dict (``'x'``: in ``coord``, ``'y'``: \f$P\f$ [Pa]).
          If provided, must be \f$\geq\f$ the kinetic pressure \f$e_C(n_e T_e + n_i T_i)\f$ everywhere and
          is used in place of the kinetic pressure to form \f$P'\f$ and \f$P_{ax}\f$.
        @param jphi_fixed_prof Optional fixed toroidal current density profile dict (``'x'``: in ``coord``,
          ``'y'``: \f$j_\phi\f$ [A/m\f$^2\f$]), added to the total without rescaling
        @param p_fixed_prof Optional additional pressure profile dict (``'x'``: in ``coord``, ``'y'``: \f$P_{fixed}\f$ [Pa],
          e.g. fast-ion pressure), added to the kinetic pressure. Sets \f$P'\f$ and \f$P_{ax}\f$ but is excluded
          from the bootstrap calculation. Mutually exclusive with ``pres_prof``.
        @param jphi_saw_prof Optional input sawtooth toroidal current density profile dict (``'x'``: in ``coord``,
          ``'y'``: \f$j_\phi\f$ [A/m\f$^2\f$], e.g. a source's sawtooth current), added without rescaling. With
          ``saw_q_s`` > 0 the reset current is added to it (returned as ``'jphi_saw'``)
        @param coord Coordinate of all ``'x'`` grids: ``'psi_n'`` (default) or ``'phi_n'`` (normalized toroidal flux).

        @par Bootstrap solver options (forwarded to ``set_boot_ops()``)
        @param isolate_edge_jbs Isolate the edge bootstrap spike from the bulk (default: False)
        @param scale_jbs Scaling factor applied to the field-aligned bootstrap current, not to its pressure-driven part ``'jphi_pd'`` (default: 1.0)
        @param djbs_tol Threshold on relative change in the bootstrap current to freeze it (default: 1e-4)
        @param diagnose_bs Print detailed output at each NL iteration (default: False)
        @param taper_edge_jphi Smoothly taper all current components (jphi_ind, _bs, _pd, _fixed, _saw) to zero at the LCFS (default: False)
        @param taper_edge_psi0 \f$\hat{\psi_n}\f$ (0=axis, 1=LCFS) where the taper begins (default: 0.999)
        @param taper_edge_shape Taper shape: 1=cos\f$^2\f$/Hann, 2=quintic smoothstep, 3=cubic power
          (default: 2)
        @param saw_q_s Sawtooth reset q floor; 0 = off (default: 0). The q of
          \f$\alpha j_{ind} + j_{BS} + j_{fixed} + j_{saw,in}\f$ in the traced geometry is reset where it dips
          below q_s (``saw_rule``); the Ip-neutral current that does this is added to ``jphi_saw``
        @param saw_dq, saw_tol, saw_relax, saw_ramp, saw_rule See ``set_boot_ops()``

        @result Dictionary with 1-D numpy array values (A/m^2 unless noted). All current densities, inputs
          included, are TokaMaker \f$j_\phi = \langle j_\phi \rangle = \langle R \rangle P' + \langle 1/R \rangle FF'/\mu_0\f$
          (see doc_tokamaker_current_conventions):
          - ``'psi_n'`` Normalised poloidal flux grid (0 = axis, 1 = LCFS) of the ``ffp_prof['x']`` nodes
            (mapped from toroidal flux if ``coord='phi_n'``)
          - ``'jdotB_bs_raw'`` The Redl \f$\langle j_{BS} \cdot B \rangle\f$ behind ``'jphi_bs_raw'`` [T A/m^2]
          - ``'jphi_bs_raw'`` Field-aligned bootstrap current density from the Redl PoP 2021 formula,
            \f$\langle j_{BS} \cdot B \rangle F \langle 1/R \rangle/\langle B^2 \rangle\f$ [A/m^2]
          - ``'jphi_pd_raw'`` Pressure-driven (diamagnetic + Pfirsch-Schlueter) current density,
            \f$P'(\langle R \rangle - F^2 \langle 1/R \rangle/\langle B^2 \rangle)\f$ [A/m^2]
          - ``'jphi_total'`` Total toroidal current density = jphi_ind + jphi_bs + jphi_pd + jphi_saw + jphi_fixed [A/m^2]
          - ``'jphi_bs'`` ``'jphi_bs_raw'``, (optionally) edge-isolated, scaled by ``scale_jbs`` and (optionally) tapered [A/m^2]
          - ``'jphi_pd'`` ``'jphi_pd_raw'``, (optionally) tapered; not isolated or scaled by ``scale_jbs`` [A/m^2]
          - ``'jphi_ind'`` Input ``ffp_prof['y']`` re-scaled and (optionally) tapered [A/m^2]
          - ``'jphi_saw'`` Sawtooth current: ``jphi_saw_prof`` (optionally tapered) plus the reset current [A/m^2]
          - ``'jphi_fixed'`` Fixed current density ``jphi_fixed_prof`` (optionally tapered, zero if not set) [A/m^2]
          - ``'saw_rho_m'``, ``'saw_rho_out'``, ``'saw_n_dips'`` Sawtooth radius (q_s + dq crossing beyond the outermost
            q < q_s, \f$\rho_{tor,N}\f$), outer end of the reset and number of regions reset, at the last reset
        '''
        from scipy.interpolate import Akima1DInterpolator
        # Keyword inputs left as None keep their values from the previous call or the loaded state
        kept = self._tMaker_equil._boot_inputs or {}
        if (coord is not None) and (coord != (kept.get('coord') or 'psi_n')):
            # Kept profiles are on the kept coordinate, so they cannot be reused on another one
            p_passed = (pres_prof is not None) or (p_fixed_prof is not None)
            stale = [key for key, passed in (('pres_prof', p_passed), ('p_fixed_prof', p_passed),
                                             ('jphi_fixed_prof', jphi_fixed_prof is not None),
                                             ('jphi_saw_prof', jphi_saw_prof is not None))
                     if (not passed) and (kept.get(key) is not None)]
            if stale:
                raise ValueError(f"coord={coord!r} differs from the kept coord={kept.get('coord') or 'psi_n'!r}: "
                                 f"pass {', '.join(stale)} on the new coordinate (or call boot_reset())")
        if F0 is None:
            F0 = kept.get('F0')
        if coord is None:
            coord = kept.get('coord') or 'psi_n'
        if (pres_prof is None) and (p_fixed_prof is None):
            pres_prof, p_fixed_prof = kept.get('pres_prof'), kept.get('p_fixed_prof')
        if jphi_fixed_prof is None:
            jphi_fixed_prof = kept.get('jphi_fixed_prof')
        if jphi_saw_prof is None:
            jphi_saw_prof = kept.get('jphi_saw_prof')
        boot_inputs = copy.deepcopy({'F0': F0, 'pres_prof': pres_prof, 'p_fixed_prof': p_fixed_prof,
                                     'jphi_fixed_prof': jphi_fixed_prof, 'jphi_saw_prof': jphi_saw_prof, 'coord': coord})
        if coord not in ('psi_n', 'phi_n'):
            raise ValueError(f"coord must be 'psi_n' or 'phi_n' (got {coord!r})")
        # --- Type / shape check on ffp_prof ---
        if not isinstance(ffp_prof, dict):
            raise TypeError(f"ffp_prof must be a dict with 'x' and 'y' keys; got {type(ffp_prof).__name__}")
        for _key in ('x', 'y'):
            if _key not in ffp_prof:
                raise ValueError(f"ffp_prof is missing required key '{_key}'")
        if len(ffp_prof['x']) != len(ffp_prof['y']):
            raise ValueError(f"ffp_prof: 'x' and 'y' must have the same length "
                             f"(got {len(ffp_prof['x'])} and {len(ffp_prof['y'])})")
        if ffp_prof.get('type', 'jphi-split-bootstrap') != 'jphi-split-bootstrap':
            raise ValueError(f"ffp_prof 'type' must be 'jphi-split-bootstrap' (got {ffp_prof['type']!r})")
        # Work on copies so the caller's profile dicts are not modified
        ffp_prof, te_prof, ti_prof = dict(ffp_prof), dict(te_prof), dict(ti_prof)
        ffp_prof.setdefault('type', 'jphi-split-bootstrap')

        # Check temperature profiles are KeV
        for _prof, _name in ((te_prof, 'te_prof'), (ti_prof, 'ti_prof')):
            if numpy.max(_prof['y']) > 500.0:
                warn(
                    f"{_name}: maximum value ({numpy.max(_prof['y']):.1f}) exceeds 500 -- "
                    "assuming input is in eV and converting to keV.",
                    UserWarning, stacklevel=2,
                )
                _prof['y'] = numpy.asarray(_prof['y']) / 1e3

        # Evaluate pprime from kinetic profiles on the same psi 'x' grid as ffp_prof
        psi_sample = numpy.asarray(ffp_prof['x'])
        Te_eV = Akima1DInterpolator(te_prof['x'], te_prof['y'])(psi_sample) * 1e3
        ne    = Akima1DInterpolator(ne_prof['x'], ne_prof['y'])(psi_sample)
        Ti_eV = Akima1DInterpolator(ti_prof['x'], ti_prof['y'])(psi_sample) * 1e3
        ni    = Akima1DInterpolator(ni_prof['x'], ni_prof['y'])(psi_sample)
        p_fixed = 0.0
        if p_fixed_prof is not None:
            if pres_prof is not None:
                raise ValueError("pres_prof and p_fixed_prof are mutually exclusive (pres_prof is already a total pressure)")
            if not isinstance(p_fixed_prof, dict):
                raise TypeError(f"p_fixed_prof must be a dict with 'x' and 'y' keys; got {type(p_fixed_prof).__name__}")
            for _key in ('x', 'y'):
                if _key not in p_fixed_prof:
                    raise ValueError(f"p_fixed_prof is missing required key '{_key}'")
            p_fixed = Akima1DInterpolator(p_fixed_prof['x'], p_fixed_prof['y'])(psi_sample)
            if numpy.any(p_fixed < 0.0):
                raise ValueError("p_fixed_prof must be >= 0 at every point on the psi grid")
        pressure = eC * ne * Te_eV + eC * ni * Ti_eV + p_fixed
        if pres_prof is not None:
            if not isinstance(pres_prof, dict):
                raise TypeError(f"pres_prof must be a dict with 'x' and 'y' keys; got {type(pres_prof).__name__}")
            for _key in ('x', 'y'):
                if _key not in pres_prof:
                    raise ValueError(f"pres_prof is missing required key '{_key}'")
            pres_vals = Akima1DInterpolator(pres_prof['x'], pres_prof['y'])(psi_sample)
            if numpy.any(pres_vals < pressure):
                raise ValueError(
                    "pres_prof must be >= the kinetic pressure (eC*(ne*Te + ni*Ti)) at every point on the psi grid"
                )
            pressure = pres_vals
        if not numpy.all(numpy.isfinite(pressure)):  # Akima gives NaN outside its data
            raise ValueError("The kinetic, pres_prof and p_fixed_prof profiles must cover ffp_prof['x']")
        pp_vals = Akima1DInterpolator(psi_sample, pressure).derivative()(psi_sample)
        pp_vals[-1] = 0.0
        # Shape only (the pax target sets the scale): normalise by the largest |P'|, which is
        # nonzero unless the pressure is flat (P'(axis) can be 0 for a flat core)
        pp_norm = pp_vals[numpy.argmax(numpy.abs(pp_vals))]
        if pp_norm == 0.0:
            raise ValueError("The pressure profile is flat (P' = 0 everywhere)")
        pp_prof = {'type': 'linterp', 'x': psi_sample, 'y': pp_vals / pp_norm}
        if coord == 'phi_n':
            # P' above is dP/dPhi_N
            pp_prof['coord'] = 'phi_n'
            ffp_prof = dict(ffp_prof, coord='phi_n')
            te_prof, ne_prof, ti_prof, ni_prof = [dict(_prof, coord='phi_n')
                                                  for _prof in (te_prof, ne_prof, ti_prof, ni_prof)]
            if isinstance(Zeff, dict):
                Zeff = dict(Zeff, coord='phi_n')
            if jphi_fixed_prof is not None:
                jphi_fixed_prof = dict(jphi_fixed_prof, coord='phi_n')
            if jphi_saw_prof is not None:
                jphi_saw_prof = dict(jphi_saw_prof, coord='phi_n')

        # Axis target = the pressure drop the P' profile carries: TokaMaker holds P = 0 at the
        # LCFS, so targeting pressure[0] would scale P' up by pressure[0]/(pressure[0] - pressure[-1])
        pax = float(pressure[0] - pressure[-1])
        if ffp_prof['x'][0] > 0:
            warn(f"Bootstrap solver expects profiles defined at psi=0 (axis). Current axis-pressure evaluated at psi_N={ffp_prof['x'][0]:.3f}. Consider extending profile to psi=0 for increased accuracy.", UserWarning, stacklevel=2)

        # Zero profile when unset (no kept value either)
        if jphi_fixed_prof is None:
            jphi_fixed_prof = {'type': 'linterp', 'x': numpy.array([0.0, 1.0]), 'y': numpy.zeros(2)}
        if jphi_saw_prof is None:
            jphi_saw_prof = {'type': 'linterp', 'x': numpy.array([0.0, 1.0]), 'y': numpy.zeros(2)}

        # Set profiles and targets
        self.set_kinetic_profiles(
            te_prof=te_prof,
            ne_prof=ne_prof,
            ti_prof=ti_prof,
            ni_prof=ni_prof,
            Zeff=Zeff,
            jphi_fixed_prof=jphi_fixed_prof,
            jphi_saw_prof=jphi_saw_prof,
        )
        # Keep the user's other targets; the jphi profile sets the FF'/P' split, so no Ip_ratio
        self.set_targets(Ip=Ip_target, pax=pax, Ip_ratio=self._oft_env.float_disable_flag, retain_previous=True)
        self.update_settings()
        self.set_profiles(
            ffp_prof=ffp_prof,
            pp_prof=pp_prof,
            foffset=F0,
        )
        self.set_boot_ops(**kwargs) # Must come after set_profiles (options not passed keep their current values)
        self._tMaker_equil._boot_inputs = boot_inputs
        self.solve()

        # Extract bootstrap profiles
        return self.get_boot_profs()

class TokaMaker_equilibrium():
    '''! TokaMaker G-S equilibrium class'''
    def __init__(self,TokaMaker_obj=None,source_eq=None,skip_targets=False,skip_constraints=False):
        '''! Initialize TokaMaker equilibrium object

        @param TokaMaker_obj TokaMaker object (See @ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker "TokaMaker")
        @param source_eq Existing equilibrium object to copy
        @param skip_targets When copying from `source_eq`, skip copying target values
        @param skip_constraints When copying from `source_eq`, skip copying constraint values
        '''
        if source_eq is None:
            source_ptr = c_void_p(None)
            if TokaMaker_obj is None:
                raise ValueError('Either "TokaMaker_obj" or "source_eq" must be provided')
        else:
            if TokaMaker_obj is not None:
                raise ValueError('"TokaMaker_obj" and "source_eq" cannot be provided together')
            TokaMaker_obj = source_eq._tMaker
            source_ptr = source_eq._equil_ptr
        ## Reference to parent TokaMaker object
        self._tMaker = TokaMaker_obj
        ## Reference to OpenFUSIONToolkit environment (See @ref OpenFUSIONToolkit._core.OFT_env "OFT_env")
        self._oft_env = self._tMaker._oft_env
        ## Internal Grad-Shafranov object (@ref psi_grad_shaf.gs_equil "gs_equil")
        self._equil_ptr = c_void_p()
        if source_eq is None:
            ## Internal value (use @ref TokaMaker.TokaMaker_equilibrium.F0 "F0" property)
            self._F0 = copy.copy(self._tMaker._F0)
            ## Internal value (use @ref TokaMaker.TokaMaker_equilibrium.Ip_target "Ip_target" property)
            self._Ip_target = None
            ## Internal value (use @ref TokaMaker.TokaMaker_equilibrium.Ip_ratio_target "Ip_ratio_target" property)
            self._Ip_ratio_target = None
            ## Internal value (use @ref TokaMaker.TokaMaker_equilibrium.Pax_target "Pax_target" property)
            self._pax_target = None
            ## Internal value (use @ref TokaMaker.TokaMaker_equilibrium.Estored_target "Estored_target" property)
            self._estored_target = None
            ## Internal value (use @ref TokaMaker.TokaMaker_equilibrium.Dflux_target "Dflux_target" property)
            self._dflux_target = None
            ## Internal value (use @ref TokaMaker.TokaMaker_equilibrium.R0_target "R0_target" property)
            self._R0_target = None
            ## Internal value (use @ref TokaMaker.TokaMaker_equilibrium.Z0_target "Z0_target" property)
            self._Z0_target = None
            ## Internal value (use @ref TokaMaker.TokaMaker_equilibrium.Isoflux_constraints "Isoflux_constraints" property)
            self._isoflux_constraints = None
            ## Internal value (use @ref TokaMaker.TokaMaker_equilibrium.Psi_constraints "Psi_constraints" property)
            self._psi_constraints = None
            ## Internal value (use @ref TokaMaker.TokaMaker_equilibrium.Saddle_constraints "Saddle_constraints" property)
            self._saddle_targets = None
            ## Internal value (use @ref TokaMaker.TokaMaker_equilibrium.Mirnov_constraints "Mirnov_constraints" property)
            self._mirnov_constraints = None
            ## Shadow of `gs_equil%boot_ops`; `None` until first call to `set_boot_ops`
            self._boot_ops = None
            ## Keyword inputs of the last `solve_bootstrap` call (kept between calls and in saved files)
            self._boot_inputs = None
        else:
            self._F0 = copy.copy(source_eq._F0)
            if skip_targets:
                self._Ip_target = None
                self._Ip_ratio_target = None
                self._pax_target = None
                self._estored_target = None
                self._dflux_target = None
                self._R0_target = None
                self._Z0_target = None
            else:
                self._Ip_target = source_eq._Ip_target
                self._Ip_ratio_target = source_eq._Ip_ratio_target
                self._pax_target = source_eq._pax_target
                self._estored_target = source_eq._estored_target
                self._dflux_target = source_eq._dflux_target
                self._R0_target = source_eq._R0_target
                self._Z0_target = source_eq._Z0_target
            if skip_constraints:
                self._isoflux_constraints = None
                self._saddle_targets = None
                self._psi_constraints = None
                self._mirnov_constraints = None
            else:
                self._isoflux_constraints = source_eq._isoflux_constraints.copy() if source_eq._isoflux_constraints is not None else None
                self._saddle_targets = source_eq._saddle_targets.copy() if source_eq._saddle_targets is not None else None
                self._psi_constraints = (source_eq._psi_constraints[0].copy(), source_eq._psi_constraints[1].copy()) if source_eq._psi_constraints is not None else None
                self._mirnov_constraints = (source_eq._mirnov_constraints[0].copy(), source_eq._mirnov_constraints[1].copy(), source_eq._mirnov_constraints[2].copy()) if source_eq._mirnov_constraints is not None else None
            ## Shadow of `gs_equil%boot_ops`; copied so subsequent set_boot_ops calls update from the source state
            self._boot_ops = copy.copy(source_eq._boot_ops)
            self._boot_inputs = copy.deepcopy(source_eq._boot_inputs)
        ## Normalized flux convention (0 -> tokamak, 1 -> spheromak)
        self.psi_convention = self._tMaker.psi_convention
        ## Free or fixed boundary flag
        self.free_boundary = bool(self._tMaker.settings.free_boundary)

        # Create equilibirum object
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_equil_copy(self._tMaker.c_ptr,source_ptr,ctypes.byref(self._equil_ptr),error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        self._tMaker._equilibria.add(self)

        # Get references to internal variables (views of Fortran memory that change with each solve, so public
        # properties and methods must return values or copies)
        o_loc = c_double_ptr()
        lim_loc = c_double_ptr()
        x_loc = c_double_ptr()
        div_flag_loc = c_bool_ptr()
        bounds_loc = c_double_ptr()
        ffp_scale_loc = c_double_ptr()
        p_scale_loc = c_double_ptr()
        has_plasma_loc = c_bool_ptr()
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_get_refs(self._equil_ptr,ctypes.byref(o_loc),ctypes.byref(lim_loc),ctypes.byref(x_loc),ctypes.byref(div_flag_loc),
                    ctypes.byref(bounds_loc),ctypes.byref(ffp_scale_loc),ctypes.byref(p_scale_loc),ctypes.byref(has_plasma_loc),error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        ## F*F' scale value [1] (use @ref TokaMaker.TokaMaker.ffp_scale "ffp_scale" property)
        self._ffp_scale = numpy.ctypeslib.as_array(ffp_scale_loc,shape=(1,))
        ## Pressure scale value [1] (use @ref TokaMaker.TokaMaker.p_scale "p_scale" property)
        self._p_scale = numpy.ctypeslib.as_array(p_scale_loc,shape=(1,))
        ## Location of O-point (magnetic axis) [2]
        self._o_point = numpy.ctypeslib.as_array(o_loc,shape=(2,))
        ## Limiting point (limter or active X-point) [2]
        self._lim_point = numpy.ctypeslib.as_array(lim_loc,shape=(2,))
        ## Location of X-points [20,2]
        self._x_points = numpy.ctypeslib.as_array(x_loc,shape=(20, 2))
        ## Diverted (limited) flag [1] (use @ref TokaMaker.TokaMaker.diverted "diverted" property)
        self._diverted = numpy.ctypeslib.as_array(div_flag_loc,shape=(1,))
        ## Bounding values for \f$\psi\f$ (\f$\psi_a\f$,\f$\psi_0\f$) [2]
        self._psi_bounds = numpy.ctypeslib.as_array(bounds_loc,shape=(2,))
        ## Bounding values for \f$\psi\f$ (\f$\psi_a\f$,\f$\psi_0\f$) [2]
        self._has_plasma = numpy.ctypeslib.as_array(has_plasma_loc,shape=(1,))

        if self.Vacuum:
            self.ffp_scale = 0.0
            self.p_scale = 0.0
            self._o_point[:] = [-1.0, 0.0]
            self._lim_point[:] = [-1.0, 0.0]
            for i in range(self._x_points.shape[0]):
                self._x_points[i,:] = [-1.0, 0.0]
            self._diverted[0] = False
            self._psi_bounds[:] = [-1.E99, 1.E99]
        else:
            if source_eq is None:
                self.ffp_scale = 0.1
                self.p_scale = 0.1
                default_prof={
                    'type': 'linterp',
                    'x': numpy.array([0.0,1.0]),
                    'y': numpy.array([1.0,0.0])
                }
                self.set_profiles(ffp_prof=default_prof, pp_prof=default_prof)

    ## Attributes that refer to the TokaMaker model or to Fortran memory, removed by `_invalidate()`
    _model_attrs = ('_tMaker', '_equil_ptr', '_ffp_scale', '_p_scale', '_o_point', '_lim_point', '_x_points',
                    '_diverted', '_psi_bounds', '_has_plasma')

    def __del__(self):
        '''! Free Fortran-side objects before object is deleted or GC'd'''
        self._invalidate()

    def _invalidate(self):
        '''! Free Fortran-side objects and remove all references to them

        Called when this object is deleted or its TokaMaker object is reset. Using the equilibrium afterward raises
        an exception (see `__getattr__()`).
        '''
        # This may hold the last reference to the TokaMaker object, whose `reset()` calls this method again. Keep all
        # references until the end, so that happens once nothing is left to free here
        removed = {name: self.__dict__.pop(name,None) for name in self._model_attrs}
        equil_ptr = removed['_equil_ptr']
        if not equil_ptr:
            return # Nothing to do
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_equil_destroy(equil_ptr,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)

    def __getattr__(self,name):
        '''! Raise a clear error if a removed attribute is used (only called for attributes that do not exist)'''
        if name in self._model_attrs:
            raise RuntimeError('Equilibrium can no longer be used, as its TokaMaker object was reset or deleted')
        raise AttributeError("'{0}' object has no attribute '{1}'".format(type(self).__name__,name))

    def copy(self):
        r'''! Create a copy of the equilibrium object'''
        return TokaMaker_equilibrium(source_eq=self)

    @property
    def c_ptr(self):
        r'''! C pointer to Fortran-side equilibrium object'''
        return self._equil_ptr

    @property
    def ffp_scale(self):
        r'''! F*F' scale value'''
        return self._ffp_scale[0]

    @ffp_scale.setter
    def ffp_scale(self,value):
        self._ffp_scale[0] = value

    @property
    def p_scale(self):
        r'''! Pressure scale value'''
        return self._p_scale[0]

    @p_scale.setter
    def p_scale(self,value):
        self._p_scale[0] = value

    @property
    def alam(self):
        r'''! F*F' scale value

        @deprecated Use `ffp_scale` property instead.'''
        return self.ffp_scale

    @alam.setter
    def alam(self,value):
        self.ffp_scale = value

    @property
    def pnorm(self):
        r'''! Pressure scale value

        @deprecated Use `p_scale` property instead.'''
        return self.p_scale

    @pnorm.setter
    def pnorm(self,value):
        self.p_scale = value

    @property
    def diverted(self):
        r'''! Diverted flag (limited if `False`)'''
        return self._diverted[0]

    @property
    def o_point(self):
        r'''! Location of O-point (magnetic axis) [2] (read-only copy)'''
        return _read_only_copy(self._o_point)

    @property
    def lim_point(self):
        r'''! Limiting point (limter or active X-point) [2] (read-only copy)'''
        return _read_only_copy(self._lim_point)

    @property
    def psi_bounds(self):
        r'''! Bounding values for \f$\psi\f$ (\f$\psi_a\f$,\f$\psi_0\f$) [2] (read-only copy)

        Assign two values to the property to change the bounds until the next solve (eg. `[-1.E99,1.E99]` to remove
        the LCFS, so that field lines can be traced from any point with @ref trace_open_surf)'''
        return _read_only_copy(self._psi_bounds)

    @psi_bounds.setter
    def psi_bounds(self,value):
        value = numpy.asarray(value, dtype=numpy.float64)
        if value.shape != (2,):
            raise ValueError('"psi_bounds" must have two values, but has shape {0}'.format(value.shape))
        self._psi_bounds[:] = value

    @property
    def Vacuum(self):
        r'''! Equilibrium is vacuum (no plasma contributions)?'''
        return not self._has_plasma[0]

    @property
    def F0(self):
        r'''! Vacuum \f$ F = B_t(R_0) * R_0 \f$'''
        return self._F0

    @property
    def Ip_target(self):
        r'''! Plasma current target'''
        return self._Ip_target

    @property
    def Ip_ratio_target(self):
        r'''! Plasma current ratio I_p(FF') / I_p(P') target'''
        return self._Ip_ratio_target

    @property
    def Pax_target(self):
        r'''! Axis pressure target'''
        return self._pax_target

    @property
    def Estored_target(self):
        r'''! Stored energy target'''
        return self._estored_target

    @property
    def Dflux_target(self):
        r'''! Dflux target'''
        return self._dflux_target

    @property
    def R0_target(self):
        r'''! Magnetic axis radial position target'''
        return self._R0_target

    @property
    def Z0_target(self):
        r'''! Magnetic axis vertical position target'''
        return self._Z0_target

    @property
    def Isoflux_constraints(self):
        r'''! Isoflux constraint points'''
        return self._isoflux_constraints

    @property
    def Psi_constraints(self):
        r'''! Flux constraint points and target values'''
        if self._psi_constraints is None:
            return None, None
        return self._psi_constraints[0], self._psi_constraints[1]

    @property
    def Saddle_constraints(self):
        r'''! Saddle constraint points'''
        return self._saddle_targets

    @property
    def Mirnov_constraints(self):
        r'''! Mirnov constraint points'''
        return self._mirnov_constraints

    def load_profiles(self, f_file='none', foffset=None, p_file='none', eta_file='none', f_NI_file='none'):
        r'''! Load flux function profiles (\f$F*F'\f$ and \f$P'\f$) from files

        @param f_file File containing \f$F*F'\f$ (or \f$F'\f$ if `mode=0`) definition
        @param foffset Value of \f$F0=R0*B0\f$
        @param p_file File containing \f$P'\f$ definition
        @param eta_file File containing $\eta$ definition
        @param f_NI_file File containing non-inductive \f$F*F'\f$ definition
        '''
        if foffset is not None:
            self._F0 = foffset
        f_file_c = self._oft_env.path2c(f_file)
        p_file_c = self._oft_env.path2c(p_file)
        eta_file_c = self._oft_env.path2c(eta_file)
        f_NI_file_c = self._oft_env.path2c(f_NI_file)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_load_profiles(self.c_ptr,f_file_c,c_double(self._F0),p_file_c,eta_file_c,f_NI_file_c,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        if (f_file != 'none') and (self._boot_ops is not None):
            # The Fortran options persist only if a bootstrap profile replaced a bootstrap profile
            bops, initialized = tokamaker_boot_ops_struct(), c_bool(False)
            tokamaker_get_boot_ops(self.c_ptr, ctypes.byref(bops), ctypes.byref(initialized), error_string)
            if not initialized.value:
                self._boot_ops = None

    def set_profiles(self, ffp_prof=None, foffset=None, pp_prof=None, ffp_NI_prof=None, keep_files=False):
        r'''! Set flux function profiles (\f$F*F'\f$ and \f$P'\f$) using a piecewise linear definition

        @param ffp_prof Dictionary object containing FF' profile ['y'] and sampled locations in normalized Psi ['x']
        @param foffset Value of \f$F0=R0*B0\f$
        @param pp_prof Dictionary object containing P' profile ['y'] and sampled locations in normalized Psi ['x']
        @param ffp_NI_prof Dictionary object containing non-inductive FF' profile ['y'] and sampled locations in normalized Psi ['x']
        @param keep_files Retain temporary profile files

        Optional profile key ['coord'] sets the coordinate of ['x']: 'psi_n' (default) or 'phi_n' (normalized
        toroidal flux, ['y'] is then the derivative w.r.t. toroidal flux, eg. \f$dP/d\hat{\Phi}\f$, except for
        jphi profiles, whose ['y'] is \f$j_\phi\f$ as usual).
        '''
        delete_files = []
        ffp_file = 'none'
        if ffp_prof is not None:
            ffp_file = self._oft_env.unique_tmpfile('tokamaker_f.prof')
            create_prof_file(self, ffp_file, ffp_prof, "F*F'")
            delete_files.append(ffp_file)
        pp_file = 'none'
        if pp_prof is not None:
            pp_file = self._oft_env.unique_tmpfile('tokamaker_p.prof')
            create_prof_file(self, pp_file, pp_prof, "P'")
            delete_files.append(pp_file)
        ffp_NI_file = 'none'
        if ffp_NI_prof is not None:
            ffp_NI_file = self._oft_env.unique_tmpfile('tokamaker_ffp_NI.prof')
            create_prof_file(self, ffp_NI_file, ffp_NI_prof, "ffp_NI")
            delete_files.append(ffp_NI_file)
        self.load_profiles(f_file=ffp_file,foffset=foffset,p_file=pp_file,f_NI_file=ffp_NI_file)
        if not keep_files:
            for file in delete_files:
                try:
                    os.remove(file)
                except:
                    print('Warning: unable to delete temporary file "{0}"'.format(file))

    def get_profile_dofs(self, prof_type):
        r'''! Retrieve degrees of freedom for desired flux profile

        @param prof_type Profile type ('ffp' or 'pp')
        @returns Values for profile degrees of freedom
        '''
        if prof_type not in ['ffp', 'pp']:
            raise ValueError('Unknown profile type "{0}", should be "ffp" or "pp"'.format(prof_type))
        n_dofs = c_int()
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_get_profile_ndofs(self.c_ptr,c_int({'ffp':1,'pp':2}[prof_type]),ctypes.byref(n_dofs),error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        dofs = numpy.zeros((n_dofs.value,), dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_get_profile_dofs(self.c_ptr,c_int({'ffp':1,'pp':2}[prof_type]),dofs,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        if n_dofs.value == 0:
            return None
        else:
            return dofs

    def set_profile_dofs(self, prof_type, dofs):
        r'''! Set degrees of freedom for desired flux profile

        @param prof_type Profile type ('ffp' or 'pp')
        @param values New values for profile degrees of freedom
        '''
        if prof_type not in ['ffp', 'pp']:
            raise ValueError('Unknown profile type "{0}", should be "ffp" or "pp"'.format(prof_type))
        n_dofs = c_int()
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_get_profile_ndofs(self.c_ptr,c_int({'ffp':1,'pp':2}[prof_type]),ctypes.byref(n_dofs),error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        if dofs.shape[0] != n_dofs.value:
            raise ValueError('Incorrect number of DoF, should be ({0},)'.format(n_dofs.value))
        dofs = numpy.ascontiguousarray(dofs, dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_set_profile_dofs(self.c_ptr,c_int({'ffp':1,'pp':2}[prof_type]),dofs,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
    
    def load_kinetic_profiles(self, te_file='none', ti_file='none', ne_file='none', ni_file='none', zeff_file='none', jphi_fixed_file='none', jphi_saw_file='none'):
        r'''! Load kinetic flux function profiles (electron/ion temperature and density) from files

        @param te_file File containing electron temperature profile in KeV
        @param ti_file File containing ion temperature profile in KeV
        @param ne_file File containing electron density profile in m^-3
        @param ni_file File containing ion density profile in m^-3
        @param zeff_file File containing effective charge profile
        @param jphi_fixed_file File containing fixed toroidal current density profile in A/m^2
        @param jphi_saw_file File containing the input sawtooth toroidal current density profile in A/m^2
        '''

        te_file_c = self._oft_env.path2c(te_file)
        ne_file_c = self._oft_env.path2c(ne_file)
        ti_file_c = self._oft_env.path2c(ti_file)
        ni_file_c = self._oft_env.path2c(ni_file)
        zeff_file_c = self._oft_env.path2c(zeff_file)
        jphi_fixed_file_c = self._oft_env.path2c(jphi_fixed_file)
        jphi_saw_file_c = self._oft_env.path2c(jphi_saw_file)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_load_kinetic_profiles(self.c_ptr,te_file_c,ne_file_c,ti_file_c,ni_file_c,zeff_file_c,jphi_fixed_file_c,jphi_saw_file_c,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)

    def set_kinetic_profiles(self, te_prof=None, ti_prof=None, ne_prof=None, ni_prof=None, Zeff=None, keep_files=False, jphi_fixed_prof=None, jphi_saw_prof=None):
        r'''! Set kinetic profiles (electron/ion temperature and density) using a piecewise linear definition

        @param te_prof Dictionary object containing electron temperature profile in KeV ['y'] and sampled locations in normalized Psi ['x']
        @param ti_prof Dictionary object containing ion temperature profile in KeV ['y'] and sampled locations in normalized Psi ['x']
        @param ne_prof Dictionary object containing electron density profile in m^-3 ['y'] and sampled locations in normalized Psi ['x']
        @param ni_prof Dictionary object containing ion density profile in m^-3 ['y'] and sampled locations in normalized Psi ['x']
        @param Zeff Effective charge state as a single value or a profile ['y'] with sampled locations in normalized Psi ['x']
        @param keep_files Retain temporary profile files
        @param jphi_fixed_prof Dictionary object containing fixed toroidal current density profile in A/m^2 ['y'] and sampled locations in normalized Psi ['x']
        @param jphi_saw_prof Dictionary object containing the input sawtooth toroidal current density profile in A/m^2 ['y'] and sampled locations in normalized Psi ['x']

        Optional profile key ['coord'] sets the coordinate of ['x']: 'psi_n' (default) or 'phi_n' (normalized toroidal flux).
        '''
        delete_files = []
        def prof_file(name, prof, label):
            '''! Validate a linterp profile dict and write it to a temporary file ('none' if `prof` is None)'''
            if prof is None:
                return 'none'
            if not isinstance(prof, dict) or 'x' not in prof or 'y' not in prof:
                raise TypeError(f"{name} must be a dict with 'x' and 'y' keys")
            if len(prof['x']) != len(prof['y']):
                raise ValueError(f"{name}: 'x' and 'y' must have the same length "
                                 f"(got {len(prof['x'])} and {len(prof['y'])})")
            if prof.get('type', 'linterp') != 'linterp':
                raise ValueError(f"{name} 'type' must be 'linterp' (got {prof['type']!r})")
            filename = self._oft_env.unique_tmpfile(f'tokamaker_{label.lower()}.prof')
            create_prof_file(self, filename, dict(prof, type='linterp'), label)
            delete_files.append(filename)
            return filename

        if Zeff is not None and numpy.isscalar(Zeff):
            Zeff = {'x': numpy.array([0.0, 1.0]), 'y': numpy.array([float(Zeff), float(Zeff)])}
        zeff_file = prof_file('Zeff', Zeff, 'Zeff')
        te_file = prof_file('te_prof', te_prof, 'Te')
        ti_file = prof_file('ti_prof', ti_prof, 'Ti')
        ne_file = prof_file('ne_prof', ne_prof, 'ne')
        ni_file = prof_file('ni_prof', ni_prof, 'ni')
        jphi_fixed_file = prof_file('jphi_fixed_prof', jphi_fixed_prof, 'jphi_fixed')
        jphi_saw_file = prof_file('jphi_saw_prof', jphi_saw_prof, 'jphi_saw')
        self.load_kinetic_profiles(te_file=te_file, ti_file=ti_file, ne_file=ne_file, ni_file=ni_file,zeff_file=zeff_file,jphi_fixed_file=jphi_fixed_file,jphi_saw_file=jphi_saw_file)
        if not keep_files:
            for file in delete_files:
                try:
                    os.remove(file)
                except:
                    print('Warning: unable to delete temporary file "{0}"'.format(file))

    def set_boot_ops(self, isolate_edge_jbs=None, scale_jbs=None, djbs_tol=None,
                     diagnose_bs=None, taper_edge_jphi=None, taper_edge_psi0=None, taper_edge_shape=None,
                     saw_q_s=None, saw_dq=None, saw_tol=None, saw_relax=None, saw_ramp=None, saw_rule=None):
        r'''! Set bootstrap current options for the jphi-split-bootstrap current profile update.

        Call after setting a `jphi-split-bootstrap`-type ffp_prof profile, and before mygs.solve().
        Any `None` value is left unchanged from the current state (defaults: `_BOOT_OPS_DEFAULTS`).

        @param isolate_edge_jbs Isolate the edge bootstrap spike from the bulk bootstrap current? (Internal default: False)
        @param scale_jbs Scaling factor applied to the field-aligned bootstrap current (the isolated spike if `isolate_edge_jbs`), not to its pressure-driven part jphi_pd. (Internal default: 1.0)
        @param djbs_tol Threshold on relative change in the bootstrap current to freeze it. (Internal default: 1e-4)
        @param diagnose_bs Print alpha/Ip scalars, bootstrap current stats, and full profile tables each NL iteration. (Internal default: False)
        @param taper_edge_jphi Smoothly taper all current components (jphi_ind, _bs, _pd, _fixed, _saw) to zero at the LCFS. (Internal default: False)
        @param taper_edge_psi0 psi_N (standard: 0=axis, 1=LCFS) where the taper begins. (Internal default: 0.999)
        @param taper_edge_shape Taper shape: 1=cos^2/Hann, 2=quintic smoothstep, 3=cubic power. (Internal default: 2)
        @param saw_q_s Sawtooth reset q floor; 0 = off. (Internal default: 0)
        @param saw_dq Reset regions end where the base q crosses saw_q_s + saw_dq. (Internal default: 0.03)
        @param saw_tol Threshold on relative change in jphi_saw to freeze it. (Internal default: 1e-4)
        @param saw_relax Under-relaxation of the jphi_saw update. (Internal default: 1)
        @param saw_ramp Reset weight ramps over this q deficit below saw_q_s; 0 = hard trigger. (Internal default: 0.01)
        @param saw_rule Reset rule: 1 = fuse (FUSE's saw_crash!: q reset from the axis out to the sawtooth radius);
          2 = local (each dip below saw_q_s raised about its q minimum, current moved only inside it). (Internal default: 2)
        '''
        if self._boot_ops is None:
            self._boot_ops = dict(_BOOT_OPS_DEFAULTS)
        for key, val in (('isolate_edge_jbs', isolate_edge_jbs), ('scale_jbs', scale_jbs), ('djbs_tol', djbs_tol),
                         ('diagnose_bs', diagnose_bs), ('taper_edge_jphi', taper_edge_jphi),
                         ('taper_edge_psi0', taper_edge_psi0), ('taper_edge_shape', taper_edge_shape),
                         ('saw_q_s', saw_q_s), ('saw_dq', saw_dq), ('saw_tol', saw_tol), ('saw_relax', saw_relax),
                         ('saw_ramp', saw_ramp), ('saw_rule', saw_rule)):
            if val is not None:
                self._boot_ops[key] = type(_BOOT_OPS_DEFAULTS[key])(val)
        if self._boot_ops['saw_q_s'] < 0.0 or self._boot_ops['saw_dq'] <= 0.0 or not (0.0 < self._boot_ops['saw_relax'] <= 1.0) \
                or self._boot_ops['saw_ramp'] < 0.0 or self._boot_ops['saw_rule'] not in (1, 2):
            raise ValueError("saw options: need saw_q_s >= 0, saw_dq > 0, 0 < saw_relax <= 1, saw_ramp >= 0, saw_rule in (1, 2)")
        if self._boot_ops['taper_edge_shape'] not in (1, 2, 3) or not (0.0 < self._boot_ops['taper_edge_psi0'] < 1.0):
            raise ValueError("taper options: need taper_edge_shape in (1, 2, 3) and 0 < taper_edge_psi0 < 1")
        bops = tokamaker_boot_ops_struct()
        for key in _BOOT_OPS_DEFAULTS:
            setattr(bops, key, self._boot_ops[key])
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_set_boot_ops(self.c_ptr, ctypes.byref(bops), error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)

    def get_boot_profs(self):
        r'''! Get the current profiles of the last G-S solve with a `jphi-split-bootstrap` current profile

        @result Dictionary of 1-D numpy arrays, keys `_BOOT_PROF_NAMES` (those available), or `None`
          if no profiles have been computed. `'psi_n'` is in standard convention (0 = axis, 1 = LCFS).
          Current densities are TokaMaker \f$j_\phi = \langle j_\phi \rangle\f$ in A/m^2 (see
          doc_tokamaker_current_conventions); `'jdotB_bs_raw'` is the Redl
          \f$\langle j_{BS} \cdot B \rangle\f$ [T A/m^2] behind `'jphi_bs_raw'`. `_raw`: from the last
          bootstrap evaluation, before scaling, isolation and taper; no suffix: as added into `'jphi_total'`.
          It also holds the sawtooth scalars `'saw_rho_m'`, `'saw_rho_out'`, `'saw_n_dips'` (zero without a reset).
        '''
        result = {}
        n = c_int(0)
        prof_ptr = c_double_ptr()
        error_string = self._oft_env.get_c_errorbuff()
        for name in _BOOT_PROF_NAMES:
            tokamaker_get_boot_prof(self.c_ptr, c_char_p(name.encode()), ctypes.byref(n), ctypes.byref(prof_ptr), error_string)
            if error_string.value != b'':
                raise Exception(error_string.value)
            if n.value > 0:
                result[name] = numpy.ctypeslib.as_array(prof_ptr, shape=(n.value,)).copy()
        if result:
            saw_rho_m, saw_rho_out, saw_n_dips = c_double(0.0), c_double(0.0), c_int(0)
            tokamaker_get_boot_saw(self.c_ptr, ctypes.byref(saw_rho_m), ctypes.byref(saw_rho_out),
                                   ctypes.byref(saw_n_dips), error_string)
            if error_string.value != b'':
                raise Exception(error_string.value)
            result.update(saw_rho_m=saw_rho_m.value, saw_rho_out=saw_rho_out.value, saw_n_dips=saw_n_dips.value)
        if result and (self.psi_convention == 0):
            # OFT convention (0 = LCFS, LCFS first) to standard convention (0 = axis, axis first)
            if 'psi_n' in result:
                result['psi_n'] = 1.0 - result['psi_n']
            for key in result:
                if isinstance(result[key], numpy.ndarray):
                    result[key] = result[key][::-1].copy()
        return result if result else None

    def set_resistivity(self, eta_prof=None):
        r'''! Set flux function profile $\eta$ using a piecewise linear definition

        Arrays should have the form array[i,:] = (\f$\hat{\psi}_i\f$, \f$f(\hat{\psi}_i)\f$) and span
        \f$\hat{\psi}_i = [0,1]\f$.

        @param eta_prof Values defining $\eta$ [:,2]
        '''
        eta_file = 'none'
        if eta_prof is not None:
            eta_file = self._oft_env.unique_tmpfile('tokamaker_eta.prof')
            create_prof_file(self, eta_file, eta_prof, "eta")
        self.load_profiles(eta_file=eta_file)

    def abspsi_to_normalized(self,psi_in):
        r'''! Convert unnormalized \f$ \psi \f$ values to normalized \f$ \hat{\psi} \f$ values

        @param psi_in Input \f$ \psi \f$ values
        @returns Normalized \f$ \hat{\psi} \f$ values
        '''
        if self.psi_convention == 0:
            return (psi_in-self.psi_bounds[1])/(self.psi_bounds[0]-self.psi_bounds[1])
        else:
            return (psi_in-self.psi_bounds[0])/(self.psi_bounds[1]-self.psi_bounds[0])

    def psinorm_to_absolute(self,psi_in):
        r'''! Convert normalized \f$ \hat{\psi} \f$ values to unnormalized values \f$ \psi \f$

        @param psi_in Input \f$ \hat{\psi} \f$ values
        @returns Unnormalized \f$ \psi \f$ values
        '''
        if self.psi_convention == 0:
            return psi_in*(self.psi_bounds[0]-self.psi_bounds[1]) + self.psi_bounds[1]
        else:
            return psi_in*(self.psi_bounds[1]-self.psi_bounds[0]) + self.psi_bounds[0]

    def get_psi(self,normalized=True):
        r'''! Get poloidal flux values on node points

        @param normalized Normalize (and offset) poloidal flux
        @result \f$\hat{\psi} = \frac{\psi-\psi_0}{\psi_a-\psi_0} \f$ or \f$\psi\f$
        '''
        psi = numpy.zeros((self._tMaker.np,),dtype=numpy.float64)
        psi_lim = c_double()
        psi_max = c_double()
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_get_psi(self._equil_ptr,psi,ctypes.byref(psi_lim),ctypes.byref(psi_max),error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        if normalized:
            psi = (psi-psi_lim.value)/(psi_max.value-psi_lim.value)
            if self.psi_convention == 0:
                psi = 1.0 - psi
        return psi

    def set_psi(self,psi,update_bounds=False):
        '''! Set poloidal flux values on node points

        @param psi Poloidal flux values (should not be normalized!)
        @param update_bounds Update plasma bounds by determining new limiting points
        '''
        if psi.shape[0] != self._tMaker.np:
            raise IndexError('Incorrect shape of "psi", should be [np]')
        psi = numpy.ascontiguousarray(psi, dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_set_psi(self.c_ptr,psi,c_bool(update_bounds),error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)

    def get_coil_currents(self):
        '''! Get currents in each coil [A] and coil region [A-turns]

        @result Coil currents [ncoils], Coil currents by region [nregs]
        '''
        currents = numpy.zeros((self._tMaker.ncoils,),dtype=numpy.float64)
        currents_reg = numpy.zeros((self._tMaker.nregs,),dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_get_coil_currents(self._equil_ptr,currents,currents_reg,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        return self._tMaker.coil_vec2dict(currents), currents_reg

    def get_globals(self):
        r'''! Get global plasma parameters

        @result Ip, [R_Ip, Z_Ip], \f$\int dV\f$, \f$\int P dV\f$, diamagnetic flux,
        enclosed toroidal flux
        '''
        Ip = c_double()
        centroid = numpy.zeros((2,),dtype=numpy.float64)
        vol = c_double()
        pvol = c_double()
        dflux = c_double()
        tflux = c_double()
        Bp_vol = c_double()
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_get_globals(self._equil_ptr,ctypes.byref(Ip),centroid,ctypes.byref(vol),ctypes.byref(pvol),
            ctypes.byref(dflux),ctypes.byref(tflux),ctypes.byref(Bp_vol),error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        return Ip.value, centroid, vol.value, pvol.value, dflux.value, tflux.value, Bp_vol.value

    def get_profiles(self,psi=None,psi_pad=1.E-8,npsi=50):
        r'''! Get G-S source profiles

        @param psi Explicit sampling locations in \f$\hat{\psi}\f$
        @param psi_pad End padding (axis and edge) for uniform sampling (ignored if `psi` is not None)
        @param npsi Number of points for uniform sampling (ignored if `psi` is not None)
        @result \f$\hat{\psi}\f$, \f$F(\hat{\psi})\f$, \f$F'(\hat{\psi})\f$,
        \f$P(\hat{\psi})\f$, \f$P'(\hat{\psi})\f$
        '''
        if psi is None:
            psi = numpy.linspace(psi_pad,1.0-psi_pad,npsi,dtype=numpy.float64)
            if self.psi_convention == 0:
                psi = numpy.ascontiguousarray(numpy.flip(psi), dtype=numpy.float64)
                psi_save = 1.0 - psi
        else:
            if self.psi_convention == 0:
                psi_save = numpy.copy(psi)
                psi = numpy.ascontiguousarray(1.0-psi, dtype=numpy.float64)
        f = numpy.zeros((psi.shape[0],), dtype=numpy.float64)
        fp = numpy.zeros((psi.shape[0],), dtype=numpy.float64)
        p = numpy.zeros((psi.shape[0],), dtype=numpy.float64)
        pp = numpy.zeros((psi.shape[0],), dtype=numpy.float64)
        #
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_get_profs(self._equil_ptr,psi.shape[0],psi,f,fp,p,pp,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        #
        if self.psi_convention == 0:
            return psi_save,f,fp,p/mu0,pp/mu0
        else:
            return psi,f,fp,p/mu0,pp/mu0

    def get_q(self,psi=None,psi_pad=0.02,npsi=50,compute_geo=False):
        r'''! Get q-profile at specified or uniformly spaced points

        @param psi Explicit sampling locations in \f$\hat{\psi}\f$
        @param psi_pad End padding (axis and edge) for uniform sampling (ignored if `psi` is not None)
        @param npsi Number of points for uniform sampling (ignored if `psi` is not None)
        @param compute_geo Compute geometric values for LCFS
        @result \f$\hat{\psi}\f$, \f$q(\hat{\psi})\f$, \f${<R>,<1/R>,<1/R^2>,dV/dPsi}\f$, length of last surface,
        [r(R_min),r(R_max)], [r(z_min),r(z_max)] (profiles are NaN on surfaces where the trace failed; the length and
        bounds are NaN if the trace of their surface failed)
        '''
        if psi is None:
            psi = numpy.linspace(psi_pad,1.0-psi_pad,npsi,dtype=numpy.float64)
            if self.psi_convention == 0:
                psi = numpy.ascontiguousarray(numpy.flip(psi), dtype=numpy.float64)
                psi_save = 1.0-psi
        else:
            if self.psi_convention == 0:
                psi_save = numpy.copy(psi)
                psi = numpy.ascontiguousarray(1.0-psi, dtype=numpy.float64)
        qvals = numpy.zeros((psi.shape[0],), dtype=numpy.float64)
        ravgs = numpy.zeros((4,psi.shape[0]), dtype=numpy.float64)
        if compute_geo:
            dl = c_double(1.0)
        else:
            dl = c_double(-1.0)
        rbounds = numpy.zeros((2,2),dtype=numpy.float64)
        zbounds = numpy.zeros((2,2),dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_get_q(self._equil_ptr,psi.shape[0],psi,qvals,ravgs,ctypes.byref(dl),rbounds,zbounds,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        failed = qvals < -1.E98 # Trace failed
        for vals in (qvals, ravgs):
            vals[...,failed] = numpy.nan
        if compute_geo and dl.value < 0.0: # Trace of the LCFS surface failed
            dl.value = numpy.nan
            rbounds.fill(numpy.nan)
            zbounds.fill(numpy.nan)
        ravg_dict = {
            '<R>': ravgs[0,:],
            '<1/R>': ravgs[1,:],
            '<1/R^2>': ravgs[2,:],
            'dV/dPsi': ravgs[3,:]
        }
        if self.psi_convention == 0:
            if compute_geo:
                return psi_save,qvals,ravg_dict,dl.value,rbounds,zbounds
            else:
                return psi_save,qvals,ravg_dict,None,None,None
        else:
            if compute_geo:
                return psi,qvals,ravg_dict,dl.value,rbounds,zbounds
            else:
                return psi,qvals,ravg_dict,None,None,None

    def get_torflux_map(self,x,inverse=False):
        r'''! Evaluate the solver's poloidal/toroidal flux map

        Uses the map built during the last solve (or load); requires at least one profile with
        `coord='phi_n'`. Stale after `set_psi` until the next solve.

        @param x \f$\hat{\psi}\f$ sampling locations (\f$\hat{\Phi}\f$ if `inverse`)
        @param inverse Map \f$\hat{\Phi} \rightarrow \hat{\psi}\f$ instead
        @result \f$\hat{\Phi}(x)\f$ (\f$\hat{\psi}(x)\f$ if `inverse`), \f$d\hat{\Phi}/d\hat{\psi}\f$ at each point
        '''
        x = numpy.atleast_1d(numpy.asarray(x, dtype=numpy.float64))
        xin = numpy.ascontiguousarray(1.0-x if self.psi_convention == 0 else x, dtype=numpy.float64)
        xout = numpy.zeros_like(xin)
        jac = numpy.zeros_like(xin)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_torflux_map(self._equil_ptr,xin.shape[0],xin,xout,jac,inverse,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        if self.psi_convention == 0:
            xout = 1.0 - xout
        return xout, jac

    def get_fsa(self,psi=None,psi_pad=0.02,npsi=50):
        r'''! Get flux surface averages and per-surface shape parameters

        Evaluates all quantities on each surface with one contour quadrature (field-line
        tracer as fallback), so every returned profile shares the same quadrature. This
        extends @ref TokaMaker.TokaMaker_equilibrium.get_q "get_q" with the
        averages needed to close a 1D transport formulation.

        Note \f$ \left< B^2 \right> \f$ is not returned as it follows exactly from
        \f$ \left< B_p^2 \right> + F^2 \left< 1/R^2 \right> \f$, since \f$ F \f$ is
        constant on a flux surface.

        Poloidal flux is returned in TokaMaker's convention (Wb/rad), where
        \f$ B_p = \left| \nabla \psi \right| / R \f$.

        @param psi Explicit sampling locations in \f$\hat{\psi}\f$
        @param psi_pad End padding (axis and edge) for uniform sampling (ignored if `psi` is not None)
        @param npsi Number of points for uniform sampling (ignored if `psi` is not None)
        @result Dictionary of flux surface profiles (NaN on surfaces where the trace failed) and scalars
        '''
        if psi is None:
            psi = numpy.linspace(psi_pad,1.0-psi_pad,npsi,dtype=numpy.float64)
            if self.psi_convention == 0:
                psi = numpy.ascontiguousarray(numpy.flip(psi), dtype=numpy.float64)
                psi_save = 1.0-psi
        else:
            psi = numpy.ascontiguousarray(psi, dtype=numpy.float64)
            if self.psi_convention == 0:
                psi_save = numpy.copy(psi)
                psi = numpy.ascontiguousarray(1.0-psi, dtype=numpy.float64)
        if self.psi_convention != 0:
            psi_save = psi
        qvals = numpy.zeros((psi.shape[0],), dtype=numpy.float64)
        ravgs = numpy.zeros((4,psi.shape[0]), dtype=numpy.float64)
        fsa_avgs = numpy.zeros((4,psi.shape[0]), dtype=numpy.float64)
        shape_geo = numpy.zeros((6,psi.shape[0]), dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_get_fsa(self._equil_ptr,psi.shape[0],psi,qvals,ravgs,fsa_avgs,shape_geo,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        failed = qvals < -1.E98 # Trace failed
        for vals in (qvals, ravgs, fsa_avgs, shape_geo):
            vals[...,failed] = numpy.nan
        # F is a flux function, so it comes straight from the source profile rather
        # than the trace. The leading zero picks up the axis value, which cannot be traced.
        fpol = self.get_profiles(psi=numpy.concatenate(([0.0], psi_save)))[1]
        F_axis = fpol[0]
        fpol = numpy.ascontiguousarray(fpol[1:])
        return {
            'psi_norm': psi_save,
            'psi': self.psinorm_to_absolute(psi_save),
            'q': qvals,
            'F': fpol,
            '<R>': ravgs[0,:],
            '<1/R>': ravgs[1,:],
            '<1/R^2>': ravgs[2,:],
            'dV/dPsi': ravgs[3,:],
            '<|grad psi|>': fsa_avgs[0,:],
            '<|grad psi|^2>': fsa_avgs[1,:],
            '<Bp^2>': fsa_avgs[2,:],
            '<1/B^2>': fsa_avgs[3,:],
            'R_min': shape_geo[0,:],
            'R_max': shape_geo[1,:],
            'Z_min': shape_geo[2,:],
            'Z_max': shape_geo[3,:],
            'R_at_Zmin': shape_geo[4,:],
            'R_at_Zmax': shape_geo[5,:],
            'psi_axis': float(self.psinorm_to_absolute(0.0)),
            'psi_boundary': float(self.psinorm_to_absolute(1.0)),
            'R_axis': float(self.o_point[0]),
            'Z_axis': float(self.o_point[1]),
            'F_axis': float(F_axis),
            'F0': float(self.F0),
            'diverted': bool(self.diverted),
        }

    def trace_surf(self,psi,nresample=None):
        r'''! Points on the surface of a given poloidal flux (contour, uniform polar angle about the O-point; tracer as fallback)

        @param psi Flux surface to trace \f$\hat{\psi}\f$
        @param nresample Number of points to resample uniformly in arc length (default: None, return all points)
        @result \f$r(\hat{\psi})\f$
        '''
        if self.psi_convention == 0:
            psi = 1.0-psi
        npoints = c_int()
        maxpoints = 80000 # Maximum number of steps for the tracer in `gs_trace_surf`
        points = numpy.empty((maxpoints,2),dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_trace_surf(self._equil_ptr,c_double(psi),c_int(maxpoints),points,ctypes.byref(npoints),error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        if npoints.value > 0:
            pts = points[:npoints.value,:].copy() # Copy to release the unused part of the buffer
            if nresample is not None:
                arclength = numpy.r_[0.0, numpy.cumsum(numpy.linalg.norm(numpy.diff(pts,axis=0),axis=1))]
                arclength_resample = numpy.linspace(0.0, arclength[-1], nresample)
                pts_old = pts
                pts = numpy.zeros((nresample,2),dtype=numpy.float64)
                pts[:,0] = numpy.interp(arclength_resample, arclength, pts_old[:,0])
                pts[:,1] = numpy.interp(arclength_resample, arclength, pts_old[:,1])
            return pts
        else:
            return None

    def trace_open_surf(self,psi=None,pt=None,direction='both',maxsteps=100000,full_output=False):
        r'''! Trace a field line outside the LCFS until it leaves the plasma region (region 1)

        The field line is integrated in physical coordinates from a starting point until it reaches the
        boundary of the plasma region (eg. a limiter or divertor target), which is included as the last
        point of the trace. The length along the field line (connection length) from the starting point is
        computed during the trace. Field lines inside the LCFS are closed and cannot be traced with this
        method (see @ref trace_surf). Tracing requires the Runge-Kutta tracer (`settings.trace_type=3`, the
        default).

        The returned error flag is:
         - `0`: Success, the trace left the plasma region
         - `>0`: The maximum number of steps was reached in at least one direction before the trace left
           the plasma region; the (incomplete) trace is still returned and the flag is the number of steps
           in the returned trace
         - `-2`: A step failed away from the boundary of the plasma region
         - `-3`: The trace stalled (no progress over several steps) away from the boundary of the plasma region
         - `-4`: The solution is no longer finite (eg. due to a vanishing field)
         - `-5`: The starting point is not in the plasma region
         - `-6`: The starting point is inside the LCFS
         - `-7`: `psi` was not found on the outboard midplane within the plasma region

        Invalid arguments raise `ValueError` instead of returning a negative flag: both or neither of `psi` and
        `pt`, `psi` inside the LCFS, `pt` with R <= 0, `maxsteps` below 100, or an unknown `direction`. This also
        applies if a tracer other than Runge-Kutta is selected (`settings.trace_type`), or if `psi` is given when the
        plasma bounds are not available (eg. no O-point was found, as in a vacuum solution).

        @param psi Starting flux surface \f$\hat{\psi}\f$ (outside the LCFS); the starting point is the
        first location on the outboard midplane (\f$ Z = Z_{axis} \f$) moving outward from the O-point where
        this value is reached
        @param pt Starting point [R,Z] (used instead of `psi`)
        @param direction Direction of tracing: 'forward' (along \f$ B \f$), 'backward' (against \f$ B \f$),
        or 'both' (both directions joined at the starting point, ordered from the backward end to the forward end)
        @param maxsteps Maximum number of tracer steps in each direction (at least 100)
        @param full_output Also return a dictionary with the starting point used ('psi': \f$\hat{\psi}\f$, or None if
        the plasma bounds are not available, 'pt': [R,Z])
        @result Points on the field line [:,2], length along the field line from the starting point [:] (negative
        in the backward direction) [m], error flag (see above), dictionary (if `full_output`); the points and
        lengths are `None` if the error flag is negative
        '''
        if (psi is None) == (pt is None):
            raise ValueError('Exactly one of "psi" or "pt" must be specified')
        directions = {'forward': (1,), 'backward': (-1,), 'both': (-1, 1)}
        if direction not in directions:
            raise ValueError('Invalid "direction", must be one of "forward", "backward", or "both"')
        maxsteps = int(maxsteps)
        if maxsteps < 100:
            raise ValueError('"maxsteps" must be at least 100')
        if psi is not None:
            if self.psi_convention == 0:
                psi = 1.0-psi
            if psi >= 0.0:
                raise ValueError('Requested flux surface is inside the LCFS')
            psi_start = c_double(psi)
            pt_start = numpy.array([-1.0, 0.0], dtype=numpy.float64)
        else:
            psi_start = c_double(0.0)
            pt_start = numpy.array(pt, dtype=numpy.float64)
            if pt_start.shape != (2,):
                raise ValueError('"pt" must be a two element array [R,Z]')
            if pt_start[0] <= 0.0:
                raise ValueError('"pt" must have R > 0')
        error_string = self._oft_env.get_c_errorbuff()
        traces = {}
        hit_maxsteps = False
        error_flag = 0
        for dir_val in directions[direction]:
            # The first trace maps "psi" to a starting point, which later traces reuse
            points = numpy.zeros((maxsteps+2,4), dtype=numpy.float64)
            npoints = c_int()
            status = c_int()
            tokamaker_trace_fl(self._equil_ptr,ctypes.byref(psi_start),pt_start,c_int(dir_val),c_int(maxsteps),points,
                               ctypes.byref(npoints),ctypes.byref(status),error_string)
            if error_string.value != b'':
                raise ValueError(error_string.value.decode())
            if status.value == -1:
                hit_maxsteps = True
            elif status.value != 1:
                error_flag = status.value
                break
            traces[dir_val] = points[:npoints.value,1:]
        if error_flag < 0:
            pts = None
            l_par = None
        else:
            if direction == 'both':
                result = numpy.vstack((traces[-1][:0:-1,:], traces[1]))
            else:
                result = traces[directions[direction][0]]
            pts = numpy.ascontiguousarray(result[:,:2])
            l_par = numpy.ascontiguousarray(result[:,2])
            if hit_maxsteps:
                error_flag = pts.shape[0]-1
        if full_output:
            psi_out = psi_start.value
            if abs(psi_out) > 1.E98: # Plasma bounds not available
                psi_out = None
            elif self.psi_convention == 0:
                psi_out = 1.0-psi_out
            info = {'psi': psi_out, 'pt': pt_start.copy()}
            return pts, l_par, error_flag, info
        return pts, l_par, error_flag

    def get_xpoints(self):
        '''! Get X-points

        @result X-points, is diverted?
        '''
        if self._x_points[0,0] < 0.0:
            return None, False
        else:
            for i in range(self._x_points.shape[0]):
                if self._x_points[i,0] < 0.0:
                    break
            return self._x_points[:i,:].copy(), self.diverted

    def get_field_eval(self,field_type):
        r'''! Create field interpolator for vector potential

        @param field_type Field to interpolate, must be one of ("B", "psi", "F", "P", "dPSI", "dBr", "dBt", or "dBz")
        @result Field interpolation object
        '''
        #
        mode_map = {'B': 1, 'PSI': 2, 'F': 3, 'P': 4, 'DPSI': 5, 'DBR': 6, 'DBT': 7, 'DBZ': 8}
        imode = mode_map.get(field_type.upper())
        if imode is None:
            raise ValueError('Invalid field type ("B", "psi", "F", "P", "dPSI", "dBr", "dBt", "dBz")')
        #
        int_obj = c_void_p()
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_get_field_eval(self._equil_ptr,imode,ctypes.byref(int_obj),error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        field_dim = 1
        if imode == 1:
            field_dim = 3
        elif imode >= 5:
            field_dim = 2
        return TokaMaker_field_interpolator(self,int_obj,imode,field_dim)

    def get_stats(self,lcfs_pad=None,axis_pad=0.02,li_normalization='std',geom_type='max',beta_Ip=None):
        r'''! Get information (Ip, q, kappa, etc.) about current G-S equilbirium

        See eq. 1 for `li_normalization='std'` and eq 2. for `li_normalization='iter'`
        in [Jackson et al.](https://dx.doi.org/10.1088/0029-5515/48/12/125002)

        @param lcfs_pad Padding at LCFS for boundary calculations (default: 1.0 for limited; 0.99 for diverted)
        @param li_normalization Form of normalized \f$ l_i \f$ returned as `l_i` ('std', 'ITER'); both forms are also returned as `l_i_std` and `l_i_iter`
        @param geom_type Method for computing geometric major/minor radius ('max': Use LCFS extrema, 'mid': Use axis plane extrema)
        @param beta_Ip Override \f$ I_p \f$ used for beta calculations
        @result Dictionary of equilibrium parameters
        '''
        Ip,centroid,vol,pvol,dflux,tflux,Bp_vol = self.get_globals()
        if beta_Ip is not None:
            Ip = beta_Ip
        p_psi = numpy.linspace(0.0,1.0,100)
        p_psi[0] = 0.001
        _,_,_,p,_ = self.get_profiles(p_psi)
        # Return reduced information for mirrors
        if self._tMaker.settings.mirror_mode:
            return {
                'Ip': Ip,
                'Ip_centroid': centroid,
                'vol': vol,
                'P_ax': p[0],
                'P_max': p.max(),
                'W_MHD': pvol*1.5,
                'dflux': dflux,
                'tflux': tflux
            }
        # Trace 95% surface and core/edge
        if lcfs_pad is None:
            lcfs_pad = 0.0
            if self.diverted or (not self.free_boundary):
                lcfs_pad = 0.01
        _, qvals, _, dl,rbounds,zbounds = self.get_q(numpy.r_[1.0-lcfs_pad,0.95,axis_pad],compute_geo=True) # Given backward so last point is LCFS (for dl)
        # Get diverted topology information
        if self.diverted:
            x_points, _ = self.get_xpoints()
            x_active = x_points[-1,:]
            if x_active[1] < zbounds[0,1]:
                zbounds[0,:] = x_active
                # Find first X-point on opposite side
                for i in range(x_points.shape[0]-1):
                    if x_points[-(i+1),1] > zbounds[1,1]:
                        zbounds[1,:] = x_points[-(i+1),:]
                        break
            elif x_active[1] > zbounds[1,1]:
                zbounds[1,:] = x_active
                # Find first X-point on opposite side
                for i in range(x_points.shape[0]-1):
                    if x_points[-(i+1),1] < zbounds[0,1]:
                        zbounds[0,:] = x_points[-(i+1),:]
                        break
        # Compute normalized inductance
        li = {
            'std': (Bp_vol/vol)/numpy.power(mu0*Ip/dl,2),
            'iter': 2.0*Bp_vol/(numpy.power(mu0*Ip,2)*self.o_point[0])
        }
        li_norm = li_normalization.lower()
        if li_norm not in li:
            raise ValueError('Invalid "li_normalization"')
        # Compute geometric major/minor radius
        if geom_type == 'mid':
            rlcfs = self.trace_surf(1.0-lcfs_pad)
            rlcfs = rlcfs[rlcfs[:,0]<self.o_point[0],:]
            iLFS = 0
            iHFS = (numpy.abs(rlcfs[:,1]-self.o_point[1])).argmin()
            R_geo = (rlcfs[iLFS,0]+rlcfs[iHFS,0])/2.0
            a_geo = (rlcfs[iLFS,0]-rlcfs[iHFS,0])/2.0
        elif geom_type == 'max':
            R_geo = (rbounds[1,0]+rbounds[0,0])/2.0
            a_geo = (rbounds[1,0]-rbounds[0,0])/2.0
        else:
            raise ValueError('Invalid "geom_type"')
        # Build dictionary
        eq_stats = {
            'Ip': Ip,
            'Ip_centroid': centroid,
            'kappa': (zbounds[1,1]-zbounds[0,1])/(rbounds[1,0]-rbounds[0,0]),
            'kappaU': (zbounds[1,1]-self.o_point[1])*2.0/(rbounds[1,0]-rbounds[0,0]),
            'kappaL': (self.o_point[1]-zbounds[0,1])*2.0/(rbounds[1,0]-rbounds[0,0]),
            'delta': ((rbounds[1,0]+rbounds[0,0])/2.0-(zbounds[1,0]+zbounds[0,0])/2.0)*2.0/(rbounds[1,0]-rbounds[0,0]),
            'deltaU': ((rbounds[1,0]+rbounds[0,0])/2.0-zbounds[1,0])*2.0/(rbounds[1,0]-rbounds[0,0]),
            'deltaL': ((rbounds[1,0]+rbounds[0,0])/2.0-zbounds[0,0])*2.0/(rbounds[1,0]-rbounds[0,0]),
            'R_geo': R_geo,
            'a_geo': a_geo,
            'vol': vol,
            'q_0': qvals[2],
            'q_95': qvals[1],
            'P_ax': p[0],
            'P_max': p.max(),
            'W_MHD': pvol*1.5,
            'beta_pol': 100.0*(2.0*pvol*mu0/vol)/numpy.power(Ip*mu0/dl,2),
            'dflux': dflux,
            'tflux': tflux,
            'l_i': li[li_norm],
            'l_i_std': li['std'],
            'l_i_iter': li['iter']
        }
        if abs(self._F0) > 0.0:
            F0_abs = abs(self._F0)
            eq_stats['beta_tor'] = 100.0*(2.0*pvol*mu0/vol)/(numpy.power(F0_abs/R_geo,2))
            eq_stats['beta_n'] = eq_stats['beta_tor']*eq_stats['a_geo']*(F0_abs/R_geo)/(Ip/1.E6)
        return eq_stats

    def print_info(self,lcfs_pad=None,axis_pad=0.02,li_normalization='std',geom_type='max',beta_Ip=None):
        r'''! Print information (Ip, q, etc.) about current G-S equilbirium

        @param lcfs_pad Padding at LCFS for boundary calculations (default: 1.0 for limited; 0.99 for diverted)
        @param li_normalization Form of normalized \f$ l_i \f$ to print ('std', 'ITER', or 'all' for both)
        @param geom_type Method for computing geometric major/minor radius ('max': Use LCFS extrema, 'mid': Use axis plane extrema)
        @param beta_Ip Override \f$ I_p \f$ used for beta calculations
        '''
        li_norm = li_normalization.lower()
        stats_norm = li_normalization
        if li_norm == 'all':
            stats_norm = 'std'
        eq_stats = self.get_stats(lcfs_pad=lcfs_pad,axis_pad=axis_pad,li_normalization=stats_norm,geom_type=geom_type,beta_Ip=beta_Ip)
        print("Equilibrium Statistics:")
        if self.diverted:
            print("  Topology                =   Diverted")
        else:
            print("  Topology                =   Limited")
        print("  Toroidal Current [A]    =   {0:11.4E}".format(eq_stats['Ip']))
        print("  Current Centroid [m]    =   {0:6.3F} {1:6.3F}".format(*eq_stats['Ip_centroid']))
        if self._tMaker.settings.dipole_mode:
            print("  Inner limiter [m]       =   {0:6.3F} {1:6.3F}".format(*self.o_point))
        elif not self._tMaker.settings.mirror_mode:
            print("  Magnetic Axis [m]       =   {0:6.3F} {1:6.3F}".format(*self.o_point))
        if not self._tMaker.settings.mirror_mode:
            print("  Elongation              =   {0:6.3F} (U: {1:6.3F}, L: {2:6.3F})".format(eq_stats['kappa'],eq_stats['kappaU'],eq_stats['kappaL']))
            print("  Triangularity           =   {0:6.3F} (U: {1:6.3F}, L: {2:6.3F})".format(eq_stats['delta'],eq_stats['deltaU'],eq_stats['deltaL']))
        print("  Plasma Volume [m^3]     =   {0:6.3F}".format(eq_stats['vol']))
        if not (self._tMaker.settings.dipole_mode or self._tMaker.settings.mirror_mode):
            print("  q_0, q_95               =   {0:6.3F} {1:6.3F}".format(eq_stats['q_0'],eq_stats['q_95']))
        if self._tMaker.settings.dipole_mode or self._tMaker.settings.mirror_mode:
            print("  Peak Pressure [Pa]      =   {0:11.4E}".format(eq_stats['P_max']))
        else:
            print("  Plasma Pressure [Pa]    =   Axis: {0:11.4E}, Peak: {1:11.4E}".format(eq_stats['P_ax'], eq_stats['P_max']))
        print("  Stored Energy [J]       =   {0:11.4E}".format(eq_stats['W_MHD'])) if 'W_MHD' in eq_stats else None
        print("  <Beta_pol> [%]          =   {0:7.4F}".format(eq_stats['beta_pol'])) if 'beta_pol' in eq_stats else None
        print("  <Beta_tor> [%]          =   {0:7.4F}".format(eq_stats['beta_tor'])) if 'beta_tor' in eq_stats else None
        print("  <Beta_n>   [%]          =   {0:7.4F}".format(eq_stats['beta_n'])) if 'beta_n' in eq_stats else None
        print("  Diamagnetic flux [Wb]   =   {0:11.4E}".format(eq_stats['dflux'])) if 'dflux' in eq_stats else None
        print("  Toroidal flux [Wb]      =   {0:11.4E}".format(eq_stats['tflux'])) if 'tflux' in eq_stats else None
        if 'l_i' in eq_stats:
            if li_norm == 'all':
                li_keys = [key for key in eq_stats if key.startswith('l_i_')]
            else:
                li_keys = ['l_i_'+li_norm]
            for key in li_keys:
                print("  {0:24}=   {1:7.4F}".format(key,eq_stats[key]))

    def calc_loopvoltage(self):
        r'''! Get plasma loop voltage

        @result Vloop [Volts]
        '''
        V_loop = c_double()
        #
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_gs_calc_vloop(self._equil_ptr,ctypes.byref(V_loop),error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        #
        if V_loop.value < 0.:
            raise ValueError('eta array not specified')
        else:
            return V_loop.value
    
    def calc_sauter_fc(self,psi=None,psi_pad=0.02,npsi=50,return_eps=False):
        r'''! Evaluate the Sauter circulating fraction and flux-surface geometry at specified or uniformly spaced points

        @param psi Explicit sampling locations in \f$\hat{\psi}\f$
        @param psi_pad End padding (axis and edge) for uniform sampling (ignored if `psi` is not None)
        @param npsi Number of points for uniform sampling (ignored if `psi` is not None)
        @param return_eps If True, append the local inverse aspect ratio array to the return tuple
        @result Tuple `(psi, fc, r_avgs, modb_avgs)`, or `(psi, fc, r_avgs, modb_avgs, eps)` when `return_eps=True`
          - `psi` [npsi] -- normalised poloidal flux \f$\hat{\psi}\f$ of each sample
          - `fc` [npsi] -- circulating-particle fraction \f$f_c\f$ (Sauter 1999)
          - `r_avgs` dict -- flux-surface averaged values \f${<R>,<1/R>,<a>}\f$ where a is minor radius
          - `modb_avgs` [2, npsi] -- flux-surface-averaged magnetic field values:
            row 0: \f$\langle |B| \rangle\f$, row 1: \f$\langle |B|^2 \rangle\f$
          - `eps` [npsi] *(only when `return_eps=True`)* -- local inverse aspect ratio
            \f$\varepsilon = (R_{\max} - R_{\min}) / (R_{\max} + R_{\min})\f$ (Redl 2021 \f$r/R_0\f$, with the
            surface's major radius \f$R_0 = (R_{\max} + R_{\min})/2\f$, as OMFIT and FUSE), where
            \f$R_{\max}\f$ and \f$R_{\min}\f$ are the maximum and minimum major radius of the surface
        '''
        if psi is None:
            psi = numpy.linspace(psi_pad,1.0-psi_pad,npsi,dtype=numpy.float64)
            if self.psi_convention == 0:
                psi = numpy.ascontiguousarray(numpy.flip(psi), dtype=numpy.float64)
                psi_save = 1.0 - psi
        else:
            if self.psi_convention == 0:
                psi_save = numpy.copy(psi)
                psi = numpy.ascontiguousarray(1.0-psi, dtype=numpy.float64)
        fc = numpy.zeros((psi.shape[0],), dtype=numpy.float64)
        r_avgs = numpy.zeros((3,psi.shape[0]), dtype=numpy.float64)
        modb_avgs = numpy.zeros((2,psi.shape[0]), dtype=numpy.float64)
        eps = numpy.zeros((psi.shape[0],), dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_sauter_fc(self._equil_ptr,psi.shape[0],psi,fc,r_avgs,modb_avgs,eps,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        ravg_dict = {
            '<R>': r_avgs[0,:],
            '<1/R>': r_avgs[1,:],
            '<a>': r_avgs[2,:]
        }
        if self.psi_convention == 0:
            result = (psi_save, fc, ravg_dict, modb_avgs)
        else:
            result = (psi, fc, ravg_dict, modb_avgs)
        return result + (eps,) if return_eps else result
    

    def calc_delstar_curr(self,psi):
        r'''! Get toroidal current density from \f$ \psi \f$ through \f$ \Delta^{*} \f$ operator

        @param psi \f$ \psi \f$ corresponding to desired current density
        @result \f$ J_{\phi} = \textrm{M}^{-1} \Delta^{*} \psi \f$ [A/m^2]
        '''
        curr = numpy.copy(psi)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_get_dels_curr(self._equil_ptr,curr,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        return curr

    def calc_jtor_plasma(self):
        r'''! Get plasma toroidal current density for current equilibrium

        @result \f$ J_{\phi} \f$ by evalutating RHS source terms [A/m^2]
        '''
        curr = numpy.zeros((self._tMaker.np,), dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_get_jtor(self._equil_ptr,curr,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        return curr

    def compute_vertical_stability_margin(self, return_gradient=False, use_filament=False, n_refine_vessel=1, proximity_frac=1):
        r'''! Compute the Tobin vertical force-gradient stability margin, -F'_z, for this
        solved equilibrium snapshot, reusing the fixed coil geometry and passive-structure
        self-consistency factorization cached on the parent TokaMaker object.

        @param return_gradient If True, also return the gradient of the stability margin.
        Only supported with use_filament=True.
        @param use_filament Use the elliptic-integral filament coupling
        @param n_refine_vessel, proximity_frac Passive-conductor mesh refinement, forwarded to
        _compute_vertical_stability_geometry.
        @result -F'_z [N/m], negative marks the instability threshold.
        '''
        if return_gradient and not use_filament:
            raise NotImplementedError("return_gradient is only supported with use_filament=True")

        geom = self._tMaker._compute_vertical_stability_geometry(n_refine_vessel=n_refine_vessel, proximity_frac=proximity_frac)
        M_ss_lu, area_grid, dM_grid_s, d2M_grid_c = (
            geom['M_ss_lu'], geom['area_grid'], geom['dM_grid_s'], geom['d2M_grid_c']
        )
        lc = self._tMaker.lc

        # Plasma current per mesh element: nodal J_phi averaged onto each triangle * area 
        J_node = self.calc_jtor_plasma()
        J_tri = J_node[lc].mean(axis=1)
        plasma_mask = J_tri != 0
        I_p_full = J_tri * area_grid

        _, currents_reg = self.get_coil_currents()
        I_c = numpy.array([currents_reg[info['reg_id'] - 1] for info in self._tMaker._coil_dict.values()])

        # If using the filament model, compute the mutual inductance between plasma and passive structures
        # Otherwise, compute the flux-drive vector from the plasma current distribution and use it to 
        # compute the induced current response in the passive structures.
        if use_filament:
            Mp_ps = dM_grid_s[plasma_mask]
            I_p = I_p_full[plasma_mask]
            flux_drive = Mp_ps.T @ I_p
            induced_current_response = lu_solve(M_ss_lu, flux_drive)
            passive_term = -(I_p @ (Mp_ps @ induced_current_response))
        else:
            flux_drive = dM_grid_s.T @ I_p_full
            induced_current_response = lu_solve(M_ss_lu, flux_drive)
            passive_term = -(flux_drive @ induced_current_response)

        coil_term = I_p_full @ (d2M_grid_c @ I_c)
        Fz_prime = passive_term + coil_term

        if not return_gradient:
            return -Fz_prime

        # Compute the gradient of the stability margin with respect to the plasma current
        dR_dI_p = 2 * (Mp_ps @ induced_current_response) - (d2M_grid_c[plasma_mask] @ I_c)
        dR_dJ_phi = numpy.zeros(len(lc))
        dR_dJ_phi[plasma_mask] = dR_dI_p * area_grid[plasma_mask]

        return -Fz_prime, dR_dJ_phi
    def get_nodal_field(self,field_name):
        r'''! Get specified field on all node points

        @param field_name Field to return, must be one of ("B", "PSI", "F", "P", "P_PERP", "P_PAR", or "dPSI")
        @result Desired field on FE nodes
        '''
        field_map = {'B': 1, 'F': 2, 'P': 3, 'P_PERP': 3, 'P_PAR': 4, 'PSI': 5, 'DPSI': 1}
        ifield = field_map.get(field_name.upper())
        if ifield is None:
            raise ValueError('Invalid field type ("B", "PSI", "F", "P", "P_PERP", "P_PAR", "dPSI")')
        # Just return psi if requested, since it is already stored in the equilibrium object
        if ifield == 5:
            return self.get_psi(False)
        # Allocate array for field values, 3 components for B-field, 1 component for others
        if ifield == 1:
            field_vals = numpy.zeros((3,self._tMaker.np), dtype=numpy.float64)
        else:
            field_vals = numpy.zeros((1,self._tMaker.np), dtype=numpy.float64)
        # Get FE projection of field onto nodes
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_get_field(self._equil_ptr,field_vals,ifield,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        # Handle gradient of psi, by converting from B-field
        if field_name.upper() == 'DPSI':
            field_old = field_vals
            field_vals = numpy.zeros((2,self._tMaker.np), dtype=numpy.float64)
            field_vals[0,:] = field_old[2,:] * self._tMaker.r[:,0]
            field_vals[1,:] = -field_old[0,:] * self._tMaker.r[:,0]
        if ifield == 1:
            return field_vals.transpose()
        else:
            return field_vals.flatten()

    def calc_local_shear(self):
        r'''! Compute local magnetic shear for current equilibrium

        \f$ S = - s \cdot \nabla \times s \f$
        \f$ s = \frac{\nabla \psi}{|\nabla \psi|} \times \frac{B}{|\nabla \psi|} \f$

        [R. Dewar et al. (1983)]

        @result \f$ S \f$ on grid points (only valid in plasma region)
        '''
        shear = numpy.zeros((self._tMaker.np,), dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_get_local_shear(self._equil_ptr,shear,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        return shear

    def calc_conductor_currents(self,psi,cell_centered=False,include_Vcoils=False):
        r'''! Get toroidal current density in conducting regions for a given \f$ \psi \f$

        @param psi Psi corresponding to field with conductor currents (eg. from time-dependent simulation)
        @param cell_centered Get currents at cell centers
        @param include_Vcoils Include voltage coils in the calculation?
        '''
        curr = self.calc_delstar_curr(psi)
        if cell_centered:
            mesh_currents = numpy.zeros((self._tMaker.lc.shape[0],))
        # Loop over conducting regions and get mask/fields
        mask = numpy.zeros((self._tMaker.lc.shape[0],), dtype=numpy.int32)
        for _, cond_reg in self._tMaker._cond_dict.items():
            eta = cond_reg.get('eta',-1.0)
            if eta > 0:
                mask_tmp = (self._tMaker.reg == cond_reg['reg_id'])
                if cell_centered:
                    mesh_currents[mask_tmp] = numpy.sum(curr[self._tMaker.lc[mask_tmp,:]],axis=1)/3.0
                mask = numpy.logical_or(mask,mask_tmp)
        # Treat vcoils as conductors when looking at induced currents
        if include_Vcoils:
            for coil_name, coil_obj in self._tMaker.coil_sets.items():
                if coil_name in self._tMaker._vcoils.keys():
                    for sub_coil in coil_obj["sub_coils"]:
                        mask_tmp = (self._tMaker.reg == sub_coil['reg_id'])
                        if cell_centered:
                            mesh_currents[mask_tmp] = numpy.mean(curr[self._tMaker.lc[mask_tmp]],axis=1)
                        mask = numpy.logical_or(mask,mask_tmp)
        if cell_centered:
            return mask, mesh_currents
        else:
            return mask, curr

    def calc_vfixed(self):
        '''! Get required vacuum flux values to balance fixed boundary equilibrium

        @result sampling points [:,2], flux values [:]
        '''
        # First call only gets the number of points
        npts = c_int(0)
        pts = numpy.zeros((1,2),dtype=numpy.float64) # Placeholders, not used by Fortran when npts=0
        fluxes = numpy.zeros((1,),dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_get_vfixed(self._equil_ptr,ctypes.byref(npts),pts,fluxes,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        pts = numpy.zeros((npts.value,2),dtype=numpy.float64)
        fluxes = numpy.zeros((npts.value,),dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_get_vfixed(self._equil_ptr,ctypes.byref(npts),pts,fluxes,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        return pts, fluxes

    def calc_inductance(self):
        r'''! Get mutual inductance matrix between coils

        @note This is the inductance in terms of A-turns. To get in terms of
        current in a single of the \f$n\f$ windings you must multiply by \f$n_i*n_j\f$.

        @result L[ncoils+1,ncoils+1]
        '''
        Lmat = numpy.zeros((self._tMaker.ncoils+1,),dtype=numpy.float64)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_get_plasma_Lmat(self._equil_ptr,Lmat,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        return Lmat[-1], Lmat[:-1]

    def compute_area_integral(self,field,reg_mask=-1):
        r'''! Compute area integral of field over a specified region

        @param field Field to integrate [np,]
        @param reg_mask ID of region for integration (negative for whole mesh)
        @result \f$ \int f dA \f$
        '''
        return self._tMaker.compute_area_integral(field,reg_mask)

    def compute_flux_integral(self,psi_vals,field_vals):
        r'''! Compute area integral of field over a specified region

        For a current, integrate `util.get_dIdA_from_jphi` of the \f$ j_\phi \f$ profile: the integral of
        \f$ j_\phi \f$ itself is not the current.

        @param field Field to integrate [np,]
        @param reg_mask ID of region for integration (negative for whole mesh)
        @result \f$ \int f dA \f$
        '''
        if psi_vals.shape[0] != field_vals.shape[0]:
            raise ValueError('"psi_vals" and "field_vals" must be the same length')
        if self.psi_convention == 0:
            psi_vals = numpy.flip(1.0-psi_vals)
            field_vals = numpy.flip(field_vals)
        result = c_double(0.0)
        psi_vals = numpy.ascontiguousarray(psi_vals, dtype=numpy.float64)
        field_vals = numpy.ascontiguousarray(field_vals, dtype=numpy.float64)
        #
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_flux_int(self._equil_ptr,psi_vals,field_vals,c_int(psi_vals.shape[0]),ctypes.byref(result),error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        return result.value

    def compute_linear_stability(self,omega=1.E4,nmodes=4,include_bounds=True,pm=False,damping_scale=None,mass_density=None,grad_floor=1.E-2,flux_constraint=None):
        r'''! Compute a part of the stability spectrum for the linearized time-dependent system

        Without `mass_density` the plasma is massless and the system is \f$ K x = -\gamma M_{\sigma} x \f$, where
        \f$ K \f$ is the linearized G-S operator and \f$ M_{\sigma} \f$ holds the conductivities.

        In the massless model the growth rate of a mode is set by the conductors alone, so as a mode approaches
        the ideal-wall limit its growth rate grows without bound. Past that limit the growth rate returns with the
        opposite sign, as a strongly damped mode, so an ideally unstable plasma can look stable. Plasma inertia
        (`mass_density`) keeps such modes in the spectrum with a finite growth rate on Alfvenic time scales. This
        replaces the deprecated `damping_scale` (a plasma resistivity that limits the growth rate), whose result
        depends on the value chosen and on `omega`. See @ref doc_gs_main_stab for the model, its limits and how to
        choose options.

        With `mass_density`, plasma inertia inside the LCFS is included through the kinetic energy of the motion
        normal to the flux surfaces, \f$ \xi_n = -\delta \psi / |\nabla \psi_0| \f$, and the quadratic problem
        \f$ (K + \gamma M_{\sigma} + \gamma^2 M_{\rho}) x = 0 \f$ is solved, with
        \f$ M_{\rho} = \mu_0 \int_{P} \rho R \phi_i \phi_j / |\nabla \psi_0|^2 dA \f$. \f$ |\nabla \psi_0| \f$,
        which vanishes at the magnetic axis and X-points, is limited below by `grad_floor` times its maximum in the
        plasma. Stable modes can then oscillate, so the growth rates are returned as complex values and the
        eigenvectors are their real parts.

        Growth rates on conductor time scales are not changed by realistic densities or by `grad_floor`. Growth
        rates on Alfvenic time scales are approximate, not a prediction: the mass of motion along the flux surfaces
        and the compressional energy are left out, which overestimates the growth rate for a given \f$ K \f$. With
        `include_bounds=True`, or with `include_bounds=False` and a finite current density or pressure gradient at
        the LCFS, \f$ K \f$ itself is not the ideal-MHD energy and the result is not a bound on the growth rate.
        Once a mode grows much faster than the conductor time scales it can no longer be controlled, so in practice
        only the fact that it is on the Alfvenic branch matters.

        @note Plasma inertia is _not_ meant to provide accurate growth rates. It limits growth rates, so that modes are
        not lost when they become ideal-wall unstable. A uniform density is enough for this. Density
        profiles are experimental: they do not make the growth rates more accurate, and a warning is issued if one is used.

        With `flux_constraint` (the default when `mass_density` is set) the eigenvectors are constrained by
        \f$ \int_P \delta\psi / R \, dA = 0 \f$ through a Lagrange multiplier. This is the plasma-wide average of
        the ideal-MHD condition on each flux surface, and removes an unphysical unstable direction of \f$ K \f$ that
        raises (or lowers) \f$ \psi \f$ throughout the plasma. It can also be applied without `mass_density`. It
        also changes the stable modes, so the massless limit of the inertia model matches the massless model only if
        the constraint is applied to both. If `omega` is exactly an eigenvalue of the constrained system the
        constraint is singular (as the shifted operator is at an eigenvalue of the unconstrained one) and an error
        is raised: change `omega` slightly.

        @note Search near the conductor time scales of interest. The spectrum near Alfvenic rates also has many
        closely spaced stable oscillations, so a search with `omega` there may not converge. Modes that do not
        converge are returned last, with a growth rate of -1E99 and a zero eigenvector, and a warning is issued.
        Searching near the conductor time scales can also find a mode that has moved to the Alfvenic branch, but
        the modes returned are those closest to `omega` in the complex plane: without conductor modes nearby,
        request enough modes (`nmodes`) to reach past the stable oscillations.

        @note Requires a free-boundary model (`settings.free_boundary=True`), otherwise an exception is raised

        @param omega Growth rate localization point (growth rates closest to this value will be found)
        @param nmodes Number of modes to compute
        @param include_bounds Include bounding flux terms for constant normalized profiles? (requires a plasma)
        @param pm Print solver statistics and raw eigenvalues?
        @param damping_scale Deprecated, use `mass_density` instead. Scale factor for damping term to artificially limit
                             growth rate (`None` or negative to disable)
        @param mass_density Plasma mass density [kg/m^3] for inertia inside the LCFS: `None` (massless, default), a
                            uniform value (recommended), or a piecewise linear profile [:,2] of
                            (\f$ \hat{\psi} \f$, \f$ \rho \f$ [kg/m^3]) with \f$ \hat{\psi} \f$ increasing
                            and in [0,1], using the same normalized flux convention as the other profiles
                            (`psi_convention`). This is not a number density [m^-3]:
                            multiply the ion number density by the ion mass. For example, about 4.2E-7 kg/m^3 for a
                            50/50 DT plasma with an ion density of 1E20 m^-3
        @param grad_floor Floor for \f$ |\nabla \psi| \f$ in the inertia term, relative to its maximum in the plasma
        @param flux_constraint Constrain \f$ \int_P \delta\psi / R \, dA = 0 \f$ over the plasma? (default: only with
                               `mass_density`)
        @result \f$ \gamma \f$ [nmodes] (complex if `mass_density` is set), eigenvectors [nmodes,self._tMaker.np]
        '''
        if damping_scale is None:
            damping_scale = -1.0
        else:
            warn(
                "`damping_scale` is deprecated, use `mass_density` instead. This argument will be removed in a future version.",
                DeprecationWarning,
                stacklevel=_user_stacklevel()
            )
        if omega < 0.0:
            raise ValueError("Omega should be positive to search for unstable modes (positive growth rates)")
        if not numpy.isfinite(omega):
            raise ValueError("Omega must be finite")
        if flux_constraint is None:
            flux_constraint = mass_density is not None
        if mass_density is None:
            rho_prof = numpy.zeros((1,2),dtype=numpy.float64)
            nrho = 0
        else:
            if numpy.ndim(mass_density) == 0:
                rho_prof = numpy.array([[0.0, mass_density], [1.0, mass_density]],dtype=numpy.float64)
            else:
                rho_prof = numpy.ascontiguousarray(mass_density,dtype=numpy.float64)
                if (rho_prof.ndim != 2) or (rho_prof.shape[1] != 2) or (rho_prof.shape[0] < 2):
                    raise ValueError("Mass density profile must have shape [n,2] with n >= 2")
            if not numpy.all(numpy.isfinite(rho_prof)):
                raise ValueError("Mass density values (and profile locations) must be finite")
            if numpy.any(numpy.diff(rho_prof[:,0]) <= 0.0):
                raise ValueError("Normalized flux values of the mass density profile must be increasing")
            if (rho_prof[0,0] < 0.0) or (rho_prof[-1,0] > 1.0):
                raise ValueError("Normalized flux values of the mass density profile must be in [0,1]")
            if self.psi_convention == 1: # Solver uses 0 on axis and 1 at the LCFS
                rho_prof = numpy.ascontiguousarray(numpy.column_stack((1.0-rho_prof[::-1,0],rho_prof[::-1,1])))
            if numpy.any(rho_prof[:,1] < 0.0) or (rho_prof[:,1].max() <= 0.0):
                raise ValueError("Mass density must be non-negative and positive somewhere")
            if not (numpy.isfinite(grad_floor) and (grad_floor > 0.0)):
                raise ValueError("grad_floor must be positive and finite")
            nrho = rho_prof.shape[0]
            if numpy.ndim(mass_density) > 0:
                warn("Plasma inertia with a density profile is experimental, use with care. As a reminder, the present "
                     "inertia implementation is not meant to provide accurate growth rates. Its purpose is to limit growth "
                     "rates, so that modes are not lost when they become ideal-wall unstable.", stacklevel=_user_stacklevel())
        eig_vals = numpy.zeros((nmodes,2),dtype=numpy.float64)
        eig_vecs = numpy.zeros((nmodes,self._tMaker.np),dtype=numpy.float64)
        damp_coeff = abs(omega)*damping_scale
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_eig_td(self._equil_ptr,c_double(omega),c_int(nmodes),eig_vals,eig_vecs,c_bool(include_bounds),c_double(damp_coeff),
                         c_int(nrho),rho_prof,c_double(grad_floor),c_bool(flux_constraint),pm,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        _warn_unconverged_modes(numpy.count_nonzero(eig_vals[:,0] < -1.E98),nmodes)
        if mass_density is None:
            return eig_vals[:,0], eig_vecs
        return eig_vals[:,0] + 1j*eig_vals[:,1], eig_vecs

    def save_eqdsk(self,filename,nr=65,nz=65,rbounds=None,zbounds=None,run_info='',lcfs_pad=0.01,rcentr=None,truncate_eq=True,limiter_file='',lcfs_pressure=0.0, cocos=7, ip_sign=1, keep=None):
        r'''! Save current equilibrium to gEQDSK format

        @param filename Filename to save equilibrium to
        @param nr Number of radial sampling points
        @param nz Number of vertical sampling points
        @param rbounds Extents of grid in R
        @param zbounds Extents of grid in Z
        @param run_info Run information for gEQDSK file (maximum of 40 characters)
        @param lcfs_pad Padding in normalized flux at LCFS
        @param rcentr `RCENTR` value for gEQDSK file (if `None`, geometric axis is used)
        @param truncate_eq Truncate equilibrium at `lcfs_pad`, if `False` \f$ q(\hat{\psi} > 1-pad) = q(1-pad) \f$
        @param limiter_file File containing limiter contour to use instead of TokaMaker limiter
        @param lcfs_pressure Plasma pressure on the LCFS (zero by default)
        @param cocos COCOS index of the file (1-8 or 11-18; default 7, TokaMaker's native convention). The native
                     writer writes COCOS 7; any other index is converted from it in Python
                     (`cocos.convert_geqdsk`)
        @param ip_sign +1 (default), or -1 to write the mirror state with the plasma current reversed
                       (`cocos.reverse_ip`, applied before the conversion), since the solver requires
                       \f$I_p > 0\f$
        @param keep Conversion rule when \f$\phi\f$ changes direction (`cocos.transform_factors`): `"lab"`
                    keeps the physical directions of \f$I_p\f$ and \f$B_0\f$, `"numeric_signs"` keeps their
                    numerical signs. `None` (default) means `"lab"`, except for `cocos=2` with `ip_sign=+1`,
                    which keeps the earlier output of this option (\f$\psi\f$, \f$P'\f$ and \f$FF'\f$
                    negated; \f$F\f$, \f$B_0\f$, \f$I_p\f$ and \f$q\f$ kept), identical to
                    `keep="numeric_signs"`
        '''
        fortran_cocos, convert_keep = _writer_plan(cocos, ip_sign, keep)
        cfilename = self._oft_env.path2c(filename)
        lim_filename = self._oft_env.path2c(limiter_file)
        if len(run_info) > 40:
            raise ValueError('"run_info" cannot be longer than 40 characters')
        crun_info = self._oft_env.path2c(run_info)
        if rbounds is None:
            rbounds = numpy.r_[self._tMaker.lim_contour[:,0].min(), self._tMaker.lim_contour[:,0].max()]
            dr = rbounds[1]-rbounds[0]
            rbounds += numpy.r_[-1.0,1.0]*dr*0.05
        if zbounds is None:
            zbounds = numpy.r_[self._tMaker.lim_contour[:,1].min(), self._tMaker.lim_contour[:,1].max()]
            dr = zbounds[1]-zbounds[0]
            zbounds += numpy.r_[-1.0,1.0]*dr*0.05
        if rcentr is None:
            rcentr = -1.0
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_save_eqdsk(self._equil_ptr,cfilename,c_int(nr),c_int(nz),rbounds,zbounds,crun_info,c_double(lcfs_pad),c_double(rcentr),c_bool(truncate_eq),lim_filename,lcfs_pressure,fortran_cocos,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        if convert_keep is not None:
            _rewrite_native_geqdsk(filename,int(cocos),ip_sign,convert_keep)

    def save_ifile(self,filename,npsi=129,ntheta=257,lcfs_pad=0.01,lcfs_pressure=0.0,pack_lcfs=True,single_precision=False,profile_derivs=False,psi_bounds=False,axis_pack=0.0,
                   theta_sampling='uniform',psi_nodes=None,adaptive_weight=0.5):
        r'''! Save current equilibrium to iFile format

        @param filename Filename to save equilibrium to
        @param npsi Number of radial sampling points
        @param ntheta Number of poloidal sampling points
        @param lcfs_pad Padding in normalized flux at LCFS
        @param lcfs_pressure Plasma pressure on the LCFS (zero by default)
        @param pack_lcfs Pack toward LCFS with quadraturic sampling?
        @param single_precision Save single precision file? (default: double precision)
        @param profile_derivs Append \f$FF'\f$ and \f$P'\f$ records after Z? (extends the i-file format)
        @param psi_bounds Append the unpadded \f$[\psi_{axis}, \psi_{LCFS}]\f$ record last? (extends the i-file format)
        @param axis_pack Normalized flux of the innermost surface, with the spacing growing by about 1.5 per surface away from
        the axis (\f$\le 0\f$: off); this uses about \f$\log_{1.5}(f_1/\mathrm{axis\_pack})\f$ of the `npsi` surfaces, with
        \f$f_1 = 2/(n_\psi-1)\f$ if `pack_lcfs` and \f$1/(n_\psi-1)\f$ otherwise
        @param theta_sampling Poloidal sampling of each surface: `'uniform'` (default: uniform polar angle about the magnetic
        axis, as in earlier versions) or `'adaptive'` (point density per unit arc length of the outermost surface
        \f$\propto 1/L + c\,(|\kappa| + |d\ln|\nabla\psi|/dl|)/(\Theta + \Lambda)\f$, i.e. arc length equidistributed together
        with the turning angle of the surface, \f$\Theta = \oint|\kappa|dl\f$, and the variation of \f$\ln|\nabla\psi|\f$,
        \f$\Lambda = \oint|d\ln|\nabla\psi||\f$, the two quantities the integrand of \f$q\f$ varies with; near an X-point this
        grades the points like \f$\delta\sinh u\f$ about the point closest to it, \f$\delta\f$ the distance of the surface from
        the X-point; the polar angles found on the outermost surface, the one closest to any X-point, are used on every
        surface, so lines of constant poloidal index stay rays from the axis and vary smoothly from surface to surface, which
        codes that fit a spline in (\f$\psi\f$, label) across surfaces need (e.g. GPEC's bicubic spline; angles chosen
        surface by surface spoil it and are not offered). It needs no X-point or shape information, so it applies unchanged
        to diverted, double-null and limited plasmas). Points lie on their flux surfaces in both modes and the first point stays at
        \f$\theta=0\f$ (outboard midplane). `'adaptive'` needs the contour surface method and a solved equilibrium (it has no
        field-line tracer path; an error is raised otherwise). For codes that integrate along the file's poloidal label (e.g.
        GPEC), `ntheta` \f$\approx\f$ 513 with `'adaptive'` resolves \f$q\f$ near the separatrix that uniform angles need
        \f$\gtrsim\f$ 2049 points for. On a DIII-D-like equilibrium the relative error of \f$q\f$ computed from the file's points at
        normalized flux 0.9999 with `'adaptive'` levels off near \f$10^{-6}\f$ from `ntheta` \f$\approx\f$ 257 instead of
        falling further (cause not yet understood)
        @param psi_nodes Explicit radial nodes in normalized flux (0 at the axis, first node 0, strictly increasing, last node
        \f$< 1\f$; keep a small pad below 1, as for `lcfs_pad`). Overrides `npsi`, `lcfs_pad`, `pack_lcfs` and `axis_pack`;
        see @ref OpenFUSIONToolkit.TokaMaker.util.ifile_psi_nodes_geometric "ifile_psi_nodes_geometric" for nodes geometric in
        \f$1-\hat\psi\f$ toward the LCFS
        @param adaptive_weight Adaptive sampling only: weight \f$c \ge 0\f$ of the shape terms (default 0.5). A share
        \f$c/(1+c)\f$ of the points follows the turning angle and \f$\ln|\nabla\psi|\f$, so the spacing along smooth parts of a
        surface is at most \f$1+c\f$ times that of uniform arc length (1.5 for the default). Safeguards for extreme settings
        (reference surface within \f$\sim 10^{-6}\f$ of the separatrix in normalized flux, large \f$c\f$): no polar-angle spacing
        is smaller than 0.005 of the uniform spacing, and \f$|\nabla\psi|\f$ is floored at \f$10^{-6}\f$ of its surface mean;
        neither binds in normal use (smallest spacing 0.04 of uniform for the default \f$c\f$ with the last node at 0.9999)
        '''
        theta_modes = {'uniform': 0, 'adaptive': 1}
        if theta_sampling not in theta_modes:
            raise ValueError("theta_sampling must be 'uniform' or 'adaptive' (got {0!r})".format(theta_sampling))
        if psi_nodes is None:
            nodes = numpy.zeros((1,), dtype=numpy.float64)
            npsi_nodes = 0
        else:
            nodes = numpy.ascontiguousarray(psi_nodes, dtype=numpy.float64)
            if nodes.ndim != 1 or nodes.shape[0] < 3:
                raise ValueError("psi_nodes must be a 1D array of at least 3 values")
            if nodes[0] != 0.0:
                raise ValueError("psi_nodes[0] must be 0 (the magnetic axis)")
            if not numpy.all(numpy.diff(nodes) > 0.0):
                raise ValueError("psi_nodes must be strictly increasing")
            if not nodes[-1] < 1.0:
                raise ValueError("psi_nodes must end inside the LCFS (last node < 1)")
            npsi_nodes = nodes.shape[0]
        cfilename = self._oft_env.path2c(filename)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_save_ifile(self._equil_ptr,cfilename,npsi,ntheta,lcfs_pad,lcfs_pressure,pack_lcfs,single_precision,profile_derivs,psi_bounds,axis_pack,
                             theta_modes[theta_sampling],adaptive_weight,npsi_nodes,nodes,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)

    def save_mug(self,filename):
        r'''! Save current equilibrium to MUG transfer format

        @param filename Filename to save equilibrium to
        '''
        cfilename = self._oft_env.path2c(filename)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_save_mug(self._equil_ptr,cfilename,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)

    def save_TokaMaker(self,filename):
        r'''! Save current equilibrium to an HDF5 file for later use with TokaMaker

        @param filename Filename to save equilibrium to
        '''
        cfilename = self._oft_env.path2c(filename)
        error_string = self._oft_env.get_c_errorbuff()
        tokamaker_save_tokamaker(self._equil_ptr,cfilename,error_string)
        if error_string.value != b'':
            raise Exception(error_string.value)
        if self._boot_inputs is not None:
            _save_boot_inputs(filename, self._boot_inputs)