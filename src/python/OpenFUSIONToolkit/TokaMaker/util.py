#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
'''! General utility and supporting functions for TokaMaker

@authors Chris Hansen
@date April 2024
@ingroup doxy_oft_python
'''
import re
import struct
import numpy
from collections import OrderedDict
from warnings import warn
from .._interface import *
from ..util import read_fortran_namelist

## @cond
tokamaker_eval_green = ctypes_subroutine(oftpy_lib.tokamaker_eval_green,
    [c_int, ctypes_numpy_array(float64,1), ctypes_numpy_array(float64,1), c_double, c_double, ctypes_numpy_array(float64,1)])
## @endcond


def create_isoflux(npts, r0, z0, a, kappa, delta, kappaL=None, deltaL=None):
    r'''! Create isoflux points using simple analytic form

    @param npts Number of points to sample (evenly spaced in \f$\theta\f$)
    @param r0 Major radial position for magnetic axis
    @param z0 Vertical position for magnetic axis
    @param a Minor radius
    @param kappa Elongation (upper only if kappaL is set)
    @param delta Triangularity (upper only if deltaL is set)
    @param kappaL Lower elongation (default: kappa)
    @param deltaL Lower triangularity (default: delta)
    @result Point list [npts,2]
    '''
    kappaU = kappa
    deltaU = delta
    if kappaL is None:
        kappaL = kappaU
    if deltaL is None:
        deltaL = deltaU
    x0 = numpy.r_[r0, z0]
    isoflux_pts = numpy.zeros((npts,2))
    for i in range(npts):
        theta = i*2.0*numpy.pi/npts
        delta = ((deltaU + deltaL) + (deltaU - deltaL)*numpy.sin(theta))/2
        kappa = ((kappaU + kappaL) + (kappaU - kappaL)*numpy.sin(theta))/2
        isoflux_pts[i,:] = x0 + a*numpy.r_[numpy.cos(theta+numpy.arcsin(delta)*numpy.sin(theta)),kappa*numpy.sin(theta)]
    return isoflux_pts


def xpoints_from_moments(r0, z0, a, kappa_upper, delta_upper,
                         kappa_lower=None, delta_lower=None):
    r'''! Compute X-point locations from Miller shaping moments

    Upper: \f$(r_0 - a\,\delta_U,\; z_0 + a\,\kappa_U)\f$.
    Lower: \f$(r_0 - a\,\delta_L,\; z_0 - a\,\kappa_L)\f$.

    @param r0 Major radial position for magnetic axis
    @param z0 Vertical position for magnetic axis
    @param a Minor radius
    @param kappa_upper Upper elongation
    @param delta_upper Upper triangularity
    @param kappa_lower Lower elongation (default: kappa_upper)
    @param delta_lower Lower triangularity (default: delta_upper)
    @result X-point array, shape (2, 2): [[R_upper, Z_upper], [R_lower, Z_lower]]
    '''
    if kappa_lower is None:
        kappa_lower = kappa_upper
    if delta_lower is None:
        delta_lower = delta_upper
    return numpy.array([
        [r0 - a * delta_upper, z0 + a * kappa_upper],
        [r0 - a * delta_lower, z0 - a * kappa_lower],
    ])


def _intor_arc(r0, z0_arc, a, kappa_eff, theta_x, r_x, zeta, n, endpoint=False, sign=1):
    r'''! Generate one half of the INTOR outer arc

    Arc spans \f$\theta\f$ from 0 (outboard midplane) to
    \f$\mathrm{sign}\cdot\theta_x\f$ (X-point).
    sign=+1 gives the upper half (Z > z0_arc); sign=-1 gives the lower half.
    delta_eff is solved so the arc passes exactly through r_x at theta_x.

    @param r0 Major radial position for magnetic axis
    @param z0_arc Vertical center for this arc half (typically the magnetic axis Z)
    @param a Minor radius
    @param kappa_eff Elongation for this half
    @param theta_x Poloidal angle at the X-point
    @param r_x R coordinate of the X-point
    @param zeta INTOR squareness parameter
    @param n Number of points to generate
    @param endpoint Whether to include the final endpoint (default: False)
    @param sign +1 for upper half, -1 for lower half (default: +1)
    @result r, z arrays for the arc segment
    '''
    arccos_val = numpy.arccos(numpy.clip((r_x - r0) / a, -1.0, 1.0))
    delta_eff = (arccos_val - theta_x + zeta * numpy.sin(2 * theta_x)) / max(numpy.sin(theta_x), 1e-8)
    theta = sign * numpy.linspace(0.0, theta_x, n, endpoint=endpoint)
    r = r0 + a * numpy.cos(theta + delta_eff * numpy.sin(theta) - zeta * numpy.sin(2 * theta))
    z = z0_arc + a * kappa_eff * numpy.sin(theta + zeta * numpy.sin(2 * theta))
    return r, z


def _inner_arc(r_x, z_x, r_inner_mid, z_inner_mid, zeta, n):
    r'''! Generate an inverted-INTOR inner arc from X-point to inner midplane

    Uses \f$R(\alpha) = r_x - a_\mathrm{in}\cos(\alpha - \zeta\sin 2\alpha)\f$,
    \f$Z(\alpha) = z_\mathrm{mid} + a_\mathrm{in}\kappa_\mathrm{in}\sin(\alpha + \zeta\sin 2\alpha)\f$
    with \f$\alpha\f$ from \f$\pi/2\f$ (X-point) to 0 (midplane, excluded).
    The tangent is vertical at the midplane, so joining upper and lower halves is kink-free.

    @param r_x R coordinate of the X-point
    @param z_x Z coordinate of the X-point
    @param r_inner_mid R at the inner midplane
    @param z_inner_mid Z at the inner midplane
    @param zeta INTOR squareness parameter
    @param n Number of points (midplane endpoint excluded)
    @result r, z arrays for the arc segment
    '''
    a_in = max(r_x - r_inner_mid, 1e-10)
    kappa_in = (z_x - z_inner_mid) / a_in
    alpha = numpy.linspace(numpy.pi / 2, 0.0, n, endpoint=False)
    r = r_x - a_in * numpy.cos(alpha - zeta * numpy.sin(2 * alpha))
    z = z_inner_mid + a_in * kappa_in * numpy.sin(alpha + zeta * numpy.sin(2 * alpha))
    return r, z


def create_isoflux_xpts(npts, r0, z0, a, kappa_upper, delta_upper,
                        kappa_lower=None, delta_lower=None,
                        r_inner_mid=None,
                        zeta_outer_upper=0.0, zeta_outer_lower=0.0,
                        zeta_inner_upper=0.0, zeta_inner_lower=0.0):
    r'''! Create isoflux boundary points for single-null configurations with X-points

    Generates a closed boundary contour suitable for use with
    \ref OpenFUSIONToolkit.TokaMaker.TokaMaker.set_isoflux_constraints "set_isoflux_constraints()"
    and \ref OpenFUSIONToolkit.TokaMaker.TokaMaker.set_saddle_constraints "set_saddle_constraints()".
    The outer (low-field-side) arc uses the INTOR analytic formula centered on the magnetic
    axis; the inner arcs use an inverted-INTOR formula that gives a smooth vertical tangent
    at the inner midplane.  Supports non-up-down-symmetric equilibria via independent upper
    and lower shaping moments and squareness values.

    Use \ref xpoints_from_moments "xpoints_from_moments()" with the same kappa/delta
    arguments to obtain the matching saddle-constraint array.

    @param npts Total number of boundary points
    @param r0 Major radial position for magnetic axis
    @param z0 Vertical position for magnetic axis
    @param a Minor radius
    @param kappa_upper Upper elongation (sets X-point height and outer arc shape)
    @param delta_upper Upper triangularity
    @param kappa_lower Lower elongation (default: kappa_upper)
    @param delta_lower Lower triangularity (default: delta_upper)
    @param r_inner_mid R at the inner midplane (default: r0 - a)
    @param zeta_outer_upper INTOR squareness of the upper outer corner (default: 0)
    @param zeta_outer_lower INTOR squareness of the lower outer corner (default: 0)
    @param zeta_inner_upper INTOR squareness of the upper inner corner (default: 0)
    @param zeta_inner_lower INTOR squareness of the lower inner corner (default: 0)
    @result Point list [npts, 2]
    '''
    if npts < 3:
        raise ValueError("\"npts\" must be at least 3")
    kU = float(kappa_upper)
    dU = float(delta_upper)
    kL = float(kappa_lower) if kappa_lower is not None else kU
    dL = float(delta_lower) if delta_lower is not None else dU
    zou = float(zeta_outer_upper)
    zol = float(zeta_outer_lower)
    ziu = float(zeta_inner_upper)
    zil = float(zeta_inner_lower)

    r_xu = r0 - a * dU
    z_xu = z0 + a * kU
    r_xl = r0 - a * dL
    z_xl = z0 - a * kL
    zsurf = (z_xu + z_xl) / 2.0

    if r_inner_mid is None:
        r_inner_mid = r0 - a

    # Outer arc: INTOR centered on z0; each half spans theta = pi/2 by the moment definition
    n_seed = max(8 * npts, 800)
    n_su = n_seed // 2
    n_sl = n_seed - n_su

    r_seed_u, z_seed_u = _intor_arc(r0, z0, a, kU, numpy.pi / 2, r_xu, zou, n_su, endpoint=True, sign=+1)
    r_seed_l, z_seed_l = _intor_arc(r0, z0, a, kL, numpy.pi / 2, r_xl, zol, n_sl, endpoint=True, sign=-1)

    r_arc = numpy.concatenate([r_seed_l[::-1], r_seed_u[1:]])
    z_arc = numpy.concatenate([z_seed_l[::-1], z_seed_u[1:]])
    r_arc[0],  z_arc[0]  = r_xl, z_xl
    r_arc[-1], z_arc[-1] = r_xu, z_xu

    outer_segs = numpy.hypot(numpy.diff(r_arc), numpy.diff(z_arc))
    outer_len  = float(outer_segs.sum())

    # Estimate inner arc lengths for proportional point allocation
    n_est = 400
    r_ui_e, z_ui_e = _inner_arc(r_xu, z_xu, r_inner_mid, zsurf, ziu, n_est)
    r_li_e, z_li_e = _inner_arc(r_xl, z_xl, r_inner_mid, zsurf, zil, n_est)
    len_ui = float(numpy.sum(numpy.hypot(numpy.diff(r_ui_e), numpy.diff(z_ui_e))))
    len_li = float(numpy.sum(numpy.hypot(numpy.diff(r_li_e), numpy.diff(z_li_e))))
    inner_len = len_ui + len_li

    n_outer   = max(2, round(npts * outer_len / (outer_len + inner_len)))
    n_inner   = npts - n_outer
    n_inner_u = max(1, round(n_inner * len_ui / inner_len))
    n_inner_l = n_inner - n_inner_u

    # Resample outer arc; upper X-point is the last point
    outer_cum = numpy.concatenate([[0.0], numpy.cumsum(outer_segs)])
    t_sample  = numpy.linspace(0.0, outer_cum[-1], n_outer, endpoint=True)
    r_outer   = numpy.interp(t_sample, outer_cum, r_arc)
    z_outer   = numpy.interp(t_sample, outer_cum, z_arc)
    r_outer[-1], z_outer[-1] = r_xu, z_xu

    # Upper inner arc: X-point -> midplane (skip X-point, already last in outer arc)
    r_iu, z_iu = _inner_arc(r_xu, z_xu, r_inner_mid, zsurf, ziu, n_inner_u + 1)
    r_iu, z_iu = r_iu[1:], z_iu[1:]

    # Lower inner arc: midplane -> X-point (reversed; drop the final X-point,
    # which is already the first point of the outer arc, to avoid a duplicate)
    r_il_raw, z_il_raw = _inner_arc(r_xl, z_xl, r_inner_mid, zsurf, zil, n_inner_l + 1)
    r_il = r_il_raw[::-1][:-1]
    z_il = z_il_raw[::-1][:-1]

    return numpy.column_stack([numpy.concatenate([r_outer, r_iu, r_il]),
                               numpy.concatenate([z_outer, z_iu, z_il])])


def create_spline_flux_fun(npts,x,y,axis_bc=(1,0.0),edge_bc=(1,0.0),normalize=True):
    r'''! Build cubic spline flux function

    @param npts Number of points for definition
    @param x Location of spline "knots" in normalized flux
    @param y Value of flux function at spline "knots"
    @param axis_bc [SciPy BC specification](https://docs.scipy.org/doc/scipy/reference/generated/scipy.interpolate.CubicSpline.html) on axis (\f$ \hat{\psi} = 0 \f$)
    @param edge_bc [SciPy BC specification](https://docs.scipy.org/doc/scipy/reference/generated/scipy.interpolate.CubicSpline.html) on LCFS (\f$ \hat{\psi} = 1 \f$)
    @param normalize Scale the profile to 1 on axis (to a maximum absolute value of 1 if the axis value is zero, ie. below 1e-8 of the maximum absolute value; unlike the axis case, this keeps the sign of the input profile)
    @result Flux function definition dictionary
    '''
    from scipy.interpolate import CubicSpline
    prof = CubicSpline(x,y,bc_type=[axis_bc,edge_bc])
    x_sample = numpy.linspace(0.0,1.0,npts)
    prof = {
        'type': 'linterp',
        'x': x_sample,
        'y': prof(x_sample)
    }
    if normalize:
        y_max = numpy.max(numpy.abs(prof['y']))
        if abs(prof['y'][0]) > 1.e-8*y_max:
            prof['y'] /= prof['y'][0]
        elif y_max > 0.0:
            prof['y'] /= y_max
        else:
            warn("Spline flux function is zero everywhere, profile was not normalized", RuntimeWarning, stacklevel=2)
    return prof



def create_power_flux_fun(npts,alpha,gamma):
    r'''! Build power law flux function of the form \f$ (1-\hat{\psi}^{\alpha})^{\gamma} \f$

    @param npts Number of points for definition
    @param alpha Inner exponent
    @param gamma Outer exponent
    @result Flux function definition dictionary
    '''
    psi_pts = numpy.linspace(0.0,1.0,npts)
    return {
        'type': 'linterp',
        'x': psi_pts,
        'y': numpy.power(1.0-numpy.power(psi_pts,alpha),gamma)
    }


def read_eqdsk(filename):
    '''! Read gEQDSK file

    @param filename Path to gEQDSK file
    @result Dictionary containing gEQDSK information
    '''
    def read_1d(fid, n):
        j = 0
        output = numpy.zeros((n,))
        for i in range(n):
            if j == 0:
                line = fid.readline()
            output[i] = line[j:j+16]
            j += 16
            if j == 16*5:
                j = 0
        return output

    def read_2d(fid, n, m):
        j = 0
        output = numpy.zeros((n, m))
        for k in range(n):
            for i in range(m):
                if j == 0:
                    line = fid.readline()
                output[k, i] = line[j:j+16]
                j += 16
                if j == 16*5:
                    j = 0
        return output
    # Read-in data
    eqdsk_obj = {}
    with open(filename, 'r') as fid:
        # Get sizes
        line = fid.readline()
        eqdsk_obj['case'] = line[:48]
        split_line = line[48:].split()
        eqdsk_obj['nr'] = int(split_line[-2])
        eqdsk_obj['nz'] = int(split_line[-1])
        # Read header content
        line_keys = [['rdim',  'zdim',  'rcentr',  'rleft',  'zmid'],
                     ['raxis', 'zaxis', 'psimag', 'psibry', 'bcentr'],
                     ['ip',    'skip',  'skip',   'skip',   'skip'],
                     ['skip',  'skip',  'skip',   'skip',   'skip']]
        for i in range(4):
            line = fid.readline()
            for j in range(5):
                if line_keys[i][j] == 'skip':
                    continue
                line_seg = line[j*16:(j+1)*16]
                eqdsk_obj[line_keys[i][j]] = float(line_seg)
        # Read flux profiles
        keys = ['fpol', 'pres', 'ffprim', 'pprime']
        for key in keys:
            eqdsk_obj[key] = read_1d(fid, eqdsk_obj['nr'])
        # Read PSI grid
        eqdsk_obj['psirz'] = read_2d(fid, eqdsk_obj['nz'],
                                        eqdsk_obj['nr'])
        # Read q-profile
        eqdsk_obj['qpsi'] = read_1d(fid, eqdsk_obj['nr'])
        # Read limiter count
        line = fid.readline()
        eqdsk_obj['nbbs'] = int(line.split()[0])
        eqdsk_obj['nlim'] = int(line.split()[1])
        # Read outer flux surface
        eqdsk_obj['rzout'] = read_2d(fid, eqdsk_obj['nbbs'], 2)
        # Read limiting corners
        eqdsk_obj['rzlim'] = read_2d(fid, eqdsk_obj['nlim'], 2)
    return eqdsk_obj


def ifile_psi_nodes_geometric(npsi,psi_break=0.9,pad=1.E-4,ncore=None):
    r'''! Radial nodes for `save_ifile(psi_nodes=...)`: linear in normalized flux \f$\hat\psi\f$ from the axis to `psi_break`,
    then geometric in \f$1-\hat\psi\f$ from \f$1-\f$`psi_break` down to `pad`

    Near the LCFS the flux surfaces of a diverted plasma pass the X-point at a distance \f$\propto\sqrt{1-\hat\psi}\f$, so
    surface quantities change on a scale that shrinks with \f$1-\hat\psi\f$; nodes geometric in \f$1-\hat\psi\f$ give the
    same number of surfaces per decade of \f$1-\hat\psi\f$ (the default quadratic packing of `save_ifile` gives a number
    per decade that falls like \f$\sqrt{1-\hat\psi}\f$). In a GPEC test on four diverted equilibria (ideal-wall
    \f$n=1\f$ energy, `theta_sampling='adaptive'`, GPEC truncating at \f$\hat\psi = 0.9999\f$), 513 nodes from this
    function with its defaults did the work of 1025 nodes of the default quadratic packing (same energy within the
    scatter of the comparison; 513 quadratic nodes were clearly worse on one case).

    @param npsi Total number of nodes (axis and last node included), at least 4
    @param psi_break Normalized flux where the linear core part ends and the geometric part starts, in (0, 1)
    @param pad Distance \f$1-\hat\psi\f$ of the last node from the LCFS, in (0, 1-`psi_break`)
    @param ncore Number of nodes of the linear part including the axis and `psi_break` (default: chosen so that the first
    geometric step matches the linear spacing as closely as possible)
    @result Nodes in normalized flux (first 0, strictly increasing, last \f$1-\f$`pad`)
    '''
    if npsi < 4:
        raise ValueError("npsi must be at least 4")
    if not (0.0 < psi_break < 1.0):
        raise ValueError("psi_break must be in (0, 1)")
    if not (0.0 < pad < 1.0-psi_break):
        raise ValueError("pad must be in (0, 1-psi_break)")
    d0 = 1.0-psi_break
    def nodes(nc):
        ng = npsi-nc  # geometric steps after psi_break
        return numpy.concatenate((numpy.linspace(0.0,psi_break,nc),1.0-d0*(pad/d0)**(numpy.arange(1,ng+1)/ng)))
    if ncore is None:
        best = None
        for nc in range(2,npsi-1):
            x = nodes(nc)
            mismatch = abs(numpy.log((x[nc]-x[nc-1])/(x[nc-1]-x[nc-2])))
            if (best is None) or (mismatch < best[0]):
                best = (mismatch,nc)
        ncore = best[1]
    if not (2 <= ncore <= npsi-2):
        raise ValueError("ncore must be in [2, npsi-2]")
    return nodes(ncore)


def read_ifile(filename):
    r'''! Read i-file inverse equilibrium file

    @param filename Path to file
    @result Dictionary containing i-file information (when present: `ffp`, `pp` for \f$FF'\f$, \f$P'\f$;
    `psi_bounds` for the unpadded \f$[\psi_{axis}, \psi_{LCFS}]\f$)
    '''
    def read_array(content,offset,var_type,count):
        if var_type in ("i", "f"):
            var_size = 4
        elif var_type in ("l", "d"):
            var_size = 8
        else:
            raise ValueError("Invalid variable type")
        array_size = var_size*count
        #
        head_val = struct.unpack_from("i",content,offset=offset)
        if head_val[0] != array_size:
            raise ValueError("Dataframe size does not match array size")
        offset += 4
        body_val = struct.unpack_from("="+var_type*count,content,offset=offset)
        offset += array_size
        tail_val = struct.unpack_from("i",content,offset=offset)
        if head_val[0] != tail_val[0]:
            raise ValueError("Head and tail values disagree")
        offset += 4
        return numpy.array(body_val), offset
    #
    with open(filename, 'rb') as handle:
        content = handle.read()
    out_dict = {}
    offset = 0
    sizes, offset = read_array(content,offset,"i",2)
    out_dict["npsi"] = sizes[0]
    out_dict["ntheta"] = sizes[1]
    var_type = "d"
    try:
        out_dict["psi"], offset = read_array(content,offset,var_type,sizes[0])
    except ValueError:
        try:
            var_type = "f"
            out_dict["psi"], offset = read_array(content,offset,var_type,sizes[0])
        except ValueError:
            raise ValueError("Unable to determine float point datatype")
    out_dict["f"], offset = read_array(content,offset,var_type,sizes[0])
    out_dict["p"], offset = read_array(content,offset,var_type,sizes[0])
    out_dict["q"], offset = read_array(content,offset,var_type,sizes[0])
    R, offset = read_array(content,offset,var_type,sizes[0]*sizes[1])
    Z, offset = read_array(content,offset,var_type,sizes[0]*sizes[1])
    out_dict["R"] = R.reshape(sizes)
    out_dict["Z"] = Z.reshape(sizes)
    # Optional records in writer order: FF', P' (npsi each), then psi bounds (2); later records are ignored
    var_size = 4 if var_type == "f" else 8
    def next_count(offset):
        if offset >= len(content):
            return 0
        return struct.unpack_from("i",content,offset=offset)[0]//var_size
    if next_count(offset) == sizes[0] and next_count(offset+var_size*sizes[0]+8) == sizes[0]:
        out_dict["ffp"], offset = read_array(content,offset,var_type,sizes[0])
        out_dict["pp"], offset = read_array(content,offset,var_type,sizes[0])
    if next_count(offset) == 2:
        out_dict["psi_bounds"], offset = read_array(content,offset,var_type,2)
    return out_dict


def eval_green(x,xc):
        r'''! Evaluate Green's function for a toroidal filament

        @param x Observation point [2]
        @param xc Coil location [:,2]
        @result \f$\psi(x)\f$ due to a coil with unit current [A] at xc
        '''
        n = x.shape[0]
        vals = numpy.zeros((n,),dtype=numpy.float64)
        r = x[:,0].copy()
        z = x[:,1].copy()
        tokamaker_eval_green(c_int(n),r,z,
            c_double(xc[0]),c_double(xc[1]),vals)
        return vals*mu0


def eval_poloidal_field(tMaker_obj,psi,pts):
    r'''! Evaluate poloidal flux and field of nodal flux vectors at arbitrary points

    Uses the finite-element interpolation of each vector, with \f$ B_R = -(\partial \psi / \partial Z) / R \f$ and
    \f$ B_Z = (\partial \psi / \partial R) / R \f$. Any flux can be evaluated, eg. that of a single coil, a wall mode or
    the plasma alone, not only that of the present equilibrium.

    @param tMaker_obj TokaMaker object
    @param psi Poloidal flux [np] or [nvec,np] (Wb/rad)
    @param pts Evaluation points [npts,2] (R, Z; m)
    @result \f$ \psi \f$ (Wb/rad), \f$ B_R \f$ (T), \f$ B_Z \f$ (T), each [npts] or [nvec,npts] (as `psi`)
    '''
    if tMaker_obj.settings.mirror_mode:
        raise ValueError('Mirror mode not supported')
    psi = numpy.asarray(psi,dtype=numpy.float64)
    psi_vecs = numpy.atleast_2d(psi)
    pts = numpy.atleast_2d(numpy.asarray(pts,dtype=numpy.float64))
    psi_out = numpy.zeros((psi_vecs.shape[0],pts.shape[0]))
    br_out = numpy.zeros((psi_vecs.shape[0],pts.shape[0]))
    bz_out = numpy.zeros((psi_vecs.shape[0],pts.shape[0]))
    for i, psi_vec in enumerate(psi_vecs):
        psi_vec = numpy.ascontiguousarray(psi_vec)
        psi_out[i,:] = tMaker_obj.get_field_eval('eval',values=psi_vec).eval(pts)[:,0]
        grad = tMaker_obj.get_field_eval('grad',values=psi_vec).eval(pts)
        br_out[i,:] = -grad[:,1]/pts[:,0]
        bz_out[i,:] = grad[:,0]/pts[:,0]
    if psi.ndim == 1:
        return psi_out[0], br_out[0], bz_out[0]
    return psi_out, br_out, bz_out


def compute_forces_components(tMaker_obj,psi,cell_centered=False):
    r'''! Compute terms needed for evaluating forces in passively conducting regions

    @param tMaker_obj TokaMaker equilibrium object
    @param psi \f$ \psi \f$ corresponding to desired currents
    @param cell_centered Evaluate at cell centers instead of node points?
    @result J_cond, B_cond, mask, R
    '''
    # Get conductor currents at cell centers
    mask, J_cond = tMaker_obj.get_conductor_currents(psi,cell_centered=cell_centered)

    # Find points inside conducting regions
    pt_mask = numpy.zeros((tMaker_obj.r.shape[0],), dtype=numpy.int32)
    pt_mask[tMaker_obj.lc[mask,:]] = 1

    # Set psi and evaluate B-field in conducting regions
    psi_save = tMaker_obj.get_psi(normalized=False)
    tMaker_obj.set_psi(psi)
    field_eval = tMaker_obj.get_field_eval('B')
    B_cond = numpy.zeros((tMaker_obj.r.shape[0],3))
    B_cond[pt_mask==1,:] = field_eval.eval(tMaker_obj.r[pt_mask==1,:2])
    tMaker_obj.set_psi(psi_save) # Reset psi

    if cell_centered:
        # Convert to cell centered
        Bv_cond = (B_cond[tMaker_obj.lc[:,0],:] + B_cond[tMaker_obj.lc[:,1],:] + B_cond[tMaker_obj.lc[:,2],:])/3.0
        rcc = (tMaker_obj.r[tMaker_obj.lc[:,0],:] + tMaker_obj.r[tMaker_obj.lc[:,1],:] + tMaker_obj.r[tMaker_obj.lc[:,2],:])/3.0
        return J_cond, Bv_cond, mask, rcc
    else:
        return J_cond, B_cond, mask, tMaker_obj.r


def _upper_keys(raw):
    r'''! View of a namelist dictionary keyed by upper-case names (Fortran names are case-insensitive)'''
    return {key.upper(): value for key, value in raw.items()}


def _finite_entries(raw, key, path):
    r'''! Numeric array of a namelist entry, refusing null (NaN) or other non-finite entries

    @param raw Namelist dictionary keyed by upper-case names
    @param key Name of the entry
    @param path File the entry was read from (for the error message)
    @result Array of the entry's values
    '''
    values = numpy.atleast_1d(numpy.asarray(raw[key], dtype=float))
    bad = numpy.flatnonzero(~numpy.isfinite(values))
    if bad.size > 0:
        raise ValueError("{0} in {1} has null or non-finite entries at positions {2} (1-based)".format(
            key, path, list(bad + 1)))
    return values


def _namelist_names(value):
    r'''! List of names from a namelist string array, as returned by `read_fortran_namelist`

    Single-quoted names may contain blanks; other names are separated by blanks.
    '''
    return [quoted.replace("''", "'") if quoted else bare
            for quoted, bare in re.findall(r"'((?:[^']|'')*)'|(\S+)", value)]


class WallModeCircuit:
    r'''! Lumped-circuit model of the passive conductors, built from their L/R eigenmodes

    The conductor current density is expanded in the slowest `nmodes` wall modes of
    @ref TokaMaker.TokaMaker.compute_wall_modes "compute_wall_modes",
    \f$ J_\phi = \sum_k x_k j_k \f$ with \f$ j_k = \psi_k / (\eta R \tau_k) \f$, where \f$ \psi_k \f$ is the
    poloidal flux of mode \f$ k \f$ and \f$ \tau_k \f$ its L/R time. Each mode is scaled to carry 1 A of
    absolute current (\f$ \int |j_k| dA = 1 \f$ A), so the amplitudes \f$ x_k \f$ are in amperes. The modes
    diagonalize the conductors' inductance and resistance, \f$ L_k = \tau_k R_k \f$, so the circuit equations
    are \f$ L_k \dot{x}_k + R_k x_k + \sum_c M_{kc} \dot{I}_c + \dot{\Phi}_k = 0 \f$, with \f$ I_c \f$ the
    coil-set currents and \f$ \Phi_k \f$ the flux linkage of any other source (eg. a plasma, from
    @ref linkage).

    Attributes:
     - `tau` L/R time constants [nmodes] (s, slowest first)
     - `psi` Poloidal flux of each mode at unit amplitude [nmodes,np] (Wb/rad)
     - `L`, `R` Self-inductance [nmodes] (H) and resistance [nmodes] (Ohm) of each mode
     - `coil_psi` Vacuum flux of unit current in each coil set [ncoils,np] (Wb/rad, by coil set id)
     - `M_coil` Mutual inductance between each mode and coil set [nmodes,ncoils] (H)
     - `J_cell` Cell-averaged current density of each mode at unit amplitude [nmodes,nc] (A/m^2)

    @note Requires a free-boundary model with an equilibrium (eg. from a vacuum solve), and no Vcoils, non-continuous
    conductors or mirror mode.
    Construction clears any eddy-current term set with `set_psi_dt`.
    '''
    def __init__(self,tMaker_obj,nmodes=40,pm=False):
        r'''! Compute the wall modes and their circuit parameters

        @param tMaker_obj TokaMaker object
        @param nmodes Number of modes
        @param pm Print eigenvalue solver statistics?
        '''
        if tMaker_obj.settings.mirror_mode:
            raise ValueError('Mirror mode not supported')
        self._gs = tMaker_obj
        eta_reg = {}
        for name, cond in tMaker_obj._cond_dict.items():
            if cond.get('eta',-1.0) > 0.0:
                if cond.get('noncontinuous',False):
                    raise ValueError('Non-continuous conductor "{0}" not supported'.format(name))
                eta_reg[cond['reg_id']] = cond['eta']
        if len(eta_reg) == 0:
            raise ValueError('No conducting regions')
        tau, psi = tMaker_obj.compute_wall_modes(nmodes,pm=pm)
        order = numpy.argsort(tau)[::-1]
        self.tau = tau[order]
        # Quadrature: 3 interior points on every conductor cell
        cells = numpy.flatnonzero(numpy.isin(tMaker_obj.reg,list(eta_reg)))
        verts = tMaker_obj.r[tMaker_obj.lc[cells],:2]
        area = tMaker_obj.get_cell_geometry()[0][cells]
        bary = numpy.array([[4.0,1.0,1.0],[1.0,4.0,1.0],[1.0,1.0,4.0]])/6.0
        self._pts = numpy.einsum('qv,cvd->cqd',bary,verts).reshape(-1,2)
        self._wts = numpy.repeat(area/3.0,3)
        eta = numpy.repeat([eta_reg[reg] for reg in tMaker_obj.reg[cells]],3)
        # Mode current densities at the quadrature points, scaled to 1 A of absolute current
        psi_q = numpy.array([self._eval(vec) for vec in psi[order]])
        self._j = psi_q/(eta*self._pts[:,0])[None,:]/self.tau[:,None]
        scale = 1.0/numpy.dot(numpy.abs(self._j),self._wts)
        self._j *= scale[:,None]
        self.psi = psi[order]*scale[:,None]
        self.R = 2.0*numpy.pi*numpy.dot(self._j**2,self._wts*eta*self._pts[:,0])
        self.L = self.tau*self.R
        self.J_cell = numpy.zeros((len(self.tau),tMaker_obj.nc))
        cell_current = (self._j*self._wts[None,:]).reshape(len(self.tau),len(cells),3).sum(axis=2)
        self.J_cell[:,cells] = cell_current/area[None,:]
        # Coil-set fluxes (vacuum solves with unit current in each set, without an eddy-current term) and
        # mode-coil mutual inductances
        tMaker_obj.set_psi_dt(numpy.zeros((tMaker_obj.np,)),-1.0)
        psi_save = tMaker_obj.get_psi(normalized=False)
        currents_save, _ = tMaker_obj.get_coil_currents()
        self.coil_psi = numpy.zeros((tMaker_obj.ncoils,tMaker_obj.np))
        for name, coil_set in tMaker_obj.coil_sets.items():
            tMaker_obj.set_coil_currents({name: 1.0})
            self.coil_psi[coil_set['id'],:] = tMaker_obj.vac_solve().get_psi(normalized=False)
        tMaker_obj.set_coil_currents(currents_save)
        tMaker_obj.set_psi(psi_save)
        self.M_coil = numpy.array([self.linkage(coil_psi) for coil_psi in self.coil_psi]).T

    def _eval(self,psi):
        return self._gs.get_field_eval('eval',values=numpy.ascontiguousarray(psi)).eval(self._pts)[:,0]

    def linkage(self,psi):
        r'''! Flux linkage of every mode with a poloidal flux, \f$ 2 \pi \int j_k \psi dA \f$

        @param psi Poloidal flux [np] (Wb/rad), eg. that of a plasma alone
        @result Flux linkage [nmodes] (Wb), the mutual inductance times the source current
        '''
        return 2.0*numpy.pi*numpy.dot(self._j,self._wts*self._eval(psi))

    def set_currents(self,x,dt=None):
        r'''! Hold the conductor currents at mode amplitudes `x` in subsequent TokaMaker solves

        Sets the eddy-current reference flux (@ref TokaMaker.TokaMaker.set_psi_dt "set_psi_dt") to
        \f$ \psi_0 = \sum_k x_k (1 + dt / \tau_k) \psi_k \f$: the implicit eddy-current step then drives
        exactly \f$ J_\phi = \sum_k x_k j_k \f$, plus the response to other flux in the conductors, which is
        of relative size \f$ \tau / dt \f$. Call `set_psi_dt` with `dt` <= 0 to remove.

        @param x Mode amplitudes [nmodes] (A)
        @param dt Time step of the eddy-current term (s; default \f$ 10^8 \sqrt{\tau_{max} \tau_{min}} \f$,
        long enough to suppress that response without losing precision)
        '''
        if dt is None:
            dt = 1.E8*numpy.sqrt(self.tau[0]*self.tau[-1])
        self._gs.set_psi_dt(numpy.dot(numpy.asarray(x)*(1.0+dt/self.tau),self.psi),dt)


def read_mhdin(path, e_coil_names=None, f_coil_names=None):
    r'''Read mhdin.dat file.

    Names are case-insensitive. Null or non-finite entries in the coil geometry or probe angles raise
    `ValueError`.

    @param path Path to file
    @param e_coil_names Names of E coils (hardcoded, generates indexed names if None)
    @param f_coil_names Names of F coils (hardcoded, generates indexed names if None)
    @result machine_dict Dictionary containing coil coordinates and turns, loop names, and probe names and angles.
    @result raw Dictionary containing all other data from mhdin.dat
    '''
    raw = read_fortran_namelist(path)
    nml = _upper_keys(raw)
    machine_dict = OrderedDict()

    # Expand later
    keys = ['MPNAM2', 'LPNAME']
    for key in keys:
        machine_dict[key] = _namelist_names(nml[key])

    e_coil_dict = OrderedDict()
    ecid = _finite_entries(nml, 'ECID', path)
    re_, ze, we, he = (_finite_entries(nml, key, path) for key in ('RE', 'ZE', 'WE', 'HE'))
    for i in range(len(ecid)):
        idx = int(ecid[i]) - 1
        e_coil_name = "ECOIL{:03d}".format(idx + 1)
        if e_coil_names:
            e_coil_name = e_coil_names[idx]
        if e_coil_name not in e_coil_dict:
            e_coil_dict[e_coil_name] = []
        e_coil_dict[e_coil_name].append([float(re_[i]), float(ze[i]), float(we[i]), float(he[i])])
    machine_dict['ECOIL'] = e_coil_dict

    f_coil_dict = OrderedDict()
    rf, zf, wf, hf, turnfc = (_finite_entries(nml, key, path) for key in ('RF', 'ZF', 'WF', 'HF', 'TURNFC'))
    for i in range(len(numpy.atleast_1d(nml['FCID']))):
        f_coil_name = "FCOIL{:03d}".format(i + 1)
        if f_coil_names:
            f_coil_name = f_coil_names[i]
        f_coil_dict[f_coil_name] = [float(rf[i]), float(zf[i]), float(wf[i]), float(hf[i]), float(turnfc[i])]
    machine_dict['FCOIL'] = f_coil_dict

    probe_angle_dict = OrderedDict()
    probe_angles = _finite_entries(nml, 'AMP2', path)
    for i, probe_name in enumerate(machine_dict['MPNAM2']):
        probe_angle_dict[probe_name] = float(probe_angles[i])
    machine_dict['AMP2'] = probe_angle_dict

    return machine_dict, raw


def read_kfile(path, machine_dict, e_coil_names=None, f_coil_names=None):
    r'''Read k-file.

    Names are case-insensitive. Null or non-finite entries in the measurements or weights raise `ValueError`
    (Fortran would keep the program's default there, which this reader does not know).

    @param path Path to file
    @param e_coil_names Names of E coils (hardcoded, generates indexed names if None)
    @param f_coil_names Names of F coils (hardcoded, generates indexed names if None)
    @param machine_dict Result from read_mhdin (contents of mhdin.dat file)
    @result probes_dict Dictionary containing probe values and weights (0 if not selected).
    @result loops_dict Dictionary containing loop values and weights (0 if not selected).
    @result e_coil_dict Dictionary containing E copil values and weights (0 if not selected).
    @result f_coil_dict Dictionary containing F coil values and weights (0 if not selected).
    @result raw Dictionary containing all other data from k-file.
    '''
    raw = read_fortran_namelist(path)
    nml = _upper_keys(raw)

    def table(names, val_key, wt_key):
        vals = _finite_entries(nml, val_key, path)
        wts = _finite_entries(nml, wt_key, path)
        return OrderedDict((name, [vals[i], wts[i]]) for i, name in enumerate(names))

    probes_dict = table(machine_dict['MPNAM2'], 'EXPMP2', 'FWTMP2')
    loops_dict = table(machine_dict['LPNAME'], 'COILS', 'FWTSI')
    if e_coil_names is None:
        e_coil_names = sorted(machine_dict['ECOIL'].keys())
    e_coil_dict = table(e_coil_names, 'ECURRT', 'FWTEC')
    if f_coil_names is None:
        f_coil_names = sorted(machine_dict['FCOIL'].keys())
    f_coil_dict = table(f_coil_names, 'BRSP', 'FWTFC')
    return probes_dict, loops_dict, e_coil_dict, f_coil_dict, raw


def get_jphi_from_GS(ffprime, pprime, R_avg, one_over_R_avg):
    r'''! Calculate j_phi profile from Grad-Shafranov equation
    @param ffprime FF'(psi_N) profile
    @param pprime P'(psi_N) profile
    @param R_avg <R>(psi_N) profile
    @param one_over_R_avg <1/R>(psi_N) profile
    @result \f$ j_{\phi}(\psi_N) \f$ profile
    '''
    return ffprime * (one_over_R_avg / mu0) + R_avg * pprime


def get_dIdA_from_jphi(jphi, pprime, R_avg, one_over_R_avg, one_over_R2_avg):
    r'''! Toroidal current per unit plasma cross-section area, \f$ dI/dA = \langle j_\phi/R \rangle / \langle 1/R \rangle \f$,
    from TokaMaker \f$ j_\phi = \langle j_\phi \rangle \f$ (doc_tokamaker_current_conventions, A5)

    Its area integral (`compute_flux_integral`) is the exact toroidal current (A9c); the integral of
    \f$ j_\phi \f$ itself is not. For one current component, pass its own `pprime` (zero if it carries
    no pressure-driven part), so the components sum to the total. (This is also IMAS's toroidal current density.)

    @param jphi \f$ j_\phi(\psi_N) \f$ profile
    @param pprime P'(psi_N) profile, in the units of `get_profiles`
    @param R_avg <R>(psi_N) profile
    @param one_over_R_avg <1/R>(psi_N) profile
    @param one_over_R2_avg <1/R^2>(psi_N) profile
    @result \f$ dI/dA \f$ on the same grid
    '''
    return (pprime + one_over_R2_avg * (jphi - R_avg * pprime) / one_over_R_avg) / one_over_R_avg


def eval_NT_H_proxy(equil, psi_surf=0.9, theta_padding=None, ax_1d=None, ax_2d=None, shear_padding=None):
    r'''! Evaluate approximate metric for H-mode accesibility for NT plasmas using relative position of shear and curvature points.

    [A.O. Nelson et al., Nucl. Fusion 62, 096020 (2022)]

    @param equil TokaMaker equilibrium object
    @param psi_surf Normalized flux surface to evaluate (default: 0.9)
    @param theta_padding Angular padding to exclude midplane regions from the analysis (default: pi/8)
    @param ax_1d Optional matplotlib axis to plot 1D information
    @param ax_2d Optional matplotlib axis to plot 2D information
    @param shear_padding Padding for the shear plotting if ax_2d is provided (default: [0.05, 0.99])
    @result Accesibility criterion at bottom and top of the plasma (True = accessible, False = inaccessible)
    '''
    # Trace desired flux surface
    surf_pts = equil.trace_surf(psi_surf,500)
    if surf_pts is None:
        raise ValueError("Unable to trace flux surface at psi_surf={}".format(psi_surf))
    surf_theta = numpy.arctan2(surf_pts[:,1]-equil.o_point[1],surf_pts[:,0]-equil.o_point[0])

    # Compute required quantities
    shear = equil.calc_local_shear()
    B_full = equil.get_nodal_field('B')
    Bsq = numpy.sum(numpy.power(B_full,2),axis=1)

    # Build required interpolators
    shear_interpolator = equil._tMaker.get_field_eval('eval',values=shear)
    Bsq_interpolator = equil._tMaker.get_field_eval('grad',values=Bsq)
    grad_psi_interpolator = equil.get_field_eval('dPSI')

    # Find shear and curvature points on desired flux surface
    surf_shear = shear_interpolator.eval(surf_pts)
    surf_curvature = Bsq_interpolator.eval(surf_pts)
    surf_grad_psi = grad_psi_interpolator.eval(surf_pts)
    surf_alignment = numpy.sum(surf_curvature*surf_grad_psi,axis=1)

    # Get maxiumum shear points and dot(curvature, grad(psi)) zero crossings at top and bottom
    if theta_padding is None:
        theta_padding = numpy.pi/8.0
    upper_mask = numpy.logical_and(surf_theta > theta_padding, surf_theta < numpy.pi - theta_padding)
    lower_mask = numpy.logical_and(surf_theta < -theta_padding, surf_theta > -(numpy.pi - theta_padding))
    iupper_shear = numpy.argmax(surf_shear[upper_mask])
    ilower_shear = numpy.argmax(surf_shear[lower_mask])
    iupper_align = numpy.argmin(abs(surf_alignment[upper_mask]))
    ilower_align = numpy.argmin(abs(surf_alignment[lower_mask]))

    # Evaluate access criterion at top and bottom
    access_upper = surf_theta[upper_mask][iupper_shear] > surf_theta[upper_mask][iupper_align]
    access_lower = surf_theta[lower_mask][ilower_shear] < surf_theta[lower_mask][ilower_align]

    if ax_1d is not None:
        ordered_pts = numpy.argsort(surf_theta)
        shear_max = abs(surf_shear).max(axis=None)
        align_max = abs(surf_alignment).max(axis=None)
        ax_1d.plot(surf_theta[ordered_pts],surf_shear[ordered_pts]/shear_max, label='Shear')
        ax_1d.plot(surf_theta[ordered_pts],surf_alignment[ordered_pts]/align_max, label=r'$\nabla B^2 \cdot \nabla \psi$')
        ax_1d.set_xlabel(r'$\theta$')
        ax_1d.set_ylabel('Normalized values')
        ax_1d.axvline(surf_theta[upper_mask][iupper_align],color='k')
        ax_1d.axvline(surf_theta[lower_mask][ilower_align],color='k')
        ax_1d.grid(True)
        ax_1d.set_xlim(-numpy.pi,numpy.pi)
        ax_1d.legend()

    if ax_2d is not None:
        # Compute dot( grad(B^2), grad(psi)) on all node in the plasma regions
        pt_mask = numpy.zeros((equil._tMaker.np,), dtype=bool)
        pt_mask[equil._tMaker.lc[(equil._tMaker.reg==1),:]] = True
        Bsq = numpy.zeros((equil._tMaker.np,2))
        Bsq[pt_mask,:] = Bsq_interpolator.eval(equil._tMaker.r[pt_mask,:2])
        grad_psi = numpy.zeros((equil._tMaker.np,2))
        grad_psi[pt_mask,:] = grad_psi_interpolator.eval(equil._tMaker.r[pt_mask,:2])
        alignment = numpy.sum(Bsq*grad_psi,axis=1)
        # Plot
        ax_2d.tricontour(equil._tMaker.r[:,0],equil._tMaker.r[:,1],equil._tMaker.lc[equil._tMaker.reg==1,:],alignment,levels=[0.0],colors='r')
        psi = equil.get_psi()
        if shear_padding is None:
            shear_padding = [0.05, 0.99]
        mask = numpy.logical_and(equil._tMaker.reg==1,numpy.any(numpy.logical_and(psi>shear_padding[0], psi<shear_padding[1])[equil._tMaker.lc], axis=1))
        shear_arc = numpy.arcsinh(shear)
        ax_2d.tricontourf(equil._tMaker.r[:,0],equil._tMaker.r[:,1],equil._tMaker.lc[mask,:],shear_arc,40)
        pt_upper = surf_pts[upper_mask][iupper_shear,:]
        pt_lower = surf_pts[lower_mask][ilower_shear,:]
        ax_2d.plot(pt_upper[0],pt_upper[1],'k*')
        ax_2d.plot(pt_lower[0],pt_lower[1],'k*')

    return access_lower, access_upper
