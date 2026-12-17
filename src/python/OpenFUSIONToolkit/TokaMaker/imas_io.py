#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! IMAS (Data Dictionary 4.x) input and output for TokaMaker, using imas-python

Output: an `equilibrium` IDS with both a rectangular R,Z grid (gEQDSK content) and an inverse
flux-surface grid (i-file content), and a `pf_active` IDS with the coil currents. Input, for
re-solves: source profiles and targets from an `equilibrium` IDS, and coil currents from `pf_active`.

Only Data Dictionary 4.x (COCOS 17) is supported; IDSs from older versions are rejected. TokaMaker
uses COCOS 7 (\f$ \psi \f$ per radian, same signs as COCOS 17), so \f$ \psi \f$-like quantities are
multiplied by \f$ 2\pi \f$ and \f$ d/d\psi \f$-like ones divided by \f$ 2\pi \f$; all other
quantities are unchanged. See @ref doc_tokamaker_imas for the fields read and written, supported
time modes and limitations.

imas-python is an optional dependency (`pip install imas-python`) and is imported on first use.

@authors Matthew Pharr
@date November 2026
@ingroup doxy_oft_python
'''
import numpy
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from .._interface import mu0
from .cocos import NATIVE_COCOS, transform_factors

## @cond
_PSI = transform_factors(NATIVE_COCOS, 17)['PSI']
## @endcond


def _imas():
    '''! Import imas-python, with an explanatory error if it is missing'''
    try:
        import imas
    except ImportError as err:
        raise ImportError('IMAS support requires imas-python (pip install imas-python)') from err
    return imas


def _dd_version(ids):
    '''! Data Dictionary version string of an IDS'''
    return _imas().util.get_data_dictionary_version(ids)


def check_dd4(ids):
    r'''! Check that an IDS uses Data Dictionary 4.x

    @param ids IDS object
    @result `ids`, unchanged
    '''
    version = _dd_version(ids)
    if int(version.split('.')[0]) != 4:
        raise ValueError('TokaMaker IMAS support requires Data Dictionary 4.x, got version {0} for "{1}"; '
                         'convert the data to DD 4 first (eg. `imas.convert_ids(ids, "4.1.1")`)'.format(
                             version, ids.metadata.name))
    return ids


def _has_node(struct, name):
    '''! Whether a structure has child `name` in its Data Dictionary version'''
    try:
        struct.metadata[name]
    except KeyError:
        return False
    return True


def _new_ids(name, dd_version=None):
    '''! Create an empty IDS with homogeneous time and TokaMaker code metadata'''
    imas = _imas()
    ids = imas.IDSFactory(dd_version).new(name)
    check_dd4(ids)
    ids.ids_properties.homogeneous_time = 1
    ids.ids_properties.comment = 'Produced by TokaMaker (Open FUSION Toolkit)'
    ids.code.name = 'TokaMaker'
    try:
        from .. import __version__
        ids.code.version = str(__version__)
    except ImportError:
        pass
    return ids


def save_imas(uri, ids_list, mode='w', dd_version=None):
    r'''! Write IDSs to an IMAS data entry

    A path ending in `.nc` writes a netCDF file, which needs no IMAS Access Layer; any other
    imas-python URI (eg. `imas:hdf5?path=...`) needs `imas_core`. The IDSs (Data Dictionary 4.x) must
    all use the same version. The entry is written with that version, or converted with
    `imas.convert_ids` to `dd_version` when given (eg. "3.41.0" for codes that read DD 3, such as
    JINTRAC and GPEC; imas-python applies the COCOS 17 / 11 sign changes). The IDSs themselves are not changed.

    @param uri Data entry URI or `.nc` file path
    @param ids_list IDS object or list of IDS objects
    @param mode Data entry open mode ('w' to create or overwrite, 'a' to append)
    @param dd_version Data Dictionary version to write (default: that of the IDSs)
    '''
    imas = _imas()
    ids_list = _as_list(ids_list)
    versions = sorted(set(_dd_version(check_dd4(ids)) for ids in ids_list))
    if len(versions) != 1:
        raise ValueError('All IDSs must use the same Data Dictionary version (got {0})'.format(', '.join(versions)))
    if dd_version is not None and dd_version != versions[0]:
        ids_list = [imas.convert_ids(ids, dd_version) for ids in ids_list]
    with imas.DBEntry(uri, mode, dd_version=dd_version or versions[0]) as entry:
        for ids in ids_list:
            entry.put(ids)


def load_imas(uri, ids_name, occurrence=0):
    r'''! Read one IDS from an IMAS data entry (Data Dictionary 4.x only)

    @param uri Data entry URI or `.nc` file path
    @param ids_name Name of the IDS (eg. 'equilibrium')
    @param occurrence IDS occurrence
    @result IDS object
    '''
    imas = _imas()
    with imas.DBEntry(uri, 'r') as entry:
        ids = entry.get(ids_name, occurrence, autoconvert=False)
    return check_dd4(ids)


def _as_equil(obj):
    '''! TokaMaker_equilibrium for a TokaMaker or TokaMaker_equilibrium object'''
    equil = getattr(obj, '_tMaker_equil', None)
    if equil is not None:
        return equil
    if hasattr(obj, '_equil_ptr'):
        return obj
    raise TypeError('Expected a TokaMaker or TokaMaker_equilibrium object')


def _as_list(vals):
    '''! Wrap a single object in a list (lists and tuples are returned as lists)'''
    if isinstance(vals, (list, tuple)):
        return list(vals)
    return [vals]


def _equilibria_and_times(eqs, times):
    '''! Equilibrium objects and their times, checking they match in number and share one mesh'''
    eqs = [_as_equil(eq) for eq in _as_list(eqs)]
    times = numpy.atleast_1d(numpy.asarray(times, dtype=numpy.float64))
    if times.shape[0] != len(eqs):
        raise ValueError('Number of times ({0}) does not match number of equilibria ({1})'.format(times.shape[0], len(eqs)))
    if any(eq._tMaker is not eqs[0]._tMaker for eq in eqs):
        raise ValueError('All equilibria must come from the same TokaMaker object (mesh and coils)')
    return eqs, times


def _vacuum_F(equil):
    r'''! Vacuum \f$ F \f$ of the solved equilibrium, from the field outside the plasma

    This is the live value, which a reconstruction with `fitF0` changes without updating the
    `F0` property.
    '''
    tmaker = equil._tMaker
    outer = tmaker.r[numpy.argmax(tmaker.r[:, 0]), :2]
    return float(numpy.asarray(equil.get_field_eval('F').eval(outer)).reshape(-1)[0])


def _check_supported(equil):
    '''! Reject equilibria the IMAS writer does not support'''
    settings = equil._tMaker.settings
    if getattr(settings, 'mirror_mode', False) or getattr(settings, 'dipole_mode', False):
        raise ValueError('IMAS equilibrium output supports tokamak equilibria only (not mirror or dipole mode)')
    if equil.psi_convention != 0:
        raise ValueError('IMAS equilibrium output supports tokamak equilibria only (psi_convention=0)')
    if equil.psi_bounds[0] < -1.E98:
        raise ValueError('IMAS equilibrium output needs an equilibrium with plasma (no LCFS found)')
    # A reconstruction can fit an overall flux scale (psiscale), which TokaMaker's field evaluators
    # include but its flux bounds, profiles and flux-surface averages do not
    # Compared on the flux difference between the O-point and the LCFS point, which does not depend on
    # the arbitrary zero of the flux
    psi_lcfs, psi_axis = equil.psi_bounds
    psi_eval = equil.get_field_eval('PSI')
    dpsi_field = float(numpy.asarray(psi_eval.eval(numpy.asarray(equil.o_point))).reshape(-1)[0]) \
        - float(numpy.asarray(psi_eval.eval(numpy.asarray(equil.lim_point))).reshape(-1)[0])
    scale = dpsi_field/(psi_axis-psi_lcfs)
    if abs(scale-1.0) > 1.E-6:
        raise ValueError('IMAS equilibrium output does not support a fitted flux scale (psiscale = {0:.6g}); '
                         'TokaMaker\'s profiles and averages would not match its field'.format(scale))
    F_vac = _vacuum_F(equil)
    if (not numpy.isfinite(F_vac)) or (F_vac == 0.0):
        raise ValueError('IMAS equilibrium output needs a finite vacuum toroidal field (F0 != 0)')


def _extrapolate_axis(x, y):
    '''! Quadratic extrapolation of y(x) to x=0 from its first three points'''
    good = numpy.isfinite(y)
    if numpy.count_nonzero(good) < 3:
        return numpy.nan
    xs, ys = x[good][:3], y[good][:3]
    return numpy.polyval(numpy.polyfit(xs, ys, 2), 0.0)


def _outline_shape(pts):
    '''! Geometric axis, minor radius, elongation and triangularities of a closed (R,Z) outline'''
    rmin, rmax = pts[:, 0].min(), pts[:, 0].max()
    a = (rmax-rmin)/2.0
    r_geo = (rmax+rmin)/2.0
    i_top, i_bot = numpy.argmax(pts[:, 1]), numpy.argmin(pts[:, 1])
    return {
        'r_geo': r_geo,
        'z_geo': (pts[:, 1].max()+pts[:, 1].min())/2.0,
        'a': a,
        'kappa': (pts[i_top, 1]-pts[i_bot, 1])/(2.0*a),
        'delta_upper': (r_geo-pts[i_top, 0])/a,
        'delta_lower': (r_geo-pts[i_bot, 0])/a,
    }


def _padded_range(vals, n):
    '''! `n` uniform points spanning the range of `vals`, padded by 5% of its width on each side'''
    lo, hi = numpy.min(vals), numpy.max(vals)
    pad = 0.05*(hi-lo)
    return numpy.linspace(lo-pad, hi+pad, n)


def _midplane_radii(equil, psi_n):
    '''! Inboard and outboard major radius of each surface at the height of the magnetic axis'''
    psi_eval = equil.get_field_eval('PSI')
    psi_lcfs, psi_axis = equil.psi_bounds
    r_axis, z_axis = equil.o_point
    tmaker = equil._tMaker
    r_lo, r_hi = tmaker.r[:, 0].min(), tmaker.r[:, 0].max()

    def psi_norm(r):
        '''! Normalized flux along the axis height'''
        pts = numpy.column_stack((numpy.atleast_1d(r), z_axis*numpy.ones_like(numpy.atleast_1d(r))))
        vals = numpy.asarray(psi_eval.eval(pts)).reshape(-1)
        return (vals-psi_axis)/(psi_lcfs-psi_axis)

    out = []
    for r_end in (max(r_lo, 1.E-3), r_hi):
        rs = numpy.linspace(r_axis, r_end, 2001)
        vals = psi_norm(rs)
        # Keep the monotonic part from the axis to the first point at or past the LCFS
        stop = numpy.argmax(vals >= 1.0) if numpy.any(vals >= 1.0) else len(vals)-1
        rs, vals = rs[:stop+1], vals[:stop+1]
        radii = numpy.full(psi_n.shape, numpy.nan)
        for i, target in enumerate(psi_n):
            if target <= 0.0:
                radii[i] = r_axis
                continue
            j = numpy.searchsorted(vals, target)
            if j <= 0 or j >= len(vals):
                continue
            radii[i] = brentq(lambda r, t=target: psi_norm(r)[0]-t, rs[j-1], rs[j])
        out.append(radii)
    return out[0], out[1]


def _fill_equilibrium_slice(ts, equil, b0, r0, npsi, nr, nz, ntheta, lcfs_pad, pack_lcfs, axis_pack):
    '''! Fill one `equilibrium.time_slice` from a TokaMaker equilibrium'''
    psi_lcfs, psi_axis = equil.psi_bounds
    r_axis, z_axis = equil.o_point
    Ip, centroid, vol, pvol, _, _, _ = equil.get_globals()
    stats = equil.get_stats(li_normalization='iter')
    psi_b = 1.0-lcfs_pad
    surf = equil.get_ifile_surfaces(npsi, ntheta, lcfs_pad, pack_lcfs, axis_pack)
    dpsi_dpsin = psi_lcfs-psi_axis  # d(psi_TM)/d(psi_N)
    psi_n = (surf['psi']-psi_axis)/dpsi_dpsin
    psi_n[0] = 0.0
    f, p, ffp, pp, q = surf['F'], surf['P'], surf['FFprime'], surf['Pprime'], surf['q']
    # Flux-surface averages (the axis is filled by its limit or by extrapolation)
    fsa = equil.get_fsa(psi=psi_n[1:])
    _, fc, _, _ = equil.calc_sauter_fc(psi=psi_n[1:])

    def with_axis(key, axis_val=None):
        '''! get_fsa profile with the axis value prepended (given, or extrapolated)'''
        vals = numpy.asarray(fsa[key], dtype=numpy.float64)
        if axis_val is None:
            axis_val = _extrapolate_axis(psi_n[1:], vals)
        return numpy.r_[axis_val, vals]

    r_avg = with_axis('<R>', r_axis)
    inv_r = with_axis('<1/R>', 1.0/r_axis)
    inv_r2 = with_axis('<1/R^2>', 1.0/r_axis**2)
    dvdpsi = with_axis('dV/dPsi')
    gpsi = with_axis('<|grad psi|>', 0.0)
    gpsi2 = with_axis('<|grad psi|^2>', 0.0)
    bp2 = with_axis('<Bp^2>', 0.0)
    inv_b2 = with_axis('<1/B^2>', r_axis**2/f[0]**2)
    gpsi2_b2 = with_axis('<|grad psi|^2/B^2>', 0.0)
    area = with_axis('area', 0.0)
    surface = with_axis('surface', 0.0)
    b_axis = abs(f[0])/r_axis
    b_min = with_axis('B_min', b_axis)
    b_max = with_axis('B_max', b_axis)
    b2 = bp2+f**2*inv_r2
    # Toroidal flux and volume by spline integration in psi_N
    dpsi_full = _PSI*dpsi_dpsin  # d(psi_IMAS)/d(psi_N)
    phi = numpy.sign(b0)*numpy.abs(CubicSpline(psi_n, q*dpsi_full).antiderivative()(psi_n))
    volume = CubicSpline(psi_n, dvdpsi*dpsi_dpsin).antiderivative()(psi_n)
    rho_tor = numpy.sqrt(numpy.abs(phi)/(numpy.pi*abs(b0)))
    # d(rho)/d(psi_N) from d(rho^2)/d(psi_N) = |q dpsi_IMAS/dpsi_N|/(pi |B0|), finite at the axis
    drho2 = numpy.abs(q*dpsi_full)/(numpy.pi*abs(b0))
    with numpy.errstate(divide='ignore', invalid='ignore'):
        drho_dpsi = drho2/(2.0*rho_tor)/dpsi_dpsin  # d(rho)/d(psi_TM)
    drho_dpsi[0] = numpy.nan
    gm2 = drho_dpsi**2*bp2
    gm3 = drho_dpsi**2*gpsi2
    gm6 = drho_dpsi**2*gpsi2_b2
    gm7 = numpy.abs(drho_dpsi)*gpsi
    for vals in (gm2, gm3, gm6, gm7):
        vals[0] = _extrapolate_axis(psi_n[1:], vals[1:])
    # Per-surface shape
    r_min = with_axis('R_min', r_axis)
    r_max = with_axis('R_max', r_axis)
    z_min = with_axis('Z_min', z_axis)
    z_max = with_axis('Z_max', z_axis)
    r_zmin = with_axis('R_at_Zmin', r_axis)
    r_zmax = with_axis('R_at_Zmax', r_axis)
    with numpy.errstate(divide='ignore', invalid='ignore'):
        a_surf = (r_max-r_min)/2.0
        r_geo_surf = (r_max+r_min)/2.0
        kappa = (z_max-z_min)/(r_max-r_min)
        delta_u = (r_geo_surf-r_zmax)/a_surf
        delta_l = (r_geo_surf-r_zmin)/a_surf
    for vals in (kappa, delta_u, delta_l):
        vals[0] = _extrapolate_axis(psi_n[1:], vals[1:])
    r_in, r_out = _midplane_radii(equil, psi_n)
    # Current densities: IMAS j_phi = <j_phi/R>/<1/R> and j_parallel = <J.B>/B0
    j_phi = (pp+inv_r2*ffp/mu0)/inv_r
    j_par = (f*pp+ffp/f*b2/mu0)/b0

    # X-points by ascending normalized flux: the first is the primary X-point, on the separatrix
    xpts, _ = equil.get_xpoints()
    xnodes = []
    if xpts is not None:
        psi_eval = equil.get_field_eval('PSI')
        xnodes = [(1, pt[0], pt[1], float(numpy.asarray(psi_eval.eval(pt)).reshape(-1)[0])) for pt in xpts]
        xnodes.sort(key=lambda node: (node[3]-psi_axis)/(psi_lcfs-psi_axis))

    # Boundary: the surface at psi_N = psi_b of the LCFS flux (the LCFS itself if lcfs_pad = 0)
    outline = equil.trace_surf(psi_b)
    shape = _outline_shape(outline)
    dl = numpy.linalg.norm(numpy.diff(numpy.vstack((outline, outline[:1])), axis=0), axis=1).sum()
    psi_bnd = _PSI*surf['psi'][-1]
    bnd = ts.boundary
    bnd.type = 1 if equil.diverted else 0
    bnd.outline.r = outline[:, 0]
    bnd.outline.z = outline[:, 1]
    if xnodes:  # Normalized to the separatrix flux (the LCFS flux only when diverted); unset without a separatrix
        bnd.psi_norm = (surf['psi'][-1]-psi_axis)/(xnodes[0][3]-psi_axis)
    bnd.psi = psi_bnd
    bnd.geometric_axis.r = shape['r_geo']
    bnd.geometric_axis.z = shape['z_geo']
    bnd.minor_radius = shape['a']
    bnd.elongation = shape['kappa']
    bnd.triangularity_upper = shape['delta_upper']
    bnd.triangularity_lower = shape['delta_lower']
    bnd.triangularity = (shape['delta_upper']+shape['delta_lower'])/2.0
    if _has_node(bnd, 'phi'):  # DD >= 4.1
        bnd.phi = phi[-1]
        bnd.rho_tor = rho_tor[-1]

    # Global quantities; `psi_boundary` is at the selected boundary above, `volume` is the whole
    # plasma (inside the LCFS). LCFS area and surface are not written as only the padded surface is traced.
    gq = ts.global_quantities
    gq.ip = Ip
    gq.psi_axis = _PSI*psi_axis
    if _has_node(gq, 'psi_magnetic_axis'):  # DD >= 4.1; the field imas-python maps to DD 3 psi_axis
        gq.psi_magnetic_axis = _PSI*psi_axis
    gq.psi_boundary = psi_bnd
    gq.magnetic_axis.r = r_axis
    gq.magnetic_axis.z = z_axis
    gq.magnetic_axis.b_field_phi = f[0]/r_axis
    gq.current_centre.r = centroid[0]
    gq.current_centre.z = centroid[1]
    gq.q_axis = q[0]
    gq.q_95 = numpy.interp(0.95, psi_n, q) if psi_b >= 0.95 else stats['q_95']
    i_qmin = numpy.nanargmin(numpy.abs(q))
    gq.q_min.value = q[i_qmin]
    gq.q_min.psi_norm = psi_n[i_qmin]
    gq.q_min.psi = _PSI*(psi_axis+psi_n[i_qmin]*dpsi_dpsin)
    gq.q_min.rho_tor_norm = rho_tor[i_qmin]/rho_tor[-1]
    gq.volume = vol
    gq.length_pol = dl
    gq.energy_mhd = 1.5*pvol
    gq.beta_pol = 4.0*pvol/(r0*mu0*Ip**2)
    gq.beta_tor = 2.0*mu0*pvol/vol/b0**2
    gq.beta_tor_norm = 100.0*gq.beta_tor*shape['a']*abs(b0)/(abs(Ip)/1.E6)
    gq.li_3 = stats['l_i']
    gq.rho_tor_boundary = rho_tor[-1]

    # Critical points of the flux map: the O-point, then the X-points by ascending normalized flux, so the
    # primary X-point (the one nearest the plasma in flux) is node 1, as the Data Dictionary requires
    nodes = [(2 if psi_axis > psi_lcfs else 0, r_axis, z_axis, psi_axis)]+xnodes
    ts.contour_tree.node.resize(len(nodes))
    for node, (ctype, rn, zn, psin_abs) in zip(ts.contour_tree.node, nodes):
        node.critical_type = ctype
        node.r = rn
        node.z = zn
        node.psi = _PSI*psin_abs

    # 1D profiles (psi_norm is normalized to the LCFS, as in the Data Dictionary)
    p1 = ts.profiles_1d
    p1.psi = _PSI*surf['psi']
    p1.psi_norm = psi_n
    p1.phi = phi
    p1.rho_tor = rho_tor
    p1.rho_tor_norm = rho_tor/rho_tor[-1]
    with numpy.errstate(divide='ignore', invalid='ignore'):
        dpsi_drho = _PSI/drho_dpsi  # d(psi_IMAS)/d(rho) = 2 pi / (d rho/d psi_TM)
    dpsi_drho[0] = 0.0
    p1.dpsi_drho_tor = dpsi_drho
    p1.f = f
    p1.f_df_dpsi = ffp/_PSI
    p1.pressure = p
    p1.dpressure_dpsi = pp/_PSI
    p1.q = q
    with numpy.errstate(divide='ignore', invalid='ignore'):
        shear = rho_tor/q*numpy.gradient(q, rho_tor)
    shear[0] = 0.0
    p1.magnetic_shear = shear
    p1.j_phi = j_phi
    p1.j_parallel = j_par
    p1.volume = volume
    p1.dvolume_dpsi = dvdpsi/_PSI
    p1.rho_volume_norm = numpy.sqrt(volume/volume[-1])
    p1.dvolume_drho_tor = dvdpsi*dpsi_drho/_PSI
    p1.area = area
    p1.darea_dpsi = CubicSpline(psi_n, area).derivative()(psi_n)/dpsi_full
    p1.surface = surface
    p1.gm1 = inv_r2
    p1.gm2 = gm2
    p1.gm3 = gm3
    p1.gm4 = inv_b2
    p1.gm5 = b2
    p1.gm6 = gm6
    p1.gm7 = gm7
    p1.gm8 = r_avg
    p1.gm9 = inv_r
    p1.b_field_min = b_min
    p1.b_field_max = b_max
    p1.trapped_fraction = numpy.r_[0.0, 1.0-fc]
    p1.r_inboard = r_in
    p1.r_outboard = r_out
    p1.geometric_axis.r = r_geo_surf
    p1.geometric_axis.z = (z_max+z_min)/2.0
    p1.elongation = kappa
    p1.triangularity_upper = delta_u
    p1.triangularity_lower = delta_l

    # 2D profiles on a rectangular grid: the limiter box padded by 5% (as in `save_eqdsk`), with points
    # outside the mesh (eg. around a fixed-boundary plasma) extrapolated from the nearest cell
    lim = equil._tMaker.lim_contour
    rg = _padded_range(lim[:, 0], nr)
    zg = _padded_range(lim[:, 1], nz)
    r2d, z2d = numpy.meshgrid(rg, zg, indexing='ij')
    pts = numpy.column_stack((r2d.reshape(-1), z2d.reshape(-1)))
    fields = []
    for name in ('PSI', 'B'):
        field_eval = equil.get_field_eval(name)
        field_eval.fbary_tol = 1.E30
        fields.append(numpy.asarray(field_eval.eval(pts)))
    psi2d = fields[0].reshape(nr, nz)
    b2d = fields[1].reshape(nr, nz, 3)
    if not (numpy.all(numpy.isfinite(psi2d)) and numpy.all(numpy.isfinite(b2d))):
        raise ValueError('Non-finite flux or field on the rectangular grid')
    ts.profiles_2d.resize(1)
    p2 = ts.profiles_2d[0]
    p2.type.index = 0
    p2.type.name = 'total'
    p2.grid_type.index = 1
    p2.grid_type.name = 'rectangular'
    p2.grid_type.description = 'Cylindrical R,Z ala eqdsk'
    p2.grid.dim1 = rg
    p2.grid.dim2 = zg  # r and z are redundant for a rectangular grid (DD), so not written
    p2.psi = _PSI*psi2d
    p2.b_field_r = b2d[:, :, 0]
    p2.b_field_phi = b2d[:, :, 1]
    p2.b_field_z = b2d[:, :, 2]

    # Inverse grid: the i-file surfaces (the 1D profile surfaces, rho_pol = sqrt(psi_N)) at uniform polar
    # angle. The i-file runs counter-clockwise from +R and repeats the periodic point; the Data Dictionary
    # angle runs clockwise, theta = -atan2(Z-Z_axis, R-R_axis), so column k is i-file point (n-k) mod n
    nth = ntheta-1
    order = numpy.mod(-numpy.arange(nth), nth)
    r_inv = surf['R'][:, order]
    z_inv = surf['Z'][:, order]
    theta = numpy.linspace(0.0, 2.0*numpy.pi, nth, endpoint=False)
    pts = numpy.column_stack((r_inv.reshape(-1), z_inv.reshape(-1)))
    b_inv = numpy.asarray(equil.get_field_eval('B').eval(pts)).reshape(npsi, nth, 3)
    ts.profiles_2d.resize(2, keep=True)
    p2 = ts.profiles_2d[1]
    p2.type.index = 0
    p2.type.name = 'total'
    p2.grid_type.index = 23
    p2.grid_type.name = 'inverse_rhopolnorm_polar'
    p2.grid_type.description = 'Flux surface type with radial label sqrt[(psi-psi_axis)/(psi_edge-psi_axis)] (dim1) and the polar poloidal angle (dim2)'
    p2.grid.dim1 = numpy.sqrt(psi_n)
    p2.grid.dim2 = theta
    p2.r = r_inv
    p2.z = z_inv
    p2.theta = numpy.broadcast_to(theta, (npsi, nth)).copy()
    p2.psi = numpy.broadcast_to(_PSI*surf['psi'][:, None], (npsi, nth)).copy()
    p2.b_field_r = b_inv[:, :, 0]
    p2.b_field_phi = b_inv[:, :, 1]
    p2.b_field_z = b_inv[:, :, 2]


def equilibrium_to_imas(eqs, times, npsi=129, nr=129, nz=129, ntheta=257, lcfs_pad=0.01, pack_lcfs=True, axis_pack=0.0,
                        r0=None, dd_version=None):
    r'''! Write TokaMaker equilibria to a new `equilibrium` IDS (Data Dictionary 4.x, COCOS 17)

    One time slice is written per equilibrium (tokamak equilibria with a vacuum field only). The
    boundary is the surface at \f$ \hat{\psi} = 1 - \f$ `lcfs_pad` (as in `save_eqdsk`).
    `profiles_2d[0]` is a rectangular R,Z grid (the gEQDSK content, as `save_eqdsk` with `nr`, `nz`) and
    `profiles_2d[1]` an inverse grid (the i-file content, as `save_ifile` with `npsi`, `ntheta`,
    `lcfs_pad`, `pack_lcfs` and `axis_pack`): the 1D profiles are on the same surfaces, from the axis to
    the boundary. See @ref doc_tokamaker_imas for the fields written and definitions that differ from `get_stats`.

    @param eqs TokaMaker or TokaMaker_equilibrium object, or a list of them (same TokaMaker object)
    @param times Time of each equilibrium [s] (scalar or list)
    @param npsi Number of flux surfaces of the 1D profiles and inverse grid (at least 4)
    @param nr Number of radial points in the rectangular grid
    @param nz Number of vertical points in the rectangular grid
    @param ntheta Number of poloidal points of the i-file surfaces, including the repeated periodic point (the inverse
    grid has `ntheta`-1 angles)
    @param lcfs_pad Padding in normalized flux at the LCFS for 1D profiles and the boundary
    @param pack_lcfs Pack the flux surfaces towards the LCFS (quadratic sampling, as `save_ifile`)?
    @param axis_pack Normalized flux of the innermost surface of a geometric axis zone (\f$\le 0\f$: off), as `save_ifile`
    @param r0 Reference major radius for `vacuum_toroidal_field` (default: geometric axis of the first equilibrium)
    @param dd_version Data Dictionary version (default: imas-python default, must be 4.x)
    @result `equilibrium` IDS
    '''
    if npsi < 4:
        raise ValueError('npsi must be at least 4 (the axis values are extrapolated from the first three surfaces)')
    if (nr < 2) or (nz < 2):
        raise ValueError('nr and nz must be at least 2')
    if ntheta < 5:
        raise ValueError('ntheta must be at least 5 (4 poloidal angles and the repeated periodic point)')
    eqs, times = _equilibria_and_times(eqs, times)
    for eq in eqs:
        _check_supported(eq)
    ids = _new_ids('equilibrium', dd_version)
    if r0 is None:
        r0 = eqs[0].get_stats()['R_geo']
    b0 = numpy.array([_vacuum_F(eq)/r0 for eq in eqs])
    ids.time = times
    ids.vacuum_toroidal_field.r0 = r0
    ids.vacuum_toroidal_field.b0 = b0
    ids.time_slice.resize(len(eqs))
    for i, eq in enumerate(eqs):
        ts = ids.time_slice[i]
        ts.time = times[i]
        _fill_equilibrium_slice(ts, eq, b0[i], r0, npsi, nr, nz, ntheta, lcfs_pad, pack_lcfs, axis_pack)
    return ids


def pf_active_to_imas(eqs, times, dd_version=None):
    r'''! Write coil currents to a new `pf_active` IDS

    Each TokaMaker coil set is one `coil` (current per turn, as in IMAS), with one `element` per
    coil region carrying its name and `turns_with_sign`. Coil geometry is not written.

    @param eqs TokaMaker or TokaMaker_equilibrium object, or a list of them (same TokaMaker object)
    @param times Time of each equilibrium [s] (scalar or list)
    @param dd_version Data Dictionary version (default: imas-python default, must be 4.x)
    @result `pf_active` IDS
    '''
    eqs, times = _equilibria_and_times(eqs, times)
    tmaker = eqs[0]._tMaker
    currents = [eq.get_coil_currents()[0] for eq in eqs]
    names = sorted(tmaker.coil_sets, key=lambda name: tmaker.coil_sets[name]['id'])
    ids = _new_ids('pf_active', dd_version)
    ids.time = times
    ids.coil.resize(len(names))
    for coil, name in zip(ids.coil, names):
        coil.name = name
        sub_coils = tmaker.coil_sets[name]['sub_coils']
        coil.element.resize(len(sub_coils))
        for element, sub_coil in zip(coil.element, sub_coils):
            element.name = sub_coil['name']
            element.turns_with_sign = sub_coil.get('nturns', 1.0)
        coil.current.data = numpy.array([curr[name] for curr in currents])
    return ids


def _clean_outline(r, z):
    '''! Closed (R,Z) outline as an (N,2) array without a repeated last point'''
    pts = numpy.column_stack((r, z))
    if (len(pts) > 1) and numpy.allclose(pts[0], pts[-1]):
        pts = pts[:-1]
    return pts


def _positive(node, what):
    '''! Value of a filled, positive IDS float node, or an error naming it'''
    if (not node.has_value) or (not numpy.isfinite(float(node))) or (float(node) <= 0.0):
        raise ValueError('{0} must be given and positive'.format(what))
    return float(node)


def _nearest(times, time):
    '''! Index of the nearest time (0 if `time` is None)'''
    times = numpy.atleast_1d(numpy.asarray(times, dtype=numpy.float64))
    if (time is None) or (times.shape[0] == 0):
        return 0
    return int(numpy.argmin(numpy.abs(times-time)))


def _slice_index(ids, slices, time):
    '''! Index of the time slice of an array of structures nearest `time`, for homogeneous or heterogeneous time'''
    if len(slices) == 0:
        raise ValueError('"{0}" has no time slices'.format(ids.metadata.name))
    mode = int(ids.ids_properties.homogeneous_time.value)
    if mode == 1:
        times = ids.time
    elif mode == 0:
        times = [float(sl.time) for sl in slices]
    else:
        raise ValueError('"{0}" has no time-dependent data (homogeneous_time={1})'.format(ids.metadata.name, mode))
    return _nearest(times, time)


def _signal_index(ids, signal, time):
    '''! Index of the sample of a `data`/`time` signal nearest `time`, for homogeneous or heterogeneous time'''
    mode = int(ids.ids_properties.homogeneous_time.value)
    if mode == 1:
        return _nearest(ids.time, time)
    if mode == 0:
        return _nearest(signal.time, time)
    raise ValueError('"{0}" has no time-dependent data (homogeneous_time={1})'.format(ids.metadata.name, mode))


def _normalized(y):
    '''! Profile normalized to its axis value (or to its largest magnitude if that is zero; zero profiles stay zero)'''
    y = numpy.asarray(y, dtype=numpy.float64)
    if not numpy.any(y != 0.0):
        return y.copy()
    scale = y[0] if y[0] != 0.0 else y[numpy.argmax(numpy.abs(y))]
    return y/scale


def _to_edge(x, y):
    r'''! Profile on \f$ \hat{\psi} \f$ extended linearly to the LCFS (\f$ \hat{\psi} = 1 \f$) if it stops inside it

    TokaMaker's piecewise-linear profiles place their last point at the LCFS, so a profile that stops at
    a padded boundary (eg. \f$ \hat{\psi} = 0.99 \f$) would otherwise be stretched to it.
    '''
    if x[-1] >= 1.0-1.E-12:
        return x, y
    slope = (y[-1]-y[-2])/(x[-1]-x[-2])
    return numpy.append(x, 1.0), numpy.append(y, y[-1]+slope*(1.0-x[-1]))


def _positive_ip(ip, source):
    '''! Plasma current, checking it is positive (TokaMaker's targets and constraints require Ip > 0)'''
    if ip <= 0.0:
        raise ValueError('Non-positive plasma current in {0}; TokaMaker requires Ip > 0 (mirror the discharge to a '
                         'positive-Ip convention first)'.format(source))
    return ip


def _first_value(it, nodes):
    '''! Value of the first filled, finite node of (structure, name) pairs of `equilibrium.time_slice[it]`'''
    for struct, name in nodes:
        if _has_node(struct, name):
            node = getattr(struct, name)
            if node.has_value and numpy.isfinite(float(node)):
                return float(node)
    raise ValueError('equilibrium.time_slice[{0}] needs one of {1} to recover the profile coordinate without '
                     'profiles_1d.psi_norm'.format(it, ', '.join(name for _, name in nodes)))


def profiles_from_imas(source, time=None):
    r'''! Source profiles and targets for TokaMaker from an `equilibrium` IDS (eg. to re-solve an equilibrium)

    From the nearest time slice, the result has:
    - 'profiles': `ffp_prof` and `pp_prof` for `set_profiles` on \f$ \hat{\psi} \f$ of the LCFS (normalized
      to their axis values); a profile that stops at a padded boundary (as TokaMaker writes them) is
      extended linearly to the LCFS
    - 'targets': `Ip` and `pax` for `set_targets`
    - 'F0': \f$ R B_\phi \f$ in vacuum, from `vacuum_toroidal_field`
    - 'isoflux': boundary outline points (N,2) for `set_isoflux`. This is the selected boundary, inside
      the LCFS for a padded boundary, so it should not be combined with X-points in one isoflux group

    @param source `equilibrium` IDS (Data Dictionary 4.x, homogeneous or heterogeneous time)
    @param time Time [s] (default: first slice)
    @result Dictionary of profiles and targets
    '''
    check_dd4(source)
    if source.metadata.name != 'equilibrium':
        raise ValueError('Unsupported IDS "{0}" (expected "equilibrium")'.format(source.metadata.name))
    it = _slice_index(source, source.time_slice, time)
    ts = source.time_slice[it]
    p1 = ts.profiles_1d
    if len(p1.psi_norm) > 0:
        psi_n = numpy.asarray(p1.psi_norm)
    else:
        # boundary.psi_norm is the boundary flux normalized to the separatrix flux, which is the LCFS flux only
        # when diverted; otherwise the LCFS flux is unknown and the selected boundary is taken as the LCFS
        psi = numpy.asarray(p1.psi)
        gq = ts.global_quantities
        # DD >= 4.1 psi_magnetic_axis (which imas-python fills from DD 3 psi_axis), else psi_axis;
        # global psi_boundary (obsolescent in DD 4.1), else boundary.psi
        psi_ax = _first_value(it, ((gq, 'psi_magnetic_axis'), (gq, 'psi_axis')))
        psi_bnd = _first_value(it, ((gq, 'psi_boundary'), (ts.boundary, 'psi')))
        diverted = ts.boundary.type.has_value and (int(ts.boundary.type) == 1)
        bnd_norm = float(ts.boundary.psi_norm) if (diverted and ts.boundary.psi_norm.has_value) else 1.0
        psi_n = bnd_norm*(psi-psi_ax)/(psi_bnd-psi_ax)
    for label, vals in (('f_df_dpsi', p1.f_df_dpsi), ('dpressure_dpsi', p1.dpressure_dpsi), ('pressure', p1.pressure)):
        vals = numpy.asarray(vals)
        if (vals.shape != psi_n.shape) or (not numpy.all(numpy.isfinite(vals))):
            raise ValueError('equilibrium.time_slice[{0}].profiles_1d.{1} must be finite and match the profile '
                             'coordinate ({2} points)'.format(it, label, psi_n.shape[0]))
    if (psi_n.shape[0] < 2) or (not numpy.all(numpy.isfinite(psi_n))):
        raise ValueError('equilibrium.time_slice[{0}].profiles_1d has no valid flux coordinate'.format(it))
    if not ts.global_quantities.ip.has_value:
        raise ValueError('equilibrium.time_slice[{0}].global_quantities.ip is not set'.format(it))
    r0 = _positive(source.vacuum_toroidal_field.r0, 'equilibrium.vacuum_toroidal_field.r0')
    # B0 is on the root time base: use the same index for homogeneous time, else the time nearest the slice
    b0 = numpy.asarray(source.vacuum_toroidal_field.b0)
    if (b0.shape[0] == 0) or (not numpy.all(numpy.isfinite(b0))):
        raise ValueError('equilibrium.vacuum_toroidal_field.b0 is empty or not finite')
    if int(source.ids_properties.homogeneous_time.value) == 1:
        ib = it
    elif b0.shape[0] == 1:
        ib = 0
    else:
        ib = _nearest(source.time, float(ts.time))
    # COCOS 17 -> 7: d/dpsi gains a factor 2 pi (_PSI) (the normalization removes it again, and the overall scale
    # is set by the targets)
    profiles = {}
    for key, vals in (('ffp_prof', p1.f_df_dpsi), ('pp_prof', p1.dpressure_dpsi)):
        x, y = _to_edge(psi_n, _normalized(_PSI*numpy.asarray(vals)))
        profiles[key] = {'type': 'linterp', 'x': x, 'y': y}
    out = {
        'profiles': profiles,
        'targets': {
            'Ip': _positive_ip(float(ts.global_quantities.ip), 'equilibrium.time_slice[{0}].global_quantities.ip'.format(it)),
            'pax': float(p1.pressure[0]),
        },
        'F0': r0*float(b0[ib]),
    }
    if len(ts.boundary.outline.r) > 0:
        out['isoflux'] = _clean_outline(ts.boundary.outline.r, ts.boundary.outline.z)
    return out


def coil_currents_from_imas(pf_active, mygs, time=None):
    r'''! Coil currents per turn for TokaMaker coil sets from a `pf_active` IDS

    Coils are matched to coil sets by name, then by upper-case name; coils without a match or without
    current data are skipped.

    @param pf_active `pf_active` IDS (Data Dictionary 4.x, homogeneous or heterogeneous time)
    @param mygs TokaMaker object
    @param time Time [s] (default: first time)
    @result Dictionary of coil currents [A] (per turn), for `set_coil_currents`
    '''
    check_dd4(pf_active)
    currents = {}
    for coil in pf_active.coil:
        name = str(coil.name)
        if name not in mygs.coil_sets:
            name = name.upper()
            if name not in mygs.coil_sets:
                continue
        data = numpy.asarray(coil.current.data)
        if data.shape[0] == 0:
            continue
        currents[name] = float(data[_signal_index(pf_active, coil.current, time)])
    return currents
