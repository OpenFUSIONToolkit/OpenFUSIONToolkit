IMAS input and output for TokaMaker     {#doc_tokamaker_imas}
================

TokaMaker can write its equilibria and coil currents to, and read them back from,
[IMAS](https://imas-data-dictionary.readthedocs.io) Interface Data Structures (IDSs) through
[imas-python](https://imas-python.readthedocs.io). The interface is in
\ref OpenFUSIONToolkit.TokaMaker.imas_io "TokaMaker.imas_io".

- Output: an `equilibrium` IDS that holds both the rectangular R,Z grid of a gEQDSK file (fields
  inside and outside the plasma) and the inverse flux-surface grid of an i-file (eg. for stability
  codes such as GPEC), with the full set of 1D profiles; and a `pf_active` IDS with the coil currents.
- Input, for re-solving an equilibrium: source profiles, targets and the boundary from an
  `equilibrium` IDS, and coil currents from a `pf_active` IDS.

imas-python is optional: install it with `pip install imas-python` (or the `imas` extra of the
OpenFUSIONToolkit package). It is only imported when the IMAS functions are used.

## Data Dictionary versions, time modes and conventions
Only Data Dictionary (DD) 4.x is supported. Every IDS read is checked, and older ones are rejected
(convert them first, eg. with `imas.convert_ids(ids, "4.1.1")`). New IDSs use imas-python's default
DD version unless `dd_version` is given; `save_imas` writes the entry with the version of its IDSs,
which must all match, or converts them to its `dd_version` (eg. DD 3 for JINTRAC and GPEC, below).
DD 4.0 lacks `boundary.phi` and `boundary.rho_tor`, which are not written there.

Output IDSs are always new and use homogeneous time (`homogeneous_time = 1`). Inputs accept
homogeneous (1) or heterogeneous (0) time; slices and signals are taken at the time nearest the one
requested, from the root `time` or their own `time` respectively.

DD 4 uses COCOS 17. TokaMaker
uses COCOS 7, which has the same signs but poloidal flux per radian, so:
- \f$ \psi \f$-like quantities (`psi`, `psi_axis`, `psi_boundary`) are multiplied by \f$ 2\pi \f$
- \f$ d/d\psi \f$-like quantities (`dpressure_dpsi`, `f_df_dpsi`, `dvolume_dpsi`, `darea_dpsi`) are divided by \f$ 2\pi \f$
- everything else (\f$ I_p \f$, \f$ q \f$, \f$ F \f$, \f$ B \f$, currents) is unchanged

In DD 4, \f$ B_R = -\partial_Z\psi/(2\pi R) \f$ and \f$ B_Z = \partial_R\psi/(2\pi R) \f$, and for positive \f$ I_p \f$
the flux decreases from the magnetic axis.

Data are written and read as in-memory IDS objects, so any imas-python data entry can be used. A
path ending in `.nc` is a netCDF file, which needs no IMAS Access Layer:
~~~{.py}
from OpenFUSIONToolkit.TokaMaker import imas_io
eq_ids = imas_io.equilibrium_to_imas([eq1, eq2], [0.0, 1.0])   # One time slice per equilibrium
pf_ids = imas_io.pf_active_to_imas([eq1, eq2], [0.0, 1.0])
imas_io.save_imas('pulse.nc', [eq_ids, pf_ids])
# Or, for a single equilibrium: gEQDSK- and i-file-style content in one file
mygs.save_equilibrium('equilibrium.nc', time=0.0)
~~~

## Output
`equilibrium_to_imas` fills, for each time slice:
- `vacuum_toroidal_field`: `r0` (default: geometric axis) and \f$ b_0 = F_0/r_0 \f$
- `global_quantities`: `ip`, `psi_axis`, `psi_boundary` (at the selected boundary), `magnetic_axis`,
  `current_centre`, `q_axis`, `q_95`, `q_min`, `volume` (whole plasma), `length_pol` (of the boundary),
  `energy_mhd`, `beta_pol`, `beta_tor`, `beta_tor_norm`, `li_3`, `rho_tor_boundary`
- `boundary`: `type`, `outline`, `psi`, `psi_norm`, `geometric_axis`, `minor_radius`, `elongation`,
  `triangularity` (upper and lower), `phi`, `rho_tor` (DD >= 4.1)
- `contour_tree.node`: the O-point and X-points (by ascending normalized flux, so node 1 is the primary
  X-point, on the separatrix)
- `profiles_1d`: `psi`, `psi_norm`, `phi`, `rho_tor`, `rho_tor_norm`, `dpsi_drho_tor`, `f`, `f_df_dpsi`,
  `pressure`, `dpressure_dpsi`, `q`, `magnetic_shear`, `j_phi`, `j_parallel`, `volume`, `dvolume_dpsi`,
  `dvolume_drho_tor`, `rho_volume_norm`, `area`, `darea_dpsi`, `surface`, `gm1`-`gm9`, `b_field_min`,
  `b_field_max`, `trapped_fraction`, `r_inboard`, `r_outboard`, `geometric_axis`, `elongation`,
  `triangularity_upper`, `triangularity_lower`
- `profiles_2d[0]`: `psi` and `b_field_r/phi/z` on a rectangular R,Z grid (the content of a gEQDSK
  file, on the same grid as `save_eqdsk`: the limiter box padded by 5%; first, as codes such as JETTO
  read only `profiles_2d[0]`). Points outside the mesh, eg. around a fixed-boundary plasma, are
  extrapolated from the nearest cell and have no physical meaning
- `profiles_2d[1]`: the inverse grid (the content of an i-file), `grid_type` 23
  (`inverse_rhopolnorm_polar`): `dim1` is \f$ \rho_{pol} = \sqrt{\hat{\psi}} \f$ on exactly the
  `profiles_1d` surfaces (so `f`, `pressure`, `q`, ... line up with it), `dim2` the polar angle
  \f$ \theta = -\mathrm{atan2}(Z-Z_{axis}, R-R_{axis}) \f$ about the O-point (0 on the outboard midplane,
  increasing clockwise in the poloidal plane, as the DD orients \f$ \theta \f$), with `r`, `z`,
  `theta`, `psi` and `b_field_r/phi/z` of each surface point. The first surface is the magnetic axis.

The flux surfaces of `profiles_1d` and the inverse grid are those of
\ref OpenFUSIONToolkit.TokaMaker.TokaMaker_equilibrium.save_ifile "save_ifile" with the same `npsi`,
`ntheta`, `lcfs_pad`, `pack_lcfs` and `axis_pack` (both use
\ref OpenFUSIONToolkit.TokaMaker.TokaMaker_equilibrium.get_ifile_surfaces "get_ifile_surfaces"):
by default 129 surfaces from the axis to \f$ \hat{\psi} = 1 - \f$ `lcfs_pad` packed towards the LCFS,
each exactly on the finite element solution. Their `psi`, `f`, `pressure`, `q`, `f_df_dpsi`,
`dpressure_dpsi`, `r` and `z` equal the i-file's (times or over \f$ 2\pi \f$ for COCOS 17). The
i-file runs counter-clockwise from +R and repeats the periodic point (`ntheta` points); the inverse
grid runs clockwise without it (`ntheta`-1 angles), so column \f$ k \f$ is i-file point
\f$ (n-k) \bmod n \f$, \f$ n \f$ = `ntheta`-1. The boundary is the same surface (as in `save_eqdsk`);
as in the Data Dictionary, `profiles_1d.psi_norm` (and `dim1`) is normalized to the LCFS and
`boundary.psi_norm` to the separatrix (the surface through the primary X-point). They agree when
diverted, where `boundary.psi_norm` is \f$ 1 - \f$ `lcfs_pad`; a limited plasma lies inside its
separatrix, and without an X-point `boundary.psi_norm` is not written. The LCFS flux (the i-file's
`psi_bounds` record) is therefore \f$ \psi_{axis} + (\psi-\psi_{axis})/ \f$ `psi_norm` on any
`profiles_1d` surface. Axis values of flux-surface averages are filled with their limits
or by extrapolation. The averages come from
\ref OpenFUSIONToolkit.TokaMaker.TokaMaker_equilibrium.get_fsa "get_fsa", so they share one quadrature.

Some definitions differ from \ref OpenFUSIONToolkit.TokaMaker.TokaMaker_equilibrium.get_stats "get_stats":
- `beta_pol` \f$ = 4 \int p\, dV / (R_0 \mu_0 I_p^2) \f$ (IMAS), not the circumference-based value of `get_stats`
- `beta_tor` is a fraction (not %), with \f$ B_0 \f$ at `r0`
- `li_3` is \f$ l_i \f$ with `li_normalization='iter'`
- `j_phi` is \f$ \langle j_\phi/R \rangle / \langle 1/R \rangle \f$ and `j_parallel` is
  \f$ \langle \mathbf{J}\cdot\mathbf{B} \rangle / B_0 \f$ (see \ref doc_tokamaker_current_conventions)


Not written: LCFS `area` and `surface` in `global_quantities` (only the padded boundary is traced),
squareness, gaps, `coordinate_system`, and GGD representations. GGD
would represent TokaMaker's high-order solution only approximately: GGD `coefficients` have no
defined basis. Only tokamak equilibria (`psi_convention=0`, not mirror or dipole mode) with a vacuum
toroidal field (\f$ F_0 \neq 0 \f$) can be written. The vacuum field is read from the solved field
(the `F0` property is not updated by a reconstruction with `fitF0`). Equilibria with a fitted flux
scale (`psiscale`, from fixed-boundary reconstructions) are rejected: TokaMaker's field evaluators
include it but its flux bounds, profiles and averages (and `save_eqdsk`) do not. The check compares
flux differences, so it does not depend on the zero of the flux.

`pf_active_to_imas` writes the current per turn of each coil set as one `coil`, with one `element`
(name and `turns_with_sign`) per coil region; coil geometry is not written. All equilibria written
together must come from the same TokaMaker object.

## Input
- \ref OpenFUSIONToolkit.TokaMaker.imas_io.profiles_from_imas "profiles_from_imas" returns, from an
  `equilibrium` IDS, `ffp_prof`/`pp_prof` for `set_profiles` (normalized to their axis values),
  `Ip`/`pax` targets, \f$ F_0 \f$, and the boundary as isoflux points. The profiles are on
  \f$ \hat{\psi} \f$ of the LCFS; ones that stop at a padded boundary (as TokaMaker writes them) are
  extended linearly to the LCFS. The isoflux points are then on that padded surface, inside the LCFS,
  so for a diverted equilibrium the X-point belongs in `set_saddles`, not in the same isoflux group. Without
  `profiles_1d.psi_norm`, the coordinate is recovered from `psi` and the global flux bounds: with
  `boundary.psi_norm` when diverted (the separatrix is the LCFS), else taking the selected boundary as
  the LCFS.
- \ref OpenFUSIONToolkit.TokaMaker.imas_io.coil_currents_from_imas "coil_currents_from_imas" returns
  the current per turn of each TokaMaker coil set found in a `pf_active` IDS (matched by name, then
  upper-case name), for `set_coil_currents`.
- TokaMaker requires \f$ I_p > 0 \f$; inputs with a negative plasma current are rejected.

A re-solve from a saved equilibrium (the mesh, coils and other constraints are set up as usual):
~~~{.py}
inputs = imas_io.profiles_from_imas(imas_io.load_imas('equilibrium.nc', 'equilibrium'))
mygs.set_profiles(**inputs['profiles'])
mygs.set_targets(**inputs['targets'])
mygs.set_isoflux(inputs['isoflux'])
mygs.set_coil_currents(imas_io.coil_currents_from_imas(imas_io.load_imas('equilibrium.nc', 'pf_active'), mygs))
~~~

## JINTRAC
JINTRAC builds against Data Dictionary 3 (COCOS 11). Coupling therefore converts at the boundary:
`save_imas(uri, ids, dd_version="3.41.0")` (or `save_equilibrium(uri, dd_version="3.41.0")`) writes
JETTO's input, and `imas.convert_ids(ids, "4.1.1")` converts its output for TokaMaker; imas-python
applies the COCOS 17 / 11 sign changes. TokaMaker writes the axis flux to both
`psi_axis` and `psi_magnetic_axis` (DD >= 4.1), as imas-python maps DD 3 `psi_axis` to the latter.
Convert to DD 3.41 (or earlier) rather than 3.42: DD 3.42 already uses some `_phi` names (eg.
`magnetic_axis.b_field_phi`), and imas-python (2.1 to 2.3) does not map `profiles_1d.j_phi` and
`profiles_2d.b_field_phi` back to `j_tor` and `b_field_tor` for it, while it does for 3.41.
JETTO reads `global_quantities.ip`, `vacuum_toroidal_field`, `boundary.outline` (at most 2500 points;
TokaMaker writes 1000), `profiles_1d.q` or `j_tor` on `rho_tor_norm`, and the rectangular
`profiles_2d[0]` with `psi_axis`, `psi_boundary` and the magnetic axis.

## GPEC
GPEC (Julia) reads an `IMASdd.dd` in DD 3 and COCOS 11 (`eq_type = "imas"`, `imas_cocos = 11`). The
IMAS Access Layer HDF5 backend, written by imas-python through `imas_core`, is a format IMASdd reads:
~~~{.py}
mygs.save_equilibrium("imas:hdf5?path=gpec_input", dd_version="3.41.0")
~~~
and in Julia `dd = IMASdd.dd(); IMASdd.h5i2imas("gpec_input/equilibrium.h5", dd)`. GPEC builds the
equilibrium from the inverse `profiles_2d[1]` (as from an i-file) and keeps the rectangular
`profiles_2d[0]` (as a gEQDSK file) for the separatrix and the field outside the plasma. DD 3 does not state the orientation of \f$ \theta \f$; the values are those of
DD 4 (clockwise), the reverse of the i-file's. IMASdd does not read imas-python's netCDF files or DD 4.

## TORAX
The equilibrium IDS contains the quantities read by TORAX's IMAS geometry loader (`geometry_type='imas'`,
TORAX 2.0); a test loads it with TORAX when TORAX is installed. For coupling TokaMaker to TORAX in one process, TORAX's `tokamaker`
geometry, which takes the output of `get_fsa` directly, needs no IMAS.
