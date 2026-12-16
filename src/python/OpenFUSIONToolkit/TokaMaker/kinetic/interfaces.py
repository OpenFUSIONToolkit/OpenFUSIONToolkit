#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
'''! Shared data containers of the kinetic reconstruction

The package imports only the standard library, numpy, scipy and the TokaMaker
Python interface.

Three containers define the boundaries between the pieces:

* :class:`ConstraintGroup` / :class:`MeasurementSet` -- one time window of
  measurements for one device, named after the IMAS data dictionary.
* :class:`ResidualTable` -- measured vs. modeled values for any solved
  equilibrium, whether or not it was fit to the measurements.

@authors Daniel Burgess
@date November 2026
@ingroup doxy_oft_python
'''

from dataclasses import dataclass, field
from typing import Dict, List, Tuple

import numpy as np

# Canonical group names and the IMAS location each one is taken from.
GROUP_IDS_PATHS = {
    "flux_loop": "magnetics.flux_loop[:].flux",
    "bpol_probe": "magnetics.b_field_pol_probe[:].field",
    "ip": "magnetics.ip[0]",
    "diamagnetic_flux": "magnetics.diamagnetic_flux[0]",
    "pf_current": "pf_active.coil[:].current",
    "mse": "mse.channel[:].polarisation_angle",
    "thomson_ne": "thomson_scattering.channel[:].n_e",
    "thomson_te": "thomson_scattering.channel[:].t_e",
    "vloop": "magnetics.flux_loop[:].voltage",
    "q": "equilibrium.time_slice[:].constraints.q[:]",
}

#: Coil roles understood by the forward model (``meta['coil_roles']`` of a ``pf_current`` group).
COIL_ROLES = ("held", "fitted", "free")


@dataclass
class ConstraintGroup:
    """One kind of measurement, all channels, reduced to a single time window.

    ``geometry`` holds per-channel arrays whose keys depend on the group:
    ``r``, ``z`` for every local measurement; ``direction_r``, ``direction_z``
    (and optionally the signed ``length``) for poloidal-field probes;
    ``coefficients`` (n, 9), in IMAS
    ``mse.channel[:].active_spatial_resolution[:].geometric_coefficients``
    order, for MSE; ``coil_names`` for coil currents (the coil sets of the
    TokaMaker mesh; when absent the labels are the coil names, see
    :func:`coil_names`).

    Channel rules, checked here: ``measured``, ``sigma``, ``valid`` and
    ``weight`` have one entry per channel; a valid channel has a finite
    ``measured`` and a finite ``sigma > 0``; ``weight`` is 1 (the default) or
    0, and 0 only on a channel that is not valid (a channel is left out of a
    fit and a score by ``valid = False``; the forward solve uses every valid
    channel, so a valid channel with weight 0 would be fitted but not scored).
    An invalid channel may hold NaN value and sigma.

    ``meta`` records how the numbers were made:

    * ``sigma_model`` -- name of the uncertainty convention (adapters'
      ``SIGMA_MODELS`` registry or an adapter-specific name), with
      ``sigma_params``;
    * ``quantity`` -- when a group can hold more than one form of the same
      measurement (MSE: ``"polarisation_angle"`` [rad, the default when
      absent] or ``"tan_polarisation_angle"``);
    * MSE ``er_corrected`` (bool: the data already have the E_r term removed,
      so the forward model must use E_R = 0), always stated by the caller (no
      adapter classifies it), with the source's evidence in ``er_evidence``
      where an adapter records it;
    * MSE ``field_orientation`` -- ``(sign_pol, sign_tor)``, default
      ``(1, 1)``: a STATED map from the equilibrium's orientation to the
      discharge's.  ``sign_pol`` multiplies the modeled ``B_R`` and ``B_Z``,
      ``sign_tor`` the modeled ``B_phi``, before the MSE formula
      (:func:`.diagnostics.mse_from_field`).  It is a convention to be
      declared from the discharge's Ip and B_t directions, never fit;
    * flux loops ``flux_reference`` -- label of the loop the fluxes are taken
      relative to (absent or None for absolute fluxes);
    * flux loops ``absolute_offset`` [Wb] and ``coils_form`` -- the absolute
      gauge the forward solve needs (it refuses a flux-loop group without
      them): the loop targets are ``measured + absolute_offset``;
      ``coils_form = "absolute"`` with ``absolute_offset = 0`` for fluxes
      stored absolutely (the IMAS adapter sets these), ``"undetermined"`` is
      refused;
    * coil currents ``coil_roles`` -- coil name -> role (:data:`COIL_ROLES`),
      read by the forward solve when the caller gives no roles.

    ``time`` and ``time_window`` of the enclosing :class:`MeasurementSet` are
    in seconds.
    """

    name: str
    labels: List[str]
    measured: np.ndarray
    sigma: np.ndarray
    valid: np.ndarray
    weight: np.ndarray = None
    geometry: Dict[str, np.ndarray] = field(default_factory=dict)
    meta: Dict[str, object] = field(default_factory=dict)

    def __post_init__(self):
        self.measured = np.asarray(self.measured, dtype=float)
        self.sigma = np.asarray(self.sigma, dtype=float)
        self.valid = np.asarray(self.valid, dtype=bool)
        if self.weight is None:
            self.weight = np.ones_like(self.measured)
        self.weight = np.asarray(self.weight, dtype=float)
        n = self.measured.shape[0]
        for arr in (self.sigma, self.valid, self.weight):
            if arr.shape != (n,):
                raise ValueError(f"group '{self.name}': arrays must all have shape ({n},)")
        if len(self.labels) != n:
            raise ValueError(f"group '{self.name}': {len(self.labels)} labels for {n} channels")
        if not np.all((self.weight == 0.0) | (self.weight == 1.0)):
            raise ValueError(f"group '{self.name}': weight must be 1 or 0 per channel (got "
                             f"{sorted(set(self.weight[(self.weight != 0.0) & (self.weight != 1.0)].tolist()))[:5]})")
        bad = self.valid & (self.weight == 0.0)
        if np.any(bad):
            raise ValueError(f"group '{self.name}': channel(s) {self._names(bad)} are valid with weight 0; leave a "
                             "channel out with valid=False (the forward solve uses every valid channel)")
        bad = self.valid & ~(np.isfinite(self.sigma) & (self.sigma > 0.0))
        if np.any(bad):
            raise ValueError(f"group '{self.name}': valid channel(s) {self._names(bad)} have sigma <= 0 or "
                             "non-finite")
        bad = self.valid & ~np.isfinite(self.measured)
        if np.any(bad):
            raise ValueError(f"group '{self.name}': valid channel(s) {self._names(bad)} have a non-finite value")

    def _names(self, mask):
        return [self.labels[i] for i in np.nonzero(mask)[0][:5]]


def coil_names(group):
    """Coil-set names of a ``pf_current`` group, one per channel: ``geometry['coil_names']`` when given, else the
    channel labels (the one rule of the package)."""
    names = group.geometry.get("coil_names")
    return [str(n) for n in (group.labels if names is None else names)]


@dataclass
class MeasurementSet:
    """All measurements for one device and one time window (times in seconds)."""

    machine: str
    time: float
    time_window: float
    groups: Dict[str, ConstraintGroup] = field(default_factory=dict)
    meta: Dict[str, object] = field(default_factory=dict)


@dataclass
class ResidualTable:
    """Measured vs. modeled values, group by group, for one equilibrium.

    ``model[name]`` is aligned with ``measurements.groups[name].measured``.
    The normalized residual is ``weight * (model - measured) / sigma``,
    matching ``equilibrium.time_slice[:].constraints.*.chi_squared``.

    ``model_valid[name]`` is a per-channel mask: False where the forward model
    could not evaluate a channel (a diagnostic returned NaN with a reason:
    off the mesh, a Thomson channel outside the LCFS, non-finite).  A channel
    enters the residual and chi^2 when it is valid in the measurement set AND
    model-valid; a group without a mask counts as model-valid everywhere.
    ``excluded[name]`` lists ``(label, reason)`` for the measurement-valid
    channels the mask removed, and ``notes`` holds table-wide remarks (groups
    skipped, MSE E_r treatment).  ``measurements`` is the set that was scored,
    not a modified copy.  ``frame`` records the orientation map used by the scorer.

    A used channel must have a finite sigma > 0: :meth:`residual` raises otherwise (a zero sigma would give
    an infinite or NaN chi^2 silently).  Channels with weight 0 do not enter chi^2 and are not counted.
    """

    measurements: MeasurementSet
    model: Dict[str, np.ndarray] = field(default_factory=dict)
    model_valid: Dict[str, np.ndarray] = field(default_factory=dict)
    excluded: Dict[str, List[Tuple[str, str]]] = field(default_factory=dict)
    notes: List[str] = field(default_factory=list)
    frame: Dict[str, object] = field(default_factory=dict)

    def used(self, name):
        """Mask of the channels of one group that enter chi^2 (valid, model-valid, weight != 0)."""
        g = self.measurements.groups[name]
        mv = self.model_valid.get(name)
        use = g.valid & (g.weight != 0)
        return use if mv is None else use & np.asarray(mv, dtype=bool)

    def residual(self, name):
        """Normalized residuals of the used channels of one group (:meth:`used`)."""
        g = self.measurements.groups[name]
        use = self.used(name)
        sig = g.sigma[use]
        if np.any(~np.isfinite(sig)) or np.any(sig <= 0):
            bad = [g.labels[i] for i in np.nonzero(use)[0][~(np.isfinite(sig) & (sig > 0))]]
            raise ValueError(f"group '{name}': used channel(s) {bad[:5]} have sigma <= 0 or non-finite")
        r = g.weight[use] * (np.asarray(self.model[name])[use] - g.measured[use]) / sig
        return r

    def chi2(self, name=None):
        """Chi-squared of one group, or of all groups when ``name`` is None."""
        names = [name] if name is not None else list(self.model)
        return float(sum(np.sum(self.residual(n) ** 2) for n in names))

    def n_valid(self, name=None):
        """Number of used channels in one group, or in all modeled groups."""
        names = [name] if name is not None else list(self.model)
        return int(sum(np.count_nonzero(self.used(n)) for n in names))
