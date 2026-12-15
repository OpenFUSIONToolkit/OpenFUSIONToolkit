#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! Speed settings of the reconstruction (:class:`SpeedSettings`); none of them changes a result

Defaults.  With no ``speed`` argument, :func:`.fit.reconstruct` runs with ``SpeedSettings()``: the three
in-process options -- the memo of pure evaluations (``memo``), the indexed point location (``mesh_index``) and
reused statistics (``reuse_stats``) -- on.  Each option gives the same result bit for
bit as without it.  ``speed=SpeedSettings(...)`` replaces the default whole; ``speed=SpeedSettings.all_off()`` turns
every option off (the behavior before these options became the default, for bitwise comparisons with older runs and
for debugging).  Every fit record holds the options in effect (``speed_in_effect``, :func:`in_effect`).

The columns of a Jacobian are evaluated one after the other in one process.  For many independent fits, one process
per fit costs the fewest core-seconds.

@authors Daniel Burgess
@date November 2026
@ingroup doxy_oft_python
'''

import contextlib
from dataclasses import asdict, dataclass

__all__ = ["SpeedSettings", "check_speed", "effective", "in_effect", "speed_scope"]


@dataclass(frozen=True)
class SpeedSettings:
    """Speed options of :func:`.fit.reconstruct` (module docstring).  None changes a value.  ``SpeedSettings()`` is
    the default (used when ``speed`` is not given): the three options on.  A given
    ``SpeedSettings`` replaces the default whole (each field as given).  :meth:`all_off` turns every option off (the
    behavior before the in-process options became the default: for bitwise comparisons with older runs and for
    debugging).

    ``memo`` (default on): the memo of pure evaluations in the current model
    (:func:`.diffusion.set_speed_memo`), and the geometry hand-off of the pass-consistency loop (a solve that
    starts from a fit center's snapshot uses the geometry that center's final pass evaluated on the same state;
    :func:`.current_model.consistent_solve`).
    ``mesh_index`` (default on): the bucket-indexed exact point-in-triangle test (:func:`.diagnostics.on_mesh`).
    ``reuse_stats`` (default on): a forward solve reuses the equilibrium statistics of its latest attempt instead of
    evaluating them again on the same state (:meth:`.forward.ForwardModel.solve`), and one ``get_globals`` of the solver
    per statistics evaluation instead of two on the same state (``forward._stats``)."""
    memo: bool = True
    mesh_index: bool = True
    reuse_stats: bool = True

    def __post_init__(self):
        for name in ("memo", "mesh_index", "reuse_stats"):
            if not isinstance(getattr(self, name), bool):
                raise ValueError(f"{name} must be True or False")

    @classmethod
    def all_off(cls):
        """Every option off: no memo, the plain point location, statistics evaluated on every solve (as before the
        options became the default; for bitwise comparisons and debugging)."""
        return cls(memo=False, mesh_index=False, reuse_stats=False)

    @property
    def active(self):
        return self.memo or self.mesh_index or self.reuse_stats

    def as_dict(self):
        return asdict(self)


def check_speed(speed, fm):
    """``speed`` when it asks for anything, else None.  Called by :func:`.fit.reconstruct` when it starts, before
    anything is solved."""
    if speed is None:
        return None
    if not isinstance(speed, SpeedSettings):
        raise TypeError("speed must be a SpeedSettings")
    if not speed.active:
        return None
    return speed


def effective(speed):
    """The settings an entry point runs with: ``speed`` when given, else the default ``SpeedSettings()`` (the three
    options on)."""
    if speed is None:
        return SpeedSettings()
    if not isinstance(speed, SpeedSettings):
        raise TypeError("speed must be a SpeedSettings")
    return speed


def in_effect(speed):
    """The speed options in effect, as written into every fit record (``speed_in_effect``): ``memo``, ``mesh_index``
    and ``reuse_stats`` read from the process-wide switches at the moment of the call (inside the entry point's
    :func:`speed_scope`, so what the run actually uses).  ``speed`` is not read (the switches hold what is in
    effect).  A record only."""
    from . import diagnostics as _diag
    from . import forward as _fw
    from . import diffusion as _dif
    return dict(memo=bool(_dif._SPEED_MEMO["on"]), mesh_index=bool(_diag.MESH_INDEX["on"]),
                reuse_stats=bool(_fw.SPEED_OPTIONS["reuse_stats"]))


@contextlib.contextmanager
def speed_scope(speed):
    """Set the process-wide options of ``speed`` (``memo``, ``mesh_index``, ``reuse_stats``, each on or off as given)
    for the duration of the block and restore the previous values afterwards; ``None`` leaves them as they are.
    :func:`.fit.reconstruct` does this itself with its settings (the default ``SpeedSettings()`` when none is given;
    the moving anchor target's moves included), and so does the forward model's construction for its row set-up
    (:class:`.forward.ForwardModel`, its ``speed`` argument).  Outside them the switches are off unless a scope sets
    them."""
    if speed is None:
        yield
        return
    from . import diagnostics as _diag
    from . import forward as _fw
    from . import diffusion as _dif
    prev = (_dif.set_speed_memo(speed.memo), _diag.MESH_INDEX["on"], _fw.SPEED_OPTIONS["reuse_stats"])
    _diag.MESH_INDEX["on"] = bool(speed.mesh_index)
    _fw.SPEED_OPTIONS["reuse_stats"] = bool(speed.reuse_stats)
    try:
        yield
    finally:
        _dif.set_speed_memo(prev[0])
        _diag.MESH_INDEX["on"] = prev[1]
        _fw.SPEED_OPTIONS["reuse_stats"] = prev[2]
