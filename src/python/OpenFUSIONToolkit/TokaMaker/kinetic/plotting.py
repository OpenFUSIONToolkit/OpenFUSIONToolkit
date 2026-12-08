#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! Plots of the files a kinetic fit writes: its gEQDSK file, its p-file and its record

Each function reads only a written file (or the object read from it) and plots its contents as stored, so the figure
shows exactly what the fit handed over:

 - :func:`plot_gfile_summary`: a gEQDSK file (``fit.geqdsk``): the flux map with the boundary and the limiter, and
   \f$ |q| \f$, the pressure, \f$ P' \f$ and \f$ FF' \f$ on \f$ \hat{\psi} \f$; optionally a second gEQDSK file overlaid
   with a label of the caller's choice;
 - :func:`plot_pfile_summary`: an Osborne p-file (``fit.peqdsk``): densities, temperatures and pressures;
 - :func:`plot_fit_summary`: the record (``record.json``): the normalized residual of every used channel by
   measurement group (``record['fit_record']['constraints']``, or ``record['constraints']`` in the record of
   ``kinetic_reconstruction.run()``) and \f$ \chi^2 \f$ per channel of each group (``record['chi2']['scored_all']``,
   or ``record['chi2_detail']['scored_all']``).

The pressure of the g-file (``PRES``) is the fitted pressure factor ``s_press`` times the p-file's ``ptot``; neither
is rescaled here, and where both appear they are labeled as such.  Nothing is smoothed, fitted or interpolated.

Every function takes an optional figure and axes, returns ``(fig, ax)`` with ``ax`` a dict of the panels, does not
call ``plt.show`` and saves only when given ``filename``.  matplotlib is imported only when a function is called.

@date December 2026
@ingroup doxy_oft_python
'''
import json

import numpy as np

from ..util import read_eqdsk
from .pfile import read_pfile

#: Colorblind-safe palette (Wong, Nature Methods 8, 441 (2011)), the order in which curves take their colors.
WONG_COLORS = ("black", "#0072B2", "#E69F00", "#009E73", "#D55E00", "#56B4E9", "#CC79A7", "#F0E442")
#: Panels of :func:`plot_gfile_summary`.
GFILE_PANELS = ("psi", "q", "pres", "pprime", "ffprim")
#: Panels of :func:`plot_pfile_summary`.
PFILE_PANELS = ("density", "temperature", "density_minor", "pressure")
#: Panels of :func:`plot_fit_summary`.
FIT_PANELS = ("residual", "chi2")
#: Name of a measurement group in the record's constraint table -> its name in ``record['chi2']`` (the table uses
#: the IMAS name of the MSE quantity).
CONSTRAINT_GROUP_NAMES = {"mse_polarisation_angle": "mse"}


def _gfile(g):
    '''A gEQDSK file path, or the dict :func:`TokaMaker.util.read_eqdsk` returns (used as given).'''
    return g if isinstance(g, dict) else read_eqdsk(g)


def _pfile(p):
    '''A p-file path, or the dict :func:`kinetic.pfile.read_pfile` returns (used as given).'''
    return p if isinstance(p, dict) else read_pfile(p)


def _record(r):
    '''A record.json path, or the record dict (used as given).'''
    if r is None or isinstance(r, dict):
        return r
    with open(r) as fh:
        return json.load(fh)


def _figure(fig, ax, panels, layout):
    '''The caller's figure and axes, or new ones.  ``ax``: None or a dict with every key of ``panels``.'''
    if ax is not None:
        missing = [k for k in panels if k not in ax]
        if missing:
            raise ValueError(f"ax: a dict with the panels {list(panels)} is required; missing {missing}")
        ax = {k: ax[k] for k in panels}
        if fig is None:
            fig = ax[panels[0]].figure
        return fig, ax
    import matplotlib.pyplot as plt
    if fig is None:
        fig = plt.figure(figsize=layout[1], constrained_layout=True)
    mosaic = fig.subplot_mosaic(layout[0])
    return fig, {k: mosaic[k] for k in panels}


def _save(fig, filename):
    if filename is not None:
        fig.savefig(filename)


def gfile_psi_n(g):
    r'''! The uniform \f$ \hat{\psi} \f$ column of a gEQDSK file's flux functions (``nr`` points from 0 to 1)

    @param g gEQDSK file path or the dict of `TokaMaker.util.read_eqdsk`
    @result Array of ``nr`` points
    '''
    g = _gfile(g)
    return np.linspace(0.0, 1.0, g['nr'])


def gfile_grid(g):
    r'''! R and Z of a gEQDSK file's flux map (``psirz[iz, ir]``)

    @param g gEQDSK file path or the dict of `TokaMaker.util.read_eqdsk`
    @result ``(R, Z)``: arrays of ``nr`` and ``nz`` points [m]
    '''
    g = _gfile(g)
    r = g['rleft'] + np.linspace(0.0, g['rdim'], g['nr'])
    z = g['zmid'] - 0.5 * g['zdim'] + np.linspace(0.0, g['zdim'], g['nz'])
    return r, z


def plot_gfile_summary(gfile, label='g-file', compare=None, compare_label='comparison', record=None,
                       plasma_nlevels=8, vacuum_nlevels=8, fig=None, ax=None, filename=None):
    r'''! Flux map, \f$ |q| \f$, pressure, \f$ P' \f$ and \f$ FF' \f$ of a gEQDSK file, as stored

    The flux map shows contours of \f$ \hat{\psi} = (\psi - \psi_{axis}) / (\psi_{bry} - \psi_{axis}) \f$ of
    ``PSIRZ`` (``plasma_nlevels`` inside, ``vacuum_nlevels`` outside the boundary), the file's boundary ``RBBBS,
    ZBBBS``, its limiter ``RLIM, ZLIM`` and its axis ``RMAXIS, ZMAXIS``.  The flux functions are plotted on the file's
    uniform \f$ \hat{\psi} \f$ column; ``QPSI`` as \f$ |q| \f$ (the file's sign convention is not changed otherwise),
    ``PRES`` in kPa, ``PPRIME`` and ``FFPRIM`` as stored.  A second file (``compare``) is drawn dashed with its own
    boundary, under ``compare_label``; nothing about it is computed.

    @param gfile gEQDSK file path, or the dict of `TokaMaker.util.read_eqdsk`
    @param label Legend label of ``gfile``
    @param compare Optional second gEQDSK file (path or dict) to overlay
    @param compare_label Legend label of ``compare``
    @param record Optional record of the fit (``record.json`` path or dict): its on-axis value
    ``record['q_axis']['q0']`` is drawn as a marker at \f$ \hat{\psi} = 0 \f$ on the \f$ |q| \f$ panel
    @param plasma_nlevels Number of flux contours inside the boundary (\f$ 0 < \hat{\psi} < 1 \f$)
    @param vacuum_nlevels Number of flux contours outside the boundary (\f$ \hat{\psi} > 1 \f$, up to the map's largest)
    @param fig Figure to draw on (`None`: a new one, or the figure of ``ax``)
    @param ax Dict of axes with the keys of `GFILE_PANELS` (`None`: new axes)
    @param filename Save the figure to this file (`None`: not saved)
    @result ``(fig, ax)``, ``ax`` the dict of panels
    '''
    g = _gfile(gfile)
    rec = _record(record)
    new_axes = ax is None
    fig, ax = _figure(fig, ax, GFILE_PANELS,
                      ([["psi", "q"], ["psi", "pres"], ["psi", "pprime"], ["psi", "ffprim"]], (11, 9)))
    curves = [(g, label, '-', WONG_COLORS[1])]
    if compare is not None:
        curves.append((_gfile(compare), compare_label, '--', WONG_COLORS[2]))
    for i, (gi, lab, style, color) in enumerate(curves):
        r, z = gfile_grid(gi)
        psi_n = (gi['psirz'] - gi['psimag']) / (gi['psibry'] - gi['psimag'])
        if i == 0:
            if plasma_nlevels > 0:
                ax['psi'].contour(r, z, psi_n, levels=np.linspace(0.0, 1.0, plasma_nlevels + 2)[1:-1],
                                  colors=WONG_COLORS[5], linewidths=0.8)
            top = np.nanmax(psi_n)
            if vacuum_nlevels > 0 and top > 1.0:
                ax['psi'].contour(r, z, psi_n, levels=np.linspace(1.0, top, vacuum_nlevels + 2)[1:-1],
                                  colors='0.6', linewidths=0.6)
            if gi.get('nlim', 0) > 0:
                ax['psi'].plot(gi['rzlim'][:, 0], gi['rzlim'][:, 1], color=WONG_COLORS[0], lw=1.5, label='limiter')
        if gi.get('nbbs', 0) > 0:
            ax['psi'].plot(gi['rzout'][:, 0], gi['rzout'][:, 1], style, color=color, lw=2,
                           label=f'{lab}: boundary')
        ax['psi'].plot(gi['raxis'], gi['zaxis'], '+', color=color, ms=10)
        x = gfile_psi_n(gi)
        ax['q'].plot(x, np.abs(gi['qpsi']), style, color=color, label=lab)
        ax['pres'].plot(x, gi['pres'] / 1.0e3, style, color=color, label=lab)
        ax['pprime'].plot(x, gi['pprime'], style, color=color, label=lab)
        ax['ffprim'].plot(x, gi['ffprim'], style, color=color, label=lab)
    q_axis = (rec or {}).get('q_axis') or {}
    if q_axis.get('q0') is not None:
        ax['q'].plot(0.0, abs(q_axis['q0']), 'o', color=WONG_COLORS[4], label="on axis (record: q_axis['q0'])")
    ax['psi'].set_aspect('equal')
    ax['psi'].set_xlabel('R [m]')
    ax['psi'].set_ylabel('Z [m]')
    ax['psi'].legend(loc='upper right', fontsize='small')
    ax['q'].set_ylabel('|q|')
    ax['pres'].set_ylabel('PRES [kPa]')
    ax['pprime'].set_ylabel("P' [Pa/(Wb/rad)]")
    ax['ffprim'].set_ylabel(r"FF' [T$^2$ m$^2$/(Wb/rad)]")
    ax['ffprim'].set_xlabel(r'$\hat{\psi}$')
    if new_axes:     # one psi_N axis, labeled on the lowest panel
        for k in ('q', 'pres', 'pprime'):
            ax[k].tick_params(labelbottom=False)
    ax['q'].legend(fontsize='small')
    for k in GFILE_PANELS[1:]:
        ax[k].grid(True, ls=':')
    _save(fig, filename)
    return fig, ax


def plot_pfile_summary(pfile, gfile=None, record=None, fig=None, ax=None, filename=None):
    r'''! Densities, temperatures and pressures of an Osborne p-file, as stored

    Panels: ``density`` (``ne``, ``ni``), ``temperature`` (``te``, ``ti``), ``density_minor`` (``nz1``, ``nb``) and
    ``pressure`` (``ptot``, ``pb`` and the thermal part ``ptot - pb``); each in the file's own units (densities in
    \f$ 10^{20} \f$ m\f$^{-3}\f$, temperatures in keV, pressures in kPa) on the file's \f$ \hat{\psi} \f$ column.  A block
    the file does not hold is left out.

    A kinetic fit's p-file does not carry the pressure factor ``s_press``; its gEQDSK file does (``PRES = s_press x
    ptot``).  With ``gfile`` that file's ``PRES`` is drawn dashed on the pressure panel and labeled so; neither curve
    is rescaled.  With ``record`` the label states the value ``record['params']['s_press']``.

    @param pfile p-file path, or the dict of `kinetic.pfile.read_pfile`
    @param gfile Optional gEQDSK file (path or dict) whose ``PRES`` is overlaid
    @param record Optional record of the fit (``record.json`` path or dict), for the value of ``s_press``
    @param fig Figure to draw on (`None`: a new one, or the figure of ``ax``)
    @param ax Dict of axes with the keys of `PFILE_PANELS` (`None`: new axes)
    @param filename Save the figure to this file (`None`: not saved)
    @result ``(fig, ax)``, ``ax`` the dict of panels
    '''
    b = _pfile(pfile)['blocks']
    rec = _record(record)
    fig, ax = _figure(fig, ax, PFILE_PANELS, ([["density", "temperature"], ["density_minor", "pressure"]], (10, 7)))

    def curve(panel, key, label, color, values=None):
        if key not in b:
            return
        y = b[key]['value'] if values is None else values
        ax[panel].plot(b[key]['psinorm'], y, color=color, label=label)

    curve('density', 'ne', r'$n_e$ (ne)', WONG_COLORS[1])
    curve('density', 'ni', r'$n_i$ (ni, thermal main ion)', WONG_COLORS[2])
    curve('temperature', 'te', r'$T_e$ (te)', WONG_COLORS[1])
    curve('temperature', 'ti', r'$T_i$ (ti)', WONG_COLORS[2])
    curve('density_minor', 'nz1', 'impurity (nz1)', WONG_COLORS[3])
    curve('density_minor', 'nb', 'fast ions (nb)', WONG_COLORS[4])
    curve('pressure', 'ptot', 'p-file ptot (without s_press)', WONG_COLORS[0])
    if 'ptot' in b and 'pb' in b and np.array_equal(b['ptot']['psinorm'], b['pb']['psinorm']):
        curve('pressure', 'ptot', 'thermal (ptot - pb)', WONG_COLORS[1],
              values=b['ptot']['value'] - b['pb']['value'])
    curve('pressure', 'pb', 'fast ions (pb)', WONG_COLORS[4])
    if gfile is not None:
        g = _gfile(gfile)
        s = ((rec or {}).get('params') or {}).get('s_press')
        lab = 'g-file PRES (= s_press x ptot)' if s is None else f'g-file PRES (= s_press x ptot, s_press = {s:.4f})'
        ax['pressure'].plot(gfile_psi_n(g), g['pres'] / 1.0e3, '--', color=WONG_COLORS[2], label=lab)
    for panel, ylabel in (('density', r'n [$10^{20}$ m$^{-3}$]'), ('temperature', 'T [keV]'),
                          ('density_minor', r'n [$10^{20}$ m$^{-3}$]'), ('pressure', 'p [kPa]')):
        ax[panel].set_ylabel(ylabel)
        ax[panel].grid(True, ls=':')
        if ax[panel].get_lines():
            ax[panel].legend(fontsize='small')
    for panel in ('density_minor', 'pressure'):
        ax[panel].set_xlabel(r'$\hat{\psi}$')
    _save(fig, filename)
    return fig, ax


def fit_residuals(record):
    r'''! Normalized residuals of the record's constraint table, per group

    The residual of a used channel is ``weight * (reconstructed - measured) / measured_error_upper``, the quantity whose
    square is the table's ``chi_squared``.

    @param record Record of the fit (``record.json`` path or dict): the DIII-D front end's record (the table at
    ``record['fit_record']['constraints']``) or the record of ``kinetic_reconstruction.run()`` (the table at
    ``record['constraints']``)
    @result Dict ``{group: (sources, residuals)}`` in the table's order, group names as in ``record['chi2']``
    '''
    rec = _record(record)
    table = ((rec or {}).get('fit_record') or {}).get('constraints') or (rec or {}).get('constraints')
    if not table:
        raise ValueError("record: no constraint table (record['fit_record']['constraints'] or "
                         f"record['constraints']); status {(rec or {}).get('status')!r}")
    out = {}
    for g, rows in table.items():
        r = np.array([c['weight'] * (c['reconstructed'] - c['measured']) / c['measured_error_upper'] for c in rows],
                     dtype=float)
        out[CONSTRAINT_GROUP_NAMES.get(g, g)] = ([str(c['source']) for c in rows], r)
    return out


def plot_fit_summary(record, fig=None, ax=None, filename=None):
    r'''! Normalized residuals per channel and \f$ \chi^2 \f$ per channel of each group, from a fit's record

    Panel ``residual``: the normalized residual (:func:`fit_residuals`) of every used channel, the groups side by side
    in the order of ``record['fit_record']['constraints']``, one color per group.  Panel ``chi2``: \f$ \chi^2 / n \f$
    of each group of ``record['chi2']['scored_all']`` with channels (``n`` above each bar; ``total`` drawn as a
    horizontal line, not as a bar); the groups the fit was fitted to (``record['chi2']['fit_groups']``) are filled,
    the groups only scored are hatched.  These \f$ \chi^2 / n \f$ divide by the channel count and are descriptive
    (``record['chi2']['scored_all_dof']['note']``); the fit's \f$ \chi^2 \f$ per degree of freedom is
    ``record['chi2']['chi2_per_dof']``.

    @param record Record of the fit (``record.json`` path or dict)
    @param fig Figure to draw on (`None`: a new one, or the figure of ``ax``)
    @param ax Dict of axes with the keys of `FIT_PANELS` (`None`: new axes)
    @param filename Save the figure to this file (`None`: not saved)
    @result ``(fig, ax)``, ``ax`` the dict of panels
    '''
    rec = _record(record)
    res = fit_residuals(rec)
    chi2 = rec.get('chi2') or rec.get('chi2_detail') or {}
    fig, ax = _figure(fig, ax, FIT_PANELS, ([["residual", "chi2"]], (12, 4.5)))
    colors = {g: WONG_COLORS[(i + 1) % len(WONG_COLORS)] for i, g in enumerate(res)}
    start = 0
    for g, (_, r) in res.items():
        ax['residual'].plot(start + np.arange(r.size), r, 'o', ms=4, color=colors[g], label=f'{g} ({r.size})')
        start += r.size
    ax['residual'].axhline(0.0, color=WONG_COLORS[0], lw=0.8)
    ax['residual'].set_xlabel('channel (used channels, groups side by side)')
    ax['residual'].set_ylabel(r'(model $-$ measured) / $\sigma$')
    ax['residual'].grid(True, ls=':')
    ax['residual'].legend(fontsize='small')
    scored = {k: v for k, v in (chi2.get('scored_all') or {}).items() if k != 'total' and v.get('n')}
    fitted = set(chi2.get('fit_groups') or {})
    names = list(scored)
    bars = ax['chi2'].bar(names, [scored[k]['chi2_per_n'] for k in names],
                          color=[colors.get(k, WONG_COLORS[6]) for k in names], edgecolor=WONG_COLORS[0])
    for bar, k in zip(bars, names):
        if k not in fitted:
            bar.set_hatch('//')
            bar.set_alpha(0.6)
        ax['chi2'].annotate(f"n={scored[k]['n']}", (bar.get_x() + 0.5 * bar.get_width(), bar.get_height()),
                            ha='center', va='bottom', fontsize='small')
    if any(k not in fitted for k in names):
        from matplotlib.patches import Patch
        ax['chi2'].add_artist(ax['chi2'].legend(handles=[Patch(facecolor='white', edgecolor=WONG_COLORS[0],
                                                               hatch='//', label='scored, not fitted')],
                                                loc='upper left', fontsize='small'))
    total = (chi2.get('scored_all') or {}).get('total') or {}
    if total.get('n'):
        ax['chi2'].axhline(total['chi2_per_n'], ls='--', color=WONG_COLORS[0],
                           label=f"total (n={total['n']})")
        ax['chi2'].legend(loc='best', fontsize='small')
    ax['chi2'].margins(y=0.15)
    ax['chi2'].set_ylabel(r'$\chi^2$ / channel')
    ax['chi2'].set_xticks(np.arange(len(names)))
    ax['chi2'].set_xticklabels(names, rotation=45, ha='right', rotation_mode='anchor')
    ax['chi2'].grid(True, ls=':', axis='y')
    _save(fig, filename)
    return fig, ax
