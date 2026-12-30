"""Figures of the evaluation blocks."""

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from . import reference

COLORS = {'surface': '#d62728', 'intermediate': '#2ca02c',
          'deep': '#1f77b4', 'column': 'k'}


def _save(fig, path):
    fig.savefig(path, dpi=130, bbox_inches='tight')
    plt.close(fig)


def _ref_band(ax, metric, t):
    for r in reference.lookup(metric):
        ax.axhspan(r['low'], r['high'], color='0.85', zorder=0)
        ax.axhline(r['value'], color='0.5', lw=0.8, ls='--', zorder=0)
        ax.text(t[0], r['value'], ' ' + r['source'].split(',')[0],
                fontsize=6, va='bottom', color='0.35')


def drift(ds, regions, outdir, label):
    for var, units in (('thetao', 'degC'), ('so', 'g/kg')):
        fig, axes = plt.subplots(len(regions), 4, figsize=(16, 2.2 *
                                 len(regions)), sharex=True, squeeze=False)
        for r, reg in enumerate(regions):
            for c, layer in enumerate(ds.layer.values):
                ax = axes[r, c]
                y = ds[var].sel(region=reg, layer=layer)
                ax.plot(ds.time.values, y, color=COLORS.get(layer, 'k'))
                if r == 0:
                    ax.set_title(layer)
                if c == 0:
                    ax.set_ylabel(f'{reg}\n{units}')
        fig.suptitle(f'{label}: volume mean {var} by layer')
        fig.autofmt_xdate()
        _save(fig, f'{outdir}/drift_{var}.png')


def straits(ds, outdir, label):
    t = ds.time.values
    names = list(ds.section.values)
    fig, axes = plt.subplots(len(names), 1, figsize=(10, 2.3 * len(names)),
                             sharex=True)
    for ax, name in zip(np.atleast_1d(axes), names):
        d = ds.sel(section=name)
        ax.plot(t, d['inflow'], color='#d62728', label='inflow')
        ax.plot(t, d['outflow'], color='#1f77b4', label='outflow')
        ax.plot(t, d['net'], color='k', label='net')
        for m in ('inflow', 'outflow', 'net'):
            _ref_band(ax, f'{name} {m}', t)
        ax.axhline(0, color='0.6', lw=0.5)
        ax.set_ylabel(f'{name}\nSv')
    np.atleast_1d(axes)[0].legend(ncol=3, fontsize=7, loc='upper right')
    fig.suptitle(f'{label}: strait transports (positive into the basin of '
                 'the section comment)')
    fig.autofmt_xdate()
    _save(fig, f'{outdir}/straits_transport.png')

    # mean profiles of the exchange
    fig, axes = plt.subplots(1, len(names), figsize=(2.6 * len(names), 4))
    for ax, name in zip(np.atleast_1d(axes), names):
        p = ds['profile'].sel(section=name).mean('time') * 1.0e3
        z = ds.depth.values
        ok = np.abs(p.values) > 0
        if ok.any():
            kmax = np.nonzero(ok)[0].max() + 1
            ax.plot(p.values[:kmax], z[:kmax], 'k')
            ax.invert_yaxis()
        ax.axvline(0, color='0.6', lw=0.5)
        ax.set_title(name, fontsize=9)
        ax.set_xlabel('mSv per level')
    np.atleast_1d(axes)[0].set_ylabel('depth (m)')
    _save(fig, f'{outdir}/straits_profiles.png')


def budget(ds, outdir, label, region='MED'):
    d = ds.sel(region=region)
    t = d.time.values
    fig, axes = plt.subplots(2, 1, figsize=(10, 6), sharex=True)
    ax = axes[0]
    for v, c, lab in (('heat_surface_per_area', '#d62728', 'surface TFLUX'),
                      ('heat_lateral_per_area', '#1f77b4', 'straits'),
                      ('heat_tendency_per_area', 'k', 'd(OHC)/dt'),
                      ('heat_residual_per_area', '0.5', 'residual')):
        ax.plot(t, d[v], color=c, label=lab)
    ax.axhline(0, color='0.6', lw=0.5)
    ax.set_ylabel('W m-2')
    ax.legend(ncol=4, fontsize=7)
    ax.set_title(f'{region} heat budget')
    ax = axes[1]
    ax.plot(t, d['EmPmR'], color='#2ca02c', label='E-P-R')
    _ref_band(ax, f'{region} E-P-R', t)
    ax.set_ylabel('m/yr')
    ax.legend(fontsize=7)
    fig.suptitle(label)
    fig.autofmt_xdate()
    _save(fig, f'{outdir}/budget_{region}.png')


def section_map(grid, sections, labels, names, outdir):
    """Map of the basins and the faces of each section, to check them."""
    fig, ax = plt.subplots(figsize=(16, 7))
    # wet cells only: the blank tiles have XC = YC = 0, which pcolormesh
    # would stretch across the map
    w = grid.wet
    ax.scatter(grid.XC[w], grid.YC[w], c=np.where(labels[w] >= 0,
               labels[w], 9), s=0.3, marker='s', cmap='tab10', vmin=0,
               vmax=9, linewidths=0)
    for k, n in enumerate(names):
        jj, ii = np.nonzero(labels == k)
        if jj.size:
            m = jj.size // 2
            ax.text(grid.XC[jj[m], ii[m]], grid.YC[jj[m], ii[m]], n,
                    fontsize=9, weight='bold')
    for name, s in sections.items():
        ju, iu, _ = s.u
        jv, iv, _ = s.v
        ax.plot(grid.XG[ju, iu], grid.YG[ju, iu], 'k.', ms=2)
        ax.plot(grid.XG[jv, iv], grid.YG[jv, iv], 'k.', ms=2)
        ax.plot([s.p1[0], s.p2[0]], [s.p1[1], s.p2[1]], 'r-', lw=0.8)
        ax.text(s.p2[0], s.p2[1], name, fontsize=7, color='r')
    ax.set_xlim(-11, 43)
    ax.set_ylim(30, 48)
    ax.set_aspect(1.25)
    _save(fig, f'{outdir}/basins_sections.png')
