#!/usr/bin/env python3
"""Evaluation of the MED-12 ocean of RegCM-ES.

    run_eval.py config.yaml [block ...]

Blocks: regions, drift, straits, budget, rivers (default: all, in this
order; rivers needs the 'rivers' section of the config).
Each block writes its numbers to <output>/data/<block>.nc and its figures
to <output>/figures; the integrated metrics, with the reference values,
go to <output>/tables/metrics.csv.  A block reuses the data of the
blocks before it if they are already written; delete the files, or pass
--redo, to compute them again (after new years of output, for instance).
"""

import argparse
import os
import sys
import time

import numpy as np
import pandas as pd
import xarray as xr
import yaml

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from medeval import (grid as mgrid, sections as msec, regions as mreg,
                     drift as mdrift, straits as mstraits,
                     budget as mbudget, rivers as mrivers, plots,
                     reference)

BLOCKS = ('regions', 'drift', 'straits', 'budget', 'rivers')


def log(msg):
    print(time.strftime('%H:%M:%S'), msg, flush=True)


class Context:
    def __init__(self, cfg, redo):
        self.cfg = cfg
        self.redo = redo
        self.done = set()
        out = cfg['output']
        self.dirs = {k: os.path.join(out, k) for k in
                     ('data', 'figures', 'tables', 'cache')}
        for d in self.dirs.values():
            os.makedirs(d, exist_ok=True)
        m = cfg['model']
        self.root = m['root']
        self.label = m.get('label', 'model')
        p = cfg.get('period', {}) or {}
        self.start, self.end = p.get('start'), p.get('end')
        c = cfg.get('constants', {}) or {}
        self.rho0 = c.get('rho0', 999.8)
        self.cp = c.get('cp', 3994.0)
        log('grid')
        self.grid = mgrid.load(os.path.join(self.dirs['cache'], 'grid.nc'),
                               m.get('grid_dir'))
        self.sections = msec.build_all(self.grid)
        self.labels, self.names = mreg.basins(self.grid, self.sections)
        self.masks = mreg.basin_masks(self.labels, self.names)
        self.sides = mbudget.strait_sides(self.sections, self.labels,
                                          self.names)

    def data(self, name):
        return os.path.join(self.dirs['data'], f'{name}.nc')

    def cached(self, name):
        if name in self.done:
            return True
        self.done.add(name)
        return os.path.exists(self.data(name)) and not self.redo


def block_regions(ctx):
    g = ctx.grid
    rows = []
    for name, s in ctx.sections.items():
        neg, pos = ctx.sides[name]
        prof = s.depth_profile_area()
        nlev = int((prof > 0).sum())
        # max_depth_m: bottom of the deepest model level with wet faces
        # (a level interface, not the partial-cell depth)
        rows.append(dict(section=name, faces=s.nfaces, area_m2=s.area(),
                         max_depth_m=g.RF[nlev], from_basin=neg,
                         to_basin=pos, comment=s.comment))
    pd.DataFrame(rows).to_csv(os.path.join(ctx.dirs['tables'],
                                           'sections.csv'), index=False)
    rows = [dict(basin=n, wet_cells=int(m.sum()),
                 area_km2=g.RAC[m].sum() / 1e6,
                 volume_km3=(g.volume * m[None]).sum() / 1e9)
            for n, m in ctx.masks.items()]
    rows.append(dict(basin='unassigned',
                     wet_cells=mreg.unassigned(g, ctx.labels)))
    pd.DataFrame(rows).to_csv(os.path.join(ctx.dirs['tables'],
                                           'basins.csv'), index=False)
    plots.section_map(g, ctx.sections, ctx.labels, ctx.names,
                      ctx.dirs['figures'])
    shp = ctx.cfg.get('subbasins_shapefile')
    if shp:
        sub, snames = mreg.subbasins(g, shp, ctx.labels)
        xr.Dataset({'basin': (('j', 'i'), ctx.labels),
                    'subbasin': (('j', 'i'), sub)},
                   attrs={'basins': ','.join(ctx.names),
                          'subbasins': ','.join(snames)}
                   ).to_netcdf(ctx.data('regions'))


def drift_masks(ctx):
    regs = ctx.cfg.get('drift_regions',
                       ['MED', 'WMED', 'EMED', 'Adriatic', 'BlackSea'])
    masks = {r: ctx.masks[r] for r in regs if r in ctx.masks}
    if os.path.exists(ctx.data('regions')):
        r = xr.open_dataset(ctx.data('regions'))
        snames = r.attrs['subbasins'].split(',')
        for s in ctx.cfg.get('drift_subbasins', []):
            k = snames.index(s)
            masks[s] = (r['subbasin'].values == k) & ctx.masks['MED']
    return masks


def block_drift(ctx):
    if ctx.cached('drift'):
        return xr.open_dataset(ctx.data('drift'))
    log('drift')
    ds = mdrift.drift(ctx.root, ctx.grid, drift_masks(ctx), ctx.start,
                      ctx.end, ctx.rho0, ctx.cp)
    ds.to_netcdf(ctx.data('drift'))
    regs = list(ds.region.values)
    plots.drift(ds, regs, ctx.dirs['figures'], ctx.label)
    return ds


def block_straits(ctx):
    if ctx.cached('straits'):
        return xr.open_dataset(ctx.data('straits'))
    log('straits')
    ds = mstraits.transports(ctx.root, ctx.grid, ctx.sections, ctx.start,
                             ctx.end, ctx.rho0, ctx.cp)
    ds.to_netcdf(ctx.data('straits'))
    plots.straits(ds, ctx.dirs['figures'], ctx.label)
    return ds


def block_budget(ctx):
    dr = block_drift(ctx)
    tr = block_straits(ctx)
    regs = [r for r in ctx.cfg.get('budget_regions',
            ['MED', 'WMED', 'EMED', 'Adriatic', 'BlackSea'])
            if r in dr.region.values]
    log('budget')
    masks = {r: ctx.masks[r] for r in regs}
    surf = mbudget.surface_integrals(ctx.root, ctx.grid, masks, ctx.start,
                                     ctx.end, ctx.rho0)
    from medeval import io
    seconds = io.month_lengths(io.open_var(ctx.root, 'thltf',
                                           start=ctx.start, end=ctx.end))
    ds = mbudget.budgets(dr, tr, surf, ctx.sides, ctx.grid, ctx.masks,
                         regs, seconds)
    ds.to_netcdf(ctx.data('budget'))
    for r in regs:
        plots.budget(ds, ctx.dirs['figures'], ctx.label, r)
    return ds


def block_rivers(ctx):
    rc = ctx.cfg.get('rivers')
    if not rc:
        log('rivers: no rivers section in the config, skipped')
        return None
    if ctx.cached('rivers'):
        return xr.open_dataset(ctx.data('rivers'))
    log('rivers: routing')
    g = mrivers.read_static(rc['static'])
    chym, ocean, outlets = mrivers.routing(
        ctx.root, ctx.grid, ctx.labels, ctx.names, ctx.start, ctx.end,
        g['lon'], g['lat'])
    for df in (chym, ocean):
        df['MED'] = df[[b for b in ('WMED', 'EMED', 'Adriatic')
                        if b in df]].sum(axis=1)
    t = chym.index.intersection(ocean.index)
    basins = list(chym.columns)
    ds = xr.Dataset(
        {'chym': (('time', 'basin'), chym.loc[t, basins].values,
                  {'units': 'm3 s-1',
                   'long_name': 'discharge of the CHyM outlets nearest to '
                                'the basin'}),
         'ocean': (('time', 'basin'), ocean.loc[t, basins].values,
                   {'units': 'm3 s-1',
                    'long_name': 'river water received by MITgcm in the '
                                 'basin (frivo times cell area)'}),
         'unassigned': (('time',), ocean.loc[t, 'unassigned'].values,
                        {'units': 'm3 s-1',
                         'long_name': 'river water on MITgcm cells of no '
                                      'basin'})},
        coords={'time': t.values, 'basin': basins})
    ds.to_netcdf(ctx.data('rivers'))
    outlets.to_csv(os.path.join(ctx.dirs['tables'], 'rivers_outlets.csv'),
                   index=False, float_format='%.4g')
    plots.rivers_routing(chym.loc[t], ocean.loc[t], ctx.dirs['figures'],
                         ctx.label)
    log('rivers: GRDC stations')
    rows = mrivers.stations(rc, ctx.root, ctx.start, ctx.end)
    mrivers.station_table(rows).to_csv(
        os.path.join(ctx.dirs['tables'], 'rivers_stations.csv'),
        index=False, float_format='%.4g')
    plots.rivers_stations(rows, ctx.dirs['figures'], ctx.label)
    return ds


def whole_years(ds):
    """ds cut to complete calendar years (all of them if there are none)."""
    t = pd.DatetimeIndex(ds.time.values)
    years = [y for y in sorted(set(t.year)) if (t.year == y).sum() == 12]
    if not years:
        return ds
    return ds.sel(time=slice(f'{years[0]}-01', f'{years[-1]}-12'))


def metrics(ctx):
    """Time means of the integrated metrics next to the references.

    Means are over complete calendar years, so that the seasonal cycle
    does not bias them (a period of 33 months has one winter too many).
    """
    rows = []
    period = None
    if os.path.exists(ctx.data('straits')):
        tr = whole_years(xr.open_dataset(ctx.data('straits')))
        period = (str(tr.time.values[0])[:7], str(tr.time.values[-1])[:7])
        for name in tr.section.values:
            for m in ('inflow', 'outflow', 'net'):
                v = tr[m].sel(section=name)
                rows.append(dict(metric=f'{name} {m}',
                                 model=float(v.mean()),
                                 model_std_monthly=float(v.std()),
                                 units='Sv'))
            rows.append(dict(metric=f'{name} heat',
                             model=float(tr['heat'].sel(section=name)
                                         .mean()), units='TW'))
    if os.path.exists(ctx.data('budget')):
        b = whole_years(xr.open_dataset(ctx.data('budget')))
        for r in b.region.values:
            d = b.sel(region=r)
            for v, nm in (('heat_surface_per_area', 'surface heat flux'),
                          ('qnet_surface_per_area', 'surface Qnet'),
                          ('heat_lateral_per_area', 'strait heat input'),
                          ('heat_residual_per_area', 'heat residual'),
                          ('EmPmR', 'E-P-R')):
                if v in d:
                    rows.append(dict(metric=f'{r} {nm}',
                                     model=float(d[v].mean()),
                                     units=d[v].attrs.get('units', '')))
    if os.path.exists(ctx.data('rivers')):
        rv = whole_years(xr.open_dataset(ctx.data('rivers')))
        if period is None:
            period = (str(rv.time.values[0])[:7], str(rv.time.values[-1])[:7])
        k = 365.25 * 86400.0 / 1.0e9
        for b in rv.basin.values:
            if float(abs(rv['chym'].sel(basin=b)).sum()) == 0.0 and \
                    float(abs(rv['ocean'].sel(basin=b)).sum()) == 0.0:
                continue
            rows.append(dict(metric=f'{b} river discharge',
                             model=float(rv['chym'].sel(basin=b).mean()) * k,
                             units='km3 yr-1'))
            rows.append(dict(metric=f'{b} river received by the ocean',
                             model=float(rv['ocean'].sel(basin=b).mean()) * k,
                             units='km3 yr-1'))
        rows.append(dict(metric='river water on no basin',
                         model=float(rv['unassigned'].mean()) * k,
                         units='km3 yr-1'))
    df = pd.DataFrame(rows)
    if df.empty:
        return
    ref = reference.table().rename(columns={'value': 'reference',
                                            'units': 'ref_units'})
    df = df.merge(ref, on='metric', how='left')
    df.insert(0, 'period', f'{period[0]}..{period[1]}' if period else '')
    df.to_csv(os.path.join(ctx.dirs['tables'], 'metrics.csv'), index=False,
              float_format='%.4g')
    log(f'metrics: {len(df)} rows')


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[1])
    ap.add_argument('config')
    ap.add_argument('blocks', nargs='*', default=list(BLOCKS))
    ap.add_argument('--redo', action='store_true',
                    help='compute again the data already written')
    a = ap.parse_args()
    with open(a.config) as f:
        cfg = yaml.safe_load(f)
    ctx = Context(cfg, a.redo)
    for b in a.blocks:
        if b not in BLOCKS:
            sys.exit(f'unknown block {b}; blocks are {BLOCKS}')
        globals()[f'block_{b}'](ctx)
    metrics(ctx)
    log('done')


if __name__ == '__main__':
    main()
