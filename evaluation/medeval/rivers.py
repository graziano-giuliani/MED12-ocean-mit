"""Rivers: CHyM discharge against GRDC, and the routing of the outlets to
the ocean basins.

Stations (adapted from CHyM-roff run/grdc_plot.py)
  The model cell of a GRDC station is the routed land cell, within
  search_km of the station, whose upstream area (dra + own cell area of
  the CHyM static file) is closest to the GRDC catchment area, with a
  penalty of dist_weight per km, so that another river of similar size
  further away is not chosen.  The observations are cut to the model
  period if they overlap it for at least min_overlap_years, else the
  whole record is used (and the panel says so).  Statistics: monthly
  climatology with the 10-90 % range of the monthly means across years,
  ratio of the means, correlation of the seasonal cycle and, on the
  overlapping months, correlation and KGE.  The model series is the
  daily CORDEX variable friver (discharge leaving the cell).

Routing
  RegESM gives the discharge of every CHyM outlet to the nearest ocean
  point within RiverMaxDist (50 km), as a surface fresh-water flux.  Here
  every outlet (daily rivo > 0 at least once) is given to the basin of
  its nearest wet MITgcm cell, and the discharge leaving CHyM into each
  basin is compared with the river flux MITgcm received there (monthly
  frivo times the cell area).  A difference means outlets dropped (too
  far from the ocean) or given to the wrong basin.

GRDC data cannot be redistributed: they are only read here.
"""

import glob
import os
import re

import numpy as np
import pandas as pd
import xarray as xr
from netCDF4 import Dataset, num2date
from scipy.spatial import cKDTree

from . import io

R_EARTH = 6371.0


# ----------------------------------------------------------- GRDC readers
def _nc_str(d, name, k):
    if name not in d.variables:
        return '?'
    v = d[name][k]
    if isinstance(v, str):
        return v.strip()
    return b''.join(np.ma.filled(v, b' ')).decode('latin-1').strip()


def _factor(units, where):
    """Factor converting GRDC discharge to m3/s."""
    u = (units or '').lower().replace(' ', '').replace('³', '3')
    u = u.replace('^', '').replace('s-1', '/s').replace('sec', 's')
    if u in ('m3/s', ''):
        return 1.0
    if u == 'l/s':
        return 1.0e-3
    raise ValueError(f"unknown discharge unit '{units}' in {where}")


def _read_netcdf(path):
    out = []
    with Dataset(path) as d:
        tv = d['time']
        units = tv.units.strip()
        if units.lower().startswith('days since'):
            # days in datetime64[D]: nanoseconds overflow after 292 years
            base = np.datetime64(units.split('since', 1)[1].strip()[:10], 'D')
            days = np.asarray(tv[:], dtype=np.int64).astype('timedelta64[D]')
            idx = pd.DatetimeIndex((base + days).astype('datetime64[ns]'))
        else:
            cal = getattr(tv, 'calendar', 'standard')
            t = num2date(tv[:], units, cal, only_use_cftime_datetimes=False)
            idx = pd.to_datetime([str(x)[:10] for x in t])
        q = d['runoff_mean']
        fac = _factor(getattr(q, 'units', ''), path)
        tfirst = q.shape[0] == len(idx)
        ids = d['id'][:]
        area = d['area'][:] if 'area' in d.variables else None
        for k in range(len(ids)):
            out.append(dict(
                id=str(int(ids[k])), river=_nc_str(d, 'river_name', k),
                station=_nc_str(d, 'station_name', k),
                lat=float(d['geo_y'][k]), lon=float(d['geo_x'][k]),
                area=float(area[k]) if area is not None else np.nan,
                src=path, k=k, tfirst=tfirst, index=idx, factor=fac))
    return out


def _read_ascii(path):
    meta = {}
    keys = {'GRDC-No.': 'id', 'River': 'river', 'Station': 'station',
            'Latitude (DD)': 'lat', 'Longitude (DD)': 'lon',
            'Catchment area': 'area', 'Unit of measure': 'units'}
    rows = []
    with open(path, encoding='latin-1') as f:
        for line in f:
            if line.startswith('#'):
                for k, v in keys.items():
                    if line[1:].strip().startswith(k):
                        meta[v] = line.split(':', 1)[1].strip()
                continue
            m = re.match(r'\s*(\d{4}-\d{2}-\d{2})\s*;[^;]*;\s*([-\d.eE+]+)',
                         line)
            if m:
                rows.append((m.group(1), float(m.group(2))))
    if not rows or 'lat' not in meta:
        return None
    s = pd.Series([v for _, v in rows],
                  index=pd.to_datetime([d for d, _ in rows]), dtype=float)
    s[s < 0] = np.nan
    s = s * _factor(meta.get('units'), path)
    try:
        area = float(re.findall(r'[-\d.]+', meta.get('area', ''))[0])
    except IndexError:
        area = np.nan
    return dict(id=str(meta.get('id', os.path.basename(path))),
                river=meta.get('river', '?'), station=meta.get('station', '?'),
                lat=float(meta['lat']), lon=float(meta['lon']), area=area,
                src=path, series=s)


def read_stations(path):
    """Metadata of the GRDC stations in a file or a directory of files.

    The series of the netCDF stations are read later, only for the
    stations used (load_series)."""
    paths = [path] if os.path.isfile(path) else \
        sorted(glob.glob(os.path.join(path, '*')))
    out = []
    for p in paths:
        if p.endswith('.nc'):
            out += _read_netcdf(p)
        elif p.endswith('.txt'):
            s = _read_ascii(p)
            if s is not None:
                out.append(s)
    for s in out:
        if not (s['area'] > 0):
            s['area'] = np.nan
    return out


def load_series(st):
    """Monthly means (m3/s) of a station; daily data need 80 % valid days."""
    if 'series' not in st:
        with Dataset(st['src']) as d:
            q = d['runoff_mean']
            x = q[:, st['k']] if st['tfirst'] else q[st['k'], :]
        x = np.ma.filled(x.astype(float), np.nan) * st['factor']
        s = pd.Series(x, index=st['index'])
        s[s < 0] = np.nan
        st['series'] = s
    ser = st['series']
    if len(ser) > 1 and \
            np.median(np.diff(ser.index.values)) <= np.timedelta64(1, 'D'):
        ok = ser.resample('MS').count() >= 0.8 * ser.resample('MS').size()
        return ser.resample('MS').mean().where(ok)
    return ser.resample('MS').mean()


# ----------------------------------------------------------- model side
def gc_km(lat1, lon1, lat2, lon2):
    p1, p2 = np.radians(lat1), np.radians(lat2)
    dl = np.radians(lon2 - lon1)
    a = np.sin((p2 - p1) / 2) ** 2 + \
        np.cos(p1) * np.cos(p2) * np.sin(dl / 2) ** 2
    return 2 * R_EARTH * np.arcsin(np.sqrt(np.minimum(a, 1.0)))


def read_static(path):
    with Dataset(path) as d:
        g = {v: np.asarray(d[v][:]) for v in
             ('lon', 'lat', 'lus', 'fdm', 'dra', 'aer')}
    if g['lon'].ndim == 1:
        g['lon'], g['lat'] = np.meshgrid(g['lon'], g['lat'])
    g['routed'] = (g['lus'] != 15) & (g['fdm'] >= 1) & (g['fdm'] <= 9)
    g['upa'] = g['dra'] + g['aer']
    return g


def match_cell(st, g, search_km, dist_weight, override=None):
    if override and int(st['id']) in override:
        i, j = override[int(st['id'])]
        return j, i, 'override'
    d = gc_km(st['lat'], st['lon'], g['lat'], g['lon'])
    cand = (d <= search_km) & g['routed']
    if not cand.any():
        return None
    if np.isfinite(st['area']):
        score = np.where(cand, np.abs(np.log(g['upa'] / st['area'])) +
                         dist_weight * d, np.inf)
    else:
        score = np.where(cand, -g['upa'], np.inf)
    j, i = np.unravel_index(np.argmin(score), score.shape)
    return j, i, 'auto'


def _file_times(d):
    tv = d['time']
    cal = getattr(tv, 'calendar', 'standard')
    t = num2date(tv[:], tv.units, cal, only_use_cftime_datetimes=False)
    return pd.DatetimeIndex([pd.Timestamp(str(x)[:10]) for x in t])


def _year_files(root, var, start, end):
    """Daily CORDEX files of var overlapping [start, end] ('YYYY-MM')."""
    y0 = int(start[:4]) if start else -9999
    y1 = int(end[:4]) if end else 9999
    out = []
    for f in io.files(root, var, 'day'):
        a, b = os.path.basename(f)[:-3].rsplit('_', 1)[1].split('-')
        if int(b[:4]) >= y0 and int(a[:4]) <= y1:
            out.append(f)
    return out


def point_series(root, cells, start, end, var='friver'):
    """Daily series of var at the (j, i) cells of the CHyM grid."""
    cells = list(dict.fromkeys(cells))
    data = {c: [] for c in cells}
    times = []
    for f in _year_files(root, var, start, end):
        with Dataset(f) as d:
            times.append(_file_times(d))
            v = d[var]
            for (j, i) in cells:
                data[(j, i)].append(
                    np.ma.filled(v[:, j, i].astype(float), np.nan))
    idx = times[0].append(times[1:]) if len(times) > 1 else times[0]
    out = {}
    for c in cells:
        s = pd.Series(np.concatenate(data[c]), index=idx).sort_index()
        s = s[~s.index.duplicated()]
        out[c] = s.loc[start:end] if (start or end) else s
    return out


def climatology(monthly):
    g = monthly.groupby(monthly.index.month)
    return (g.mean().reindex(range(1, 13)),
            g.quantile(0.10).reindex(range(1, 13)),
            g.quantile(0.90).reindex(range(1, 13)))


def kge(sim, obs):
    r = np.corrcoef(sim, obs)[0, 1]
    beta = sim.mean() / obs.mean()
    gamma = (sim.std() / sim.mean()) / (obs.std() / obs.mean())
    return 1 - np.sqrt((r - 1) ** 2 + (beta - 1) ** 2 + (gamma - 1) ** 2), r


def stations(cfg, root, start, end):
    """Matched stations with their statistics (list of dicts)."""
    g = read_static(cfg['static'])
    search_km = float(cfg.get('search_km', 30.0))
    dist_weight = float(cfg.get('dist_weight', 0.02))
    min_years = float(cfg.get('min_overlap_years', 1.5))
    override = {int(k): tuple(v) for k, v in
                (cfg.get('cell_override') or {}).items()}
    regulated = {str(x).upper() for x in cfg.get('regulated', [])}
    allst = read_stations(cfg['grdc'])
    chosen = []
    for key in cfg.get('stations', []):
        if isinstance(key, int) or str(key).isdigit():
            cand = [s for s in allst if s['id'] == str(key)]
        else:
            cand = [s for s in allst
                    if s['station'].upper() == str(key).upper()]
        cand = [s for s in cand if match_cell(s, g, search_km, dist_weight,
                                              override)]
        if not cand:
            print(f'rivers: station {key} not found or outside the domain')
            continue
        chosen.append(max(cand, key=lambda s: np.nan_to_num(s['area'])))
    for st in chosen:
        j, i, how = match_cell(st, g, search_km, dist_weight, override)
        st.update(j=j, i=i, how=how, mlat=g['lat'][j, i],
                  mlon=g['lon'][j, i], marea=g['upa'][j, i],
                  dist=gc_km(st['lat'], st['lon'], g['lat'][j, i],
                             g['lon'][j, i]))
    sim = point_series(root, [(s['j'], s['i']) for s in chosen], start, end)
    rows = []
    for st in chosen:
        ms = sim[(st['j'], st['i'])].resample('MS').mean()
        mo = load_series(st).dropna()
        if mo.empty:
            print(f"rivers: station {st['station']} has no data")
            continue
        ov = mo[(mo.index >= ms.index[0]) & (mo.index <= ms.index[-1])]
        st['overlap_years'] = len(ov) / 12.0
        if st['overlap_years'] >= min_years:
            st['obs_used'] = ov
            st['obs_label'] = (f'GRDC {ov.index[0]:%Y-%m} to '
                               f'{ov.index[-1]:%Y-%m} ({len(ov)} months)')
        else:
            st['obs_used'] = mo
            what = 'no overlap' if len(ov) == 0 else \
                f'overlap {len(ov)} months'
            st['obs_label'] = (f'GRDC, {what}: all data {mo.index[0]:%Y}-'
                               f'{mo.index[-1]:%Y} ({len(mo)} months)')
        st['obs_overlap'] = ov
        st['sim_m'] = ms
        st['clim_o'] = climatology(st['obs_used'])
        st['clim_m'] = climatology(ms)
        co, cm = st['clim_o'][0], st['clim_m'][0]
        st['ratio'] = cm.mean() / co.mean()
        st['r_seas'] = np.corrcoef(cm.values, co.values)[0, 1]
        both = pd.concat([ms, ov], axis=1, join='inner').dropna()
        if len(both) >= 12:
            st['kge'], st['r_month'] = kge(both.iloc[:, 0].values,
                                           both.iloc[:, 1].values)
        else:
            st['kge'], st['r_month'] = np.nan, np.nan
        words = set(re.findall(r'[A-Z]+', st['river'].upper()))
        st['regulated'] = bool(words & regulated)
        st['area_ratio'] = st['marea'] / st['area'] \
            if np.isfinite(st['area']) else np.nan
        rows.append(st)
    return rows


def station_table(rows):
    return pd.DataFrame([dict(
        grdc_id=s['id'], river=s['river'], station=s['station'],
        lat=s['lat'], lon=s['lon'], grdc_area_km2=s['area'],
        model_i=s['i'], model_j=s['j'], model_area_km2=s['marea'],
        dist_km=s['dist'], area_ratio=s['area_ratio'], obs=s['obs_label'],
        mean_obs=s['clim_o'][0].mean(), mean_model=s['clim_m'][0].mean(),
        ratio=s['ratio'], r_seasonal=s['r_seas'], r_monthly=s['r_month'],
        kge=s['kge'], regulated=s['regulated']) for s in rows])


# ----------------------------------------------------------- routing
def _xyz(lon, lat):
    lo, la = np.radians(lon), np.radians(lat)
    return np.column_stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo),
                            np.sin(la)])


def routing(root, grid, labels, names, start, end, chym_lon, chym_lat):
    """Monthly discharge (m3/s) leaving CHyM into each basin and received
    by MITgcm there, and the mean of every outlet with its basin.

    labels: basin index of every MITgcm cell (-1: land or unassigned).
    chym_lon, chym_lat: 2-D coordinates of the CHyM grid.
    """
    wet = labels >= 0
    jw, iw = np.nonzero(wet)
    tree = cKDTree(_xyz(grid.XC[wet], grid.YC[wet]))
    nb = len(names)
    cell_basin = {}       # flat CHyM index -> (basin, distance km)
    days, sums = [], []
    acc = {}              # flat index -> sum of the daily discharge
    for f in _year_files(root, 'rivo', start, end):
        with Dataset(f) as d:
            t = _file_times(d)
            v = d['rivo']
            n = len(t)
            for k0 in range(0, n, 31):
                x = np.ma.filled(v[k0:k0 + 31].astype(float), 0.0)
                x = x.reshape(x.shape[0], -1)
                nz = np.nonzero((x != 0).any(0))[0]
                new = [c for c in nz if c not in cell_basin]
                if new:
                    lon = chym_lon.ravel()[new]
                    lat = chym_lat.ravel()[new]
                    dist, idx = tree.query(_xyz(lon, lat))
                    for c, dd, q in zip(new, dist, idx):
                        cell_basin[c] = (int(labels[jw[q], iw[q]]),
                                         dd * R_EARTH)
                b = np.array([cell_basin[c][0] for c in nz], dtype=int)
                xs = x[:, nz]
                for kk in range(xs.shape[0]):
                    sums.append(np.bincount(b, weights=xs[kk], minlength=nb))
                days.extend(t[k0:k0 + xs.shape[0]])
                for c, col in zip(nz, xs.T):
                    acc[c] = acc.get(c, 0.0) + col.sum()
    ntot = len(days)
    chym = pd.DataFrame(np.array(sums), index=pd.DatetimeIndex(days),
                        columns=names).sort_index()
    chym = chym[~chym.index.duplicated()]
    if start or end:
        chym = chym.loc[start:end]
    chym_m = chym.resample('MS').mean()

    # received by MITgcm: frivo (m/s) * RAC summed per basin, monthly
    fr = io.open_var(root, 'frivo', start=start, end=end)
    rec = []
    for k in range(fr.sizes['time']):
        q = np.nan_to_num(np.asarray(fr.isel(time=k).values, float)) * grid.RAC
        rec.append([q[labels == b].sum() for b in range(nb)])
    t = pd.DatetimeIndex(fr.time.values).to_period('M').to_timestamp()
    ocean_m = pd.DataFrame(np.array(rec), index=t, columns=names)

    # river water falling on cells of no basin (land in MITgcm, unassigned)
    lost = []
    for k in range(fr.sizes['time']):
        q = np.nan_to_num(np.asarray(fr.isel(time=k).values, float)) * grid.RAC
        lost.append(q[labels < 0].sum())
    ocean_m['unassigned'] = lost

    outlets = pd.DataFrame([dict(
        lon=float(chym_lon.ravel()[c]), lat=float(chym_lat.ravel()[c]),
        basin=names[cb[0]] if cb[0] >= 0 else 'none',
        dist_ocean_km=cb[1], mean_m3s=acc[c] / max(ntot, 1))
        for c, cb in cell_basin.items()])
    outlets = outlets.sort_values('mean_m3s', ascending=False)
    return chym_m, ocean_m, outlets
