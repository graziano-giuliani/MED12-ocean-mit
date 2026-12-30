"""Heat, freshwater and salt budgets of the basins.

For a basin B (or the composite MED):
    d(OHC)/dt = Q_surf + sum over straits of the heat transport into B
    d(V)/dt   = FW_surf + sum of the volume transport into B
    d(OSC)/dt = S_surf + sum of the salt transport into B
Q_surf is the total heat flux TFLUX (thltf, W m-2, which matches the heat
content changes) integrated over B; oceQnet (hfndo) is given too.  FW_surf
is oceFWflx (sltnf, kg m-2 s-1, P - E + R) / rho0.  The sides of each
strait are found from the basin labels, so the internal straits of MED
cancel.  The tendency of a monthly mean content series is a centred
difference; the residual shows how well the budget closes with monthly
means (it is not exactly zero even for a perfect model).

The values per unit area are relative to the basin surface, as in
Jordà et al. (2017).
"""

import numpy as np
import xarray as xr

from . import io
from .regions import COMPOSITES


def strait_sides(sections, labels, names):
    """{section: (basin on the negative side, basin on the positive side)}."""
    out = {}
    for sname, sec in sections.items():
        sides = []
        for cells, sgn in ((sec.u_cells, sec.u[2]), (sec.v_cells, sec.v[2])):
            (ja, ia), (jb, ib) = cells
            if ja.size == 0:
                continue
            # cell b is on the positive side where sign > 0
            pos = np.where(sgn > 0, labels[jb, ib], labels[ja, ia])
            neg = np.where(sgn > 0, labels[ja, ia], labels[jb, ib])
            sides.append((neg, pos))
        # cells in no basin (a dead-end cell cut off by the section, as
        # in the bay of Vlore at Otranto) carry no budget: skip them
        neg = np.unique(np.concatenate([s[0] for s in sides]))
        pos = np.unique(np.concatenate([s[1] for s in sides]))
        neg, pos = neg[neg >= 0], pos[pos >= 0]
        if neg.size != 1 or pos.size != 1:
            out[sname] = (None, None)
        else:
            out[sname] = (names[neg[0]], names[pos[0]])
    return out


def members(region):
    return COMPOSITES.get(region, (region,))


def surface_integrals(root, grid, masks, start=None, end=None, rho0=999.8):
    """Monthly area integrals of the surface fluxes per region."""
    out = {}
    for var, scale, units in (('thltf', 1.0, 'W'), ('hfndo', 1.0, 'W'),
                              ('sltnf', 1.0 / rho0, 'm3 s-1'),
                              ('tsltf', 1.0e-3, 'kg s-1')):
        try:
            da = io.open_var(root, var, start=start, end=end)
        except FileNotFoundError:
            continue
        vals = np.zeros((len(masks), da.time.size))
        for t in range(da.time.size):
            f = np.asarray(da.isel(time=t).values, np.float64)
            f = np.where(np.isfinite(f), f, 0.0) * grid.RAC
            for n, m in enumerate(masks.values()):
                vals[n, t] = f[m].sum() * scale
        out[var] = xr.DataArray(vals, dims=('region', 'time'),
                                coords={'region': list(masks),
                                        'time': da.time},
                                attrs={'units': units})
    return xr.Dataset(out)


def lateral(trans, sides, region):
    """Transports into region through its straits (section, time)."""
    inside = set(members(region))
    sel, sign = [], []
    for sname, (neg, pos) in sides.items():
        if sname not in trans.section.values:
            continue
        if pos in inside and neg not in inside:
            sel.append(sname); sign.append(1.0)
        elif neg in inside and pos not in inside:
            sel.append(sname); sign.append(-1.0)
    s = xr.DataArray(sign, dims='section', coords={'section': sel})
    return trans.sel(section=sel) * s


def tendency(content, seconds):
    """Centred difference of a monthly series of means (per second)."""
    c = content.values
    tmid = np.concatenate([[0.0], np.cumsum(seconds)])
    tmid = 0.5 * (tmid[:-1] + tmid[1:])
    d = np.full_like(c, np.nan, dtype=np.float64)
    d[..., 1:-1] = (c[..., 2:] - c[..., :-2]) / (tmid[2:] - tmid[:-2])
    return content.copy(data=d)


def budgets(drift_ds, trans, surf, sides, grid, masks, regions, seconds):
    """Dataset of budget terms per region (W, Sv) and per unit area."""
    ds = xr.Dataset()
    area = xr.DataArray([grid.RAC[masks[r]].sum() for r in regions],
                        dims='region', coords={'region': regions})
    ohc = drift_ds['ohc'].sel(layer='column', region=regions)
    osc = drift_ds['osc'].sel(layer='column', region=regions)
    lat_heat, lat_vol, lat_salt, straits_used = [], [], [], []
    for r in regions:
        lt = lateral(trans, sides, r)
        straits_used.append(','.join(str(s) for s in lt.section.values))
        lat_heat.append(lt['heat'].sum('section') * 1.0e12)
        lat_vol.append(lt['net'].sum('section') * 1.0e6)
        lat_salt.append(lt['salt'].sum('section') * 1.0e6)
    rc = {'region': regions}
    ds['heat_lateral'] = xr.concat(lat_heat, 'region').assign_coords(rc)
    ds['vol_lateral'] = xr.concat(lat_vol, 'region').assign_coords(rc)
    ds['salt_lateral'] = xr.concat(lat_salt, 'region').assign_coords(rc)
    ds['heat_surface'] = surf['thltf'].sel(region=regions)
    if 'hfndo' in surf:
        ds['qnet_surface'] = surf['hfndo'].sel(region=regions)
    ds['fw_surface'] = surf['sltnf'].sel(region=regions)
    ds['heat_tendency'] = tendency(ohc, seconds)
    ds['heat_residual'] = ds['heat_tendency'] - (ds['heat_surface'] +
                                                 ds['heat_lateral'])
    # salt content in kg, salt transport in m3 s-1 g kg-1 -> kg s-1
    ds['salt_tendency'] = tendency(osc, seconds)
    ds['salt_lateral_kg'] = ds['salt_lateral'] * 999.8e-3
    ds['area'] = area
    ds['straits'] = ('region', straits_used)
    for v in ('heat_lateral', 'heat_surface', 'heat_tendency',
              'heat_residual', 'qnet_surface'):
        if v in ds:
            ds[v].attrs['units'] = 'W'
            ds[v + '_per_area'] = ds[v] / area
            ds[v + '_per_area'].attrs['units'] = 'W m-2'
    for v in ('vol_lateral', 'fw_surface'):
        ds[v].attrs['units'] = 'm3 s-1'
    # E - P - R in m/yr, as usually quoted
    ds['EmPmR'] = -ds['fw_surface'] / area * 86400.0 * 365.25
    ds['EmPmR'].attrs['units'] = 'm yr-1'
    return ds
