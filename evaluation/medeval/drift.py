"""Drift of the ocean state: volume means of T and S in layers and basins.

Layers follow Llasses et al. (2018) for the Med-CORDEX ensemble:
surface 0-150 m, intermediate 150-600 m, deep 600 m to the bottom, plus
the whole column.  The series show the adjustment of the model from the
initial state, and when the warmup is over.  Heat content is rho0 cp
times the volume integral of theta (J, referenced to 0 degC), salt content
the volume integral of S (kg, with rho0).
"""

import numpy as np
import xarray as xr

from . import io

LAYERS = {
    'surface':      (0.0, 150.0),
    'intermediate': (150.0, 600.0),
    'deep':         (600.0, 1.0e5),
    'column':       (0.0, 1.0e5),
}


def layer_means(root, grid, masks, var, start=None, end=None,
                layers=LAYERS):
    """Volume means of var (thetao or so) per region and layer, monthly."""
    da = io.open_var(root, var, start=start, end=end)
    regions, lnames = list(masks), list(layers)
    lw = {l: grid.layer_weights(*layers[l]) for l in lnames}
    # per region: flat indices of its wet cells and the weights per layer
    sel = {}
    for r, m in masks.items():
        idx = np.flatnonzero((grid.hFacC > 0) & m[None])
        sel[r] = (idx, np.stack([lw[l].ravel()[idx] for l in lnames]))
    del lw
    out = np.full((len(regions), len(lnames), da.time.size), np.nan)
    for t in range(da.time.size):
        f = np.asarray(da.isel(time=t).values, np.float64).ravel()
        for n, r in enumerate(regions):
            idx, w = sel[r]
            v = f[idx]
            v = np.where(np.isfinite(v), v, 0.0)
            tot = w.sum(axis=1)
            with np.errstate(invalid='ignore', divide='ignore'):
                out[n, :, t] = (w * v).sum(axis=1) / tot
    res = xr.DataArray(out, dims=('region', 'layer', 'time'),
                       coords={'region': regions, 'layer': lnames,
                               'time': da.time}, name=f'{var}_mean')
    res.attrs['units'] = da.attrs.get('units', '')
    vol = xr.DataArray([sel[r][1].sum(axis=1) for r in regions],
                       dims=('region', 'layer'),
                       coords={'region': regions, 'layer': lnames})
    vol = vol.where(vol > 0)
    return res, vol


def drift(root, grid, masks, start=None, end=None, rho0=999.8, cp=3994.0):
    """Dataset of layer means of T and S, and heat and salt content."""
    tm, vol = layer_means(root, grid, masks, 'thetao', start, end)
    sm, _ = layer_means(root, grid, masks, 'so', start, end)
    ds = xr.Dataset({'thetao': tm, 'so': sm, 'volume': vol})
    ds['thetao'].attrs['units'] = 'degC'
    ds['so'].attrs['units'] = 'g kg-1'
    ds['volume'].attrs['units'] = 'm3'
    ds['ohc'] = rho0 * cp * ds['thetao'] * ds['volume']
    ds['ohc'].attrs['units'] = 'J'
    ds['osc'] = rho0 * 1.0e-3 * ds['so'] * ds['volume']
    ds['osc'].attrs['units'] = 'kg'
    return ds
