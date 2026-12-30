"""Reading the CORDEX-CMIP6 files written by mitgcmtonc.py and chymcordex.py.

Layout: <root>/<freq>/<var>/<var>_..._<freq>_<start>-<end>.nc, one file
per year.  Files are opened lazily and cut to the period of the config.
"""

import glob
import os
import numpy as np
import xarray as xr


def files(root, var, freq='mon'):
    out = sorted(glob.glob(os.path.join(root, freq, var, f'{var}_*.nc')))
    if not out:
        raise FileNotFoundError(f'no {freq} files for {var} under {root}')
    return out


def open_var(root, var, freq='mon', start=None, end=None, chunks=None):
    """DataArray of var over the period [start, end] (strings 'YYYY-MM')."""
    # lat and lon are 2-D with the names of dimensions, so the files
    # cannot be ordered by coordinates: they are in time order by name
    ds = xr.open_mfdataset(files(root, var, freq), combine='nested',
                           concat_dim='time', data_vars='minimal',
                           coords='minimal', compat='override',
                           join='override', chunks=chunks or {'time': 1},
                           decode_times=True)
    da = ds[var]
    if 'time_bnds' in ds:
        b = ds['time_bnds']
        dt = (b[:, 1] - b[:, 0]) / np.timedelta64(1, 's')
        # mitgcmtonc stamps a mean at the end of its interval: use the
        # middle, so that months and seasons are the right ones
        mid = b[:, 0].values + (b[:, 1].values - b[:, 0].values) / 2
        da = da.assign_coords(time=('time', mid, da.time.attrs),
                              dt=('time', dt.values))
    if start or end:
        da = da.sel(time=slice(start, end))
    return da


def read_box(da, box):
    """Numpy array (t, k, ny, nx) of da cut to a (j, i) box of slices.

    The CORDEX dims are (time, depth, lat, lon), lat and lon being indices
    of the native grid.
    """
    jsl, isl = box
    return np.asarray(da.isel(lat=jsl, lon=isl).values, dtype=np.float64)


def month_lengths(da):
    """Length of each record in seconds (from time_bnds, else 30 days)."""
    if 'dt' in da.coords:
        return da['dt'].values
    return np.full(da['time'].size, 30.0 * 86400.0)
