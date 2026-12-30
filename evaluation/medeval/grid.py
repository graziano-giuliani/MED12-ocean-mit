"""MITgcm grid of the MED-12 ocean, read once from the run directory.

The CORDEX files carry only positions, so areas, face lengths, layer
thicknesses and partial cell factors come from the grid files that MITgcm
writes into its run directory (XC.data, RAC.data, hFacC.data, ...).  They
are cached into a small netCDF file, so the run directory is needed only
the first time (it lives on scratch and may be purged).

Index convention (as in MITgcm and in the CORDEX files):
    tracer cell (j, i)
    u face (j, i) is the west face of cell (j, i), between (j, i-1), (j, i)
    v face (j, i) is the south face of cell (j, i), between (j-1, i), (j, i)
"""

import os
import numpy as np
import xarray as xr

FIELDS_2D = ('XC', 'YC', 'XG', 'YG', 'RAC', 'DXG', 'DYG', 'DXC', 'DYC',
             'Depth')
FIELDS_3D = ('hFacC', 'hFacW', 'hFacS')
FIELDS_1D = ('DRF', 'RC', 'RF')


def read_rundir(rundir):
    """Read the MITgcm grid files of a run directory into a Dataset."""
    from MITgcmutils import mds
    ds = xr.Dataset()
    for name in FIELDS_2D:
        ds[name] = (('j', 'i'), mds.rdmds(os.path.join(rundir, name)))
    for name in FIELDS_3D:
        ds[name] = (('k', 'j', 'i'), mds.rdmds(os.path.join(rundir, name)))
    ds['DRF'] = (('k',), mds.rdmds(os.path.join(rundir, 'DRF')).ravel())
    ds['RC'] = (('k',), -mds.rdmds(os.path.join(rundir, 'RC')).ravel())
    ds['RF'] = (('kp1',), -mds.rdmds(os.path.join(rundir, 'RF')).ravel())
    ds['RC'].attrs['comment'] = 'depth of the cell centres, positive down'
    ds['RF'].attrs['comment'] = 'depth of the cell interfaces, positive down'
    ds.attrs['source'] = os.path.abspath(rundir)
    return ds


def load(cache, rundir=None):
    """Grid from the cache file, made from rundir if it does not exist."""
    if not os.path.exists(cache):
        if rundir is None:
            raise FileNotFoundError(
                f'{cache} does not exist and no MITgcm run dir was given')
        ds = read_rundir(rundir)
        os.makedirs(os.path.dirname(os.path.abspath(cache)), exist_ok=True)
        ds.to_netcdf(cache, encoding={v: {'zlib': True, 'complevel': 4}
                                      for v in ds.data_vars})
    return Grid(xr.open_dataset(cache).load())


class Grid:
    """Grid metrics as numpy arrays, with a few derived quantities."""

    def __init__(self, ds):
        self.ds = ds
        for name in ds.data_vars:
            setattr(self, name, ds[name].values)
        self.nz, self.ny, self.nx = self.hFacC.shape
        self.wet = self.hFacC[0] > 0
        # cell volume (rStar changes it by eta/H, neglected here)
        self.volume = (self.RAC[None] * self.DRF[:, None, None] *
                       self.hFacC)

    def layer_weights(self, top, bottom):
        """Volume of each cell lying between depths top and bottom (m)."""
        upper = np.clip(self.RF[:-1], top, bottom)
        lower = np.clip(self.RF[1:], top, bottom)
        frac = (lower - upper) / self.DRF
        return self.volume * frac[:, None, None]

    def nearest(self, lon, lat):
        """(j, i) of the tracer point nearest to lon, lat."""
        coslat = np.cos(np.deg2rad(lat))
        d2 = ((self.XC - lon) * coslat) ** 2 + (self.YC - lat) ** 2
        return np.unravel_index(np.argmin(d2), d2.shape)
