#!/usr/bin/env python3
"""
Cell-average a high-resolution bathymetry (EMODnet DTM, 1/16', ~115 m) on the
MITgcm grid.

Every source pixel goes to the model cell that contains it: the cell is the
quadrilateral of its four corners (XG, YG), from the grid file written by
grid/make_grid.py (lon_bnds, lat_bnds). Each cell tests only the pixels in the
box of its corners (compiled with numba, cells in parallel). The source is read
in bands of rows, so it never has to fit in memory (the 2022 EMODnet DTM
GeoTIFF is 22 GB).

For every model cell the output has:
  elevation       negative depth, mean over the WET pixels of the cell,
                  0 where wet_fraction < --wet-threshold (land)
  wet_fraction    fraction of the source pixels that are sea (0..1)
  depth_mean_wet  mean depth of the wet pixels, no land/sea decision
  depth_max       deepest pixel in the cell (thalweg: useful for straits)
  depth_volume    cell mean depth with land as 0 m (keeps the volume)
  n_pixels        number of source pixels in the cell

Sea is elevation < 0; land may be 0 (EMODnet GeoTIFF), positive, NaN or the
nodata value of the file.

Usage
-----
  python3 remap_bathymetry.py SOURCE GRID.nc OUT.nc \
         [--wet-threshold 0.5] [--stride 1] [--band 512] [--threads 4]

SOURCE: GeoTIFF in lon/lat (.tif, read with rasterio) or netCDF on a regular
grid with 1-D lon and lat.
GRID.nc: the grid_file of make_grid.py (lon, lat, lon_bnds, lat_bnds).
"""

import argparse
import sys
import time

import numba
import numpy as np
from netCDF4 import Dataset


def find_var(ds, candidates, what):
    for name in candidates:
        if name in ds.variables:
            return name
    sys.exit(f"Cannot find {what} variable (tried {candidates}) in {ds.filepath()}")


# ------------------------------------------------------------------ source
class Source:
    """Regular lon/lat source: pixel centre coordinates and a row reader."""

    def __init__(self, path):
        self.path = path
        self.tif = not path.endswith(".nc")
        if self.tif:
            import rasterio
            with rasterio.open(path) as r:
                t = r.transform
                if t.b != 0 or t.d != 0:
                    sys.exit(f"{path}: rotated GeoTIFF not supported")
                if r.crs is not None and not r.crs.is_geographic:
                    sys.exit(f"{path}: not in longitude/latitude ({r.crs})")
                self.lon = t.c + (np.arange(r.width) + 0.5) * t.a
                self.lat = t.f + (np.arange(r.height) + 0.5) * t.e
                self.nodata = r.nodata
        else:
            with Dataset(path) as s:
                vlon = find_var(s, ["lon", "longitude", "x"], "lon")
                vlat = find_var(s, ["lat", "latitude", "y"], "lat")
                self.vz = find_var(s, ["elevation", "z", "depth", "Band1"],
                                   "elevation")
                self.lon = np.asarray(s[vlon][:], dtype=np.float64)
                self.lat = np.asarray(s[vlat][:], dtype=np.float64)
                if self.lon.ndim != 1 or self.lat.ndim != 1:
                    sys.exit("Source must be on a regular grid with 1-D lon and lat.")
                dims = s[self.vz].dimensions
                self.lat_first = dims.index(s[vlat].dimensions[0]) == 0
            self.nodata = None
        self.handle = None

    def read(self, j0, j1, i0, i1, stride):
        """Rows j0:j1, columns i0:i1 (step stride), as float64, land NaN."""
        if self.handle is None:
            if self.tif:
                import rasterio
                self.handle = rasterio.open(self.path)
            else:
                self.handle = Dataset(self.path)
                self.handle[self.vz].set_auto_mask(True)
        if self.tif:
            from rasterio.windows import Window
            z = self.handle.read(1, window=Window(i0, j0, i1 - i0, j1 - j0))
            z = z[::stride, ::stride].astype(np.float64)
            if self.nodata is not None:
                z[z == self.nodata] = np.nan
        else:
            v = self.handle[self.vz]
            if self.lat_first:
                z = v[j0:j1:stride, i0:i1:stride]
            else:
                z = v[i0:i1:stride, j0:j1:stride].T
            z = np.ma.filled(z.astype(np.float64), np.nan)
        return z


# ------------------------------------------------------------------ cells
@numba.njit(parallel=True, cache=True)
def accumulate(z, plon, plat, blon, blat, sign, cells, c0, c1, r0, r1,
               n_all, n_wet, sum_wet, max_dep):
    """Sums of the pixels z[r, c] (lon plon[c], lat plat[r]) inside each cell.
    A cell owns its sums, so the loop on the cells runs in parallel."""
    for q in numba.prange(cells.size):
        k = cells[q]
        for r in range(r0[q], r1[q]):
            y = plat[r]
            for c in range(c0[q], c1[q]):
                x = plon[c]
                inside = True
                for m in range(4):
                    n = (m + 1) % 4
                    cross = ((blon[k, n] - blon[k, m]) * (y - blat[k, m])
                             - (blat[k, n] - blat[k, m]) * (x - blon[k, m]))
                    if cross * sign[k] < 0.0:
                        inside = False
                        break
                if inside:
                    n_all[k] += 1
                    v = z[r, c]
                    if v < 0.0:                  # False for NaN
                        n_wet[k] += 1
                        sum_wet[k] -= v
                        if -v > max_dep[k]:
                            max_dep[k] = -v


def read_grid(path):
    with Dataset(path) as g:
        lon = np.asarray(g[find_var(g, ["lon", "XC"], "lon")][:], np.float64)
        lat = np.asarray(g[find_var(g, ["lat", "YC"], "lat")][:], np.float64)
        if "lon_bnds" not in g.variables or "lat_bnds" not in g.variables:
            sys.exit(f"{path}: no lon_bnds/lat_bnds; use the grid_file "
                     "written by grid/make_grid.py")
        blon = np.asarray(g["lon_bnds"][:], np.float64)
        blat = np.asarray(g["lat_bnds"][:], np.float64)
    if lon.ndim != 2:
        sys.exit("Grid lon/lat must be 2-D (y, x).")
    return lon, lat, blon, blat


def index_range(coord, lo, hi):
    """[first, last+1) of the indices of coord (monotonic) in [lo, hi]."""
    if coord[-1] >= coord[0]:
        return (np.searchsorted(coord, lo, "left"),
                np.searchsorted(coord, hi, "right"))
    rc = coord[::-1]
    n = coord.size
    return (n - np.searchsorted(rc, hi, "right"),
            n - np.searchsorted(rc, lo, "left"))


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("source", help="bathymetry: GeoTIFF or netCDF, regular lon/lat")
    p.add_argument("grid", help="grid_file of make_grid.py (with lon_bnds, lat_bnds)")
    p.add_argument("output", help="output netCDF")
    p.add_argument("--wet-threshold", type=float, default=0.5,
                   help="minimum wet fraction for a cell to be sea (default 0.5)")
    p.add_argument("--stride", type=int, default=1,
                   help="use every N-th source pixel in each direction (default 1)")
    p.add_argument("--band", type=int, default=512,
                   help="source rows read at a time (default 512)")
    p.add_argument("--threads", type=int, default=4,
                   help="threads for the cell loop (default 4)")
    a = p.parse_args()
    numba.set_num_threads(a.threads)

    lon, lat, blon, blat = read_grid(a.grid)
    src = Source(a.source)
    ny, nx = lon.shape
    ncell = ny * nx
    blon = blon.reshape(ncell, 4)
    blat = blat.reshape(ncell, 4)
    if src.lon.max() > 180.0 and blon.min() < 0.0:
        blon = np.where(blon < 0.0, blon + 360.0, blon)   # source in 0..360
    area = 0.5 * sum(blon[:, m] * blat[:, (m + 1) % 4]
                     - blon[:, (m + 1) % 4] * blat[:, m] for m in range(4))
    sign = np.sign(area)

    # source pixels (with the stride) in the box of the corners of each cell
    lon_min, lon_max = blon.min(), blon.max()
    lat_min, lat_max = blat.min(), blat.max()
    slat = src.lat[::a.stride]
    slon = src.lon[::a.stride]
    i0, i1 = index_range(slon, lon_min, lon_max)
    j0, j1 = index_range(slat, lat_min, lat_max)
    if i1 <= i0 or j1 <= j0:
        sys.exit("The source does not cover the grid.")
    if (slon.min() > lon_min or slon.max() < lon_max
            or slat.min() > lat_min or slat.max() < lat_max):
        print(f"WARNING: the source ({slon.min():.2f}..{slon.max():.2f}E, "
              f"{slat.min():.2f}..{slat.max():.2f}N) does not cover all the "
              f"grid ({lon_min:.2f}..{lon_max:.2f}E, {lat_min:.2f}..{lat_max:.2f}N)")
    plon = slon[i0:i1]
    c0, c1 = index_range(plon, blon.min(1), blon.max(1))
    rlo, rhi = index_range(slat, blat.min(1), blat.max(1))  # strided rows
    print(f"Source pixels used: {(i1 - i0) * (j1 - j0) / 1e6:.0f} M, "
          f"{a.threads} threads", flush=True)

    n_all = np.zeros(ncell, dtype=np.int64)
    n_wet = np.zeros(ncell, dtype=np.int64)
    sum_wet = np.zeros(ncell)
    max_dep = np.zeros(ncell)
    step = max(a.band // a.stride, 1)
    t0 = time.time()
    for b0 in range(j0, j1, step):
        b1 = min(b0 + step, j1)
        sel = np.flatnonzero((rlo < b1) & (rhi > b0) & (c1 > c0))
        if sel.size:
            z = src.read(b0 * a.stride, (b1 - 1) * a.stride + 1,
                         i0 * a.stride, (i1 - 1) * a.stride + 1, a.stride)
            accumulate(z, plon, slat[b0:b1], blon, blat, sign, sel,
                       c0[sel], c1[sel],
                       np.maximum(rlo[sel], b0) - b0,
                       np.minimum(rhi[sel], b1) - b0,
                       n_all, n_wet, sum_wet, max_dep)
        done = (b1 - j0) / (j1 - j0)
        el = time.time() - t0
        print(f"\r  {100 * done:5.1f} %  ({el / 60:.1f} min, "
              f"~{el * (1 / done - 1) / 60:.1f} min left)", end="", flush=True)
    print()
    outside = (i1 - i0) * (j1 - j0) - n_all.sum()

    # ---------------------------------------------------------------- fields
    with np.errstate(invalid="ignore", divide="ignore"):
        frac = np.where(n_all > 0, n_wet / n_all, 0.0)
        mean_wet = np.where(n_wet > 0, sum_wet / n_wet, 0.0)
    volume = mean_wet * frac
    ocean = frac >= a.wet_threshold
    elev = np.where(ocean, -mean_wet, 0.0)

    empty = (n_all == 0).sum()
    if empty:
        print(f"WARNING: {empty} model cells received no source pixels "
              f"(source does not cover them, or stride too large); set to land.")
    print(f"Pixels outside the grid: {outside / 1e6:.1f} M; pixels per cell "
          f"{n_all[n_all > 0].min()}..{n_all.max()}")
    print(f"Ocean cells: {ocean.sum()} of {ncell}; "
          f"shallowest ocean depth {mean_wet[ocean].min():.1f} m; "
          f"deepest {mean_wet[ocean].max():.0f} m")

    def shp(x):
        return x.reshape(ny, nx)

    # ---------------------------------------------------------------- write
    with Dataset(a.output, "w", format="NETCDF4") as o:
        o.createDimension("y", ny)
        o.createDimension("x", nx)
        o.title = "Cell-averaged bathymetry for MITgcm"
        o.source = a.source
        o.grid = a.grid
        o.method = ("average of the source pixels inside each cell (corners "
                    f"of the grid file); wet_threshold={a.wet_threshold}, "
                    f"stride={a.stride}")
        o.history = " ".join(sys.argv)

        def var(name, data, dtype="f4", **att):
            v = o.createVariable(name, dtype, ("y", "x"), zlib=True)
            v.setncatts(att)
            v[:] = data

        var("lon", lon, standard_name="longitude", units="degrees_east")
        var("lat", lat, standard_name="latitude", units="degrees_north")
        var("elevation", shp(elev), long_name="Elevation relative to sea level "
            "(negative = depth), mean over wet pixels, 0 = land",
            units="m", coordinates="lat lon")
        var("wet_fraction", shp(frac), long_name="Fraction of sea source pixels",
            units="1", coordinates="lat lon")
        var("depth_mean_wet", shp(mean_wet), long_name="Mean depth of wet pixels",
            units="m", coordinates="lat lon")
        var("depth_max", shp(max_dep), long_name="Deepest source pixel in cell",
            units="m", coordinates="lat lon")
        var("depth_volume", shp(volume), long_name="Cell-mean depth with land as 0",
            units="m", coordinates="lat lon")
        var("n_pixels", shp(n_all), dtype="i4", long_name="Source pixels in cell",
            coordinates="lat lon")
    print(f"Wrote {a.output}")


if __name__ == "__main__":
    main()
