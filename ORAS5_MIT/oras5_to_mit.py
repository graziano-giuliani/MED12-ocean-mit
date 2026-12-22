#!/usr/bin/env python3
"""
Interpolate ORAS5 monthly means (ORCA025, tripolar) on the MITgcm grid:
sea level (sossheig), temperature (votemper), salinity (vosaline) and the
currents (vozocrtx, vomecrty).

For each month the script reads only the band of ORCA rows that covers the
target domain. The weights are computed once per run and used for every month.

Horizontal: inverse-distance weights of the 4 nearest wet source points of the
same level (great-circle distances, KD-tree on unit vectors), only from points
within --radius km. Cells with no wet source point near enough take the value
of the level above (at the surface: of the nearest wet point), like the old
remapnn / vertfillmiss / setmisstonn chain of cdo.
Vertical: linear in depth to the levels of DEPTH.nc, constant above the first
and below the last source level.

Currents: NEMO writes u and v along the ORCA grid lines, at the U and V
points. They are averaged to the T points (mean of the wet faces), rotated
to east/north with the angle of the ORCA grid lines (from the coordinates of
the V points), interpolated to the U and V points of MITgcm (middle of the
west and south faces of the cells of GRID.nc) and rotated on the MITgcm grid
lines (from the cell corners), so vozocrtx is the velocity normal to the
west face and vomecrty normal to the south face, as MITgcm wants.

Output: OUT_DIR/<var>/<name of the ORAS5 file>, variable <var> (time, depth,
y, x) or (time, y, x), computed only on the sea cells of MASK.nc, land 0 as
before; what input/produce_mitgcm_input.py reads.

Usage:
  python3 oras5_to_mit.py [VAR ...] [--src ../ORAS5] [--out-dir .]
         [--grid ../grid/grid.nc] [--mask ../bathy/mask.nc]
         [--depth ../grid/depth.nc] [--radius 100] [--months 199001 ...]
         [--overwrite]
VAR: any of sossheig votemper vosaline vozocrtx vomecrty (default all). The
two currents always go together.
"""

import argparse
import glob
import os
import re
import sys
import time

import numpy as np
from netCDF4 import Dataset
from scipy.spatial import cKDTree

R_EARTH = 6371.0                    # km
ALL_VARS = ["sossheig", "votemper", "vosaline", "vozocrtx", "vomecrty"]
MARGIN = 2.0                        # degrees of source around the target


def xyz(lon, lat):
    lo, la = np.radians(lon), np.radians(lat)
    return np.stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo),
                     np.sin(la)], axis=-1)


def axis_angle(lon0, lat0, lon1, lat1):
    """Angle from east (radians, counterclockwise) of the segment 0 -> 1."""
    dlon = (lon1 - lon0 + 180.0) % 360.0 - 180.0
    dx = dlon * np.cos(np.radians(0.5 * (lat0 + lat1)))
    return np.arctan2(lat1 - lat0, dx)


# ------------------------------------------------------------------ target
class Target:
    def __init__(self, gfile, mfile, dfile):
        with Dataset(gfile) as g:
            self.lon = np.asarray(g["lon"][:], dtype=np.float64)
            self.lat = np.asarray(g["lat"][:], dtype=np.float64)
            blon = np.asarray(g["lon_bnds"][:], dtype=np.float64)
            blat = np.asarray(g["lat_bnds"][:], dtype=np.float64)
        with Dataset(mfile) as m:
            self.mask = np.asarray(m["mask"][:], dtype=np.float32)
        with Dataset(dfile) as d:
            self.depth = np.asarray(d["depth"][:], dtype=np.float64)
        if self.mask.shape != self.lon.shape:
            sys.exit(f"{mfile} {self.mask.shape} is not on the grid of {gfile} "
                     f"{self.lon.shape}")
        self.sea = np.flatnonzero(self.mask.ravel() > 0)   # cells computed
        # corners counterclockwise from south-west: SW, SE, NE, NW
        sw, se, nw = (blon[..., 0], blat[..., 0]), (blon[..., 1], blat[..., 1]), \
                     (blon[..., 3], blat[..., 3])

        def mid(a, b):
            dl = (b[0] - a[0] + 180.0) % 360.0 - 180.0
            return a[0] + 0.5 * dl, 0.5 * (a[1] + b[1])
        self.ulon, self.ulat = mid(sw, nw)            # west face
        self.vlon, self.vlat = mid(sw, se)            # south face
        # grid i line at the U point: normal to the west face
        self.ang_u = axis_angle(*sw, *nw) - 0.5 * np.pi
        # grid i line at the V point: along the south face
        self.ang_v = axis_angle(*sw, *se)

    def bbox(self):
        return (self.lon.min(), self.lon.max(), self.lat.min(), self.lat.max())


# ------------------------------------------------------------------ source
def find_files(src, var):
    files = sorted(glob.glob(os.path.join(src, var, f"{var}_*.nc")))
    out = {}
    for f in files:
        m = re.search(r"_(\d{6})_", os.path.basename(f))
        if m:
            out[m.group(1)] = f
    return out


class Band:
    """Rows j0:j1 of the ORCA grid that cover the target (+ margin), columns
    1..nx-2 (the first and last ORCA columns repeat the last and first)."""

    def __init__(self, tfile, target):
        with Dataset(tfile) as d:
            lon = np.asarray(d["nav_lon"][:], dtype=np.float64)
            lat = np.asarray(d["nav_lat"][:], dtype=np.float64)
        lo0, lo1, la0, la1 = target.bbox()
        c = 0.5 * (lo0 + lo1)
        half = 0.5 * (lo1 - lo0) + MARGIN
        dl = np.abs((lon - c + 180.0) % 360.0 - 180.0)
        sel = (dl <= half) & (lat >= la0 - MARGIN) & (lat <= la1 + MARGIN)
        rows = np.flatnonzero(sel.any(axis=1))
        if rows.size == 0:
            sys.exit("ORAS5 does not cover the target domain")
        self.j0 = max(rows[0], 1)                   # one row below for V(j-1)
        self.j1 = min(rows[-1] + 1, lon.shape[0])
        self.nx = lon.shape[1]
        self.lon = lon[self.j0:self.j1, 1:-1]
        self.lat = lat[self.j0:self.j1, 1:-1]
        self.sel = sel[self.j0:self.j1, 1:-1]

    def read(self, f, var, nlev=None):
        """Field on the T rows of the band, rows j0-1:j1 (one more below),
        all columns; NaN on land. 3-D: (z, y, x), 2-D: (1, y, x)."""
        with Dataset(f) as d:
            v = d[var]
            if v.ndim == 4:
                a = v[0, :, self.j0 - 1:self.j1, :]
            else:
                a = v[0, self.j0 - 1:self.j1, :][None]
            dep = None
            for n in ("deptht", "depthu", "depthv"):
                if n in d.variables:
                    dep = np.asarray(d[n][:], dtype=np.float64)
        a = np.ma.filled(a.astype(np.float32), np.nan)
        a[np.abs(a) > 1e30] = np.nan
        return a, dep


def orca_angle(vfile, band):
    """Angle of the ORCA i lines at the T points of the band, from the
    direction of the j line between V(j-1) and V(j)."""
    with Dataset(vfile) as d:
        lon = np.asarray(d["nav_lon"][band.j0 - 1:band.j1, :], dtype=np.float64)
        lat = np.asarray(d["nav_lat"][band.j0 - 1:band.j1, :], dtype=np.float64)
    a = axis_angle(lon[:-1], lat[:-1], lon[1:], lat[1:]) - 0.5 * np.pi
    return a[:, 1:-1]


# ------------------------------------------------------------------ weights
class Weights:
    """Per level: indices into the wet points of the band and weights, for the
    target points (lon, lat); 'ok' False where no wet point is near enough."""

    def __init__(self, band, wet, tlon, tlat, radius, k=4):
        txyz = xyz(tlon, tlat)
        chord = 2.0 * np.sin(0.5 * radius / R_EARTH)
        self.levels = []
        sxyz_all = xyz(band.lon, band.lat)
        for lev in range(wet.shape[0]):
            w = wet[lev] & band.sel
            pts = np.flatnonzero(w.ravel())
            if pts.size == 0:
                self.levels.append(None)
                continue
            tree = cKDTree(sxyz_all.reshape(-1, 3)[pts])
            kk = min(k, pts.size)
            d, i = tree.query(txyz, k=kk)
            if kk == 1:
                d, i = d[:, None], i[:, None]
            near = d <= chord
            wt = np.where(near, 1.0 / np.maximum(d, 1e-9) ** 2, 0.0)
            s = wt.sum(axis=1)
            ok = s > 0
            wt[ok] /= s[ok, None]
            entry = dict(idx=pts[i].astype(np.int32), wt=wt.astype(np.float32),
                         ok=ok)
            if lev == 0:                  # nearest wet point, no distance limit
                entry["nn"] = pts[i[:, 0]]
            self.levels.append(entry)
        self.n = tlon.size

    def apply(self, field):
        """field (z, ny_band, nx_band) with NaN on land -> (z, npoints)."""
        nz = field.shape[0]
        out = np.empty((nz, self.n), dtype=np.float32)
        prev = None
        for lev in range(nz):
            e = self.levels[lev] if lev < len(self.levels) else None
            f = field[lev].ravel()
            if e is None:
                v = np.full(self.n, np.nan, dtype=np.float32)
            else:
                vals = np.nan_to_num(f[e["idx"]])
                v = (vals * e["wt"]).sum(axis=1)
                v[~e["ok"]] = np.nan
            if lev == 0:
                bad = np.isnan(v)
                v[bad] = f[e["nn"][bad]]
            else:
                bad = np.isnan(v)
                v[bad] = prev[bad]
            out[lev] = v
            prev = v
        return out


def vertical(field, zsrc, ztgt):
    """Linear in depth, constant outside the source levels."""
    if field.shape[0] == 1:
        return field
    k = np.clip(np.searchsorted(zsrc, ztgt), 1, len(zsrc) - 1)
    w = ((ztgt - zsrc[k - 1]) / (zsrc[k] - zsrc[k - 1])).clip(0.0, 1.0)
    return ((1.0 - w)[:, None] * field[k - 1] +
            w[:, None] * field[k]).astype(np.float32)


# ------------------------------------------------------------------ output
def write(path, var, data, target, lon, lat, units, long_name, depth, tsrc):
    """data (z, npoints) on the sea cells; land is 0."""
    full = np.zeros((data.shape[0], target.lon.size), dtype=np.float32)
    full[:, target.sea] = data
    data = full.reshape((data.shape[0],) + target.lon.shape)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".tmp"
    with Dataset(tmp, "w", format="NETCDF4") as d:
        d.title = f"ORAS5 {var} on the MITgcm grid"
        d.history = " ".join(sys.argv)
        d.createDimension("time_counter", None)
        ny, nx = target.lon.shape
        d.createDimension("y", ny)
        d.createDimension("x", nx)
        t = d.createVariable("time_counter", "f8", ("time_counter",))
        t.setncatts(tsrc[1])
        t[:] = tsrc[0]
        for n, a, u in (("lon", lon, "degrees_east"), ("lat", lat, "degrees_north")):
            v = d.createVariable(n, "f4", ("y", "x"), zlib=True)
            v.units = u
            v[:] = a
        dims = ("time_counter", "y", "x")
        if data.shape[0] > 1:
            d.createDimension("depth", len(depth))
            z = d.createVariable("depth", "f4", ("depth",))
            z.units, z.positive = "m", "down"
            z[:] = depth
            dims = ("time_counter", "depth", "y", "x")
        v = d.createVariable(var, "f4", dims, zlib=True, complevel=4)
        v.units, v.long_name, v.coordinates = units, long_name, "lat lon"
        v[0] = data if data.shape[0] > 1 else data[0]
    os.replace(tmp, path)


def time_of(f):
    with Dataset(f) as d:
        t = d["time_counter"]
        return np.asarray(t[:]), {k: t.getncattr(k) for k in t.ncattrs()
                                  if k != "_FillValue"}


# ------------------------------------------------------------------ main
def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("vars", nargs="*", default=ALL_VARS)
    p.add_argument("--src", default="../ORAS5")
    p.add_argument("--out-dir", default=".")
    p.add_argument("--grid", default="../grid/grid.nc")
    p.add_argument("--mask", default="../bathy/mask.nc")
    p.add_argument("--depth", default="../grid/depth.nc")
    p.add_argument("--radius", type=float, default=100.0,
                   help="km, farthest wet source point used (default 100)")
    p.add_argument("--months", nargs="*", help="YYYYMM to do (default all)")
    p.add_argument("--overwrite", action="store_true")
    a = p.parse_args()

    bad = set(a.vars) - set(ALL_VARS)
    if bad:
        sys.exit(f"unknown variables {sorted(bad)}")
    vars_ = list(a.vars)
    if ("vozocrtx" in vars_) != ("vomecrty" in vars_):
        sys.exit("vozocrtx and vomecrty go together")

    tg = Target(a.grid, a.mask, a.depth)
    files = {v: find_files(a.src, v) for v in vars_}
    months = sorted(set.intersection(*(set(f) for f in files.values())))
    if a.months:
        months = [m for m in months if m in a.months]
    if not months:
        sys.exit("no month with all the variables requested")
    print(f"{len(months)} months, variables {' '.join(vars_)}, "
          f"target {tg.lon.shape[1]} x {tg.lon.shape[0]} x {len(tg.depth)}")

    # the band is defined on the T points: coordinates of a T file
    tfile = None
    for tv in ("votemper", "vosaline", "sossheig"):
        tfile = find_files(a.src, tv).get(months[0])
        if tfile:
            break
    if tfile is None:
        sys.exit(f"need a votemper, vosaline or sossheig file of {months[0]} "
                 "for the coordinates of the T points")
    band = Band(tfile, tg)
    print(f"ORCA rows {band.j0}:{band.j1}, {band.sel.sum()} source points in the box")
    cache = {}

    def weights(key, wet, lon, lat):
        if key not in cache:
            t0 = time.time()
            cache[key] = Weights(band, wet, lon.ravel()[tg.sea],
                                 lat.ravel()[tg.sea], a.radius)
            print(f"   weights {key}: {time.time() - t0:.1f} s")
        return cache[key]

    vel_angle = None
    for m in months:
        t0 = time.time()
        for var in [v for v in vars_ if v != "vomecrty"]:
            f = files[var][m]
            if var == "vozocrtx":
                names = {"vozocrtx": f, "vomecrty": files["vomecrty"][m]}
                outs = {k: os.path.join(a.out_dir, k, os.path.basename(v))
                        for k, v in names.items()}
            else:
                outs = {var: os.path.join(a.out_dir, var, os.path.basename(f))}
            if not a.overwrite and all(os.path.exists(o) for o in outs.values()):
                continue
            if var != "vozocrtx":
                fld, zs = band.read(f, var)
                wet = ~np.isnan(fld[:, 1:, 1:-1])
                w = weights((var == "sossheig", "T"), wet, tg.lon, tg.lat)
                out = vertical(w.apply(fld[:, 1:, 1:-1]), zs, tg.depth)
                units = "m" if var == "sossheig" else ("degC" if var == "votemper" else "1e-3")
                write(outs[var], var, out, tg, tg.lon, tg.lat, units, var,
                      tg.depth, time_of(f))
                continue
            # ------------------------------------------- currents
            u, zs = band.read(names["vozocrtx"], "vozocrtx")
            v, _ = band.read(names["vomecrty"], "vomecrty")
            # T point (j, i) of the band: U(i-1), U(i); V(j-1), V(j)
            # mean of the wet faces; 0 where both faces are land
            def face_mean(a, b):
                n = (~np.isnan(a)).astype(np.float32) + ~np.isnan(b)
                return np.where(n > 0, (np.nan_to_num(a) + np.nan_to_num(b)) /
                                np.maximum(n, 1), 0.0).astype(np.float32)
            ut = face_mean(u[:, 1:, :-2], u[:, 1:, 1:-1])
            vt = face_mean(v[:, :-1, 1:-1], v[:, 1:, 1:-1])
            wet = (~np.isnan(u[:, 1:, :-2]) | ~np.isnan(u[:, 1:, 1:-1]) |
                   ~np.isnan(v[:, :-1, 1:-1]) | ~np.isnan(v[:, 1:, 1:-1]))
            if vel_angle is None:
                vel_angle = orca_angle(names["vomecrty"], band)
            ca, sa = np.cos(vel_angle), np.sin(vel_angle)
            east = np.where(wet, ut * ca - vt * sa, np.nan).astype(np.float32)
            north = np.where(wet, ut * sa + vt * ca, np.nan).astype(np.float32)
            wu = weights(("vel", "U"), wet, tg.ulon, tg.ulat)
            wv = weights(("vel", "V"), wet, tg.vlon, tg.vlat)
            eu = vertical(wu.apply(east), zs, tg.depth)
            nu = vertical(wu.apply(north), zs, tg.depth)
            ev = vertical(wv.apply(east), zs, tg.depth)
            nv = vertical(wv.apply(north), zs, tg.depth)
            au = tg.ang_u.ravel()[tg.sea]
            av = tg.ang_v.ravel()[tg.sea]
            um = eu * np.cos(au) + nu * np.sin(au)
            vm = -ev * np.sin(av) + nv * np.cos(av)
            tt = time_of(names["vozocrtx"])
            write(outs["vozocrtx"], "vozocrtx", um, tg, tg.ulon, tg.ulat, "m s-1",
                  "velocity along the MITgcm grid i direction, west face", tg.depth, tt)
            write(outs["vomecrty"], "vomecrty", vm, tg, tg.vlon, tg.vlat, "m s-1",
                  "velocity along the MITgcm grid j direction, south face", tg.depth, tt)
        print(f"{m}: {time.time() - t0:.1f} s")
    print("Done")


if __name__ == "__main__":
    main()
