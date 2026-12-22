#!/usr/bin/env python3
"""
Interpolate CMIP6 ocean monthly fields (Omon thetao, so, zos and optionally
uo, vo) of any model on the MITgcm grid, for input/produce_mitgcm_input.py.
Replaces the process_cmip_2d.py / process_cmip_3d.py copies of the model
directories (EC-Earth3-Veg_MIT, MPI-ESM1-2-HR_MIT, NorESM2-MM_MIT).

  python3 cmip_to_mit.py SRC [VAR ...] --out-dir ../EC-Earth3-Veg_MIT
         [--grid ../grid/grid.nc] [--mask ../bathy/mask.nc]
         [--depth ../grid/depth.nc] [--radius KM] [--years 1970 1979]
         [--overwrite]

SRC holds one directory per variable with the CMIP6 files as downloaded
(e.g. ../EC-Earth3-Veg/historical, with thetao/, so/, zos/): any number of
months per file, any calendar. VAR default: thetao so zos.

What is taken from each file, so the script does not depend on the model:
  coordinates  latitude/longitude, lat/lon or nav_lat/nav_lon, 1-D (regular,
               "gr") or 2-D (curvilinear, "gn"); each variable uses the
               coordinates of its own file (U/V points for uo/vo).
  depth        lev / olevel / depth, from its units (m or cm), positive down.
  land         masked values (_FillValue / missing_value); the sea mask of
               the first month is used for the weights of the whole file
               set and the script stops if a later month differs.
  units        thetao in K is converted to degC.
Method as oras5_to_mit.py: inverse-distance weights of the 4 nearest wet
points per level within --radius km (default 2.5 times the source spacing
over the domain), level above where there is none (nearest point at the
surface), linear in depth, values only on the sea cells (land 0).

Currents (uo vo, together): CMIP6 uo/vo on the native grid are along the
grid lines ("x-ward", "y-ward"). The angle of the grid lines is computed
from the coordinates of the uo file (i lines) and of the vo file (j lines),
both are interpolated with u and v to the MITgcm U and V points, rotated to
east/north and then on the MITgcm grid lines from the cell corners
(vozocrtx-like: normal to the west face, vomecrty-like: to the south face).
On a regular grid ("gr") the angle is zero.

Output: OUT_DIR/<var>/<var>_year<YYYY>_mon<MM>.nc, variable <var>.
"""

import argparse
import glob
import os
import sys
import types

import cftime
import numpy as np
from netCDF4 import Dataset

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "ORAS5_MIT"))
from oras5_to_mit import (MARGIN, Target, Weights, axis_angle,  # noqa: E402
                          vertical, write)

LON_NAMES = ("longitude", "lon", "nav_lon")
LAT_NAMES = ("latitude", "lat", "nav_lat")
LEV_NAMES = ("lev", "olevel", "depth", "deptht")


def pick(ds, names, what, f):
    for n in names:
        if n in ds.variables:
            return n
    sys.exit(f"{f}: no {what} variable (tried {names})")


class Source:
    """Coordinates, levels and months of the files of one variable."""

    def __init__(self, src, var):
        self.var = var
        self.files = sorted(glob.glob(os.path.join(src, var, "*.nc")))
        if not self.files:
            sys.exit(f"no files in {os.path.join(src, var)}")
        f = self.files[0]
        with Dataset(f) as d:
            lon = np.asarray(d[pick(d, LON_NAMES, "longitude", f)][:], np.float64)
            lat = np.asarray(d[pick(d, LAT_NAMES, "latitude", f)][:], np.float64)
            if lon.ndim == 1:
                lon, lat = np.meshgrid(lon, lat)
                self.regular = True
            else:
                self.regular = False
            self.lon = ((lon + 180.0) % 360.0) - 180.0
            self.lat = lat
            v = d[var]
            self.ndim = v.ndim
            self.units = getattr(v, "units", "")
            self.lev = None
            if v.ndim == 4:
                ln = pick(d, LEV_NAMES, "depth", f)
                z = np.asarray(d[ln][:], np.float64)
                u = getattr(d[ln], "units", "m").lower()
                if u.startswith("c"):              # cm, centimeters
                    z = z / 100.0
                self.lev = np.abs(z)
                if np.any(np.diff(self.lev) <= 0):
                    sys.exit(f"{f}: levels not increasing with depth")
        # months: (file, record, year, month, time value, time attributes)
        self.months = []
        for f in self.files:
            with Dataset(f) as d:
                t = d["time"]
                cal = getattr(t, "calendar", "standard")
                dates = cftime.num2date(t[:], t.units, calendar=cal)
                att = {"units": t.units, "calendar": cal}
                for k, dt in enumerate(dates):
                    self.months.append((f, k, dt.year, dt.month,
                                        float(t[k]), att))

    def read(self, f, k):
        with Dataset(f) as d:
            a = d[self.var][k]
        a = np.ma.filled(np.ma.asarray(a, dtype=np.float32), np.nan)
        a[~np.isfinite(a) | (np.abs(a) > 1e19)] = np.nan
        if self.var == "thetao" and self.units.strip() in ("K", "degK", "kelvin"):
            a -= 273.15
        return a if a.ndim == 3 else a[None]

    def i_angle(self):
        """Angle of the grid i lines (radians from east), centred."""
        if self.regular:
            return np.zeros(self.lon.shape)
        lo, la = self.lon, self.lat
        return axis_angle(np.roll(lo, 1, 1), np.roll(la, 1, 1),
                          np.roll(lo, -1, 1), np.roll(la, -1, 1))

    def j_angle(self):
        """Angle of the grid i lines from the j lines (j line - 90 deg)."""
        if self.regular:
            return np.zeros(self.lon.shape)
        lo, la = self.lon, self.lat
        a = np.empty(lo.shape)
        a[1:-1] = axis_angle(lo[:-2], la[:-2], lo[2:], la[2:])
        a[0] = axis_angle(lo[0], la[0], lo[1], la[1])
        a[-1] = axis_angle(lo[-2], la[-2], lo[-1], la[-1])
        return a - 0.5 * np.pi


def band_of(s, tg):
    lo0, lo1, la0, la1 = tg.bbox()
    c = 0.5 * (lo0 + lo1)
    half = 0.5 * (lo1 - lo0) + 2 * MARGIN
    dl = np.abs((s.lon - c + 180.0) % 360.0 - 180.0)
    sel = (dl <= half) & (s.lat >= la0 - 2 * MARGIN) & (s.lat <= la1 + 2 * MARGIN)
    if not sel.any():
        sys.exit(f"{s.var}: the source does not cover the target domain")
    return types.SimpleNamespace(lon=s.lon, lat=s.lat, sel=sel)


def spacing_km(s, band):
    """Median distance between neighbours along i over the domain."""
    lo, la = s.lon, s.lat
    dx = np.hypot(((np.roll(lo, -1, 1) - lo + 180) % 360 - 180) *
                  np.cos(np.radians(la)), np.roll(la, -1, 1) - la) * 111.2
    return float(np.median(dx[band.sel]))


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("src")
    p.add_argument("vars", nargs="*", default=["thetao", "so", "zos"])
    p.add_argument("--out-dir", required=True)
    p.add_argument("--grid", default="../grid/grid.nc")
    p.add_argument("--mask", default="../bathy/mask.nc")
    p.add_argument("--depth", default="../grid/depth.nc")
    p.add_argument("--radius", type=float,
                   help="km (default 2.5 times the source spacing)")
    p.add_argument("--years", nargs=2, type=int, metavar=("FIRST", "LAST"))
    p.add_argument("--overwrite", action="store_true")
    a = p.parse_args()
    if ("uo" in a.vars) != ("vo" in a.vars):
        sys.exit("uo and vo go together")

    tg = Target(a.grid, a.mask, a.depth)
    sea_lon = {"T": tg.lon, "U": tg.ulon, "V": tg.vlon}
    sea_lat = {"T": tg.lat, "U": tg.ulat, "V": tg.vlat}
    src = {v: Source(a.src, v) for v in a.vars}

    def make_weights(s, f, k, where):
        band = band_of(s, tg)
        r = a.radius or 2.5 * spacing_km(s, band)
        wet = ~np.isnan(s.read(f, k))
        w = Weights(band, wet, sea_lon[where].ravel()[tg.sea],
                    sea_lat[where].ravel()[tg.sea], r)
        print(f"{s.var}: {'regular' if s.regular else 'curvilinear'} "
              f"{s.lon.shape[1]} x {s.lon.shape[0]}"
              f"{f' x {len(s.lev)}' if s.lev is not None else ''}, "
              f"{band.sel.sum()} points over the domain, radius {r:.0f} km"
              f"{', to ' + where + ' points' if where != 'T' else ''}")
        return w, wet

    def check_mask(s, a3, wet0, f, k):
        if not np.array_equal(~np.isnan(a3), wet0):
            sys.exit(f"{f} record {k}: sea mask differs from the first month")

    def wanted(s):
        return [m for m in s.months if not a.years or
                a.years[0] <= m[2] <= a.years[1]]

    def outname(var, y, m):
        return os.path.join(a.out_dir, var, f"{var}_year{y}_mon{m:02d}.nc")

    for var in [v for v in a.vars if v not in ("uo", "vo")]:
        s = src[var]
        w = None
        for f, k, y, m, tv, ta in wanted(s):
            out = outname(var, y, m)
            if os.path.exists(out) and not a.overwrite:
                continue
            fld = s.read(f, k)
            if w is None:
                w, wet0 = make_weights(s, f, k, "T")
            check_mask(s, fld, wet0, f, k)
            res = w.apply(fld)
            if s.lev is not None:
                res = vertical(res, s.lev, tg.depth)
            write(out, var, res, tg, tg.lon, tg.lat, s.units, var,
                  tg.depth, (np.array([tv]), ta))
        print(f"{var}: done")

    if "uo" in a.vars:
        su, sv = src["uo"], src["vo"]
        mv = {(y, m): (f, k) for f, k, y, m, _, _ in sv.months}
        cu, snu = np.cos(su.i_angle()), np.sin(su.i_angle())
        cv, snv = np.cos(sv.j_angle()), np.sin(sv.j_angle())
        ws = None
        for f, k, y, m, tv, ta in wanted(su):
            if (y, m) not in mv:
                sys.exit(f"vo missing for {y}-{m:02d}")
            outs = (outname("uo", y, m), outname("vo", y, m))
            if all(os.path.exists(o) for o in outs) and not a.overwrite:
                continue
            u = su.read(f, k)
            v = sv.read(*mv[(y, m)])
            if ws is None:
                wuU, wu0 = make_weights(su, f, k, "U")
                wuV, _ = make_weights(su, f, k, "V")
                wvU, wv0 = make_weights(sv, *mv[(y, m)], "U")
                wvV, _ = make_weights(sv, *mv[(y, m)], "V")
                ws = True

                def ang(w, c, s_):
                    # angle of the source grid at the target, from cos/sin
                    cc = w.apply(np.broadcast_to(c, u.shape[1:])[None])[0]
                    ss = w.apply(np.broadcast_to(s_, u.shape[1:])[None])[0]
                    n = np.hypot(cc, ss)
                    return cc / n, ss / n
                # cos/sin of the source angles interpolated where needed
                cuU, suU = ang(wuU, cu, snu)
                cuV, suV = ang(wuV, cu, snu)
                cvU, svU = ang(wvU, cv, snv)
                cvV, svV = ang(wvV, cv, snv)
            check_mask(su, u, wu0, f, k)
            check_mask(sv, v, wv0, *mv[(y, m)])
            zu, zv = su.lev, sv.lev

            def at(w, fld, z):
                r = w.apply(fld)
                return vertical(r, z, tg.depth) if z is not None else r
            uU, uV = at(wuU, u, zu), at(wuV, u, zu)
            vU, vV = at(wvU, v, zv), at(wvV, v, zv)
            # east/north at the MITgcm U and V points
            eU = uU * cuU - vU * svU
            nU = uU * suU + vU * cvU
            eV = uV * cuV - vV * svV
            nV = uV * suV + vV * cvV
            au = tg.ang_u.ravel()[tg.sea]
            av = tg.ang_v.ravel()[tg.sea]
            um = eU * np.cos(au) + nU * np.sin(au)
            vm = -eV * np.sin(av) + nV * np.cos(av)
            write(outs[0], "uo", um, tg, tg.ulon, tg.ulat, "m s-1",
                  "velocity along the MITgcm grid i direction, west face",
                  tg.depth, (np.array([tv]), ta))
            write(outs[1], "vo", vm, tg, tg.vlon, tg.vlat, "m s-1",
                  "velocity along the MITgcm grid j direction, south face",
                  tg.depth, (np.array([tv]), ta))
        print("uo vo: done")


if __name__ == "__main__":
    main()
