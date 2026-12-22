#!/usr/bin/env python3
"""
Monthly temperature and salinity on the MITgcm grid for the initial state:
MEDHYMAP (Jorda et al., 2017) in the Mediterranean, ORAS5 in the Atlantic,
the Black Sea and the Sea of Azov, and a two-layer Marmara Sea.

One step, from the original yearly MEDHYMAP files (no prepare / split / merge
scripts): the variables are read directly from MEDHYMAP/orig/medhymap_*_YYYY.nc
and ORAS5 comes from ORAS5_MIT (made by oras5_to_mit.py, which the boundary
conditions need anyway).

Regions, on the sea cells of MASK.nc:
  Atlantic    west of GIBRALTAR_LON                         -> ORAS5
  Black Sea   connected to the Black Sea, Bosphorus cut     -> ORAS5
  Azov        the Black Sea part north of Kerch             -> ORAS5, S + AZOV_DS
  Marmara     connected to the Marmara Sea, both straits cut -> two layers:
              ORAS5 above MARMARA_TOP m, Aegean water of MEDHYMAP at the
              Dardanelles sill depth below MARMARA_BOTTOM m, linear between
              (ORAS5 has Black Sea water below 800 m in the Marmara troughs)
  Mediterranean the rest                                     -> MEDHYMAP
MEDHYMAP is interpolated as in oras5_to_mit.py: inverse-distance weights of
the 4 nearest wet points per level within --radius km, level above where
there is none, linear in depth.

Output: OUT_DIR/{temperature,salinity}/medhymap_v2_2_YYYY_ok_monMM.nc, what
input/produce_mitgcm_input.py reads (land 0).

Usage:
  python3 medhymap_to_mit.py [YEAR ...] [--src ../MEDHYMAP/orig]
         [--oras5 ../ORAS5_MIT] [--out-dir .] [--grid ../grid/grid.nc]
         [--mask ../bathy/mask.nc] [--depth ../grid/depth.nc] [--radius 60]
"""

import argparse
import glob
import os
import re
import sys
import types

import numpy as np
from netCDF4 import Dataset
from scipy import ndimage

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "ORAS5_MIT"))
from oras5_to_mit import Target, Weights, vertical, xyz   # noqa: E402

GIBRALTAR_LON = -5.6
SEEDS = {"black": (34.0, 43.0), "marmara": (28.0, 40.8)}
# strait cells cut to separate the basins (lon0, lon1, lat0, lat1); the
# Bosphorus goes with the Marmara, the Dardanelles with the Mediterranean
BOSPHORUS = (28.90, 29.25, 41.00, 41.25)
DARDANELLES = (26.10, 26.75, 39.95, 40.45)
AZOV = (34.8, 39.5, 45.25, 47.5)       # box, Black Sea part only
AZOV_DS = -8.0                          # ORAS5 Azov has Black Sea salinity (~19)
MARMARA_TOP = 15.0                      # m, bottom of the ORAS5 upper layer
MARMARA_BOTTOM = 30.0                   # m, top of the Aegean lower layer
AEGEAN_SOURCE = dict(point=(26.0, 39.9), radius=60.0, depth=60.0)
MAP = {"temperature": "votemper", "salinity": "vosaline"}


def regions(tg):
    lon, lat, sea = tg.lon, tg.lat, tg.mask > 0

    def box(b):
        return (lon >= b[0]) & (lon <= b[1]) & (lat >= b[2]) & (lat <= b[3])

    def comp(seed, cut):
        lab, _ = ndimage.label(sea & ~cut)
        d = (lon - seed[0]) ** 2 + (lat - seed[1]) ** 2
        d[~(sea & ~cut)] = np.inf
        return lab == lab.flat[np.argmin(d)]

    cut = box(BOSPHORUS) | box(DARDANELLES)
    black = comp(SEEDS["black"], cut)
    marmara = comp(SEEDS["marmara"], cut) | (sea & box(BOSPHORUS))
    atlantic = sea & (lon < GIBRALTAR_LON)
    if (black & marmara).any() or (black & atlantic).any():
        sys.exit("regions overlap: check the strait cuts")
    azov = black & box(AZOV)
    med = sea & ~black & ~marmara & ~atlantic
    return dict(med=med, atlantic=atlantic, black=black, azov=azov,
                marmara=marmara)


def oras5_file(root, var, y, m):
    f = sorted(glob.glob(os.path.join(root, var, f"{var}_*_{y}{m:02d}_*.nc")))
    return f[0] if f else None


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("years", nargs="*", type=int)
    p.add_argument("--src", default="../MEDHYMAP/orig")
    p.add_argument("--oras5", default="../ORAS5_MIT")
    p.add_argument("--out-dir", default=".")
    p.add_argument("--grid", default="../grid/grid.nc")
    p.add_argument("--mask", default="../bathy/mask.nc")
    p.add_argument("--depth", default="../grid/depth.nc")
    p.add_argument("--radius", type=float, default=60.0,
                   help="km, farthest MEDHYMAP point used (default 60)")
    a = p.parse_args()

    files = {}
    for f in glob.glob(os.path.join(a.src, "medhymap_*_[0-9][0-9][0-9][0-9].nc")):
        files[int(re.search(r"_(\d{4})\.nc$", f).group(1))] = f
    years = a.years or sorted(files)
    if not years or any(y not in files for y in years):
        sys.exit(f"MEDHYMAP files for {years} not all in {a.src}")

    tg = Target(a.grid, a.mask, a.depth)
    reg = regions(tg)
    flat = {k: v.ravel()[tg.sea] for k, v in reg.items()}
    print("cells: " + ", ".join(f"{k} {v.sum()}" for k, v in reg.items()))
    med_idx = np.flatnonzero(flat["med"])
    # Aegean cells feeding the Marmara lower layer
    p0 = xyz(*AEGEAN_SOURCE["point"])
    ch = np.linalg.norm(xyz(tg.lon.ravel()[tg.sea], tg.lat.ravel()[tg.sea]) - p0,
                        axis=-1) * 6371.0
    aegean = np.flatnonzero(flat["med"] & (ch <= AEGEAN_SOURCE["radius"]))
    k_sill = int(np.argmin(abs(tg.depth - AEGEAN_SOURCE["depth"])))
    zt = tg.depth
    wm = np.clip((zt - MARMARA_TOP) / (MARMARA_BOTTOM - MARMARA_TOP), 0, 1)

    weights = None
    skipped = 0
    for y in years:
        with Dataset(files[y]) as d:
            d.set_auto_mask(False)
            lon = np.asarray(d["longitude"][:], dtype=np.float64)
            lat = np.asarray(d["latitude"][:], dtype=np.float64)
            zs = np.asarray(d["depth"][:], dtype=np.float64)
            tsrc = np.asarray(d["time"][:], dtype=np.float64)
            data = {v: np.asarray(d[v][:], dtype=np.float32) for v in MAP}
        for v in data.values():
            v[~np.isfinite(v) | (np.abs(v) > 1e3)] = np.nan
        if weights is None:
            lo2, la2 = np.meshgrid(lon, lat)
            band = types.SimpleNamespace(lon=lo2, lat=la2,
                                         sel=np.ones(lo2.shape, bool))
            wet = ~np.isnan(data["temperature"][0])
            weights = Weights(band, wet, tg.lon.ravel()[tg.sea][med_idx],
                              tg.lat.ravel()[tg.sea][med_idx], a.radius)
        for mi in range(data["temperature"].shape[0]):
            m = mi + 1
            if any(oras5_file(a.oras5, ov, y, m) is None for ov in MAP.values()):
                print(f"{y}-{m:02d}: no ORAS5 in {a.oras5} (oras5_to_mit.py), skipped")
                skipped += 1
                continue
            for var, ovar in MAP.items():
                with Dataset(oras5_file(a.oras5, ovar, y, m)) as o:
                    full = np.asarray(o[ovar][0], dtype=np.float32)
                out = full.reshape(full.shape[0], -1)[:, tg.sea].copy()
                if out.shape[0] != len(zt):
                    sys.exit("ORAS5_MIT files are on other levels than --depth")
                med = vertical(weights.apply(data[var][mi]), zs, zt)
                out[:, med_idx] = med
                if var == "salinity":
                    out[:, flat["azov"]] += AZOV_DS
                lower = out[k_sill, aegean].mean()
                mar = flat["marmara"]
                out[:, mar] = ((1 - wm)[:, None] * out[:, mar] +
                               wm[:, None] * lower)
                res = np.zeros((len(zt), tg.lon.size), dtype=np.float32)
                res[:, tg.sea] = out
                write(os.path.join(a.out_dir, var,
                                   f"medhymap_v2_2_{y}_ok_mon{m:02d}.nc"),
                      var, res.reshape((len(zt),) + tg.lon.shape), tg,
                      tsrc[mi])
            print(f"{y}-{m:02d}")
    print("Done" + (f", {skipped} months skipped" if skipped else ""))


def write(path, var, data, tg, t):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".tmp"
    with Dataset(tmp, "w", format="NETCDF4") as d:
        d.title = f"MEDHYMAP + ORAS5 {var} on the MITgcm grid"
        d.history = " ".join(sys.argv)
        d.createDimension("time", None)
        d.createDimension("depth", data.shape[0])
        d.createDimension("y", data.shape[1])
        d.createDimension("x", data.shape[2])
        tv = d.createVariable("time", "f8", ("time",))
        tv.units, tv.calendar = "days since 1950-01-01 00:00:00", "standard"
        tv[:] = [t]
        z = d.createVariable("depth", "f4", ("depth",))
        z.units, z.positive = "m", "down"
        z[:] = tg.depth
        for n, arr, u in (("lon", tg.lon, "degrees_east"),
                          ("lat", tg.lat, "degrees_north")):
            v = d.createVariable(n, "f4", ("y", "x"), zlib=True)
            v.units = u
            v[:] = arr
        v = d.createVariable(var, "f4", ("time", "depth", "y", "x"),
                             zlib=True, complevel=4)
        v.units = "degC" if var == "temperature" else "1e-3"
        v.coordinates = "lat lon"
        v[0] = data
    os.replace(tmp, path)


if __name__ == "__main__":
    main()
