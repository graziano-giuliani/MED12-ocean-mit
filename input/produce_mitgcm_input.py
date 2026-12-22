#!/usr/bin/env python3
"""
MITgcm binary input from the data interpolated on the model grid
(ORAS5_MIT, MEDHYMAP_MIT, CMIP6 *_MIT): initial state, open-boundary and
relaxation (RBCS) files. Settings in config.yaml.

  python3 produce_mitgcm_input.py ic obcs rbcs     # any of the three
          [--config config.yaml] [--path DIR]

ic    initial/<source>_<var>_<YYYYMM>_<N>_decades.bin, for every source of
      source_init and its variables_init: mean of the start month and the
      month before (centred on the first day of the start month) over the
      years of ic_decades decades around the start (the start decade, and
      for N > 1 also (N-1)//2 decades before and N//2 after).
obcs  obcs/<Bndy>_<var>_<first>_<last>.data, one record per month from the
      month BEFORE the start to the end, for the active boundaries of
      config.yaml. MITgcm reads them through EXF as monthly means:
      obcs?period = -1. and obcs?startdate1 = first day of <first> in
      data.exf. The velocity normal to a southern/western boundary is taken
      on the face inside the boundary cell, V(J+1) / U(I+1)
      (pkg/obcs/obcs_readparms.F); u and v are on the west/south faces.
rbcs  rbcs/<var>.<iteration>.data for rbcsSingleTimeFiles: one file per
      month from the month BEFORE the start, iteration n*mit_rbcs_dt/mit_dt;
      with rbcsForcingCycle = 0, RBCS puts file n at (n - 1/2) periods from
      the start, so file 0 is the month before.

A month missing in the period stops the script (a missing record would move
all the following ones), except for the initial state, which averages the
years that are there and lists the missing ones.
--path replaces the path of the source in config.yaml.
"""

import argparse
import glob
import os
import re
import sys

import numpy as np
import yaml
from netCDF4 import Dataset

BOUNDARIES = ("North", "South", "East", "West")
# velocity normal to a southern/western boundary: face inside the cell
NORMAL_SHIFT = {("South", "vomecrty"): 1, ("West", "vozocrtx"): 1,
                ("South", "vo"): 1, ("West", "uo"): 1}          # ORAS5, CMIP6
DATE_PATTERNS = (re.compile(r"_(\d{4})(\d{2})_"),            # ORAS5
                 re.compile(r"_(\d{4})_ok_mon(\d{2})"),       # MEDHYMAP
                 re.compile(r"year(\d{4})_mon(\d{2})"))       # CMIP6


def month_add(ym, n):
    y, m = divmod(ym // 100 * 12 + ym % 100 - 1 + n, 12)
    return y * 100 + m + 1


def months_between(a, b):
    out = [a]
    while out[-1] < b:
        out.append(month_add(out[-1], 1))
    return out


def find(path, var):
    """{YYYYMM: file} of variable var under path/var."""
    out = {}
    for f in glob.glob(os.path.join(os.path.expanduser(path), var, "*.nc")):
        for p in DATE_PATTERNS:
            m = p.search(os.path.basename(f))
            if m:
                ym = int(m.group(1)) * 100 + int(m.group(2))
                if ym in out:
                    sys.exit(f"two files of {var} for {ym}: {out[ym]}, {f}")
                out[ym] = f
                break
    return out


def read(f, var):
    with Dataset(f) as d:
        v = d[var][:]
    a = np.ma.filled(np.ma.asarray(v, dtype=np.float32), 0.0)
    return a[0] if a.shape[0] == 1 else a        # drop the time axis


class Config:
    def __init__(self, path):
        with open(path) as f:
            self.c = yaml.safe_load(f)
        c = self.c
        self.start = c["start_year"] * 100 + c["start_month"]
        self.end = (c["end_year"] * 100 + c["end_month"]
                    if c["end_year"] > 0 else None)

    def variables(self, source, key):
        v = self.c.get(source, {}).get(key) or ""
        return v.split()

    def path(self, source, override):
        return override or self.c[source]["path"]


def period_files(cfg, files, var):
    """Files from the month before the start to the end, all present."""
    first = month_add(cfg.start, -1)
    last = cfg.end or (max(files) if files else first)
    months = months_between(first, last)
    missing = [m for m in months if m not in files]
    if missing:
        sys.exit(f"{var}: missing months {missing[:12]}"
                 f"{' ...' if len(missing) > 12 else ''} "
                 f"(needed {first}-{last})")
    return months


# ------------------------------------------------------------------ ic
def do_ic(cfg, override):
    c = cfg.c
    n = int(c["ic_decades"])
    y0, m0 = divmod(cfg.start, 100)
    d = y0 // 10 * 10
    years = range(d - 10 * ((n - 1) // 2), d + 10 * (n // 2) + 10)
    os.makedirs("initial", exist_ok=True)
    for source in c["source_init"].split():
        path = cfg.path(source, override)
        for var in cfg.variables(source, "variables_init"):
            files = find(path, var)
            want = [month_add(y * 100 + m0, k) for y in years for k in (-1, 0)]
            have = [files[m] for m in want if m in files]
            missing = [m for m in want if m not in files]
            if not have:
                sys.exit(f"ic {source} {var}: no file for months {want[:4]} ...")
            mean = None
            for f in have:
                a = read(f, var).astype(np.float64)
                mean = a if mean is None else mean + a
            mean /= len(have)
            out = os.path.join("initial", f"{source}_{var}_{cfg.start}_{n}_decades.bin")
            mean.astype(">f4").tofile(out)
            print(f"ic   {out}: mean of {len(have)} months "
                  f"({years[0]}-{years[-1]}, months {m0 - 1 or 12} and {m0})"
                  + (f"; missing {len(missing)}: {missing[:6]}"
                     f"{' ...' if len(missing) > 6 else ''}" if missing else ""))


# ------------------------------------------------------------------ obcs
def do_obcs(cfg, override):
    c = cfg.c
    source = c["source_obcs"]
    path = cfg.path(source, override)
    active = [b for b in BOUNDARIES if c["boundary"][b]["active"]]
    os.makedirs("obcs", exist_ok=True)
    for var in cfg.variables(source, "variables_obcs"):
        files = find(path, var)
        months = period_files(cfg, files, var)
        outs = {b: open(os.path.join(
                    "obcs", f"{b}_{var}_{months[0]}_{months[-1]}.data"), "wb")
                for b in active}
        for m in months:
            a = read(files[m], var)
            for b in active:
                key = "j" if b in ("North", "South") else "i"
                k = c["boundary"][b][key] + NORMAL_SHIFT.get((b, var), 0)
                if a.ndim == 3:
                    sec = a[:, k, :] if key == "j" else a[:, :, k]
                else:
                    sec = a[k, :] if key == "j" else a[:, k]
                sec.astype(">f4").tofile(outs[b])
        for f in outs.values():
            f.close()
        print(f"obcs {var}: {len(months)} months {months[0]}-{months[-1]}, "
              f"boundaries {' '.join(active)}")
    print("     data.exf: obcs?period = -1., obcs?startdate1 = "
          f"{month_add(cfg.start, -1)}01")


# ------------------------------------------------------------------ rbcs
def do_rbcs(cfg, override):
    c = cfg.c
    source = c["source_rbcs"]
    path = cfg.path(source, override)
    if c["mit_rbcs_dt"] % c["mit_dt"]:
        sys.exit("mit_rbcs_dt must be a multiple of mit_dt")
    step = c["mit_rbcs_dt"] // c["mit_dt"]
    os.makedirs("rbcs", exist_ok=True)
    for var in cfg.variables(source, "variables_rbcs"):
        files = find(path, var)
        months = period_files(cfg, files, var)
        for n, m in enumerate(months):
            read(files[m], var).astype(">f4").tofile(
                os.path.join("rbcs", f"{var}.{n * step:010d}.data"))
        print(f"rbcs {var}: {len(months)} files {months[0]}-{months[-1]} "
              f"(iteration step {step})")


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("what", nargs="+", choices=["ic", "obcs", "rbcs"])
    p.add_argument("--config", default="config.yaml")
    p.add_argument("--path", help="directory of the interpolated data, "
                   "instead of the path of the source in config.yaml")
    a = p.parse_args()
    cfg = Config(a.config)
    for w in a.what:
        {"ic": do_ic, "obcs": do_obcs, "rbcs": do_rbcs}[w](cfg, a.path)
    print("Done")


if __name__ == "__main__":
    main()
