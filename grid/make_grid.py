#!/usr/bin/env python3
"""
Create the horizontal and vertical grid of MITgcm for a regional domain.

Usage:  python3 make_grid.py [config.yaml]      (default: make_grid.yaml)

Grid types (key `horizontal.type` in the YAML file):

  orca      cut of a global NEMO ORCA coordinates file (no interpolation).
  mercator  isotropic Mercator grid (dx = dy everywhere), computed exactly.
  latlon    regular longitude-latitude grid, computed exactly.

Outputs (paths in the `output` section, a missing key skips that output):

  mitgcm_dir   the 18 big-endian float32 files read by MITgcm with
               usingCurvilinearGrid = .TRUE. (LONC.bin ... RAZ.bin, and
               ANGLECS.bin, ANGLESN.bin, read by the ini_curvilinear_grid.F
               of coupled/MITgcm/code)
  grid_file    netCDF with all the grid fields, CF lon/lat with cell bounds
  scrip_file   SCRIP grid file (for ESMF/cdo weights)
  griddes      cdo grid description (with cell bounds)
  depth_file   netCDF with the depth and thickness of the levels
  delz_file    the `delz` lines for the &PARM04 namelist of `data`
  rbcs_file    netCDF of the relaxation mask; maskrbcs.bin goes in mitgcm_dir
  orca_cut_file  (orca only) the cut with its halo, in the NEMO format,
               read by tools/mitgcmtonc.py

MITgcm conventions used for the binary files, cell (j,i):

  xC,yC  centre            xG,yG  south-west corner
  dxF    through the centre along x, dyF along y
  dxG    south face,       dyG    west face
  dxC    from centre i-1 to i (at the U point), dyC from j-1 to j (V point)
  dxV    from V point i-1 to i (at the corner), dyU from U point j-1 to j
  rA     cell, rAw  around the U point, rAs around V, rAz around the corner
  AngleCS, AngleSN  cosine and sine of the angle of the grid x axis with
         the east at the centre (east = CS*u - SN*v, north = SN*u + CS*v)
"""

import os
import sys
import datetime
import subprocess
import numpy as np
import yaml
from netCDF4 import Dataset

ORCA_VARS = ("glamt", "glamu", "glamv", "glamf",
             "gphit", "gphiu", "gphiv", "gphif",
             "e1t", "e1u", "e1v", "e1f", "e2t", "e2u", "e2v", "e2f")
NAMES = ("LONC", "LATC", "LONG", "LATG", "DXF", "DYF", "DXG", "DYG",
         "DXC", "DYC", "DXV", "DYU", "RA", "RAW", "RAS", "RAZ",
         "ANGLECS", "ANGLESN")


# ================================================================ horizontal

def separable_grid(lon_e, lat_e, lat_c, radius):
    """
    Exact metrics of a grid whose rows are parallels and columns meridians.

    lon_e (nx+3), lat_e (ny+3): cell edges, with one extra cell on each side.
    lat_c (ny+2): latitude of the cell centres, with the extra cells.
    Returns a dict of (ny,nx) arrays.
    """
    lon_c = 0.5 * (lon_e[:-1] + lon_e[1:])           # (nx+2)
    rad = np.radians
    nx, ny = lon_e.size - 3, lat_e.size - 3
    dlon_e = rad(np.diff(lon_e))                     # width of cells (nx+2)
    dlon_c = rad(np.diff(lon_c))                     # centre to centre (nx+1)
    se, sc = np.sin(rad(lat_e)), np.sin(rad(lat_c))
    ce, cc = np.cos(rad(lat_e)), np.cos(rad(lat_c))
    ii = slice(1, nx + 1)                            # interior cells
    jj = slice(1, ny + 1)

    def grid2(yv, xv):
        return np.broadcast_to(yv[:, None], (ny, nx)) * \
               np.broadcast_to(xv[None, :], (ny, nx))

    one_x = np.ones(nx)
    g = {}
    g["LONC"] = grid2(np.ones(ny), lon_c[ii])
    g["LATC"] = grid2(lat_c[jj], one_x)
    g["LONG"] = grid2(np.ones(ny), lon_e[1:nx + 1])
    g["LATG"] = grid2(lat_e[1:ny + 1], one_x)
    g["DXF"] = radius * grid2(cc[jj], dlon_e[ii])
    g["DYF"] = radius * grid2(rad(np.diff(lat_e))[jj], one_x)
    g["DXG"] = radius * grid2(ce[1:ny + 1], dlon_e[ii])
    g["DYG"] = g["DYF"].copy()
    g["DXC"] = radius * grid2(cc[jj], dlon_c[0:nx])
    g["DYC"] = radius * grid2(rad(np.diff(lat_c))[0:ny], one_x)
    g["DXV"] = radius * grid2(ce[1:ny + 1], dlon_c[0:nx])
    g["DYU"] = g["DYC"].copy()
    r2 = radius * radius
    g["RA"] = r2 * grid2(np.diff(se)[jj], dlon_e[ii])
    g["RAW"] = r2 * grid2(np.diff(se)[jj], dlon_c[0:nx])
    g["RAS"] = r2 * grid2(np.diff(sc)[0:ny], dlon_e[ii])
    g["RAZ"] = r2 * grid2(np.diff(sc)[0:ny], dlon_c[0:nx])
    # cell corners, counterclockwise from south-west
    lo = (lon_e[1:nx + 1], lon_e[2:nx + 2], lon_e[2:nx + 2], lon_e[1:nx + 1])
    la = (lat_e[1:ny + 1], lat_e[1:ny + 1], lat_e[2:ny + 2], lat_e[2:ny + 2])
    g["ANGLECS"] = np.ones((ny, nx))         # rows are parallels
    g["ANGLESN"] = np.zeros((ny, nx))
    g["lon_bnds"] = np.stack([grid2(np.ones(ny), x) for x in lo], axis=-1)
    g["lat_bnds"] = np.stack([grid2(y, one_x) for y in la], axis=-1)
    return g


def edges(a0, a1, step):
    """Edges from a0 by step, enough cells to reach a1 (nearest)."""
    n = int(round((a1 - a0) / step))
    if n < 1:
        sys.exit(f"Empty domain: {a0} -> {a1} with step {step}")
    return a0 + step * np.arange(-1, n + 2), n


def make_latlon(c, radius):
    lon_e, nx = edges(c["west"], c["east"], c["dlon"])
    lat_e, ny = edges(c["south"], c["north"], c.get("dlat", c["dlon"]))
    if lat_e[0] < -90 or lat_e[-1] > 90:
        sys.exit("latlon: the domain reaches a pole")
    return separable_grid(lon_e, lat_e, 0.5 * (lat_e[:-1] + lat_e[1:]),
                          radius)


def make_mercator(c, radius):
    """Mercator: the step in y = ln tan(pi/4 + lat/2) equals the step in lon."""
    lon_e, nx = edges(c["west"], c["east"], c["dlon"])
    step = np.radians(c["dlon"])

    def y(lat):
        return np.log(np.tan(np.pi / 4 + np.radians(lat) / 2))

    def lat(yv):
        return np.degrees(2 * np.arctan(np.exp(yv)) - np.pi / 2)

    y_e, ny = edges(y(c["south"]), y(c["north"]), step)
    y_c = 0.5 * (y_e[:-1] + y_e[1:])     # centre: middle in Mercator y
    return separable_grid(lon_e, lat(y_e), lat(y_c), radius)


def orca_angles(v):
    """
    Cosine and sine of the angle of the grid x axis with the east at the T
    points, from the geometry of the cut with its halo: the x axis from
    the u points on the two sides of the cell, the y axis from the v
    points, averaged. Not from the face lengths, which the strait narrowing
    of bathy/med_zero_out.py changes.
    """
    lat = np.radians(v["gphit"][1:-1, 1:-1])

    def lon_diff(a, b):
        return (a - b + 180.0) % 360.0 - 180.0

    lu, pu, lv, pv = v["glamu"], v["gphiu"], v["glamv"], v["gphiv"]
    xe = lon_diff(lu[1:-1, 1:-1], lu[1:-1, 0:-2]) * np.cos(lat)
    xn = pu[1:-1, 1:-1] - pu[1:-1, 0:-2]
    ye = pv[1:-1, 1:-1] - pv[0:-2, 1:-1]        # y axis turned by -90
    yn = -lon_diff(lv[1:-1, 1:-1], lv[0:-2, 1:-1]) * np.cos(lat)
    nx, ny = np.hypot(xe, xn), np.hypot(ye, yn)
    cs, sn = xe / nx + ye / ny, xn / nx + yn / ny
    norm = np.hypot(cs, sn)
    return cs / norm, sn / norm


def make_orca(c, radius):
    """
    Cut of a global ORCA file.  NEMO points of T cell (j,i): u east face,
    v north face, f north-east corner.  The cut is read with a halo of one
    cell, so that MITgcm cell (j,i) is the NEMO cell (j+1,i+1) of the cut.
    """
    ds = Dataset(c["file"])
    nyg, nxg = ds["glamt"].shape[-2:]
    period = nxg - 2                     # columns 0 and nxg-1 are copies

    def read(name):
        v = ds[name]
        return v[0] if v.ndim == 3 else v

    if "indices" in c:                   # 1-based, inclusive, as in NEMO
        i1, i2, j1, j2 = c["indices"]
    else:
        w, e, s, n = (c["box"][k] for k in ("west", "east", "south", "north"))
        lon = np.asarray(read("glamt")[:], dtype=np.float64)
        lat = np.asarray(read("gphit")[:], dtype=np.float64)
        lon = (lon - w) % 360.0          # 0 at the west side of the box
        inside = (lon <= (e - w) % 360.0) & (lat >= s) & (lat <= n)
        inside[:, [0, -1]] = False
        jin, iin = np.nonzero(inside)
        if jin.size == 0:
            sys.exit("orca: no T point inside the box")
        j1, j2 = jin.min() + 1, jin.max() + 1
        icol = np.unique(iin)            # columns, may cross the seam
        gaps = np.diff(np.concatenate([icol, [icol[0] + period]]))
        k = np.argmax(gaps)              # largest gap is outside the box
        i1 = icol[(k + 1) % icol.size] + 1
        i2 = icol[k] + 1
        if i2 < i1:
            i2 += period
        print(f"orca: box -> indices {i1} {i2} {j1} {j2}")
    if j1 < 2 or j2 > nyg - 3:
        sys.exit("orca: the cut must not touch the south row or the north fold")
    # 0-based rows and columns of the cut with its halo
    rows = np.arange(j1 - 2, j2 + 1)
    cols = 1 + (np.arange(i1 - 2, i2 + 1) - 1) % period

    def cut(name):
        return np.asarray(read(name)[rows.min():rows.max() + 1, :],
                          dtype=np.float64)[:, cols]

    v = {n: cut(n) for n in ORCA_VARS}
    ds.close()
    C, W, S = (slice(1, -1), slice(1, -1)), (slice(1, -1), slice(0, -2)), \
              (slice(0, -2), slice(1, -1))
    Z = (slice(0, -2), slice(0, -2))
    g = {"LONC": v["glamt"][C], "LATC": v["gphit"][C],
         "LONG": v["glamf"][Z], "LATG": v["gphif"][Z],
         "DXF": v["e1t"][C], "DYF": v["e2t"][C],
         "DXG": v["e1v"][S], "DYG": v["e2u"][W],
         "DXC": v["e1u"][W], "DYC": v["e2v"][S],
         "DXV": v["e1f"][Z], "DYU": v["e2f"][Z]}
    g["RA"] = g["DXF"] * g["DYF"]
    g["RAW"] = g["DXC"] * g["DYG"]
    g["RAS"] = g["DXG"] * g["DYC"]
    g["RAZ"] = g["DXV"] * g["DYU"]
    g["ANGLECS"], g["ANGLESN"] = orca_angles(v)
    corners = ((slice(0, -2), slice(0, -2)), (slice(0, -2), slice(1, -1)),
               (slice(1, -1), slice(1, -1)), (slice(1, -1), slice(0, -2)))
    g["lon_bnds"] = np.stack([v["glamf"][k] for k in corners], axis=-1)
    g["lat_bnds"] = np.stack([v["gphif"][k] for k in corners], axis=-1)
    g["orca_cut"] = v
    return g


def write_orca_cut(path, v):
    """The cut with its halo in the NEMO format (as the NEMO tools did)."""
    ny, nx = v["glamt"].shape
    with Dataset(path, "w") as d:
        d.createDimension("x", nx)
        d.createDimension("y", ny)
        d.createDimension("z", 1)
        d.createDimension("time", None)
        for n, k, u in (("nav_lon", "glamt", "degrees_east"),
                        ("nav_lat", "gphit", "degrees_north")):
            x = d.createVariable(n, "f4", ("y", "x"))
            x.units = u
            x[:] = v[k]
        for n in ORCA_VARS:
            x = d.createVariable(n, "f8", ("z", "y", "x"))
            x[0] = v[n]


# ================================================================ vertical

def make_levels(c):
    if c is None:
        return None
    t = c["type"]
    if t == "tanh":
        # dz(k) = (dz_max+dz_min)/2 + (dz_max-dz_min)/2 tanh((k-k_center)/width)
        k = np.arange(1, c["nz"] + 1, dtype=np.float64)
        a = 0.5 * (c["dz_max"] + c["dz_min"])
        b = 0.5 * (c["dz_max"] - c["dz_min"])
        dz = a + b * np.tanh((k - c["k_center"]) / c["width"])
    elif t == "list":
        dz = np.asarray(c["dz"], dtype=np.float64)
    elif t == "file":
        with Dataset(c["file"]) as d:
            dz = np.asarray(d["cell_thickness"][:], dtype=np.float64)
    else:
        sys.exit(f"vertical: unknown type {t}")
    if np.any(dz <= 0):
        sys.exit("vertical: negative or zero thickness")
    return dz


# ================================================================ outputs

def rbcs_mask(c, ny, nx, nz):
    """Relaxation weight: linear ramp from 1 at the boundary to 1/n at the
    n-th point inside, the largest over the boundaries.

    sides: {west: true, ...} ramps from the edges of the domain;
    segments: list of open boundaries with the indices of data.obcs (1-based,
      inclusive): {side: west/east, i: I, j: [J1, J2]} or
      {side: south/north, j: J, i: [I1, I2]}, each with an optional npoints;
      the ramp goes inward from row/column I or J over the span of the
      segment (for boundaries inside the domain, e.g. at a cut)."""
    def ramp(n):
        if n < 1:
            sys.exit("rbcs: npoints must be at least 1")
        return np.linspace(1.0, 1.0 / n, n)

    n0 = c.get("npoints", 1)
    m = np.zeros((ny, nx))
    side = c.get("sides", {})
    r = ramp(n0)
    k = min(n0, nx)
    if side.get("west"):
        m[:, :k] = np.maximum(m[:, :k], r[None, :k])
    if side.get("east"):
        m[:, nx - k:] = np.maximum(m[:, nx - k:], r[None, :k][:, ::-1])
    k = min(n0, ny)
    if side.get("south"):
        m[:k, :] = np.maximum(m[:k, :], r[:k, None])
    if side.get("north"):
        m[ny - k:, :] = np.maximum(m[ny - k:, :], r[:k, None][::-1, :])

    for sg in c.get("segments", []):
        sd = sg["side"]
        r = ramp(sg.get("npoints", n0))
        n = r.size
        if sd in ("west", "east"):
            i0 = sg["i"] - 1
            j1, j2 = sg["j"][0] - 1, sg["j"][1]
            if not (0 <= i0 < nx and 0 <= j1 < j2 <= ny):
                sys.exit(f"rbcs: segment {sg} outside the grid {nx} x {ny}")
            for kk in range(n):
                i = i0 + kk if sd == "west" else i0 - kk
                if 0 <= i < nx:
                    m[j1:j2, i] = np.maximum(m[j1:j2, i], r[kk])
        elif sd in ("south", "north"):
            j0 = sg["j"] - 1
            i1, i2 = sg["i"][0] - 1, sg["i"][1]
            if not (0 <= j0 < ny and 0 <= i1 < i2 <= nx):
                sys.exit(f"rbcs: segment {sg} outside the grid {nx} x {ny}")
            for kk in range(n):
                j = j0 + kk if sd == "south" else j0 - kk
                if 0 <= j < ny:
                    m[j, i1:i2] = np.maximum(m[j, i1:i2], r[kk])
        else:
            sys.exit(f"rbcs: unknown side {sd!r}")
    return np.broadcast_to(m, (nz, ny, nx))


def write_grid_file(path, g, title):
    ny, nx = g["LONC"].shape
    with Dataset(path, "w", format="NETCDF4") as d:
        d.title = title
        d.Conventions = "CF-1.8"
        d.history = (datetime.datetime.now(datetime.timezone.utc)
                     .strftime("%Y-%m-%d %H:%M:%S UTC") + " make_grid.py")
        d.createDimension("y", ny)
        d.createDimension("x", nx)
        d.createDimension("nv", 4)
        lon = d.createVariable("lon", "f8", ("y", "x"))
        lon.standard_name, lon.units = "longitude", "degrees_east"
        lon.bounds = "lon_bnds"
        lon[:] = g["LONC"]
        lat = d.createVariable("lat", "f8", ("y", "x"))
        lat.standard_name, lat.units = "latitude", "degrees_north"
        lat.bounds = "lat_bnds"
        lat[:] = g["LATC"]
        for n in ("lon_bnds", "lat_bnds"):
            v = d.createVariable(n, "f8", ("y", "x", "nv"))
            v.units = "degrees_east" if n[1] == "o" else "degrees_north"
            v[:] = g[n]
        info = {"LONG": ("longitude of the south-west corner", "degrees_east"),
                "LATG": ("latitude of the south-west corner", "degrees_north"),
                "DXF": ("dx through the centre", "m"),
                "DYF": ("dy through the centre", "m"),
                "DXG": ("length of the south face", "m"),
                "DYG": ("length of the west face", "m"),
                "DXC": ("dx between centres, at the U point", "m"),
                "DYC": ("dy between centres, at the V point", "m"),
                "DXV": ("dx between V points, at the corner", "m"),
                "DYU": ("dy between U points, at the corner", "m"),
                "RA": ("area of the cell", "m2"),
                "RAW": ("area around the U point", "m2"),
                "RAS": ("area around the V point", "m2"),
                "RAZ": ("area around the corner", "m2")}
        for n, (ln, u) in info.items():
            v = d.createVariable(n, "f8", ("y", "x"))
            v.long_name, v.units = ln, u
            v.coordinates = "lat lon"
            v[:] = g[n]
        d["RA"].standard_name = "cell_area"


def write_scrip(path, g, title):
    ny, nx = g["LONC"].shape
    with Dataset(path, "w") as d:
        d.title = title
        d.createDimension("grid_size", nx * ny)
        d.createDimension("grid_corners", 4)
        d.createDimension("grid_rank", 2)
        v = d.createVariable("grid_dims", "i4", ("grid_rank",))
        v[:] = (nx, ny)                  # SCRIP order: fastest first
        for n, k in (("grid_center_lat", "LATC"), ("grid_center_lon", "LONC")):
            v = d.createVariable(n, "f8", ("grid_size",))
            v.units = "degrees"
            v.bounds = n.replace("center", "corner")
            v[:] = g[k].ravel()
        v = d.createVariable("grid_imask", "i4", ("grid_size",))
        v.units = "unitless"
        v[:] = 1
        for n, k in (("grid_corner_lat", "lat_bnds"),
                     ("grid_corner_lon", "lon_bnds")):
            v = d.createVariable(n, "f8", ("grid_size", "grid_corners"))
            v.units = "degrees"
            v[:] = g[k].reshape(-1, 4)
        v = d.createVariable("grid_area", "f8", ("grid_size",))
        v.units = "square radians"
        v[:] = g["RA"].ravel() / RADIUS ** 2


def write_levels(cfg, dz):
    z = np.cumsum(dz) - 0.5 * dz
    if "depth_file" in cfg:
        with Dataset(cfg["depth_file"], "w") as d:
            d.Conventions = "CF-1.8"
            d.createDimension("depth", dz.size)
            v = d.createVariable("depth", "f8", ("depth",))
            v.standard_name, v.units, v.positive = "depth", "m", "down"
            v[:] = z
            v = d.createVariable("cell_thickness", "f8", ("depth",))
            v.standard_name, v.units = "cell_thickness", "m"
            v.coordinates = "depth"
            v[:] = dz
    if "delz_file" in cfg:
        vals = ["%.15g" % x for x in dz]
        lines = [" delz = " + ", ".join(vals[0:4]) + ","]
        for i in range(4, len(vals), 4):
            lines.append("        " + ", ".join(vals[i:i + 4]) + ",")
        with open(cfg["delz_file"], "w") as f:
            f.write("\n".join(lines) + "\n")
    print(f"levels: {dz.size}, dz {dz[0]:.3f} -> {dz[-1]:.3f} m, "
          f"bottom {dz.sum():.1f} m")


def report(g):
    dx, dy = g["DXF"], g["DYF"]
    r = dx / dy
    ny, nx = dx.shape
    print(f"grid: nx = {nx}, ny = {ny}")
    print(f"  lon {g['LONC'].min():.3f} .. {g['LONC'].max():.3f}, "
          f"lat {g['LATC'].min():.3f} .. {g['LATC'].max():.3f}")
    print(f"  dx {dx.min()/1e3:.2f} .. {dx.max()/1e3:.2f} km, "
          f"dy {dy.min()/1e3:.2f} .. {dy.max()/1e3:.2f} km, "
          f"dx/dy {r.min():.3f} .. {r.max():.3f}")


# ================================================================ main

cfgfile = sys.argv[1] if len(sys.argv) > 1 else "make_grid.yaml"
with open(cfgfile) as f:
    config = yaml.safe_load(f)

hc = config["horizontal"]
RADIUS = float(hc.get("radius", 6371229.0))
gtype = hc["type"]
makers = {"orca": make_orca, "mercator": make_mercator, "latlon": make_latlon}
if gtype not in makers:
    sys.exit(f"horizontal: unknown type {gtype}")
grid = makers[gtype](hc[gtype], RADIUS)
report(grid)
title = config.get("title", f"MITgcm {gtype} grid")
out = config["output"]

if "mitgcm_dir" in out:
    os.makedirs(out["mitgcm_dir"], exist_ok=True)
    for name in NAMES:
        grid[name].astype(">f4").tofile(
            os.path.join(out["mitgcm_dir"], name + ".bin"))
if "orca_cut_file" in out:
    if gtype != "orca":
        sys.exit("output: orca_cut_file only with the orca grid")
    write_orca_cut(out["orca_cut_file"], grid["orca_cut"])
if "grid_file" in out:
    write_grid_file(out["grid_file"], grid, title)
if "scrip_file" in out:
    write_scrip(out["scrip_file"], grid, title)
if "griddes" in out:
    if "grid_file" not in out:
        sys.exit("output: griddes needs grid_file")
    des = subprocess.run(["cdo", "-s", "griddes", out["grid_file"]],
                         check=True, capture_output=True, text=True).stdout
    with open(out["griddes"], "w") as f:
        f.write(des)

dz = make_levels(config.get("vertical"))
if dz is not None:
    write_levels(out, dz)

if "rbcs" in config and "rbcs_file" in out:
    if dz is None:
        sys.exit("rbcs: needs the vertical section")
    ny, nx = grid["LONC"].shape
    mask = rbcs_mask(config["rbcs"], ny, nx, dz.size)
    with Dataset(out["rbcs_file"], "w") as d:
        d.createDimension("depth", dz.size)
        d.createDimension("y", ny)
        d.createDimension("x", nx)
        v = d.createVariable("depth", "f8", ("depth",))
        v.units, v.positive = "m", "down"
        v[:] = np.cumsum(dz) - 0.5 * dz
        for n, k, u in (("lon", "LONC", "degrees_east"),
                        ("lat", "LATC", "degrees_north")):
            v = d.createVariable(n, "f8", ("y", "x"))
            v.units = u
            v[:] = grid[k]
        v = d.createVariable("maskrbcs", "f4", ("depth", "y", "x"))
        v.units, v.coordinates = "1", "lat lon"
        v[:] = mask
    if "mitgcm_dir" in out:
        mask.astype(">f4").tofile(os.path.join(out["mitgcm_dir"],
                                               "maskrbcs.bin"))
print("Done")
