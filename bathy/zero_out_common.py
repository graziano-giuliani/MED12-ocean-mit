"""
Shared steps of the domain scripts med_zero_out.py and was_zero_out.py: turn
the cell-averaged bathymetry from remap_bathymetry.py into the MITgcm
bathymetry.

A domain script sets its edits in a dict (see run() for the keys) and calls
run(cfg). All edits are in lon/lat (box cuts may also be grid indices, when
they are tied to the OBCS indices). No random noise: the output is identical
every time the script is run.

Steps
  1. land/sea from the interpolation (wet_fraction >= threshold used there)
  2. cuts: grid-index boxes and lon/lat boxes set to land
  3. force chosen islands to land, close chosen inlets
  4. route each strait along its real path (least-cost path through cells that
     contain water, forced through way-points) and set its depth
  5. keep only water connected to the seed points
  6. remove one-cell dead-end inlets (strait cells protected)
  7. apply a minimum depth (and a maximum, the bottom of the vertical grid)
  8. diagnostics: sill depth of each strait, faces of the strait channels
  9. write BATHYMETRY.nc (with mask), BATHYMETRY.bin, maskrbcs.bin, mask.nc

Command line of the domain scripts:
  python3 xxx_zero_out.py [interpolated.nc] [BATHYMETRY.nc] [grid.nc]
         [--input-dir DIR] [--rbcs maskrbcs.nc] [--mask mask.nc]
         [--faces strait_faces.txt] [--bin BATHYMETRY.bin]
grid.nc is the grid_file of grid/make_grid.py: the cell corners place the
lon/lat points of the edits in the cell that contains them, and DXG/DYG give
the exact widths of the strait faces.
"""

import argparse
import heapq
import os
import sys

import numpy as np
from netCDF4 import Dataset
from scipy import ndimage


# ============================================================== helpers

class Grid:
    """Cell centres and corners of the grid file, to place lon/lat points."""

    def __init__(self, lon, lat, blon, blat):
        self.lon, self.lat, self.blon, self.blat = lon, lat, blon, blat

    def nearest(self, lo, la):
        """(j, i) of the cell containing the point lo, la (cell corners);
        the cell with the nearest centre if the point is in none."""
        lon, lat, blon, blat = self.lon, self.lat, self.blon, self.blat
        d = (lon - lo) ** 2 * np.cos(np.radians(la)) ** 2 + (lat - la) ** 2
        j0, i0 = np.unravel_index(np.argmin(d), lon.shape)
        c = np.cos(np.radians(la))
        for dj in (0, -1, 1):
            for di in (0, -1, 1):
                j, i = j0 + dj, i0 + di
                if not (0 <= j < lon.shape[0] and 0 <= i < lon.shape[1]):
                    continue
                x = (blon[j, i] - lo) * c
                y = blat[j, i] - la
                cross = x * np.roll(y, -1) - np.roll(x, -1) * y
                if (cross >= 0).all():          # corners counterclockwise
                    return j, i
        return j0, i0


def least_cost_path(cost, a, b):
    """Dijkstra on a 4-connected grid; cost is paid on entering a cell."""
    ny, nx = cost.shape
    dist = np.full(cost.shape, np.inf)
    prev = -np.ones(cost.shape + (2,), dtype=int)
    dist[a] = 0.0
    heap = [(0.0, a)]
    while heap:
        d, (j, i) = heapq.heappop(heap)
        if (j, i) == b:
            break
        if d > dist[j, i]:
            continue
        for dj, di in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            jj, ii = j + dj, i + di
            if 0 <= jj < ny and 0 <= ii < nx:
                nd = d + cost[jj, ii]
                if nd < dist[jj, ii]:
                    dist[jj, ii] = nd
                    prev[jj, ii] = (j, i)
                    heapq.heappush(heap, (nd, (jj, ii)))
    path, c = [], b
    while c != a:
        path.append(c)
        c = tuple(prev[c])
        if c[0] < 0:
            raise RuntimeError("no path found")
    path.append(a)
    return path[::-1]


def sill_depth(depth, a, b):
    """Deepest depth at which a and b are still connected (minimax path)."""
    if depth[a] <= 0 or depth[b] <= 0:
        return None
    levels = np.unique(depth[(depth > 0) & (depth <= min(depth[a], depth[b]))])
    lo, hi = 0, len(levels) - 1
    best = None
    while lo <= hi:                       # binary search on the threshold
        mid = (lo + hi) // 2
        lab, _ = ndimage.label(depth >= levels[mid])
        if lab[a] > 0 and lab[a] == lab[b]:
            best = levels[mid]
            lo = mid + 1
        else:
            hi = mid - 1
    return best


def parse_args(defaults):
    p = argparse.ArgumentParser(description=defaults.get("description"))
    p.add_argument("ifile", nargs="?", default=defaults["ifile"])
    p.add_argument("ofile", nargs="?", default=defaults["ofile"])
    p.add_argument("gfile", nargs="?", default=defaults["gfile"])
    p.add_argument("--input-dir", default=defaults["input_dir"],
                   help="where MITgcm reads its binaries (default %(default)s)")
    p.add_argument("--rbcs", default=defaults.get("rbcs", "maskrbcs.nc"),
                   help="RBCS mask of make_grid.py, set to 0 on land if present")
    p.add_argument("--mask", default=defaults.get("mask", "mask.nc"))
    p.add_argument("--faces", default=defaults.get("faces", "strait_faces.txt"))
    p.add_argument("--bin", default=defaults.get("bin"),
                   help="name of the bathymetry binary in --input-dir "
                        "(default: OFILE with .bin)")
    return p.parse_args()


# ============================================================== main

def run(cfg, args):
    """cfg keys (all optional except seeds):
      min_depth          m, minimum depth of the sea cells (default 5)
      max_depth          m, deeper cells are set to this (None: no limit)
      open_sea_fraction  strait cells wetter than this keep their depth (0.9)
      index_cuts         [(slice_j, slice_i), ...] set to land
      box_cuts           {name: (lon0, lon1, lat0, lat1)} cell centres inside
                         set to land
      seeds              {name: (lon, lat)} water connected to these is kept
      islands, close     {name: (lon, lat)} cells forced to land
      close_lines        {name: [(lon, lat), ...]} cells crossed by the
                         polyline forced to land (a 4-connected chain, so no
                         water passes through it)
      straits            {name: dict(path=[(lon, lat), ...],
                          depth="thalweg" | metres, clip=(min, max),
                          route="deep")}  route="deep": the path prefers
                         cells already as deep as clip min (fewer edits),
                         otherwise it follows the wettest cells
      sill_checks        {name: [(lon, lat), (lon, lat)]}
      single_basin       require one connected ocean at the end (True)
    """
    min_depth = cfg.get("min_depth", 5.0)
    max_depth = cfg.get("max_depth")
    open_sea_fraction = cfg.get("open_sea_fraction", 0.9)

    # ---------------------------------------------------------- read
    with Dataset(args.ifile) as src:
        lon = np.asarray(src["lon"][:], dtype=np.float64)
        lat = np.asarray(src["lat"][:], dtype=np.float64)
        elev = np.asarray(src["elevation"][:], dtype=np.float64)
        wf = np.asarray(src["wet_fraction"][:], dtype=np.float64)
        dmax = np.asarray(src["depth_max"][:], dtype=np.float64)
        gatts = {k: src.getncattr(k) for k in src.ncattrs()}

    with Dataset(args.gfile) as grd:
        glon = np.asarray(grd["lon"][:], dtype=np.float64)
        glat = np.asarray(grd["lat"][:], dtype=np.float64)
        blon = np.asarray(grd["lon_bnds"][:], dtype=np.float64)
        blat = np.asarray(grd["lat_bnds"][:], dtype=np.float64)
        dxg = np.asarray(grd["DXG"][:], dtype=np.float64)
        dyg = np.asarray(grd["DYG"][:], dtype=np.float64)
    if glon.shape != lon.shape or max(abs(glon - lon).max(),
                                      abs(glat - lat).max()) > 1e-4:
        sys.exit(f"{args.ifile} is not on the grid of {args.gfile}: remap the "
                 "bathymetry again on this grid")
    g = Grid(lon, lat, blon, blat)
    nearest = g.nearest

    depth = np.where(elev < 0.0, -elev, 0.0)
    edited = np.zeros(depth.shape, dtype=np.uint8)  # 1 island/close, 2 strait, 3 floor/cap
    protect = np.zeros(depth.shape, dtype=bool)

    # ---------------------------------------------------------- 2. cuts
    for sj, si in cfg.get("index_cuts", []):
        depth[sj, si] = 0.0
    for name, (lo0, lo1, la0, la1) in cfg.get("box_cuts", {}).items():
        box = (lon >= lo0) & (lon <= lo1) & (lat >= la0) & (lat <= la1)
        print(f"cut    {name:12s} {np.count_nonzero(box & (depth > 0))} sea cells")
        depth[box] = 0.0

    # ---------------------------------------------------------- 3. islands / closures
    for name, (lo, la) in {**cfg.get("islands", {}), **cfg.get("close", {})}.items():
        j, i = nearest(lo, la)
        if depth[j, i] > 0:
            depth[j, i] = 0.0
            edited[j, i] = 1
        print(f"land   {name:12s} [{j},{i}]  {lon[j, i]:.2f}E {lat[j, i]:.2f}N")

    for name, pts in cfg.get("close_lines", {}).items():
        cells = []
        for (lo0, la0), (lo1, la1) in zip(pts[:-1], pts[1:]):
            n = int(np.ceil(np.hypot(lo1 - lo0, la1 - la0) / 0.01)) + 1
            for t in np.linspace(0.0, 1.0, n):
                c = nearest(lo0 + t * (lo1 - lo0), la0 + t * (la1 - la0))
                if cells and c != cells[-1] and c[0] != cells[-1][0] \
                        and c[1] != cells[-1][1]:
                    cells.append((cells[-1][0], c[1]))   # no diagonal step
                if not cells or c != cells[-1]:
                    cells.append(c)
        nwet = 0
        for j, i in cells:
            if depth[j, i] > 0:
                nwet += 1
                depth[j, i] = 0.0
                edited[j, i] = 1
        print(f"close  {name:12s} {len(cells)} cells on the line, {nwet} were sea")

    # ---------------------------------------------------------- 4. straits
    faces = []
    for name, s in cfg.get("straits", {}).items():
        pts = [nearest(lo, la) for lo, la in s["path"]]
        js = [p[0] for p in pts]
        is_ = [p[1] for p in pts]
        j0, j1 = max(min(js) - 4, 0), min(max(js) + 5, depth.shape[0])
        i0, i1 = max(min(is_) - 4, 0), min(max(is_) + 5, depth.shape[1])
        cost = 1.0 / (wf[j0:j1, i0:i1] + 0.01)     # land cells (wf=0) cost 100
        if s.get("route") == "deep":
            if s["clip"][0] is None:
                sys.exit(f"strait {name}: route='deep' needs a clip minimum")
            need = s["clip"][0]
            short = np.clip(need - depth[j0:j1, i0:i1], 0.0, need) / need
            cost = cost * (1.0 + 10.0 * short)    # deepening a cell costs up to 11
        path = []
        for a, b in zip(pts[:-1], pts[1:]):
            seg = least_cost_path(cost, (a[0] - j0, a[1] - i0),
                                  (b[0] - j0, b[1] - i0))
            seg = [(j + j0, i + i0) for j, i in seg]
            path += seg if not path else seg[1:]

        lo_c, hi_c = s["clip"]
        print(f"strait {name}: {len(path)} cells")
        for j, i in path:
            protect[j, i] = True
            const = s["depth"] != "thalweg"
            if depth[j, i] > 0 and (const or wf[j, i] >= open_sea_fraction):
                new = depth[j, i]           # keep existing water; clip still applies
            else:
                new = dmax[j, i] if s["depth"] == "thalweg" else float(s["depth"])
            if lo_c is not None:
                new = max(new, lo_c)
            if hi_c is not None:
                new = min(new, hi_c)
            if new != depth[j, i]:
                edited[j, i] = 2
            print(f"   [{j},{i}] {lon[j, i]:6.2f}E {lat[j, i]:5.2f}N  wf {wf[j, i]:.2f}"
                  f"  {depth[j, i]:6.1f} -> {new:6.1f} m")
            depth[j, i] = new
        for (ja, ia), (jb, ib) in zip(path[:-1], path[1:]):
            if ja == jb:   # zonal step: U point at max(i)
                jf, if_ = ja, max(ia, ib)
                faces.append((name, "U", jf, if_, dyg[jf, if_],
                              min(depth[ja, ia], depth[jb, ib])))
            else:          # meridional step: V point at max(j)
                jf, if_ = max(ja, jb), ia
                faces.append((name, "V", jf, if_, dxg[jf, if_],
                              min(depth[ja, ia], depth[jb, ib])))

    # ---------------------------------------------------------- 5/6. connectivity + dead ends
    seeds = cfg["seeds"]

    def keep_connected(depth):
        lab, n = ndimage.label(depth > 0)
        keep = {lab[nearest(lo, la)] for lo, la in seeds.values()} - {0}
        removed = []
        for c in range(1, n + 1):
            if c not in keep:
                jj, ii = np.where(lab == c)
                removed.append((len(jj), lon[jj, ii].mean(), lat[jj, ii].mean()))
        return np.where(np.isin(lab, list(keep)), depth, 0.0), removed

    for name, (lo, la) in seeds.items():
        if depth[nearest(lo, la)] <= 0:
            sys.exit(f"seed {name} ({lo}, {la}) is on land")
    depth, removed = keep_connected(depth)
    print(f"\nremoved {len(removed)} disconnected water bodies "
          f"({sum(r[0] for r in removed)} cells); largest:")
    for n, lo, la in sorted(removed, reverse=True)[:12]:
        print(f"   {n:4d} cells near {lo:6.2f}E {la:5.2f}N")

    n_dead = 0
    while True:
        wet = depth > 0
        p = np.pad(wet, 1, mode="edge")          # domain edge counts like its neighbour
        nland = 4 - (p[:-2, 1:-1].astype(int) + p[2:, 1:-1] + p[1:-1, :-2] + p[1:-1, 2:])
        dead = wet & (nland >= 3) & ~protect
        if not dead.any():
            break
        n_dead += dead.sum()
        depth[dead] = 0.0
    depth, removed2 = keep_connected(depth)
    print(f"removed {n_dead} dead-end cells, then {len(removed2)} newly isolated bodies")

    # ---------------------------------------------------------- 7. minimum / maximum depth
    floor = (depth > 0) & (depth < min_depth)
    edited[floor & (edited == 0)] = 3
    depth[floor] = min_depth
    print(f"minimum depth {min_depth} m applied to {floor.sum()} cells")
    if max_depth is not None:
        cap = depth > max_depth
        edited[cap & (edited == 0)] = 3
        depth[cap] = max_depth
        print(f"maximum depth {max_depth} m applied to {cap.sum()} cells")

    wet = depth > 0
    lab, n = ndimage.label(wet)
    if cfg.get("single_basin", True):
        assert n == 1, f"ocean is split into {n} pieces - check straits"

    # ---------------------------------------------------------- 8. diagnostics
    print("\nsill depths (deepest connecting level):")
    for name, (a, b) in cfg.get("sill_checks", {}).items():
        s = sill_depth(depth, nearest(*a), nearest(*b))
        print(f"   {name:12s} {'not connected' if s is None else f'{s:7.1f} m'}")

    with open(args.faces, "w") as f:
        f.write("# Velocity faces along the hand-routed straits.\n"
                "# j,i are 1-based (Fortran) indices of the U or V point.\n"
                "# Flow through a U face uses dyG(i,j); through a V face dxG(i,j).\n"
                "# width_m is dyG (U) or dxG (V) of the grid file.\n"
                "# strait  type  j  i  width_m  depth_m\n")
        for name, t, j, i, w, d in faces:
            f.write(f"{name:16s} {t} {j + 1:4d} {i + 1:4d} {w:8.0f} {d:7.1f}\n")
    print(f"strait faces written to {args.faces}")
    print(f"ocean cells: {wet.sum()}, depth {depth[wet].min():.1f}-{depth[wet].max():.0f} m")

    # ---------------------------------------------------------- 9. write
    elev_out = (-depth).astype(np.float32)
    mask = wet.astype(np.uint8)

    with Dataset(args.ofile, "w", format="NETCDF4") as dst:
        for k, v in gatts.items():
            dst.setncattr(k, v)
        dst.history = f"{gatts.get('history', '')}\n{' '.join(sys.argv)}"
        ny, nx = depth.shape
        dst.createDimension("y", ny)
        dst.createDimension("x", nx)

        def var(name, data, dtype, **att):
            v = dst.createVariable(name, dtype, ("y", "x"), zlib=True)
            v.setncatts(att)
            v[:] = data

        var("lon", lon, "f4", standard_name="longitude", units="degrees_east")
        var("lat", lat, "f4", standard_name="latitude", units="degrees_north")
        var("elevation", elev_out, "f4", long_name="Elevation relative to sea level",
            units="m", coordinates="lat lon")
        var("mask", mask, "u1", standard_name="sea_binary_mask", units="1",
            coordinates="lat lon")
        var("edited", edited, "u1", coordinates="lat lon",
            long_name="hand edit: 0 none, 1 island/closure, 2 strait, "
                      "3 minimum/maximum depth")

    with Dataset(args.mask, "w", format="NETCDF4") as m:
        m.createDimension("y", depth.shape[0])
        m.createDimension("x", depth.shape[1])
        for name, data, dt in (("lon", lon, "f4"), ("lat", lat, "f4"),
                               ("mask", mask, "u1")):
            v = m.createVariable(name, dt, ("y", "x"))
            v[:] = data
        m["lon"].setncatts({"standard_name": "longitude", "long_name": "longitude",
                            "units": "degrees_east"})
        m["lat"].setncatts({"standard_name": "latitude", "long_name": "latitude",
                            "units": "degrees_north"})
        m["mask"].standard_name = "sea_binary_mask"
        m["mask"].units = "1"
        m["mask"].coordinates = "lat lon"

    os.makedirs(args.input_dir, exist_ok=True)
    binfile = os.path.join(args.input_dir, args.bin or
                           os.path.splitext(os.path.basename(args.ofile))[0] + ".bin")
    elev_out.astype(">f4").tofile(binfile)
    print(f"wrote {args.ofile}, {args.mask}, {binfile}")

    if os.path.exists(args.rbcs):
        with Dataset(args.rbcs, "r+") as ds:
            mr = np.asarray(ds["maskrbcs"][:])
            mr = np.where(mask[None, :, :] > 0, mr, 0.0)
            ds["maskrbcs"][:] = mr
        mr.astype(">f4").tofile(os.path.join(args.input_dir, "maskrbcs.bin"))
        print(f"updated {args.rbcs} and maskrbcs.bin")
    else:
        print(f"{args.rbcs} not found: RBCS mask not updated")
