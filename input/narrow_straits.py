#!/usr/bin/env python3
"""
Narrow the hand-routed straits by reducing the face lengths in DXG/DYG.

On the MITgcm C-grid the volume/tracer transport through a face is
    U face (i,j):  uVel * dyG(i,j) * drF * hFacW      (zonal flow)
    V face (i,j):  vVel * dxG(i,j) * drF * hFacS      (meridional flow)
so the width of a channel is set ONLY by DYG at U faces and DXG at V faces.
Continuity and tracer budgets use the same transports, so the model stays
conservative.

Deliberately NOT changed:
  DXC, DYC  distances between cell centres = channel LENGTH, not width;
            changing them alters pressure gradients and travel distances.
  DXF, DYF, DXV, DYU  enter the viscous/vorticity operators and the grid
            length scales of the Leith/biharmonic viscosity and its stability
            limits; shrinking them 5-10x would cut the stable biharmonic
            viscosity by up to 10^4 and can make the run blow up.
  RA, RAW, RAS, RAZ  cell areas: keeping them keeps the strait cells' volume
            (a small extra reservoir), harmless for conservation.

A face is narrowed only if
  (a) it is a BRIDGE of the ocean grid: removing it would disconnect the
      basins, i.e. it belongs to the one-cell channel (flow cannot go around), and
  (b) at least one of its two cells was land in the cell-averaged
      interpolation (wet_fraction < --land-fraction): the channel there is
      genuinely narrower than a grid cell. Cells that are mostly water, such
      as the mouths or the entrance of the Gulf of Corinth, keep their width.

Straits the ocean can go around (Messina, Bonifacio) are not bridges, and a
strait not routed by med_zero_out.py (Kerch) has no faces in strait_faces.txt:
for those in SECTIONS the faces of the narrowest section of the model in a
box are scaled so that the section has the area measured on the EMODnet DTM
(the area of a face is its width times the smaller depth of its two cells).

The widths are always taken from the grid file of make_grid.py, never from
the binary files, so the script can be run again (after a new bathymetry or
a change of the widths) without narrowing twice. Run it after make_grid.py,
which writes the full-width DXG.bin and DYG.bin.

Usage (from the bathy directory, after med_zero_out.py)
  python3 ../input/narrow_straits.py [--interp MIT_BATHY.nc]
          [--faces strait_faces.txt] [--bathy BATHYMETRY.nc]
          [--grid ../grid/grid.nc] [--out-dir ../input] [--prec 32]
          [--land-fraction 0.5]
"""

import argparse
import os

import numpy as np
from netCDF4 import Dataset
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import breadth_first_order

# ------------------------------------------------------------------ widths
# Target widths in metres. CHECK THESE AGAINST A CHART: they are typical
# literature values, not measured for your exact face positions.
# WIDTH: default for every bridge face of a strait (None = leave untouched).
# FACE_WIDTH: overrides for single faces, keyed (strait, lon, lat) of the
# narrows: the face of that strait nearest to the point is used, so the key
# holds when the grid or the routing of the strait changes.
WIDTH = {
    "Bosphorus":      1500.0,   # 0.7-3.7 km, mean ~1.5 km
    "Dardanelles":    4000.0,   # 1.2-6 km
    "Rion-Antirrion": 2000.0,   # ~2 km at the bridge
    "Oreoi":          None,     # several km: left at grid width
}
FACE_WIDTH = {
    ("Bosphorus",   29.06, 41.09): 700.0,     # Rumelihisari narrows
    ("Dardanelles", 26.40, 40.15): 1300.0,    # Canakkale narrows
}


# Straits narrowed by cross-section area, bridges or not. box: lon0, lon1,
# lat0, lat1 around the narrows, wide enough to reach land on both sides;
# flow: "EW" (section along a column of U faces) or "NS" (row of V faces);
# area: km2 of the narrowest section of the EMODnet DTM 2022 at 115 m
# (sum of the depths of the pixels across, measured on the same box).
SECTIONS = {
    "Messina":   dict(box=(15.50, 15.75, 38.00, 38.33), flow="NS", area=0.603),
    "Bonifacio": dict(box=(9.00, 9.45, 41.15, 41.48), flow="EW", area=0.663),
    "Kerch":     dict(box=(36.35, 36.80, 45.15, 45.45), flow="NS", area=0.029),
}


def narrowest_section(name, sec, lon, lat, depth, grid):
    """Faces (var, js, is) and area (m2) of the narrowest section in the box."""
    x0, x1, y0, y1 = sec["box"]
    jj, ii = np.where((lon >= x0) & (lon <= x1) & (lat >= y0) & (lat <= y1))
    if jj.size == 0:
        raise SystemExit(f"SECTIONS: no cell in the box of {name}")
    j0, j1, i0, i1 = jj.min(), jj.max(), ii.min(), ii.max()
    best = None
    if sec["flow"] == "EW":                    # U faces between i-1 and i
        var = "DYG"
        for i in range(i0 + 1, i1 + 1):
            js = np.arange(j0, j1 + 1)
            h = np.minimum(depth[js, i - 1], depth[js, i])
            ok = h > 0
            if not ok.any():
                continue
            area = (h[ok] * grid[var][js[ok], i]).sum()
            if best is None or area < best[0]:
                best = (area, js[ok], np.full(ok.sum(), i), ok[0] or ok[-1])
    else:                                      # V faces between j-1 and j
        var = "DXG"
        for j in range(j0 + 1, j1 + 1):
            is_ = np.arange(i0, i1 + 1)
            h = np.minimum(depth[j - 1, is_], depth[j, is_])
            ok = h > 0
            if not ok.any():
                continue
            area = (h[ok] * grid[var][j, is_[ok]]).sum()
            if best is None or area < best[0]:
                best = (area, np.full(ok.sum(), j), is_[ok], ok[0] or ok[-1])
    if best is None:
        raise SystemExit(f"SECTIONS: {name} is closed in the model")
    area, js, is_, edge = best
    if edge:
        raise SystemExit(f"SECTIONS: the narrowest section of {name} reaches the "
                         "edge of its box: enlarge the box")
    return var, js, is_, area


def read_faces(path):
    faces = []
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            name, t, j, i, w, d = line.split()
            faces.append((name, t, int(j), int(i), float(w), float(d)))
    return faces


def face_cells(t, j, i):
    """0-based cells on the two sides of a face (1-based j, i)."""
    j0, i0 = j - 1, i - 1
    if t == "U":
        return (j0, i0 - 1), (j0, i0), "DYG"
    return (j0 - 1, i0), (j0, i0), "DXG"


def narrows_faces(faces, lon, lat):
    """Map every FACE_WIDTH key to the nearest face of its strait."""
    out = {}
    for (name, lo, la), width in FACE_WIDTH.items():
        best = None
        for f in faces:
            if f[0] != name:
                continue
            c1, c2, _ = face_cells(f[1], f[2], f[3])
            flo = 0.5 * (lon[c1] + lon[c2])
            fla = 0.5 * (lat[c1] + lat[c2])
            d = ((flo - lo) * np.cos(np.radians(la))) ** 2 + (fla - la) ** 2
            if best is None or d < best[0]:
                best = (d, f[1:4])
        if best is None:
            raise SystemExit(f"FACE_WIDTH: no face of {name} in the faces file")
        if np.sqrt(best[0]) > 0.15:
            raise SystemExit(f"FACE_WIDTH: {name} {lo}E {la}N is "
                             f"{np.sqrt(best[0]) * 111:.0f} km from its strait")
        out[(name,) + best[1]] = width
    return out


def ocean_graph(wet):
    ny, nx = wet.shape
    idx = -np.ones(wet.shape, dtype=np.int64)
    idx[wet] = np.arange(wet.sum())
    rows, cols = [], []
    for a, b in ((idx[:, :-1], idx[:, 1:]), (idx[:-1, :], idx[1:, :])):
        ok = (a >= 0) & (b >= 0)
        rows += [a[ok], b[ok]]
        cols += [b[ok], a[ok]]
    r = np.concatenate(rows)
    c = np.concatenate(cols)
    g = coo_matrix((np.ones(len(r), dtype=np.int8), (r, c)),
                   shape=(wet.sum(), wet.sum())).tocsr()
    return g, idx


def is_bridge(g, n1, n2):
    h = g.copy().tolil()
    h[n1, n2] = 0
    h[n2, n1] = 0
    h = h.tocsr()
    h.eliminate_zeros()
    reached = breadth_first_order(h, n1, directed=False, return_predecessors=False)
    return n2 not in set(reached.tolist())


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--faces", default="strait_faces.txt")
    p.add_argument("--bathy", default="BATHYMETRY.nc", help="output of med_zero_out.py (needs 'mask')")
    p.add_argument("--interp", default="MIT_BATHY.nc",
                   help="output of remap_bathymetry.py (needs 'wet_fraction')")
    p.add_argument("--land-fraction", type=float, default=0.5,
                   help="a cell with wet_fraction below this was land before routing")
    p.add_argument("--grid", default="../grid/grid.nc",
                   help="grid file of make_grid.py (full widths DXG, DYG)")
    p.add_argument("--out-dir", default="../input",
                   help="where DXG.bin and DYG.bin are written")
    p.add_argument("--prec", type=int, default=32, choices=(32, 64))
    a = p.parse_args()

    with Dataset(a.bathy) as d:
        wet = np.asarray(d["mask"][:]) > 0
        seadepth = np.maximum(-np.asarray(d["elevation"][:], dtype=np.float64), 0.0)
    with Dataset(a.interp) as d:
        wf = np.asarray(d["wet_fraction"][:])
    ny, nx = wet.shape
    dt = ">f4" if a.prec == 32 else ">f8"

    with Dataset(a.grid) as d:
        grid = {name: np.asarray(d[name][:], dtype=np.float64)
                for name in ("DXG", "DYG")}
        lon = np.asarray(d["lon"][:], dtype=np.float64)
        lat = np.asarray(d["lat"][:], dtype=np.float64)
    if grid["DXG"].shape != (ny, nx):
        raise SystemExit(f"{a.grid}: grid {grid['DXG'].shape}, bathymetry {(ny, nx)}")
    orig = {k: v.copy() for k, v in grid.items()}
    faces = read_faces(a.faces)
    face_width = narrows_faces(faces, lon, lat)

    g, idx = ocean_graph(wet)
    print(f"{'strait':16s} face   j    i   cells        width now -> new   note")
    for name, t, j, i, w_est, depth in faces:
        j0, i0 = j - 1, i - 1                          # 0-based
        c1, c2, var = face_cells(t, j, i)
        now = grid[var][j0, i0]
        tag = f"{name:16s} {t}  {j:4d} {i:4d}  {var}"
        if not (wet[c1] and wet[c2]):
            print(f"{tag} {now:8.0f}             SKIP: face not between two wet cells")
            continue
        target = face_width.get((name, t, j, i), WIDTH.get(name))
        if target is None:
            print(f"{tag} {now:8.0f}             no target width set")
            continue
        if min(wf[c1], wf[c2]) >= a.land_fraction:
            print(f"{tag} {now:8.0f}             mostly water (wf {wf[c1]:.2f}/{wf[c2]:.2f}): unchanged")
            continue
        if not is_bridge(g, idx[c1], idx[c2]):
            print(f"{tag} {now:8.0f}             open water (not a bridge): unchanged")
            continue
        if target >= now:
            print(f"{tag} {now:8.0f}             target {target:.0f} >= grid width: unchanged")
            continue
        grid[var][j0, i0] = target
        print(f"{tag} {now:8.0f} -> {target:6.0f}   factor {target / now:.2f}")

    print(f"\n{'strait':16s} faces  section now -> EMODnet  factor  width now -> new")
    for name, sec in SECTIONS.items():
        var, js, is_, area = narrowest_section(name, sec, lon, lat, seadepth, grid)
        width = grid[var][js, is_].sum()
        factor = sec["area"] * 1e6 / area
        where = (f"{var} j={js[0] + 1} i={is_.min() + 1}..{is_.max() + 1}" if var == "DXG"
                 else f"{var} i={is_[0] + 1} j={js.min() + 1}..{js.max() + 1}")
        if factor >= 1.0:
            print(f"{name:16s} {len(js):3d}   {area / 1e6:6.3f} km2 >= {sec['area']:.3f}: "
                  f"unchanged ({where})")
            continue
        grid[var][js, is_] *= factor
        print(f"{name:16s} {len(js):3d}   {area / 1e6:6.3f} -> {sec['area']:.3f} km2"
              f"  {factor:5.2f}  {width / 1e3:5.1f} -> {width * factor / 1e3:5.1f} km  ({where})")

    os.makedirs(a.out_dir, exist_ok=True)
    for name, arr in grid.items():
        changed = int((arr != orig[name]).sum())
        out = os.path.join(a.out_dir, name + ".bin")
        arr.astype(dt).tofile(out)
        print(f"wrote {out} ({changed} faces changed)")


if __name__ == "__main__":
    main()
