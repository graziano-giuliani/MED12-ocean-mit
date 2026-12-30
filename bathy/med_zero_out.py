#!/usr/bin/env python3
"""
MITgcm bathymetry of the Mediterranean + Black Sea (MED12) configuration from
the cell-averaged bathymetry of remap_bathymetry.py. The steps are in
zero_out_common.py; this file holds only the edits of the domain. After the
bathymetry it narrows the straits narrower than a cell in DXG.bin and DYG.bin
(Bosphorus, Dardanelles, Rion-Antirrion by width; Bonifacio, Kerch by the
EMODnet cross-section area; Messina is made shallower instead, see STRAITS).
Run it again after every make_grid.py, which writes full-width DXG.bin and
DYG.bin.

The Atlantic open-boundary cut is in grid indices, tied to the OBCS indices of
data.obcs (south row 26, north row 130, west column 1); everything else is in
lon/lat.

Usage:  python3 med_zero_out.py [MIT_BATHY.nc] [BATHYMETRY.nc] [../grid/grid.nc]
               [--input-dir ../input] [--rbcs maskrbcs.nc] [--mask mask.nc]
               [--faces strait_faces.txt]
"""

import zero_out_common as zc

MIN_DEPTH = 5.0                     # m; r* + 1 m top levels cope with this
OPEN_SEA_FRACTION = 0.9             # strait cells wetter than this keep their depth

# Atlantic: keep only the box feeding the western open boundary (grid indices,
# same as the original script so that data.obcs stays valid).
ATLANTIC_CUTS = [
    (slice(0, 25), slice(0, 62)),
    (slice(130, None), slice(0, 62)),
]

# Points inside the basins we keep (everything not connected to them is removed).
SEEDS = {"Mediterranean": (18.0, 34.0), "Black Sea": (34.0, 43.0)}

# Small islands wanted as one land cell (lon, lat of the island).
ISLANDS = {
    "Lampedusa": (12.59, 35.51),
    "Capri":     (14.24, 40.55),
    "Ponza":     (12.96, 40.90),
    "Giglio":    (10.90, 42.36),
    "Elba":      (10.25, 42.78),
}

# Cells to force to land (lon, lat), e.g. lagoon mouths. Disconnected lagoons
# (Amvrakikos, Kalloni, Novigrad/Posedarje, Bou Grara, Dnieper-Bug liman,
# Sivash, ...) are removed automatically by the connectivity step.
CLOSE = {
}

# Straits. 'path': way-points from one basin to the other, following the real
# channel. 'depth': "thalweg" (deepest source pixel, used on every path cell
# that is not open sea) or a number (used only on cells that were land). 'clip': (min, max) applied to the strait depths, None = no
# limit. Depths are positive metres.
STRAITS = {
    "Dardanelles": dict(
        path=[(26.10, 40.00), (26.33, 40.09), (26.42, 40.17),
              (26.60, 40.32), (26.69, 40.40), (26.95, 40.50)],
        depth="thalweg", clip=(50.0, None)),       # EMODnet thalweg >= 52 m
    "Bosphorus": dict(
        path=[(28.95, 40.95), (29.00, 41.03), (29.09, 41.12), (29.10, 41.28)],
        depth="thalweg", clip=(35.0, None)),      # southern sill ~32-35 m
    "Rion-Antirrion": dict(
        path=[(21.60, 38.27), (21.78, 38.31), (22.04, 38.32)],
        depth=62.0, clip=(62.0, None)),           # sill ~62 m
    "Oreoi": dict(
        path=[(22.95, 38.80), (23.07, 38.97), (23.12, 39.10)],
        depth="thalweg", clip=(None, None)),
    # Messina: the two cells of the one-cell channel at the sill capped at
    # 30 m (EMODnet sill ~72-80 m). Without tides and with the weak drag of
    # a one-cell channel, the 96 m sill passed 0.25 Sv into the Ionian
    # (1980-81 of the coupled run), an order of magnitude above the real net
    # flow; the transport scales with the sill section (W H to W H^1.5),
    # so 30 m is expected to bring it to about 0.05-0.08 Sv. The width stays
    # the full cell width (no NARROW_SECTIONS entry).
    "Messina": dict(
        path=[(15.611, 38.210), (15.614, 38.269)],
        depth=30.0, clip=(None, 30.0)),
}

# Strait sills reported at the end (two points, one on each side).
SILL_CHECKS = {
    "Gibraltar":   [(-6.8, 36.0), (-4.5, 36.2)],
    "Sicily":      [(11.0, 38.0), (13.0, 36.0)],
    "Otranto":     [(18.5, 41.5), (19.0, 39.3)],   # South Adriatic Pit, Ionian
    "Dardanelles": [(25.95, 40.0), (27.5, 40.7)],
    "Bosphorus":   [(28.6, 40.85), (29.6, 41.6)],
    "Kerch":       [(36.6, 44.85), (36.9, 45.8)],
}


# Straits narrower than a cell: width of their faces in DXG.bin and DYG.bin
# (zero_out_common.narrow, run after the bathymetry). Target widths in metres. CHECK THESE AGAINST A CHART: they are typical
# literature values, not measured for your exact face positions.
# NARROW_WIDTHS: default for every bridge face of a strait (None = leave
# untouched). NARROW_FACE_WIDTHS: overrides for single faces, keyed (strait,
# lon, lat) of the narrows: the face of that strait nearest to the point is used, so the key
# holds when the grid or the routing of the strait changes.
NARROW_WIDTHS = {
    "Bosphorus":      1500.0,   # 0.7-3.7 km, mean ~1.5 km
    "Dardanelles":    4000.0,   # 1.2-6 km
    "Rion-Antirrion": 2000.0,   # ~2 km at the bridge
    "Oreoi":          None,     # several km: left at grid width
}
NARROW_FACE_WIDTHS = {
    ("Bosphorus",   29.06, 41.09): 700.0,     # Rumelihisari narrows
    ("Dardanelles", 26.40, 40.15): 1300.0,    # Canakkale narrows
}

# Straits narrowed by cross-section area, bridges or not. box: lon0, lon1,
# lat0, lat1 around the narrows, wide enough to reach land on both sides;
# flow: "EW" (section along a column of U faces) or "NS" (row of V faces);
# area: km2 of the narrowest section of the EMODnet DTM 2022 at 115 m
# (sum of the depths of the pixels across, measured on the same box).
NARROW_SECTIONS = {
    "Bonifacio": dict(box=(9.00, 9.45, 41.15, 41.48), flow="EW", area=0.663),
    "Kerch":     dict(box=(36.35, 36.80, 45.15, 45.45), flow="NS", area=0.029),
}


if __name__ == "__main__":
    args = zc.parse_args(dict(
        description="MITgcm bathymetry of MED12",
        ifile="MIT_BATHY.nc", ofile="BATHYMETRY.nc", gfile="../grid/grid.nc",
        input_dir="../input"))
    zc.run(dict(min_depth=MIN_DEPTH, open_sea_fraction=OPEN_SEA_FRACTION,
                index_cuts=ATLANTIC_CUTS, seeds=SEEDS, islands=ISLANDS,
                close=CLOSE, straits=STRAITS, sill_checks=SILL_CHECKS), args)
    zc.narrow(dict(widths=NARROW_WIDTHS, face_widths=NARROW_FACE_WIDTHS,
                   sections=NARROW_SECTIONS), args)
