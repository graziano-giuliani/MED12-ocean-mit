#!/usr/bin/env python3
"""
MITgcm bathymetry of the Mediterranean + Black Sea (MED12) configuration from
the cell-averaged bathymetry of remap_bathymetry.py. The steps are in
zero_out_common.py; this file holds only the edits of the domain.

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


if __name__ == "__main__":
    args = zc.parse_args(dict(
        description="MITgcm bathymetry of MED12",
        ifile="MIT_BATHY.nc", ofile="BATHYMETRY.nc", gfile="../grid/grid.nc",
        input_dir="../input"))
    zc.run(dict(min_depth=MIN_DEPTH, open_sea_fraction=OPEN_SEA_FRACTION,
                index_cuts=ATLANTIC_CUTS, seeds=SEEDS, islands=ISLANDS,
                close=CLOSE, straits=STRAITS, sill_checks=SILL_CHECKS), args)
