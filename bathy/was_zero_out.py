#!/usr/bin/env python3
"""
MITgcm bathymetry of the Indian Ocean (WAS) configuration from the
cell-averaged bathymetry of remap_bathymetry.py (GEBCO 2026). The steps are in
zero_out_common.py; this file holds only the edits of the domain. All edits
are in lon/lat.

Open boundaries: south (row 1) and east (column 600), see
standalone/WAS/data/data.obcs. The Mediterranean corner (with the Dead Sea)
and the Gulf of Suez are cut; the Danakil depression and other land below sea
level go because they are not connected to the seeds.

Usage:  python3 was_zero_out.py [was_MIT_BATHY.nc] [was_BATHYMETRY.nc]
               [../grid/was_grid.nc] [--input-dir ../standalone/WAS/input]
               [--rbcs ../grid/was_maskrbcs.nc] [--mask was_mask.nc]
               [--faces was_strait_faces.txt] [--bin BATHYMETRY.bin]
"""

import zero_out_common as zc

MIN_DEPTH = 5.0                     # m; same r* set-up as MED
MAX_DEPTH = 5961.0                  # m; bottom of the 83 tanh levels
OPEN_SEA_FRACTION = 0.9             # strait cells wetter than this keep their depth

# Points inside the basins we keep. Each marginal sea has its own seed, so a
# closed strait makes the final single-basin check fail.
SEEDS = {
    "Indian Ocean": (75.0, -5.0),
    "Red Sea":      (38.5, 20.0),
    "Persian Gulf": (51.5, 27.0),
    "Andaman Sea":  (95.0, 12.0),
}

# Boxes set to land: (lon0, lon1, lat0, lat1) of the cell centres.
BOX_CUTS = {
    "Mediterranean": (31.9, 36.5, 30.5, 32.4),     # with the Dead Sea
    "Gulf of Suez":  (32.0, 33.85, 27.72, 30.5),   # closed at the Strait of Gubal
}

ISLANDS = {}
CLOSE = {}

# Adam's Bridge: shoals of 1-3 m between Rameswaram and Mannar, mostly above
# water; the remap leaves a 5-9 m shelf about 80 km wide. Closed, so Palk Bay
# exchanges only through Palk Strait to the north.
CLOSE_LINES = {
    "Adam's Bridge": [(79.0, 9.32), (79.45, 9.20), (79.75, 9.10), (80.15, 9.05)],
}

# Bab-el-Mandeb: the cell averages leave the axis at 78 m (42.5E 13.7N); the
# GEBCO 15" sill (Hanish) is 142 m. The path follows the deep cells from the
# southern Red Sea to the Gulf of Aden, and shallower cells go to 142 m.
STRAITS = {
    "Bab-el-Mandeb": dict(
        path=[(42.3, 14.5), (43.4, 12.5), (43.8, 12.35)],
        depth=142.0, clip=(142.0, None), route="deep"),
}

# Strait sills reported at the end (two points, one on each side). GEBCO 15"
# sills between the same points: Bab-el-Mandeb 142 m, Hormuz 65 m (inner
# Gulf; 83 m at the strait itself), Tiran 212 m (the strait is ~4 km wide,
# narrower than a cell: left as the remap gives it), Palk Strait 5 m. Adam's
# Bridge (GEBCO 3 m) is closed, so it has no check: Palk Bay and the Gulf of
# Mannar meet only around Sri Lanka.
SILL_CHECKS = {
    "Bab-el-Mandeb": [(38.5, 20.0), (46.0, 12.5)],    # Red Sea, Gulf of Aden
    "Hormuz":        [(51.5, 27.0), (58.5, 24.5)],    # Persian Gulf, Gulf of Oman
    "Tiran":         [(34.75, 28.7), (36.0, 26.5)],   # Gulf of Aqaba, Red Sea
    "Palk Strait":   [(79.5, 9.9), (80.5, 11.5)],     # Palk Bay, Bay of Bengal
}

if __name__ == "__main__":
    args = zc.parse_args(dict(
        description="MITgcm bathymetry of WAS",
        ifile="was_MIT_BATHY.nc", ofile="was_BATHYMETRY.nc",
        gfile="../grid/was_grid.nc", input_dir="../standalone/WAS/input",
        rbcs="../grid/was_maskrbcs.nc", mask="was_mask.nc",
        faces="was_strait_faces.txt", bin="BATHYMETRY.bin"))
    zc.run(dict(min_depth=MIN_DEPTH, max_depth=MAX_DEPTH,
                open_sea_fraction=OPEN_SEA_FRACTION, box_cuts=BOX_CUTS,
                seeds=SEEDS, islands=ISLANDS, close=CLOSE,
                close_lines=CLOSE_LINES, straits=STRAITS,
                sill_checks=SILL_CHECKS), args)
