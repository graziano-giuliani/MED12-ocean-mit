#!/usr/bin/env python3
"""
Choose the MITgcm tile size and list the land-only (blank) tiles.

MITgcm with pkg/exch2 can leave out the tiles that have no sea point
(blankList in data.exch2): fewer processes for the same speed, or smaller
tiles and a faster run with the same processes.

Usage:
  python3 blank_tiles.py BATHYMETRY.bin NX NY [--olx 4] [--procs P]
        list tile sizes that divide NX and NY, with active tiles and cost
  python3 blank_tiles.py BATHYMETRY.bin NX NY --tile SNX SNY [--nsx N]
        write data.exch2 and print the SIZE.h values for that tile size

BATHYMETRY.bin: big-endian float32 (NY,NX), depth negative or positive, zero
on land (the file read by MITgcm as bathyFile).  A netCDF file with a 2-D
variable can be given instead, with --var NAME.

Cost model: the time of a step is set by the busiest process, about
(tiles per process) * (sNx + 2 OLx) * (sNy + 2 OLy) points, halo included.
"""

import argparse
import math
import sys
import numpy as np


def read_wet(a):
    if a.file.endswith(".nc"):
        from netCDF4 import Dataset
        with Dataset(a.file) as d:
            z = np.asarray(d[a.var][:], dtype=np.float64)
    else:
        z = np.fromfile(a.file, ">f4").astype(np.float64)
        if z.size != a.nx * a.ny:
            sys.exit(f"{a.file}: {z.size} values, expected {a.nx}*{a.ny}")
        z = z.reshape(a.ny, a.nx)
    if z.shape != (a.ny, a.nx):
        sys.exit(f"shape {z.shape}, expected ({a.ny}, {a.nx})")
    return z != 0.0


def active_tiles(wet, snx, sny):
    ny, nx = wet.shape
    t = wet.reshape(ny // sny, sny, nx // snx, snx).any(axis=(1, 3))
    return t                                   # (nTy, nTx), True = sea


def divisors(n, lo, hi):
    return [d for d in range(lo, hi + 1) if n % d == 0]


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("file")
    p.add_argument("nx", type=int)
    p.add_argument("ny", type=int)
    p.add_argument("--var", default="depth")
    p.add_argument("--olx", type=int, default=4, help="halo width (default 4)")
    p.add_argument("--procs", type=int, default=0,
                   help="list only options with at most this many processes")
    p.add_argument("--min", type=int, default=8, help="smallest tile side")
    p.add_argument("--max", type=int, default=80, help="largest tile side")
    p.add_argument("--tile", type=int, nargs=2, metavar=("SNX", "SNY"))
    p.add_argument("--nsx", type=int, default=1, help="tiles per process")
    p.add_argument("--out", default="data.exch2")
    a = p.parse_args()

    wet = read_wet(a)
    ol = a.olx
    print(f"grid {a.nx} x {a.ny}, sea points {wet.sum()} "
          f"({100 * wet.mean():.1f}%)")

    if a.tile is None:
        rows = []
        for snx in divisors(a.nx, a.min, a.max):
            for sny in divisors(a.ny, a.min, a.max):
                t = active_tiles(wet, snx, sny)
                n = int(t.sum())
                if a.procs and n > a.procs:
                    continue
                cost = (snx + 2 * ol) * (sny + 2 * ol)
                rows.append((n, t.size, snx, sny, cost))
        if not rows:
            sys.exit("no tile size found: change --min/--max/--procs")
        ref = None
        print("\n procs  tiles  blank   sNx x sNy   points/proc  "
              "work/sea point")
        for n, tot, snx, sny, cost in sorted(rows):
            eff = n * cost / wet.sum()
            print(f" {n:5d}  {tot:5d}  {tot - n:5d}   {snx:3d} x {sny:3d}"
                  f"   {cost:9d}    {eff:6.2f}")
        print("\nprocs = active tiles (one tile per process). A step costs "
              "about points/proc;\nwork/sea point = total points computed "
              "(halo included) per sea point.")
        return

    snx, sny = a.tile
    if a.nx % snx or a.ny % sny:
        sys.exit("the tile size must divide NX and NY")
    t = active_tiles(wet, snx, sny)
    ntx, nty = a.nx // snx, a.ny // sny
    blank = [k + 1 for k, v in enumerate(t.ravel()) if not v]   # SW first
    nact = t.size - len(blank)
    if nact % a.nsx:
        sys.exit(f"{nact} active tiles are not a multiple of --nsx {a.nsx}")
    nproc = nact // a.nsx
    with open(a.out, "w") as f:
        f.write("# Blank tiles for a %d x %d grid, tiles %d x %d\n"
                % (a.nx, a.ny, snx, sny))
        f.write("# made by blank_tiles.py: %d tiles, %d active, %d blank\n"
                % (t.size, nact, len(blank)))
        f.write(" &W2_EXCH2_PARM01\n")
        f.write("  preDefTopol = 1,\n")
        f.write("  dimsFacets = %d, %d,\n" % (a.nx, a.ny))
        for i in range(0, len(blank), 10):
            lead = "  blankList = " if i == 0 else "              "
            f.write(lead + ", ".join(str(b) for b in blank[i:i + 10]) + ",\n")
        f.write(" &\n")
    print(f"tiles {ntx} x {nty} = {t.size}: active {nact}, blank {len(blank)}")
    print(f"wrote {a.out}")
    print("\nSIZE.h:")
    print(f"     &           sNx = {snx:4d},\n     &           sNy = {sny:4d},")
    print(f"     &           OLx = {ol:4d},\n     &           OLy = {ol:4d},")
    print(f"     &           nSx = {a.nsx:4d},\n     &           nSy =    1,")
    print(f"     &           nPx = {nproc:4d},\n     &           nPy =    1,")
    print(f"     &           Nx  = sNx*nSx*nPx,\n     &           Ny  = sNy*nSy*nPy,")
    need = t.size
    print(f"\nW2_EXCH2_SIZE.h: W2_maxNbTiles must be at least {need} "
          f"(default 2*{nact} = {2 * nact})")
    print(f"MPI processes for the ocean: {nproc}")


if __name__ == "__main__":
    main()
