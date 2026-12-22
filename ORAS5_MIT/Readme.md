# Processing of ORAS5 data

The ORAS5 monthly means downloaded in the *ORAS5* directory (one directory
per variable, ORCA025 grid) are interpolated onto the *MITgcm* grid by
`oras5_to_mit.py`: sea level (sossheig), temperature (votemper), salinity
(vosaline) and the currents (vozocrtx, vomecrty).

    python3 oras5_to_mit.py                      # all variables, all months
    python3 oras5_to_mit.py votemper vosaline    # some variables
    python3 oras5_to_mit.py --months 199001 199002

The defaults are the MED12 files: `--grid ../grid/grid.nc` (grid file of
make_grid.py, with the cell corners), `--mask ../bathy/mask.nc`,
`--depth ../grid/depth.nc`, output in `<var>/` here with the name of the
ORAS5 file, as `input/produce_*.py` expect. For WAS, e.g.:

    python3 oras5_to_mit.py --grid ../grid/was_grid.nc \
        --mask ../bathy/was_mask.nc --depth ../grid/was_depth.nc \
        --out-dir ../WAS_ORAS5_MIT

## Method

* Only the band of ORCA rows that covers the domain is read.
* Horizontal: inverse-distance weights of the 4 nearest wet ORAS5 points of
  the same level, within `--radius` km (default 100). Farther than that, the
  value of the level above (at the surface, of the nearest wet point), as the
  old cdo remapnn / vertfillmiss / setmisstonn chain. The weights are computed
  once per run (about 20 s for MED12, 45 s for WAS) and used for every month;
  then a month of all five variables takes about 6 s (MED12), 1.7 GB of
  memory at most.
* Vertical: linear in depth to the MITgcm levels, constant above the first
  and below the last ORAS5 level.
* Values only on the sea cells of the mask, 0 on land.
* Currents: NEMO writes u and v along the ORCA grid lines (up to 11 degrees
  from east in the Mediterranean). They are averaged to the T points (mean of
  the wet faces), rotated to east/north with the angle of the ORCA grid lines,
  interpolated to the U and V points of MITgcm (middle of the west and south
  faces of the cells) and rotated on the MITgcm grid lines from the cell
  corners: `vozocrtx` is the velocity normal to the west face of the cell,
  `vomecrty` normal to the south face. With a synthetic current the error is
  0.25 % rms on MED12 (0.06 % on WAS). `input/produce_mitgcm_input.py` takes the
  normal velocity of a southern or western boundary on the face inside the
  boundary cell, as MITgcm wants.
