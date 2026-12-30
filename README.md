![University of  Trieste](UNITS.jpg)

This repository contains the glue linking together the pieces composig the
RegCM-ES1-1, the Regional Earth System Moddel of UNESCO ICTP which is used
for the MED-CORDEX simulation run by the ICTP in collaboration with OGS and
the University of Trieste.

Following here you can find the procedure followed to prepare the run.

The RegCM5 component is not here described.

# Create the MITgcm grid

  The script **grid/make_grid.py** creates the horizontal and vertical grid
  from one YAML file. It needs python3 with numpy, netCDF4, pyyaml and the
  cdo command. Three grid types are available:

  * **orca**: cut of the global NEMO ORCA grid, as for the MED12 experiment.
    Download the global grid into the **grid** directory:

      `http://clima-dods.ictp.it/MITGCM/coordinates_ORCA_R12.nc`

    The cut is given with the indices of the T points in the global grid
    (1-based, as in the NEMO tools). No interpolation is done, and no NEMO
    program is needed.

  * **mercator**: isotropic Mercator grid (square cells, the latitude step is
    the longitude step times the cosine of the latitude). Only the domain
    edges and the longitude step are needed.

  * **latlon**: regular longitude-latitude grid, as for the Indian Ocean
    experiment (**grid/was_make_grid.yaml**).

  The vertical levels are given in the same file, with a tanh function, a
  list of thicknesses or a netCDF file. The relaxation zone of RBCS ramps
  inward from the open boundaries, given as segments with the same 1-based
  indices as **data.obcs** (or from whole sides of the domain).

  Configuration of the MED12 experiment, **grid/make_grid.yaml**:

      > cd grid
      > python3 make_grid.py make_grid.yaml

  It writes:

  * the 16 binary files of the grid read by MITgcm (**LONC.bin** ... **RAZ.bin**)
    and **maskrbcs.bin** in the **input** directory
  * **grid.nc**, with all the grid fields and the cell corners
  * **../bathy/scrip_griddes.nc** (SCRIP) and **../bathy/grid_description.des**
    (cdo), used by the bathymetry and forcing scripts
  * **1_coordinates_ORCA_R12.nc**, the ORCA cut in the NEMO format, read by
    **tools/mitgcmtonc.py** (only for the orca grid)
  * **depth.nc** with the levels, and **delz.txt** with the lines to put in
    **&PARM04** of the **data** namelist

  The grid of MITgcm must have the same size as in **SIZE.h**. For complex
  boundaries list them as RBCS segments, each with its own ramp width; MED12
  relaxes on the west side (32 points) and on the south and north rows of
  the Atlantic box, rows 26 and 130 (12 points). These must stay the first
  and last sea rows left by med_zero_out.py (which sets the mask to zero on
  land), as in **data.obcs** and **input/config.yaml**.

# Stand alone MITgcm model build

  * Download model code (I use my fork here):

     > git clone https://github.com/graziano-giuliani/MITgcm.git

  * Modify the file **leonardo_install_intelifx.sh**. This script must point to
    the MITgcm root directory (MIT). The PRJ should be the current directory.
    The user must have an opt file in the opt directory with compiler,
    library and system generalities (I have a GNU, Intel ifort and Intel ifx
    templates there).

  * The code contains the modding. Important is the **SIZE.h** which must match
    the system computational platform.

  * Run the script, in the build the code would compile in mitgcmuv

# Bathymetry, initial condition and external forcings creation
    
  * Download the EMODnet Digital Terrain Model 2022 (1/16 arc minute, about
    115 m, GeoTIFF of 22 GB) from https://emodnet.ec.europa.eu/geoviewer/ as
    **EMODnet_DTM_2022.tif** into the bathy directory. Any bathymetry on a
    regular lon/lat grid works (GeoTIFF, or netCDF with 1-D lon and lat), with
    the sea negative.

  * Average the source on the model cells (python3 with rasterio and numba):

     > cd bathy
     > python3 remap_bathymetry.py EMODnet_DTM_2022.tif ../grid/grid.nc MIT_BATHY.nc

    Every pixel goes to the cell that contains it, from the true corners of
    **grid.nc** (made by make_grid.py). It takes about a minute on a laptop,
    mostly to read the file. The output has the wet fraction, mean depth of
    the wet pixels, deepest pixel and the volume-preserving depth of each cell.
    The EMODnet file stops at 43E: the cells farther east are land, and the
    script says so.

  * Fine tuning, binary and mask creation:

     > python3 med_zero_out.py MIT_BATHY.nc BATHYMETRY.nc ../grid/grid.nc

    Atlantic cut to the open boundary box, islands, straits routed along their
    real path, removal of the isolated waters and of the one-cell inlets,
    minimum depth; it prints the sill of the main straits and writes
    **BATHYMETRY.nc**, **mask.nc**, **../input/BATHYMETRY.bin**, the RBCS mask
    set to zero on land and **strait_faces.txt** (faces of the straits, with
    the dxG or dyG width of the grid). The blank tiles (see below) depend on
    this bathymetry.

    As its last step it narrows the straits narrower than a cell by reducing
    the width of their faces in **../input/DXG.bin** and **../input/DYG.bin**
    (zero_out_common.narrow, with the widths in med_zero_out.py): Bosphorus,
    Dardanelles and Rion-Antirrion to the widths set there, Bonifacio and
    Kerch so that their narrowest section has the area of the EMODnet DTM.
    Messina keeps its width but its sill is capped at 30 m: without tides
    the 96 m sill let 0.25 Sv through, an order of magnitude too much. It starts from the full widths of **grid.nc**, so it can be
    run again. make_grid.py writes full-width DXG.bin and DYG.bin: run
    med_zero_out.py again after every make_grid.py.

    Copy the **mask.nc** file into **ORAS5_MIT** and **ERA5** directories.

  * Indian Ocean (WAS) configuration, from GEBCO 2026 (the four 90x90
    degree GeoTIFF tiles around 0-180E, joined in a virtual mosaic):

     > cd grid
     > python3 make_grid.py was_make_grid.yaml
     > cd ../bathy
     > gdalbuildvrt gebco_2026_was.vrt gebco_2026_sub_ice_n*_w0.0_e90.0_geotiff.tif \
                    gebco_2026_sub_ice_n*_w90.0_e180.0_geotiff.tif
     > python3 remap_bathymetry.py gebco_2026_was.vrt ../grid/was_grid.nc was_MIT_BATHY.nc
     > python3 was_zero_out.py

    make_grid.py writes the WAS grid (0.11 degrees, 600x440, the 83 tanh
    levels and the RBCS ramps of the south and east open boundaries) into
    **../standalone/WAS/input**. was_zero_out.py cuts the Mediterranean and
    the Gulf of Suez, closes Adam's Bridge, routes Bab-el-Mandeb at the
    142 m GEBCO sill and writes **was_BATHYMETRY.nc**, **was_mask.nc** and
    **../standalone/WAS/input/BATHYMETRY.bin**, with the RBCS mask set to
    zero on land. The steps shared with med_zero_out.py are in
    **zero_out_common.py**.

  * Download ORAS5 dataset in directory ORAS5:

     > python3 download.py

     > mkdir sossheig vosaline votemper

     > mv votemper*nc votemper

     > mv vosaline*nc vosaline

     > mv sossheig*nc sossheig

  * Interpolate ORAS5 dataset to MIT in directory ORAS5_MIT:

     > python3 process_oras_3d.py ../ORAS5/vosaline

     > python3 process_oras_3d.py ../ORAS5/votemper

     > python3 process_oras_2d.py ../ORAS5/sossheig

  * Download ERA5 dataset in directory ERA5:

     > python3 download_surface_monthly.py

  * Compute the specific humidity from the Dewpoint temperature. An example
    script doing the job is provided.

  * Process ERA5 data to be used as external forcings in ERA5:

     > python3 process_era5_2d.py

  * We are now ready to prepare the initial and boundary conditions.
    In the **input** direcory, a yaml config file contains the start
    year and month of the simulation and the number of decades to
    average into the initial condition file. Edit it to suit your
    necessities.

  * With a CMIP6 model instead of ORAS5 (the CMIP6 files as downloaded, one
    directory per variable; any model, grid and calendar):

     > python3 ../tools/cmip_to_mit.py ../EC-Earth3-Veg/historical \
               thetao so zos uo vo --out-dir ../EC-Earth3-Veg_MIT

    and set the source and the path of the model in **config.yaml**.

  * Create the initial state, the open-boundary and the RBCS files:

     > python3 produce_mitgcm_input.py ic obcs rbcs

    **initial/**: mean of the start month and the month before over the
    decades of ic_decades. **obcs/** and **rbcs/**: one record per month
    from the month before the start to the end (a missing month stops the
    script). The open boundaries are read by EXF as calendar monthly means:
    obcs?period = -1. and obcs?startdate1 = first day of the month before
    the start in **data.exf** (the script prints it).

  * Create external forcings data: 

     > python3 produce_extf.py

  * All the binary input files should now be ready!

# Run the model

  Now that we have the input data, link all the **bin** files in the input
  directory in the **run** directory. Link there all the files in the **data**
  ditrectory. Link the model binary **mitgcmuv**. Create your job to submit.
  This is our first experiment log.

# Blank tiles: no processes on land

  About two thirds of the domain is land, and with the plain decomposition
  of **SIZE.h** most processes compute only land points. With pkg/exch2
  MITgcm leaves out the tiles without sea (**blankList** in **data.exch2**):
  the same speed with fewer processes, or smaller tiles and a faster run
  with the same processes. RegESM supports it (the land tiles are given to
  the ocean processes, they are not computed).

  * Choose the tile size from the bathymetry of the run:

     > python3 tools/blank_tiles.py BATHYMETRY.bin 660 368

    lists the tile sizes that divide the grid with the number of processes
    (one tile each), the blank tiles and the points per process.

  * Write **data.exch2** and get the values for **SIZE.h**:

     > python3 tools/blank_tiles.py BATHYMETRY.bin 660 368 --tile 22 23

    (**--nsx N** for N tiles per process). Put the values in a copy of
    SIZE.h (in **coupled/MITgcm/code**), and **data.exch2** in the run
    directory.

  * Compile with pkg/exch2:

     > SIZEFILE=SIZE_mine.h EXCH2=1 bash leonardo_install_intelifx.sh

    For Leonardo **code/SIZE_leonardo_blank.h** is ready: tiles 22 x 23 as
    in SIZE_leonardo.h, 212 active of 480 with the current bathymetry, so
    the same speed with 212 processes instead of 480 (two 112-core DCGP
    nodes). With it the install script turns pkg/exch2 on by itself:

     > SIZEFILE=SIZE_leonardo_blank.h bash leonardo_install_intelifx.sh

    If blank_tiles.py prints another number of active tiles for your
    bathymetry, change nPx in it.

    **code/W2_EXCH2_SIZE.h** has room for up to three blank tiles for each
    active one; if MITgcm stops in W2_SET_MAP_TILES make its factor larger.

  * The number of OCN processes in **PETs** of **namelist.rc** is nPx*nPy of
    the new SIZE.h. RegESM reads LONC, LATC, LONG and LATG.bin from the run
    directory for the land tiles.

  * The blank tiles depend on the bathymetry: run blank_tiles.py again when
    it changes. With OBCS, MITgcm does not check that the blank tiles are
    really dry.

# Protocol

  https://zenodo.org/records/11659642
