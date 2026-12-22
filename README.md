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
  list of thicknesses or a netCDF file. The relaxation zone of RBCS is set
  for each side of the domain.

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
  boundaries edit the RBCS mask afterwards (zero_out.py sets it to zero on
  land).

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
    
  * We created EMODnet Mediterranean grid by merging togheter original tiles of
    EMODnet Bathymetry DTM Tiles [https://emodnet.ec.europa.eu/geoviewer/].
    Result in Mediterranean_basin.nc here:

      `http://clima-dods.ictp.it/MITGCM/Mediterranean_basin.nc`

    An ETOPO high resolution dataset for global can instead be had here:

      `http://clima-dods.ictp.it/regcm4/SURFACE/ETOPO_BTM_30s.nc`

  * Download any of the above into the bathy directory.

  * For the med, we use a cdo command using a distance weighted remapping
    using 128 points around the target one.

     > python3 remap_bathymetry.py

  * Fine tuning, binary and mask creation:

     > python3 zero_out.py

    Copy the **mask.nc** file into **ORAS5_MIT** and **ERA5** directories.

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

  * Create binary boundary conditions:

     > python3 produce_bc.py

  * Compute monthly decadal averages to be used as initial conditions:

     > python3 produce_ic.py

  * Create external forcings data: 

     > python3 produce_extf.py

  * All the binary input files should now be ready!

# Run the model

  Now that we have the input data, link all the **bin** files in the input
  directory in the **run** directory. Link there all the files in the **data**
  ditrectory. Link the model binary **mitgcmuv**. Create your job to submit.
  This is our first experiment log.

# Protocol

  https://zenodo.org/records/11659642
