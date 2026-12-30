#!/usr/bin/env python3

"""
mitgcmtonc.py — Convert MITgcm binary output to CORDEX-CMIP6 NetCDF4.

Usage:
    mitgcmtonc.py <binfile> [<binfile> ...]

Each <binfile> must be a MITgcm diagnostic output file named as
<VARNAME>.<ITER>.data (e.g. THETA.0000043200.data).  The script reads
the matching .meta file implicitly via MITgcmutils.mds.

Required files in the working directory:
    hFacC.data / hFacC.meta   land/sea mask and grid dimensions
    hFacW.data, hFacS.data    masks of the u and v points (if missing:
                              the mask of the tracer points)
    XC.data, YC.data          tracer (C-grid) lon/lat
    RC.data                   cell-centre depths (negative, m)
    RF.data                   cell-face depths  (negative, m)
    data, data.pkg, ...       f90 namelist files (written to NC global attrs)

Output is written to:
    <outpath>/CORDEX-CMIP6/DD/<domain>/<inst>/<driver>/<experiment>/
    <member>/<source_id>/<version>/<freq>/<variable>/
    <variable>_<domain>_..._<freq>_<start>-<end>.nc

One file for each variable and year, as in the RegCM output: each record
is appended to the file of its year, and the file is renamed so that
<start>-<end> are its first and last record (a year in progress has a
shorter period). A record whose time is already in the file is skipped.

Each input converted, or already in the file, is moved with its .meta to
mitgcm_output/processed/, so that it is not given again: run in the run
directory as
    mitgcmtonc.py mitgcm_output/*.data

Dependencies:
    numpy, xarray, MITgcmutils, f90nml, python-dateutil
"""

import os
import sys
import datetime
import dateutil
from dateutil.relativedelta import relativedelta
import glob
import uuid
import numpy as np
import shutil
import xarray as xr
from MITgcmutils import mds
from netCDF4 import Dataset
import f90nml

EPOCH_DAYS = "days since 1950-01-01 00:00:00"

def seconds_to_days(values, time_units_hours):
    """
    Convert a time array in 'seconds since <epoch>' to
    'days since 1950-01-01 00:00:00'.
    Returns the day-valued array and the matching bounds array.
    """
    import netCDF4 as nc
    # Decode to datetime objects
    dts = nc.num2date(values, time_units_hours,
                      calendar="proleptic_gregorian")
    # Re-encode as days since 1950-01-01
    days = nc.date2num(dts, EPOCH_DAYS, calendar="proleptic_gregorian")
    return np.array(days, dtype=np.float64)


# ---- USER CONFIGURATION ------------------------------------------------
timestep = 150            # MITgcm timestep in seconds (deltaT in data namelist)
start_simulation = "1979-08-01 00:00:00"  # simulation t=0 (ISO 8601)
calendar = "proleptic_gregorian" # CF calendar name;
                          # pure Gregorian without Julian cutover
domain = 'MED-12'         # CORDEX domain_id
myinst = 'ICTP'           # institution_id
ginst  = 'ECMWF'          # driving_institution_id
gmodel = 'ERA5'           # driving_source_id
gmemb  = 'r1i1p1f1'       # driving_variant_label
experiment = 'evaluation' # CORDEX experiment_id
outpath = '.'             # root output directory
regular_ll_grid = False
# Cut of the NEMO ORCA12 coordinates made by grid/make_grid.py: the model
# grid with one more cell on each side
nemo_grid = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                         '..', 'grid', '1_coordinates_ORCA_R12.nc')
# the inputs already converted
processed_dir = os.path.join('mitgcm_output', 'processed')
# ---- END CONFIGURATION -------------------------------------------------

def getcoords(fname, which):
    """
    Positions and cell corners (SW, SE, NE, NW) of the points of a
    stagger, from the NEMO coordinates of the cut with its extra cell on
    each side: the model point (j,i) is the NEMO T point (j+1,i+1), and
    the MITgcm south-west corner (XG,YG) the NEMO f point (j,i).
      c, z  T points, corners at the f points
      u     west face, NEMO u point (j+1,i), corners at the v points
      v     south face, NEMO v point (j,i+1), corners at the u points
    Returns (lon, lat, lon_corners, lat_corners), None for others.
    """
    centre, corner, sl = {'c': ('t', 'f', (slice(1, -1), slice(1, -1))),
                          'z': ('t', 'f', (slice(1, -1), slice(1, -1))),
                          'u': ('u', 'v', (slice(1, -1), slice(0, -2))),
                          'v': ('v', 'u', (slice(0, -2), slice(1, -1))),
                          }.get(which, (None, None, None))
    if centre is None:
        return None
    with Dataset(fname) as mesh:
        lon = mesh.variables['glam' + centre][0][sl]
        lat = mesh.variables['gphi' + centre][0][sl]
        glam = mesh.variables['glam' + corner][0]
        gphi = mesh.variables['gphi' + corner][0]
    corners = [(slice(0, -2), slice(0, -2)),   # SW
               (slice(0, -2), slice(1, -1)),   # SE
               (slice(1, -1), slice(1, -1)),   # NE
               (slice(1, -1), slice(0, -2))]   # NW
    lon_corners = np.stack([glam[c] for c in corners], axis=-1)
    lat_corners = np.stack([gphi[c] for c in corners], axis=-1)
    return lon, lat, lon_corners, lat_corners

def grid_angles(fname):
    """
    Cosine and sine of the angle of the grid x axis with the east at the
    T points, from the NEMO coordinates of the cut: the x axis from the u
    points on the two sides of the cell, the y axis from the v points,
    averaged. Not AngleCS and AngleSN of MITgcm, which are wrong on the
    cells next to a blank tile.
    """
    with Dataset(fname) as mesh:
        lat = np.radians(mesh.variables['gphit'][0][1:-1, 1:-1])
        lu = mesh.variables['glamu'][0]
        pu = mesh.variables['gphiu'][0]
        lv = mesh.variables['glamv'][0]
        pv = mesh.variables['gphiv'][0]
    def lon_diff(a, b):
        return (a - b + 180.0) % 360.0 - 180.0
    # x axis: east u point minus west u point
    xe = lon_diff(lu[1:-1, 1:-1], lu[1:-1, 0:-2]) * np.cos(lat)
    xn = pu[1:-1, 1:-1] - pu[1:-1, 0:-2]
    # y axis: north v point minus south v point, turned by -90 degrees
    ye = pv[1:-1, 1:-1] - pv[0:-2, 1:-1]
    yn = -lon_diff(lv[1:-1, 1:-1], lv[0:-2, 1:-1]) * np.cos(lat)
    nx = np.hypot(xe, xn)
    ny = np.hypot(ye, yn)
    cs = xe / nx + ye / ny
    sn = xn / nx + yn / ny
    norm = np.hypot(cs, sn)
    return cs / norm, sn / norm

table_map = {'mon': 'Omon',
             'day': 'Oday'}

metainfo = mds.parsemeta('hFacC.meta')
NX = metainfo['dimList'][0]
NY = metainfo['dimList'][3]
NZ = metainfo['dimList'][6]
try:
    avpickup = glob.glob('pickup.*.meta')[0]
    metainfo = mds.parsemeta(avpickup)
    NFPICKUP = metainfo['nrecords'][0]
    pickup_flds = metainfo['fldList']
except:
    NFPICKUP = 0
    pass

zc = - np.fromfile('RC.data', '>f4')
zf = - np.fromfile('RF.data', '>f4')
zz = np.empty((len(zc),2), dtype='f4')
zz[:,0] = zf[0:-1]
zz[:,1] = zf[1:]

# Variable mapping: MITgcm internal name -> CORDEX-CMIP6 metadata.
# Keys:  esgf_name     short variable name as published on ESGF
#        standard_name CF standard name (must match CF table exactly)
#        long_name     human-readable description
#        units         CF unit string (space-separated, negative exponents)
#        dimensions    2 = surface field, 3 = full 3-D field
#        stagger       'c'=tracer, 'u'=zonal, 'v'=meridional, 'z'=vertical
#        coordinates   auxiliary coordinate variables to attach
names = {
          'EXFtaux'     : { 'esgf_name'     : 'ftaux',
     'standard_name' : 'downward_x_stress_at_sea_water_surface',
     'long_name'     : 'X Component of Wind Stress at Sea Surface',
     'units'         : 'Pa',
     'notes'         : 'U Ocean velocity increase if positive',
     'comment'       : 'EXF package input to MITgcm',
     'dimensions'    : 2,
     'stagger'       : 'c',
     'coordinates'   : 'lat lon',
                          },
          'EXFtauy'     : { 'esgf_name'     : 'ftauy',
     'standard_name' : 'downward_y_stress_at_sea_water_surface',
     'long_name'     : 'Y Component of Wind Stress at Sea Surface',
     'units'         : 'Pa',
     'notes'         : 'V Ocean velocity increase if positive',
     'comment'       : 'EXF package input to MITgcm',
     'dimensions'    : 2,
     'stagger'       : 'c',
     'coordinates'   : 'lat lon',
                          },
          'EXFevap'     : { 'esgf_name'     : 'fevap',
     'standard_name' : 'evaporation_flux_at_sea_water_surface',
     'long_name'     : 'Evaporation flux at Sea Surface',
     'units'         : 'm s-1',
     'notes'         : 'Ocean salinity increases if positive',
     'comment'       : 'EXF package input to MITgcm',
     'dimensions'    : 2,
     'stagger'       : 'c',
     'coordinates'   : 'lat lon',
                          },
          'EXFpreci'    : { 'esgf_name'     : 'fpr',
     'standard_name' : 'precipitation_flux_at_sea_water_surface',
     'long_name'     : 'Precipitation flux at Sea Surface',
     'units'         : 'm s-1',
     'notes'         : 'Ocean salinity decreases if positive',
     'comment'       : 'EXF package input to MITgcm',
     'dimensions'    : 2,
     'stagger'       : 'c',
     'coordinates'   : 'lat lon',
                          },
          'EXFhl'       : { 'esgf_name'     : 'fhfls',
     'standard_name' : 'downward_latent_heat_flux_at_sea_water_surface',
     'long_name'     : 'Latent heat flux at Sea Surface',
     'units'         : 'W m-2',
     'notes'         : 'Ocean temperature increases if positive',
     'comment'       : 'EXF package input to MITgcm',
     'dimensions'    : 2,
     'stagger'       : 'c',
     'coordinates'   : 'lat lon',
                          },
          'EXFhs'       : { 'esgf_name'     : 'fhfss',
     'standard_name' : 'downward_sensible_heat_flux_at_sea_water_surface',
     'long_name'     : 'Sensible heat flux at Sea Surface',
     'units'         : 'W m-2',
     'notes'         : 'Ocean temperature increases if positive',
     'comment'       : 'EXF package input to MITgcm',
     'dimensions'    : 2,
     'stagger'       : 'c',
     'coordinates'   : 'lat lon',
                          },
          'EXFlwnet'    : { 'esgf_name'     : 'frlntus',
     'standard_name' : 'net_upward_longwave_flux_at_sea_water_surface',
     'long_name'     : 'Net Upward Longwave Radiation at Sea Water Surface',
     'units'         : 'W m-2',
     'notes'         : 'Ocean temperature decreases if positive',
     'comment'       : 'EXF package input to MITgcm',
     'dimensions'    : 2,
     'stagger'       : 'c',
     'coordinates'   : 'lat lon',
                          },
          'EXFswnet'    : { 'esgf_name'     : 'frsntus',
     'standard_name' : 'net_upward_shortwave_flux_at_sea_water_surface',
     'long_name'     : 'Net Upward Shortwave Radiation at Sea Water Surface',
     'units'         : 'W m-2',
     'notes'         : 'Ocean temperature increases if positive',
     'comment'       : 'EXF package input to MITgcm',
     'dimensions'    : 2,
     'stagger'       : 'c',
     'coordinates'   : 'lat lon',
                          },
          'EXFroff'     : { 'esgf_name'     : 'frivo',
     'standard_name' : 'water_flux_into_sea_water_from_rivers',
     'long_name'     : 'Forcing River freshwater flux',
     'units'         : 'm s-1',
     'notes'         : 'Ocean salinity decreases if positive',
     'comment'       : 'EXF package input to MITgcm',
     'dimensions'    : 2,
     'stagger'       : 'c',
     'coordinates'   : 'lat lon',
                          },
          'SALT'        : { 'esgf_name'     : 'so',
     'standard_name' : 'sea_water_practical_salinity',
     'long_name'     : 'Ocean salinity',
     'units'         : '1',
     'notes'         : 'none',
     'comment'       : 'Output from MITgcm',
     'dimensions'    : 3,
     'stagger'       : 'c',
     'coordinates'   : 'lat lon',
                          },
          'THETA'       : { 'esgf_name'     : 'thetao',
     'standard_name' : 'sea_water_potential_temperature',
     'long_name'     : 'Ocean potential temperature',
     'units'         : 'degrees_Celsius',
     'notes'         : 'none',
     'comment'       : 'Output from MITgcm',
     'dimensions'    : 3,
     'stagger'       : 'c',
     'coordinates'   : 'lat lon',
                          },
          'RHO'         : { 'esgf_name'     : 'rhopoto',
     'standard_name' : 'sea_water_potential_density_anomaly',
     'long_name'     : 'Sea Water Potential Density Anomaly',
     'notes'         : 'none',
     'comment'       : 'Output from MITgcm',
     'units'         : 'kg m-3',
     'dimensions'    : 3,
     'stagger'       : 'c',
     'coordinates'   : 'lat lon',
                          },
          'ELEVATION'   : { 'esgf_name'     : 'zos',
     'standard_name' : 'sea_surface_height_above_geoid',
     'long_name'     : 'Sea Surface Elevation Anomaly',
     'notes'         : 'none',
     'comment'       : 'Output from MITgcm',
     'units'         : 'm',
     'dimensions'    : 2,
     'stagger'       : 'c',
     'coordinates'   : 'lat lon',
                          },
          'HFLUX'       : { 'esgf_name'     : 'hfndo',
     'standard_name' : 'surface_net_heat_flux_in_sea_water',
     'long_name'     : 'Net Heat Flux into the Ocean',
     'units'         : 'W m-2',
     'notes'         : 'Ocean temperature increases if positive',
     'comment'       : 'Output from MITgcm',
     'dimensions'    : 2,
     'stagger'       : 'c',
     'coordinates'   : 'lat lon',
                          },
          'SWAVE'       : { 'esgf_name'     : 'rnsdo',
     'standard_name' : 'surface_net_shortwave_radiation_flux_in_sea_water',
     'long_name'     : 'Surface Net Shortwave Flux into the Ocean',
     'units'         : 'W m-2',
     'notes'         : 'Ocean temperature increases if positive',
     'comment'       : 'Output from MITgcm',
     'dimensions'    : 2,
     'stagger'       : 'c',
     'coordinates'   : 'lat lon',
                          },
          'oceFWflx'    : { 'esgf_name'     : 'sltnf',
     'standard_name' : 'net_freshwater_flux',
     'long_name'     : 'Net Surface Freshwater Flux into the Ocean',
     'units'         : 'kg m-2 s-1',
     'notes'         : 'Ocean salinity decreases if positive',
     'comment'       : 'Output from MITgcm',
     'dimensions'    : 2,
     'stagger'       : 'c',
     'coordinates'   : 'lat lon',
                          },
          'MLD'         : { 'esgf_name'     : 'mlot',
     'standard_name' : 'ocean_mixed_layer_thickness_defined_by_temperature',
     'long_name'     : 'Ocean Mixed Layer Thickness Definded by temperature',
     'units'         : 'm',
     'notes'         : 'The MITgcm model calculates the equivalent density drop corresponding to a 0.2C temperature drop using the thermal expansion coefficient',
     'comment'       : 'MITgcm Ocean output',
     'dimensions'    : 2,
     'stagger'       : 'c',
     'coordinates'   : 'lat lon',
                          },
#         'SFLUX'       : { 'esgf_name'     : 'osalttend',
#    'standard_name' : 'tendency_of_sea_water_salinity_expressed_as_salt_content',
#    'long_name'     : 'Tendency of Sea Water Salinity Expressed as Salt Content',
#    'units'         : 'g m-2 s-1',
#    'dimensions'    : 2,
#    'stagger'       : 'c',
#    'coordinates'   : 'lat lon',
#                         },
#         'SFORC_S'     : { 'esgf_name'     : 'ssltff',
#    'standard_name' : 'surface_forcing_salinity_flux',
#    'long_name'     : 'Surface Forcing Salinity Flux',
#    'units'         : 'g m-2 s-1',
#    'dimensions'    : 2,
#    'stagger'       : 'c',
#    'coordinates'   : 'lat lon',
#                         },
#         'SFORC_T'     : { 'esgf_name'     : 'sthff',
#    'standard_name' : 'surface_forcing_energy_flux',
#    'long_name'     : 'Surface Forcing Temperature Flux',
#    'units'         : 'W m-2',
#    'dimensions'    : 2,
#    'stagger'       : 'c',
#    'coordinates'   : 'lat lon',
#                         },
          'T_SFLUX'     : { 'esgf_name'     : 'tsltf',
     'standard_name' : 'total_salinity_flux',
     'long_name'     : 'Total Salinity Flux',
     'units'         : 'g m-2 s-1',
     'notes'         : 'none',
     'comment'       : 'Output from MITgcm',
     'dimensions'    : 2,
     'stagger'       : 'c',
     'coordinates'   : 'lat lon',
                          },
          'T_TFLUX'     : { 'esgf_name'     : 'thltf',
     'standard_name' : 'total_theta_flux',
     'long_name'     : 'Total Theta Flux',
     'units'         : 'degrees_Celsius s-1',
     'notes'         : 'none',
     'comment'       : 'Output from MITgcm',
     'dimensions'    : 2,
     'stagger'       : 'c',
     'coordinates'   : 'lat lon',
                          },
          'USLTMASS'    : { 'esgf_name'     : 'usltmo',
     'standard_name' : 'zonal_mass_weight_salinity_transport',
     'long_name'     : 'Zonal Mass Weight Salinity Transport',
     'units'         : 'g kg-1 m s-1',
     'notes'         : 'none',
     'comment'       : 'Output from MITgcm',
     'dimensions'    : 3,
     'stagger'       : 'c',
     'coordinates'   : 'lat lon',
                          },
          'VSLTMASS'    : { 'esgf_name'     : 'vsltmo',
     'standard_name' : 'meridional_mass_weight_salinity_transport',
     'long_name'     : 'Meridional Mass Weight Salinity Transport',
     'units'         : 'g kg-1 m s-1',
     'notes'         : 'none',
     'comment'       : 'Output from MITgcm',
     'dimensions'    : 3,
     'stagger'       : 'c',
     'coordinates'   : 'lat lon',
                          },
          'UTHMASS'     : { 'esgf_name'     : 'uthmo',
     'standard_name' : 'zonal_mass_weight_potential_temperature_transport',
     'long_name'     : 'Zonal Mass Weight Potential Temperature Transport',
     'units'         : 'K m s-1',
     'notes'         : 'none',
     'comment'       : 'Output from MITgcm',
     'dimensions'    : 3,
     'stagger'       : 'c',
     'coordinates'   : 'lat lon',
                          },
          'VTHMASS'     : { 'esgf_name'     : 'vthmo',
     'standard_name' : 'meridional_mass_weight_potential_temperature_transport',
     'long_name'     : 'Meridional Mass Weight Potential Temperature Transport',
     'units'         : 'K m s-1',
     'notes'         : 'none',
     'comment'       : 'Output from MITgcm',
     'dimensions'    : 3,
     'stagger'       : 'c',
     'coordinates'   : 'lat lon',
                          },
          'UVEL'        : { 'esgf_name'     : 'uo',
     'standard_name' : 'eastward_sea_water_velocity',
     'long_name'     : 'Eastward Sea Water Velocity',
     'units'         : 'm s-1',
     'notes'         : 'none',
     'comment'       : 'Output from MITgcm, moved to the cell centres and rotated to east and north',
     'dimensions'    : 3,
     'stagger'       : 'u',
     'coordinates'   : 'lat lon',
                          },
          'VVEL'        : { 'esgf_name'     : 'vo',
     'standard_name' : 'northward_sea_water_velocity',
     'long_name'     : 'Northward Sea Water Velocity',
     'units'         : 'm s-1',
     'dimensions'    : 3,
     'notes'         : 'none',
     'comment'       : 'Output from MITgcm, moved to the cell centres and rotated to east and north',
     'stagger'       : 'v',
     'coordinates'   : 'lat lon',
                          },
          'WVEL'        : { 'esgf_name'     : 'wo',
     'standard_name' : 'upward_sea_water_velocity',
     'long_name'     : 'Upward Sea Water Velocity',
     'units'         : 'm s-1',
     'notes'         : 'none',
     'comment'       : 'Output from MITgcm',
     'dimensions'    : 3,
     'stagger'       : 'z',
     'coordinates'   : 'lat lon',
                          },
          'UVELMASS'    : { 'esgf_name'     : 'umo',
     'standard_name' : 'ocean_mass_x_transport',
     'long_name'     : 'Ocean Mass X Transport',
     'units'         : 'm s-1',
     'notes'         : 'none',
     'comment'       : 'Output from MITgcm',
     'dimensions'    : 3,
     'stagger'       : 'u',
     'coordinates'   : 'lat lon',
                          },
          'VVELMASS'    : { 'esgf_name'     : 'vmo',
     'standard_name' : 'ocean_mass_y_transport',
     'long_name'     : 'Ocean Mass Y transport',
     'units'         : 'm s-1',
     'notes'         : 'none',
     'comment'       : 'Output from MITgcm',
     'dimensions'    : 3,
     'stagger'       : 'v',
     'coordinates'   : 'lat lon',
                          },
          'U_WSTRESS'   : { 'esgf_name'     : 'tauuo',
     'standard_name' : 'surface_downward_x_stress',
     'long_name'     : 'Surface Downward X Stress',
     'units'         : 'N m-2',
     'notes'         : 'none',
     'comment'       : 'Output from MITgcm',
     'dimensions'    : 2,
     'stagger'       : 'u',
     'coordinates'   : 'lat lon',
                          },
          'V_WSTRESS'   : { 'esgf_name'     : 'tauvo',
     'standard_name' : 'surface_downward_y_stress',
     'long_name'     : 'Surface Downward Y Stress',
     'units'         : 'N m-2',
     'notes'         : 'none',
     'comment'       : 'Output from MITgcm',
     'dimensions'    : 2,
     'stagger'       : 'v',
     'coordinates'   : 'lat lon',
                          },
          'SST'      : { 'esgf_name'     : 'tos',
     'standard_name' : 'sea_surface_temperature',
     'long_name'     : 'Sea Surface Temperature',
     'units'         : 'degrees_Celsius',
     'notes'         : 'none',
     'comment'       : 'Output from MITgcm',
     'dimensions'    : 2,
     'stagger'       : 'c',
     'coordinates'   : 'lat lon',
                          },
          'SOS'      : { 'esgf_name'     : 'sos',
     'standard_name' : 'sea_surface_salinity',
     'long_name'     : 'Sea Surface Salinity',
     'units'         : '1',
     'notes'         : 'none',
     'comment'       : 'Output from MITgcm',
     'dimensions'    : 2,
     'stagger'       : 'c',
     'coordinates'   : 'lat lon',
                          },
         #'pickup'      : { 'esgf_name'     : 'pickup',
         #                  'standard_name' : 'pickup',
         #                  'long_name'     : 'Pickup field',
         #                  'units'         : '1',
         #                  'dimensions'    : NFPICKUP,
         #                  'stagger'       : 'none',
         #                  'coordinates'   : 'lat lon',
         #                },
         #'pickup_ggl90': { 'esgf_name'     : 'pickup_ggl90',
         #                  'standard_name' : 'pickup_ggl90',
         #                  'long_name'     : 'Pickup field for ggl90',
         #                  'units'         : '1',
         #                  'dimensions'    : 3,
         #                  'stagger'       : 'none',
         #                  'coordinates'   : 'lat lon',
         #                },
          }

def readmask(fname):
    return np.fromfile(fname, '>f4').reshape((1,NZ,NY,NX)) > 0.0

masks = {'c': readmask('hFacC.data')}
for st, fname in (('u', 'hFacW.data'), ('v', 'hFacS.data')):
    masks[st] = readmask(fname) if os.path.exists(fname) else masks['c']

# The currents UVEL and VVEL are along the grid axes, on the west and
# south faces of the cells. Both are moved to the cell centres (mean of
# the open faces) and rotated to east and north with the grid angle.
rotated = {'UVEL': 0, 'VVEL': 1}
angle_cs, angle_sn = grid_angles(nemo_grid)

def to_centre(f, axis):
    """
    Mean of the two faces of each cell along axis (NaN on land faces);
    zero where both faces are closed, as in a one-cell inlet.
    """
    pad = [(0, 0)] * f.ndim
    pad[axis] = (0, 1)
    g = np.pad(f, pad, constant_values=np.nan)
    lo = np.take(g, range(0, g.shape[axis] - 1), axis=axis)
    hi = np.take(g, range(1, g.shape[axis]), axis=axis)
    n = np.isfinite(lo).astype(np.float32) + np.isfinite(hi)
    with np.errstate(invalid='ignore'):
        return np.where(n > 0, (np.nan_to_num(lo) + np.nan_to_num(hi)) / n,
                        0.0)

def east_north(binfile, which, shape):
    """Eastward (which 0) or northward (1) current at the cell centres."""
    comp = {}
    for v, st, axis in (('UVEL', 'u', -1), ('VVEL', 'v', -2)):
        fname = binfile.replace(names_order[which], v)
        if not os.path.exists(fname):
            # already converted and moved
            fname = os.path.join(processed_dir, os.path.basename(fname))
        if not os.path.exists(fname):
            print('Missing', fname, 'to rotate the currents')
            return None
        rv = np.fromfile(fname, '>f4',
                         count = int(np.prod(shape))).reshape(shape)
        comp[v] = to_centre(np.where(masks[st], rv, np.nan), axis)
    u, v = comp['UVEL'], comp['VVEL']
    if which == 0:
        h = angle_cs * u - angle_sn * v
    else:
        h = angle_sn * u + angle_cs * v
    return np.where(masks['c'], h, np.nan)

names_order = ('UVEL', 'VVEL')

def iteration_key(binfile):
    """Variable and iteration of <VAR>.<ITER>.data, for the time order."""
    name = os.path.basename(os.path.splitext(binfile)[0])
    try:
        vname, vdate = name.split('.')
        return (vname, int(vdate))
    except ValueError:
        return (name, -1)

coord_cache = {}

def getcoords_cached(fname, which):
    if which not in coord_cache:
        coord_cache[which] = getcoords(fname, which)
    return coord_cache[which]

def date_string(d, cfrq):
    return d.strftime('%Y%m%d') if cfrq == 'day' else d.strftime('%Y%m')

def write_yearly(ds, opath, prefix, s_ym, l_ym, cfrq, encode, infname):
    """
    Write the record of ds in the file of the year of s_ym, created by the
    first record and named <prefix><first>-<last>.nc. Returns 'written',
    'present' (the time is already there) or 'old' (before the last
    record of the file: not written).
    """
    year = s_ym.strftime('%Y')
    found = sorted(glob.glob(os.path.join(opath, prefix + year + '*-*.nc')))
    if len(found) > 1:
        print('More than one file for', infname, year, ':', found)
        sys.exit(1)
    last = date_string(l_ym, cfrq)
    if not found:
        ncfile = os.path.join(opath, prefix + date_string(s_ym, cfrq) +
                              '-' + last + '.nc')
        ds.to_netcdf(ncfile, format = 'NETCDF4', encoding = encode,
                     unlimited_dims = ('time'))
        return 'written'
    ncfile = found[0]
    tnew = float(ds['time'].values[0])
    with Dataset(ncfile, 'a') as nc:
        times = nc.variables['time'][:]
        n = len(times)
        if np.any(np.abs(times - tnew) < 1.e-6):
            return 'present'
        if n > 0 and tnew < times[-1]:
            print('Record before the last of', ncfile, ': not written')
            return 'old'
        nc.variables['time'][n] = tnew
        nc.variables['time_bnds'][n, :] = ds['time_bnds'].values[0]
        nc.variables[infname][n] = ds[infname].values[0]
        # the creation line, and one line updated at each append
        created = getattr(nc, 'history', '').split('\n')[0]
        nc.history = (created + '\n' + datetime.datetime.now().isoformat() +
                      ': records appended up to ' + date_string(s_ym, cfrq))
    first = os.path.basename(ncfile)[len(prefix):].split('-')[0]
    newfile = os.path.join(opath, prefix + first + '-' + last + '.nc')
    if newfile != ncfile:
        os.rename(ncfile, newfile)
    return 'written'

def move_processed(binfile):
    """Move a converted input and its .meta to processed_dir."""
    os.makedirs(processed_dir, exist_ok=True)
    for f in (binfile, os.path.splitext(binfile)[0] + '.meta'):
        if os.path.exists(f):
            shutil.move(f, os.path.join(processed_dir, os.path.basename(f)))

for binfile in sorted(sys.argv[1:], key=iteration_key):
    name = os.path.basename(os.path.splitext(binfile)[0])

    try:
        vname,vdate = name.split('.')
    except:
        continue

    if vname not in names.keys( ):
        continue

    etime = float(vdate)*timestep
    e_ym = (datetime.datetime.fromisoformat(start_simulation)+
            datetime.timedelta(seconds=etime))
    if vname in ['SST', 'SOS', 'ELEVATION']:
        s_ym = e_ym + relativedelta(days=-1)
        cfrq = 'day'
    else:
        s_ym = e_ym + relativedelta(months=-1)
        cfrq = 'mon'

    absolute_difference = e_ym - s_ym
    stime = etime - absolute_difference.total_seconds( )

    units = "seconds since "+start_simulation+' UTC'
    etime = seconds_to_days((etime,), units)
    stime = seconds_to_days((stime,), units)

    print(vname,s_ym)

    # the rotated currents are at the cell centres
    stagger = 'c' if vname in rotated else names[vname]['stagger']

    # the whole model grid
    nnx1 = 0
    nnx2 = NX
    nny1 = 0
    nny2 = NY

    # positions and corners from the NEMO grid: XC and YC of the model are
    # zero on the blank tiles (pkg/exch2), they are used only on a regular
    # grid
    cbounds = None
    lon = np.fromfile('XC.data', '>f4').reshape((NY,NX))
    lat = np.fromfile('YC.data', '>f4').reshape((NY,NX))
    if not regular_ll_grid:
        coords = getcoords_cached(nemo_grid, stagger)
        if coords:
            if coords[0].shape != (NY, NX):
                print('The NEMO grid', nemo_grid, 'is not the model grid')
                sys.exit(1)
            lon, lat = coords[0], coords[1]
            cbounds = coords[2:]

    if cbounds:
        xbnds = xr.DataArray(name = 'lon_bnds',
                             data = cbounds[0],
                             dims=['lat', 'lon', 'cbnds'],
                             attrs=dict(units='degrees_east')
                            )
        ybnds = xr.DataArray(name = 'lat_bnds',
                             data = cbounds[1],
                             dims=['lat', 'lon', 'cbnds'],
                             attrs=dict(units='degrees_north')
                            )
        xlon = xr.DataArray(name = "lon",
                            data = lon[nny1:nny2,nnx1:nnx2],
                            dims = ["lat","lon"],
                            attrs = dict(standard_name = "longitude",
                                         bounds = 'lon_bnds',
                                         units = "degrees_east"))
        xlat = xr.DataArray(name = "lat",
                            data = lat[nny1:nny2,nnx1:nnx2],
                            dims = ["lat","lon"],
                            attrs = dict(standard_name = "latitude",
                                         bounds = 'lat_bnds',
                                         units = "degrees_north"))
    else:   
        xlon = xr.DataArray(name = "lon",
                            data = lon[nny1:nny2,nnx1:nnx2],
                            dims = ["lat","lon"],
                            attrs = dict(standard_name = "longitude",
                                         units = "degrees_east"))
        xlat = xr.DataArray(name = "lat",
                            data = lat[nny1:nny2,nnx1:nnx2],
                            dims = ["lat","lon"],
                            attrs = dict(standard_name = "latitude",
                                         units = "degrees_north"))
    
    zbnds = xr.DataArray(name = "depth_bnds",
                         data = zz,
                         dims = ["depth","zbnds"],
                         attrs = dict(standard_name = "depth_bounds",
                                      units = "m"))
    xdepth = xr.DataArray(name = "depth",
                          data = zc, 
                          dims = ["depth"],
                          attrs = dict(standard_name = "depth",
                                       positive = "down",
                                       bounds = "depth_bnds",
                                       units = "m"))
    if NFPICKUP > 1:
        xfield = xr.DataArray(name = "field",
                              data = np.linspace(1,NFPICKUP,NFPICKUP), 
                              dims = ["field"],
                              attrs = dict(standard_name = "field",
                                           units = "1"))
    xtime_bnds = xr.DataArray(name="time_bnds",
                              data=np.vstack((stime,etime)).T,
                              dims=["time", "tbnds"],
                              attrs=dict(standard_name="time")
                             )
    xtime = xr.DataArray(name = "time",
                         data = etime,
                         dims = ["time"],
                         attrs = dict(standard_name = "time",
                                      calendar = calendar,
                                      bounds = "time_bnds",
                                      units = EPOCH_DAYS))
    if names[vname]['dimensions'] == 2:
        dims = ["time","lat","lon"]
        coords = dict(lon = xlon, lat = xlat, time = xtime)
        count = NY*NX
        rv = np.fromfile(binfile, '>f4', count = count).reshape(1,NY,NX)
        mask = masks.get(stagger, masks['c'])
        h = np.where(mask[0,0,:,:],rv,np.nan)
    elif names[vname]['dimensions'] == 3:
        coords = dict(lon = xlon, lat = xlat, depth = xdepth, time = xtime)
        count = NZ*NY*NX
        if 'pickup' in vname:
            dims = ["time","depth","lat","lon"]
            h = np.fromfile(binfile, '>f8',
                            count = count).reshape(1,NZ,NY,NX)
        else:
            dims = ["time","depth","lat","lon"]
            if vname in rotated:
                h = east_north(binfile, rotated[vname], (1,NZ,NY,NX))
                if h is None:
                    continue
            else:
                rv = np.fromfile(binfile, '>f4',
                            count = count).reshape(1,NZ,NY,NX)
                mask = masks.get(stagger, masks['c'])
                h = np.where(mask,rv,np.nan)
    else:
        if vname == 'pickup':
            dims = ["time","field","lat","lon"]
            coords = dict(lon = xlon, lat = xlat, field = xfield, time = xtime)
            count = NFPICKUP*NY*NX
            h = np.fromfile(binfile, '>f8',
                        count = count).reshape(1,NFPICKUP,NY,NX)
        else:
            print('Unrecognized number of dimensions for ',vname)
            continue
    try:
        infname = names[vname]['esgf_name']
    except:
        infname = vname

    da = xr.DataArray(name = infname, data = h[Ellipsis,nny1:nny2,nnx1:nnx2],
                      dims = dims, coords = coords,
                      attrs = dict(standard_name = names[vname]['standard_name'],
                                   cell_methods = 'time: mean',
                                   comment = names[vname]['comment'],
                                   notes = names[vname]['notes'],
                                   long_name = names[vname]['long_name'],
                                   units = names[vname]['units'],
                                   coordinates = names[vname]['coordinates']),
                     )
    ds = da.to_dataset( )
    ds["time_bnds"] = xtime_bnds
    if names[vname]['dimensions'] == 3:
        ds["depth_bnds"] = zbnds
    if cbounds:
        ds["lon_bnds"] = xbnds
        ds["lat_bnds"] = ybnds
    now = datetime.datetime.now( ).isoformat( )
    ds.attrs['Conventions'] = "CF-1.11"
    ds.attrs['creation_date'] = now
    ds.attrs['tracking_id'] = 'hdl:21.14103/'+str(uuid.uuid4( ))
    ds.attrs['description'] = domain+' simulation'
    ds.attrs['title'] = 'Coupled RegCM-ES1-1 simulation. Ocean Component is MITgcm checkpoint69e. Output prepared for CORDEX experiment'
    ds.attrs['activity_id'] = 'CORDEX'
    ds.attrs['contact'] = 'ggiulian@ictp.it'
    ds.attrs['experiment_id'] = experiment
    ds.attrs['domain'] = 'Mediterranean'
    ds.attrs['domain_id'] = domain
    if not regular_ll_grid:
        ds.attrs['grid'] = 'MITgcm ORCA curvilinear tripolar grid at 1/12 degree resolution (MED-12)'
        
    if experiment == 'evaluation':
        ds.attrs['driving_experiment'] = 'reanalysis simulation of the recent past'
    elif experiment == 'historical':
        ds.attrs['driving_experiment'] = 'scenario simulation of the recent past'
    else:
        ds.attrs['driving_experiment'] = 'future scenario simulation'
    ds.attrs['driving_experiment_id'] = experiment
    ds.attrs['driving_institution_id'] = ginst
    ds.attrs['driving_source_id'] = gmodel
    ds.attrs['driving_variant_label'] = gmemb
    ds.attrs['institution'] = 'The Abdus Salam International Centre for Theoretical Physics, Trieste, Italy'
    ds.attrs['institution_id'] = myinst
    ds.attrs['license'] = 'https://cordex.org/data-access/cordex-cmip6-data/cordex-cmip6-terms-of-use'
    ds.attrs['mip_era'] = 'CMIP6'
    ds.attrs['product'] = 'model-output'
    ds.attrs['project_id'] = 'CORDEX-CMIP6'
    ds.attrs['source'] = 'The Regional Earth System Model RegCM-ES version 1.1 based on RegCM v5.0, MITgcm v6.9d and CHyM (2025)'
    ds.attrs['source_id'] = 'RegCM-ES1-1'
    ds.attrs['source_type'] = 'AORCM'
    ds.attrs['realm'] = 'ocean'
    ds.attrs['table_id'] = 'Table '+table_map.get(cfrq)
    ds.attrs['grid_label'] = 'gn'
    ds.attrs['frequency'] = cfrq
    ds.attrs['variable_id'] = infname
    ds.attrs['version_realization'] = 'v2-r1'
    ds.attrs['version_realization_info'] = 'none'
    ds.attrs['activity_participation'] = 'DD'
    ds.attrs['cohort'] = 'Registered'
    ds.attrs['further_info_url'] = 'https://www.medcordex.eu/Med-CORDEX-2_baseline-runs_protocol.pdf'
    ds.attrs['label'] = 'RegCM-ES1-1'
    ds.attrs['label_extended'] = 'The Regional Earth System Model RegCM-ES version 1.1 based on RegCM v5.0, MITgcm v6.9d and CHyM (2025)'
    ds.attrs['release_year'] = '2025'
    ds.attrs['title'] = 'ICTP Regional Climate Coupled Model V1.1'
    ds.attrs['references'] = 'https://github.com/graziano-giuliani/MED12-ocean-mit'
    ds.attrs['model_revision'] = '1.1'
    ds.attrs['history'] = now+': Created by RegCM-ES model run'
    if vname == 'pickup':
        ds.attrs['FieldList'] = pickup_flds

    # Append all MITgcm namelist parameters as global attributes so the
    # exact model configuration is self-documented in the NetCDF file.
    # Attribute names are prefixed with the namelist stem (e.g. mit_deltaTmom).
    for ff in ['data', 'data.pkg', 'data.cal', 'data.ggl90',
               'data.rbcs', 'data.obcs']:
        att1 = f90nml.read(ff)
        if ff == "data":
            aa = "mit"
        else:
            aa = os.path.splitext(ff)[1][1:]
        for v in att1.keys( ):
            for a in att1[v].keys( ):
                ds.attrs[aa+'_'+a] = str(att1[v][a])

    if 'pickup' in vname:
        opath = '.'
    else:
        opath = os.path.join(outpath,'CORDEX-CMIP6','DD',domain,myinst,
              gmodel,experiment,gmemb,'RegCM-ES1-1','v2-r1',cfrq,
              infname)
        os.makedirs(opath,exist_ok=True)
    # the name ends with the last day (month) in the period
    l_ym = e_ym - relativedelta(seconds=1)
    prefix = (infname + '_' + domain + '_' + gmodel + '_' + experiment +
              '_' + gmemb + '_' + myinst + '_RegCM-ES1-1_v2-r1_' + cfrq +
              '_')
    encode = { infname : { 'zlib': True,
                           'complevel' : 6,
                           'significant_digits' : 4,
                         },
             }
    if 'pickup' in vname:
        ncfile = os.path.join(opath, prefix + date_string(s_ym, cfrq) +
                              '-' + date_string(l_ym, cfrq) + '.nc')
        ds.to_netcdf(ncfile, format = 'NETCDF4', encoding = encode,
                     unlimited_dims = ('time'))
        continue
    try:
        status = write_yearly(ds, opath, prefix, s_ym, l_ym, cfrq, encode,
                              infname)
    except Exception as e:
        print('Error for', infname, s_ym, ':', e)
        continue
    if status == 'present':
        print('  already in the yearly file')
    if status in ('written', 'present'):
        move_processed(binfile)
