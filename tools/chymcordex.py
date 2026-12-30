#!/usr/bin/env python3
"""
chymcordex.py: CORDEX-CMIP6 style daily files from the CHyM_cpl output.

Usage:
    chymcordex.py chym_med_output/chym_dis_YYYYMMDDHH.nc [...]

Each input is a monthly file of daily means written by CHyM_cpl
(chym_out): time in days since the first day of the file, with
time_bnds, the river discharge (dis), the runoff from the land surface
(ro) and the discharge into the sea at the outlets (dis_sea). On a
regular grid lon and lat are 1-D, with their bounds; on any other grid
2-D. The &iniparam namelist of chym.namelist, read in the current
directory, is written in the global attributes.

One output file for each variable and year, as in the RegCM output: the
records are appended to the file of their year (time in days since
1950-01-01), and the file is renamed so that its name gives its first
and last day (a year in progress has a shorter period). The records
already in the file are skipped.

An input whose month is complete is moved, when all its records are in
the output, to processed/ under its directory, so that it is not given
again. The file of the month that the model is still writing stays,
and the next run adds its new days:
    chymcordex.py chym_med_output/chym_dis_*.nc
"""

import os
import sys
import glob
import shutil
import datetime
import uuid
import numpy as np
import cftime
import f90nml
from netCDF4 import Dataset

# Need to be setup.
domain = 'MED-12'
myinst = 'ICTP'
ginst = 'ECMWF'
gmodel = 'ERA5'
gmemb = 'r1i1p1f1'
experiment = 'evaluation'
outpath = '.'
# End Setup

FILL = np.float32(1.0e20)
EPOCH_DAYS = 'days since 1950-01-01 00:00:00'

# Input variable -> output name, with the conversion to the output units
# (standard_name and long_name: those of the input when not given)
names = {'dis': {'esgf_name': 'friver',
                 'units': 'm3 s-1',
                 'factor': 1.0},
         'ro': {'esgf_name': 'iroff',
                'standard_name': 'runoff_flux',
                'long_name': 'Total runoff routed into river',
                'units': 'kg m-2 s-1',
                # m s-1 of water -> kg m-2 s-1
                'factor': 1000.0},
         'dis_sea': {'esgf_name': 'rivo',
                     'units': 'm3 s-1',
                     'factor': 1.0},
         }


def dates_of(dsin):
    """First and last day of the records, from time_bnds when present."""
    time = dsin.variables['time']
    cal = getattr(time, 'calendar', 'standard')
    if 'time_bnds' in dsin.variables:
        tb = dsin.variables['time_bnds'][:]
        first = cftime.num2date(tb[0, 0], time.units, cal)
        # the upper bound is midnight after the last day
        last = cftime.num2date(tb[-1, 1] - 0.5, time.units, cal)
    else:
        t = time[:]
        first = cftime.num2date(t[0], time.units, cal)
        last = cftime.num2date(t[-1], time.units, cal)
    return first, last


def copy_var(dsin, dsout, name, dims=None):
    vin = dsin.variables[name]
    vout = dsout.createVariable(name, vin.dtype, dims or vin.dimensions)
    vout.setncatts({k: vin.getncattr(k) for k in vin.ncattrs()
                    if k not in ('_FillValue', 'missing_value')})
    vout[:] = vin[:]
    return vout


try:
    nml = f90nml.read('chym.namelist')['iniparam']
except (OSError, KeyError):
    print('chym.namelist not found here: no model parameters in the files')
    nml = {}

def set_globals(dsout, infname, grid):
    now = datetime.datetime.now().isoformat()
    dsout.Conventions = "CF-1.11"
    dsout.creation_date = now
    dsout.tracking_id = 'hdl:21.14103/' + str(uuid.uuid4())
    dsout.description = domain + ' simulation'
    dsout.activity_id = 'CORDEX'
    dsout.contact = 'ggiulian@ictp.it'
    dsout.experiment_id = experiment
    dsout.domain = 'Mediterranean'
    dsout.domain_id = domain
    dsout.grid = grid
    if experiment == 'evaluation':
        dsout.driving_experiment = 'reanalysis simulation of the recent past'
    elif experiment == 'historical':
        dsout.driving_experiment = 'scenario simulation of the recent past'
    else:
        dsout.driving_experiment = 'future scenario simulation'
    dsout.driving_experiment_id = experiment
    dsout.driving_institution_id = ginst
    dsout.driving_source_id = gmodel
    dsout.driving_variant_label = gmemb
    dsout.frequency = 'day'
    dsout.table_id = 'Table day'
    dsout.institution = ('The Abdus Salam International Centre for '
                         'Theoretical Physics, Trieste, Italy')
    dsout.institution_id = myinst
    dsout.license = ('https://cordex.org/data-access/cordex-cmip6-data/'
                     'cordex-cmip6-terms-of-use')
    dsout.mip_era = 'CMIP6'
    dsout.product = 'model-output'
    dsout.project_id = 'CORDEX-CMIP6'
    dsout.source = ('The Regional Earth System Model RegCM-ES version '
                    '1.1 based on RegCM v5.0, MITgcm v6.9d and CHyM '
                    '(2025)')
    dsout.source_id = 'RegCM-ES1-1'
    dsout.source_type = 'AORCM'
    dsout.realm = 'land'
    dsout.variable_id = infname
    dsout.version_realization = 'v2-r1'
    dsout.version_realization_info = 'none'
    dsout.activity_participation = 'DD'
    dsout.cohort = 'Registered'
    dsout.further_info_url = ('https://www.medcordex.eu/'
                              'Med-CORDEX-2_baseline-runs_protocol.pdf')
    dsout.label = 'RegCM-ES1-1'
    dsout.label_extended = dsout.source
    dsout.release_year = '2025'
    dsout.title = 'ICTP Regional Climate Coupled Model V1.1'
    dsout.references = \
        'https://github.com/graziano-giuliani/MED12-ocean-mit'
    dsout.model_revision = '1.1'
    dsout.history = now + ': Created by RegCM-ES1-1 model run'
    for a in nml.keys():
        dsout.setncattr(a, str(nml[a]))


def create_yearly(ncfile, dsin, var, spec, infname, grid, regular, cal):
    """New yearly file: coordinates and an empty time axis."""
    vin = dsin.variables[var]
    dsout = Dataset(ncfile, 'w')
    for name, dimension in dsin.dimensions.items():
        dsout.createDimension(
            name, (len(dimension) if not dimension.isunlimited() else None))
    for c in ('lon', 'lat', 'lon_bnds', 'lat_bnds'):
        if c in dsin.variables:
            copy_var(dsin, dsout, c)
    tin = dsin.variables['time']
    t = dsout.createVariable('time', 'f8', tin.dimensions)
    t.setncatts({k: tin.getncattr(k) for k in tin.ncattrs()})
    t.units = EPOCH_DAYS
    t.calendar = cal
    if 'time_bnds' in dsin.variables:
        tb = dsin.variables['time_bnds']
        b = dsout.createVariable('time_bnds', 'f8', tb.dimensions)
        b.units = EPOCH_DAYS
        b.calendar = cal
    xvar = dsout.createVariable(infname, 'f4', vin.dimensions,
                                fill_value=FILL, compression='zlib',
                                complevel=6, significant_digits=4)
    xvar.standard_name = spec.get(
        'standard_name', getattr(vin, 'standard_name', ''))
    xvar.long_name = spec.get('long_name', getattr(vin, 'long_name', var))
    xvar.units = spec['units']
    xvar.cell_methods = 'area: mean time: mean'
    if hasattr(vin, 'comment'):
        xvar.comment = vin.comment
    if not regular:
        xvar.coordinates = 'lat lon'
    set_globals(dsout, infname, grid)
    dsout.close()


def append_records(ncfile, dsin, var, spec, infname, times, bnds, last):
    """
    Append the records later than the last one in ncfile. Returns the
    number appended, and False if some record is before the last one of
    the file without being in it.
    """
    vin = dsin.variables[var]
    with Dataset(ncfile, 'a') as nc:
        old = nc.variables['time'][:]
        n = len(old)
        ok = True
        new = []
        for k, t in enumerate(times):
            if n and np.any(np.abs(old - t) < 1.e-6):
                continue                      # already there
            if n and t < old[-1]:
                print('  record', k, 'of', var, 'before the last one of',
                      os.path.basename(ncfile), ': not written')
                ok = False
                continue
            new.append(k)
        for k in new:
            nc.variables['time'][n] = times[k]
            if 'time_bnds' in nc.variables:
                nc.variables['time_bnds'][n, :] = bnds[k]
            # masked where the input has its fill value (off the network)
            nc.variables[infname][n] = np.ma.masked_invalid(
                vin[k] * spec['factor'])
            n += 1
        if new:
            created = getattr(nc, 'history', '').split('\n')[0]
            nc.history = (created + '\n' +
                          datetime.datetime.now().isoformat() +
                          ': records appended up to ' + last)
    return len(new), ok


try:
    nml = f90nml.read('chym.namelist')['iniparam']
except (OSError, KeyError):
    print('chym.namelist not found here: no model parameters in the files')
    nml = {}

for infile in sorted(sys.argv[1:]):
    dsin = Dataset(infile, 'r')
    tin = dsin.variables['time']
    cal = getattr(tin, 'calendar', 'standard')
    # time and bounds of the records on the common axis
    dates = cftime.num2date(tin[:], tin.units, cal)
    times = cftime.date2num(dates, EPOCH_DAYS, cal)
    if 'time_bnds' in dsin.variables:
        tb = cftime.num2date(dsin.variables['time_bnds'][:], tin.units, cal)
        bnds = np.array([cftime.date2num(list(b), EPOCH_DAYS, cal)
                         for b in tb])
    else:
        bnds = None
    first, last = dates_of(dsin)
    # the month is complete when the last record ends on the 1st of a month
    complete = bnds is not None and tb[-1][1].day == 1 and \
        tb[-1][1].month != tb[0][0].month
    lon = dsin.variables['lon']
    regular = lon.ndim == 1
    if regular:
        step = abs(float(lon[1] - lon[0]))
        grid = f'regular latitude-longitude grid, {step:.3f} degrees'
    else:
        grid = 'CHyM curvilinear grid'
    year = first.strftime('%Y')
    done = True
    for var in names.keys():
        if var not in dsin.variables:
            continue
        spec = names[var]
        infname = spec['esgf_name']

        opath = os.path.join(outpath, 'CORDEX-CMIP6', 'DD', domain, myinst,
                             gmodel, experiment, gmemb, 'RegCM-ES1-1',
                             'v2-r1', 'day', infname)
        os.makedirs(opath, exist_ok=True)
        prefix = (infname + '_' + domain + '_' + gmodel + '_' + experiment +
                  '_' + gmemb + '_' + myinst + '_RegCM-ES1-1_v2-r1_day_')
        found = sorted(glob.glob(os.path.join(opath, prefix + year +
                                              '*-*.nc')))
        if len(found) > 1:
            print('More than one file for', infname, year, ':', found)
            sys.exit(1)
        if found:
            ncfile = found[0]
            start = os.path.basename(ncfile)[len(prefix):].split('-')[0]
        else:
            start = first.strftime('%Y%m%d')
            ncfile = os.path.join(opath, prefix + start + '-' +
                                  last.strftime('%Y%m%d') + '.nc')
            create_yearly(ncfile, dsin, var, spec, infname, grid, regular,
                          cal)
        nnew, ok = append_records(ncfile, dsin, var, spec, infname, times,
                                  bnds, last.strftime('%Y%m%d'))
        done = done and ok
        # the name gives the last day in the file
        with Dataset(ncfile) as nc:
            t = nc.variables['time']
            tl = cftime.num2date(nc.variables['time_bnds'][-1, 1] - 0.5
                                 if 'time_bnds' in nc.variables
                                 else t[-1], t.units, t.calendar)
        newfile = os.path.join(opath, prefix + start + '-' +
                               tl.strftime('%Y%m%d') + '.nc')
        if newfile != ncfile:
            os.rename(ncfile, newfile)
        print(os.path.basename(newfile), ':', nnew, 'records appended')

    dsin.close()
    if complete and done:
        pdir = os.path.join(os.path.dirname(infile), 'processed')
        os.makedirs(pdir, exist_ok=True)
        shutil.move(infile, os.path.join(pdir, os.path.basename(infile)))
