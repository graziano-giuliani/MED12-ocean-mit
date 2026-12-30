"""Volume, heat and salt transports through the straits.

For each section and month, from the face values of umo/vmo, uthmo/vthmo,
usltmo/vsltmo:
    net      sum over faces and levels                         (Sv)
    inflow   sum of the positive face/level values             (Sv)
    outflow  sum of the negative face/level values             (Sv)
    profile  net per level, summed over faces                  (Sv)
    heat     rho0 * cp * sum of the theta transport            (TW, 0 degC)
    salt     sum of the salinity transport                     (Sv g/kg)
Inflow and outflow from monthly means underestimate the values from
instantaneous fields, as in the other model studies that use monthly
output; the literature values in reference.py are of the same kind
(long-term means of the two layers).
"""

import numpy as np
import xarray as xr

from . import io

SV = 1.0e6


def transports(root, grid, sections, start=None, end=None, rho0=999.8,
               cp=3994.0, heat=True, salt=True):
    """Dataset of monthly transports for all sections."""
    pairs = {'vol': ('umo', 'vmo')}
    if heat:
        pairs['heat'] = ('uthmo', 'vthmo')
    if salt:
        pairs['salt'] = ('usltmo', 'vsltmo')
    arrays = {key: (io.open_var(root, u, start=start, end=end),
                    io.open_var(root, v, start=start, end=end))
              for key, (u, v) in pairs.items()}
    time = arrays['vol'][0]['time']
    depth = grid.RC
    out = xr.Dataset(coords={'time': time, 'depth': ('depth', depth)})
    names = list(sections)
    out = out.assign_coords(section=('section', names))
    res = {k: np.zeros((len(names), time.size)) for k in
           ('net', 'inflow', 'outflow', 'heat', 'salt')}
    prof = np.zeros((len(names), time.size, depth.size))
    full = (slice(0, grid.ny), slice(0, grid.nx))
    for t in range(time.size):
        # one full record per variable: the files are compressed by
        # record, so reading boxes would decompress it once per section
        rec = {key: (np.asarray(u.isel(time=t).values, np.float64)[None],
                     np.asarray(v.isel(time=t).values, np.float64)[None])
               for key, (u, v) in arrays.items()}
        for n, name in enumerate(names):
            sec = sections[name]
            f = sec.face_values(*rec['vol'], full)[0]
            res['net'][n, t] = f.sum() / SV
            res['inflow'][n, t] = f[f > 0].sum() / SV
            res['outflow'][n, t] = f[f < 0].sum() / SV
            prof[n, t] = f.sum(axis=1) / SV
            if heat:
                h = sec.face_values(*rec['heat'], full)[0]
                res['heat'][n, t] = rho0 * cp * h.sum() / 1.0e12
            if salt:
                s_ = sec.face_values(*rec['salt'], full)[0]
                res['salt'][n, t] = s_.sum() / SV
    units = {'net': 'Sv', 'inflow': 'Sv', 'outflow': 'Sv', 'heat': 'TW',
             'salt': 'Sv g kg-1'}
    for k, v in res.items():
        if (k == 'heat' and not heat) or (k == 'salt' and not salt):
            continue
        out[k] = (('section', 'time'), v, {'units': units[k]})
    out['profile'] = (('section', 'time', 'depth'), prof, {'units': 'Sv'})
    out['nfaces'] = ('section', [sections[n].nfaces for n in names])
    out['area'] = ('section', [sections[n].area() for n in names],
                   {'units': 'm2'})
    for n in names:
        out.attrs[f'{n}_comment'] = sections[n].comment
    out.attrs['heat_reference'] = 'heat transport referenced to 0 degC'
    return out
