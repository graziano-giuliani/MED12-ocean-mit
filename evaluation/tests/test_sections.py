"""Synthetic checks of the sections, the basin partition and the budget
sides: two basins joined by a strait of two cells in a land wall."""

import os
import sys

import numpy as np
import xarray as xr

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))

from medeval import grid as mgrid, sections as msec, regions as mreg
from medeval import budget as mbudget

NZ, NY, NX = 3, 20, 30


def make_grid():
    lon = np.linspace(0.0, 2.9, NX)
    lat = np.linspace(40.0, 41.9, NY)
    XC, YC = np.meshgrid(lon, lat)
    h = np.ones((NZ, NY, NX))
    h[:, :, 15] = 0.0            # wall at i = 15 ...
    h[:, 9:11, 15] = 1.0         # ... with a strait at j = 9, 10
    h[2, 9, 15] = 0.0            # only two levels at j = 9
    h[:, 0, :] = h[:, -1, :] = 0.0
    h[:, :, 0] = h[:, :, -1] = 0.0
    hw = h.copy(); hw[:, :, 1:] = np.minimum(h[:, :, 1:], h[:, :, :-1])
    hs = h.copy(); hs[:, 1:, :] = np.minimum(h[:, 1:, :], h[:, :-1, :])
    ds = xr.Dataset({
        'XC': (('j', 'i'), XC), 'YC': (('j', 'i'), YC),
        'XG': (('j', 'i'), XC - 0.05), 'YG': (('j', 'i'), YC - 0.05),
        'RAC': (('j', 'i'), np.full((NY, NX), 1.0e8)),
        'DXG': (('j', 'i'), np.full((NY, NX), 1.0e4)),
        'DYG': (('j', 'i'), np.full((NY, NX), 2.0e4)),
        'DXC': (('j', 'i'), np.full((NY, NX), 1.0e4)),
        'DYC': (('j', 'i'), np.full((NY, NX), 1.0e4)),
        'Depth': (('j', 'i'), h.sum(0) * 10.0),
        'hFacC': (('k', 'j', 'i'), h), 'hFacW': (('k', 'j', 'i'), hw),
        'hFacS': (('k', 'j', 'i'), hs),
        'DRF': (('k',), np.full(NZ, 10.0)),
        'RC': (('k',), np.array([5.0, 15.0, 25.0])),
        'RF': (('kp1',), np.array([0.0, 10.0, 20.0, 30.0])),
    })
    return mgrid.Grid(ds)


def strait(g):
    lon = 0.5 * (g.XC[0, 14] + g.XC[0, 16])
    return msec.Section('S', g, p1=(lon, 40.0), p2=(lon, 41.9),
                        towards=(2.5, 41.0))


def test_faces_and_sign():
    g = make_grid()
    s = strait(g)
    ju, iu, su = s.u
    # the line is between i = 15 and 16 or 14 and 15: one u face per wet
    # row of the strait, both positive (eastward = towards)
    assert sorted(ju.tolist()) == [9, 10]
    assert np.all(su == 1.0)
    assert s.v[0].size == 0


def test_transport_uniform_flow():
    g = make_grid()
    s = strait(g)
    # umo = hFacW * u, with u = 1 m/s everywhere eastward
    u = (g.hFacW * 1.0)[None]
    v = np.zeros_like(u)
    full = (slice(0, NY), slice(0, NX))
    f = s.face_values(u, v, full)
    # 5 wet face-levels of 2e4 m x 10 m
    assert np.isclose(f.sum(), 5 * 2.0e4 * 10.0)
    assert np.isclose(s.area(), 5 * 2.0e4 * 10.0)


def test_partition_and_sides(monkeypatch):
    g = make_grid()
    s = strait(g)
    monkeypatch.setattr(mreg, 'BASINS', {'West': (0.5, 41.0),
                                         'East': (2.5, 41.0)})
    labels, names = mreg.basins(g, {'S': s}, walls=('S',))
    assert names == ['West', 'East']
    assert mreg.unassigned(g, labels) == 0
    sides = mbudget.strait_sides({'S': s}, labels, names)
    assert sides['S'] == ('West', 'East')


def test_leak_is_detected(monkeypatch):
    g = make_grid()
    s = strait(g)
    monkeypatch.setattr(mreg, 'BASINS', {'West': (0.5, 41.0),
                                         'East': (2.5, 41.0)})
    try:
        mreg.basins(g, {'S': s}, walls=())
    except ValueError as e:
        assert 'connected' in str(e)
    else:
        raise AssertionError('leak not detected')


def test_layer_weights():
    g = make_grid()
    w = g.layer_weights(0.0, 15.0)
    # first level whole, second half
    assert np.allclose(w[0], g.volume[0])
    assert np.allclose(w[1], 0.5 * g.volume[1])
    assert np.allclose(w[2], 0.0)
