"""Strait sections on the native MITgcm faces.

A section is a straight line from p1 to p2, both on land, and a point
`towards` in the basin that positive transports go into.  The faces of the
section are the u and v faces whose two cells lie on opposite sides of the
line and whose position along it is between p1 and p2.  Because the cells
change side only once along each grid line, these faces make a closed
staircase cut across the strait, and the sums over them are exact.

umo and vmo (UVELMASS, VVELMASS) are hFac * velocity on the faces, so the
volume transport across a face is umo * dyG * drF (u) or vmo * dxG * drF (v).
uthmo/vthmo and usltmo/vsltmo are on the same faces.
"""

import numpy as np

# Positive towards the 'towards' point.  End points are on land in the
# model mask (checked against hFacC, see check_sections in regions.py).
SECTIONS = {
    'Gibraltar':   dict(p1=(-5.72, 36.50), p2=(-5.72, 35.50),
                        towards=(-3.0, 36.5),
                        comment='Camarinal sill longitude; positive into '
                                'the Mediterranean'),
    'Sicily':      dict(p1=(10.95, 36.95), p2=(12.75, 37.75),
                        towards=(15.0, 35.0),
                        comment='Cape Bon to Sicily; positive into the '
                                'eastern basin'),
    'Messina':     dict(p1=(15.45, 38.18), p2=(15.80, 38.18),
                        towards=(15.5, 37.5),
                        comment='positive into the Ionian'),
    'Corsica':     dict(p1=(9.35, 42.95), p2=(10.60, 42.95),
                        towards=(9.5, 43.5),
                        comment='Corsica to Tuscany; positive northward '
                                'into the Ligurian'),
    'Otranto':     dict(p1=(18.30, 40.05), p2=(19.60, 40.45),
                        towards=(18.5, 41.5),
                        comment='positive into the Adriatic'),
    'Dardanelles': dict(p1=(26.30, 40.145), p2=(26.55, 40.145),
                        towards=(27.5, 40.7),
                        comment='positive into the Sea of Marmara'),
    'Bosphorus':   dict(p1=(28.95, 41.145), p2=(29.20, 41.145),
                        towards=(31.0, 43.0),
                        comment='positive into the Black Sea'),
}

EARTH_KM_PER_DEG = 111.195


def _local_xy(lon, lat, lon0, lat0):
    x = (lon - lon0) * np.cos(np.deg2rad(lat0)) * EARTH_KM_PER_DEG
    y = (lat - lat0) * EARTH_KM_PER_DEG
    return x, y


class Section:
    """Faces of one section and the sign of each one."""

    def __init__(self, name, grid, p1, p2, towards, comment='', margin=0.0):
        self.name = name
        self.comment = comment
        self.p1, self.p2, self.towards = p1, p2, towards
        lon0, lat0 = 0.5 * (p1[0] + p2[0]), 0.5 * (p1[1] + p2[1])
        x, y = _local_xy(grid.XC, grid.YC, lon0, lat0)
        x1, y1 = _local_xy(p1[0], p1[1], lon0, lat0)
        x2, y2 = _local_xy(p2[0], p2[1], lon0, lat0)
        length = np.hypot(x2 - x1, y2 - y1)
        ax, ay = (x2 - x1) / length, (y2 - y1) / length
        nx, ny = -ay, ax
        xt, yt = _local_xy(towards[0], towards[1], lon0, lat0)
        if (xt - x1) * nx + (yt - y1) * ny < 0:
            nx, ny = -nx, -ny
        side = (x - x1) * nx + (y - y1) * ny
        along = ((x - x1) * ax + (y - y1) * ay) / length
        inside = (along >= -margin) & (along <= 1 + margin)
        # cells far from the line cannot share a face that crosses it
        near = np.abs(side) < 30.0
        pos = side > 0
        wet = grid.wet

        # u face (j, i) between (j, i-1) and (j, i)
        a, b = np.s_[:, :-1], np.s_[:, 1:]
        cross = ((pos[a] != pos[b]) & inside[a] & inside[b] &
                 near[a] & near[b] & wet[a] & wet[b])
        ju, iu = np.nonzero(cross)
        iu = iu + 1
        # flow in +i goes from (j, i-1) to (j, i): positive if (j, i) is
        # on the positive side
        su = np.where(pos[ju, iu], 1.0, -1.0)

        # v face (j, i) between (j-1, i) and (j, i)
        a, b = np.s_[:-1, :], np.s_[1:, :]
        cross = ((pos[a] != pos[b]) & inside[a] & inside[b] &
                 near[a] & near[b] & wet[a] & wet[b])
        jv, iv = np.nonzero(cross)
        jv = jv + 1
        sv = np.where(pos[jv, iv], 1.0, -1.0)

        self.u = (ju, iu, su)
        self.v = (jv, iv, sv)
        # face areas per level: length * drF * hFac is already in umo
        self.u_len = grid.DYG[ju, iu]
        self.v_len = grid.DXG[jv, iv]
        self.u_hfac = grid.hFacW[:, ju, iu]
        self.v_hfac = grid.hFacS[:, jv, iv]
        self.drf = grid.DRF
        # cells on each side, used as walls by the basin partition
        self.u_cells = ((ju, iu - 1), (ju, iu))
        self.v_cells = ((jv - 1, iv), (jv, iv))

    @property
    def nfaces(self):
        return self.u[0].size + self.v[0].size

    def box(self, pad=1):
        """j and i slices that hold all the faces of the section."""
        js = np.concatenate([self.u[0], self.v[0], self.v[0] - 1])
        is_ = np.concatenate([self.u[1], self.u[1] - 1, self.v[1]])
        return (slice(max(js.min() - pad, 0), js.max() + pad + 1),
                slice(max(is_.min() - pad, 0), is_.max() + pad + 1))

    def area(self):
        """Wet area of the section (m2), from the grid."""
        return (np.nansum(self.u_hfac * self.drf[:, None] * self.u_len) +
                np.nansum(self.v_hfac * self.drf[:, None] * self.v_len))

    def depth_profile_area(self):
        """Wet area per level (m2)."""
        return (np.nansum(self.u_hfac * self.u_len, axis=1) +
                np.nansum(self.v_hfac * self.v_len, axis=1)) * self.drf

    def face_values(self, ufield, vfield, box):
        """Signed per-face values * face length * drF, shape (t, k, face).

        ufield, vfield: numpy arrays (t, k, ny_box, nx_box) cut with box.
        """
        j0, i0 = box[0].start, box[1].start
        ju, iu, su = self.u
        jv, iv, sv = self.v
        fu = ufield[:, :, ju - j0, iu - i0] * (su * self.u_len)
        fv = vfield[:, :, jv - j0, iv - i0] * (sv * self.v_len)
        f = np.concatenate([fu, fv], axis=-1) * self.drf[None, :, None]
        return np.nan_to_num(f)


def build_all(grid, names=None):
    names = names or list(SECTIONS)
    return {n: Section(n, grid, **SECTIONS[n]) for n in names}
