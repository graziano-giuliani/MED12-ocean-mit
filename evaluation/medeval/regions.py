"""Basins and sub-basins on the model grid.

Basins are cut by the strait sections themselves: the surface wet cells
are connected through their open faces, the faces of the wall sections are
removed, and each connected part is named by a seed point.  The basin
boundaries are therefore exactly the faces where the strait transports are
computed, and budgets close without gaps.

Sub-basins (Alboran, Balearic, Ligurian, Tyrrhenian, Adriatic, Ionian,
Aegean, Levantine, ...) come from the IHO polygons in Mediterraneo.shp; wet
cells that fall between polygons on the coast take the nearest sub-basin
of the same basin.
"""

import numpy as np
from scipy import ndimage
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

WALLS = ('Gibraltar', 'Sicily', 'Messina', 'Otranto', 'Dardanelles',
         'Bosphorus')

# seed points (lon, lat) inside each basin
BASINS = {
    'Atlantic':  (-8.0, 36.0),
    'WMED':      (5.0, 39.5),
    'EMED':      (25.0, 34.0),
    'Adriatic':  (15.0, 43.0),
    'Marmara':   (28.0, 40.8),
    'BlackSea':  (34.0, 43.5),
}

# composite regions used by the diagnostics
COMPOSITES = {
    'MED': ('WMED', 'EMED', 'Adriatic'),
}

SHAPE_NAMES = {
    'ALBORAN SEA': 'Alboran',
    'BALEARIC SEA': 'Balearic',
    'LIGURIAN SEA': 'Ligurian',
    'TYRRHENIAN SEA': 'Tyrrhenian',
    'MEDITERRANEAN SEA, WESTERN BASIN': 'Algero-Provencal',
    'STRAIT OF SICILY': 'SicilyChannel',
    'ADRIATIC SEA': 'Adriatic',
    'IONIAN SEA': 'Ionian',
    'AEGEAN SEA': 'Aegean',
    'MEDITERRANEAN SEA, EASTERN BASIN': 'Levantine',
    'STRAIT OF GIBRALTAR': 'Gibraltar',
    'SEA OF MARMARA': 'Marmara',
    'BLACK SEA': 'BlackSea',
    'SEA OF AZOV': 'Azov',
}


def basins(grid, sections, walls=WALLS):
    """Label the surface wet cells by basin.

    Returns (labels, names): labels is an int array, -1 on land and on
    wet cells not connected to any seed; names[k] is the name of label k.
    Raises if two seeds end up in the same part (a section leaks).
    """
    ny, nx = grid.wet.shape
    index = -np.ones((ny, nx), dtype=np.int64)
    index[grid.wet] = np.arange(grid.wet.sum())
    blocked_u = np.zeros((ny, nx), bool)
    blocked_v = np.zeros((ny, nx), bool)
    for name in walls:
        ju, iu, _ = sections[name].u
        jv, iv, _ = sections[name].v
        blocked_u[ju, iu] = True
        blocked_v[jv, iv] = True
    rows, cols = [], []
    # u faces (j, i): (j, i-1) -- (j, i)
    ok = grid.wet[:, :-1] & grid.wet[:, 1:] & ~blocked_u[:, 1:]
    rows.append(index[:, :-1][ok]); cols.append(index[:, 1:][ok])
    # v faces (j, i): (j-1, i) -- (j, i)
    ok = grid.wet[:-1, :] & grid.wet[1:, :] & ~blocked_v[1:, :]
    rows.append(index[:-1, :][ok]); cols.append(index[1:, :][ok])
    rows, cols = np.concatenate(rows), np.concatenate(cols)
    n = int(grid.wet.sum())
    graph = coo_matrix((np.ones(rows.size), (rows, cols)), shape=(n, n))
    _, comp = connected_components(graph, directed=False)
    part = -np.ones((ny, nx), dtype=np.int64)
    part[grid.wet] = comp

    labels = -np.ones((ny, nx), dtype=np.int64)
    names = []
    seen = {}
    for k, (bname, (lon, lat)) in enumerate(BASINS.items()):
        j, i = grid.nearest(lon, lat)
        if not grid.wet[j, i]:
            raise ValueError(f'seed of {bname} is on land')
        c = part[j, i]
        if c in seen:
            raise ValueError(f'{bname} and {seen[c]} are connected: '
                             'a section does not close its strait')
        seen[c] = bname
        labels[part == c] = k
        names.append(bname)
    return labels, names


def unassigned(grid, labels):
    """Number of wet cells in no basin (isolated cells, lakes)."""
    return int((grid.wet & (labels < 0)).sum())


def basin_masks(labels, names):
    masks = {n: labels == k for k, n in enumerate(names)}
    for cname, parts in COMPOSITES.items():
        masks[cname] = np.logical_or.reduce([masks[p] for p in parts])
    return masks


def subbasins(grid, shapefile, labels):
    """Sub-basin label of each wet cell from the IHO polygons.

    Returns (sub, names).  Wet cells outside every polygon take the label
    of the nearest labelled cell (coastal cells and cells of the Atlantic
    box take whatever is nearest, so use them only within the basins).
    """
    import geopandas
    import regionmask
    gdf = geopandas.read_file(shapefile)
    gdf['name'] = [SHAPE_NAMES.get(s, s) for s in gdf['SUB_REGION']]
    regs = regionmask.from_geopandas(gdf, names='name', abbrevs='_from_name')
    m = regs.mask(grid.XC, grid.YC).values   # NaN outside, else number
    names = list(regs.names)
    sub = np.where(np.isfinite(m), m, -1).astype(np.int64)
    sub[~grid.wet] = -1
    # fill coastal wet cells outside polygons from the nearest labelled one
    missing = grid.wet & (sub < 0) & (labels >= 0)
    if missing.any():
        _, (jj, ii) = ndimage.distance_transform_edt(sub < 0,
                                                     return_indices=True)
        sub[missing] = sub[jj[missing], ii[missing]]
    sub[labels < 0] = -1
    return sub, names


def subbasin_masks(sub, names, basin_mask_med):
    """Sub-basin masks restricted to the Mediterranean proper."""
    out = {}
    for k, n in enumerate(names):
        m = (sub == k) & basin_mask_med
        if m.any():
            out[n] = m
    return out
