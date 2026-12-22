"""Reference vectors for the TypeScript port (../test/reference.json)."""
import json
from pathlib import Path
import numpy as np
from e4 import Projection, HexGrid, VERTS, FACES, VERT0_LAT, VERT0_LON, VERT0_AZ, lonlat_to_xyz, xyz_to_lonlat, lonlat_to_id, id_to_lonlat

HERE = Path(__file__).parent
proj = Projection()
rng = np.random.default_rng(99)
v = rng.normal(size=(500, 3)); v /= np.linalg.norm(v, axis=1)[:, None]
face, xy = proj.forward(v)
back = proj.inverse(face, xy)
ref = dict(orientation=[VERT0_LAT, VERT0_LON, VERT0_AZ],
           verts=VERTS.tolist(), faces=FACES.tolist(),
           points=v.tolist(), face=face.tolist(), xy=xy.tolist(), back=back.tolist(), cells={}, rings={})
for res in (3, 9, 15):
    g = HexGrid(proj, res)
    f, lat, c = g.point_to_cell(v)
    ref['cells'][res] = dict(face=f.tolist(), lat=lat.tolist(), center=c.tolist())
g = HexGrid(proj, 6)
_, lat, c = g.point_to_cell(v[:25])
ref['rings']['6'] = [g.boundary(cc, dens=1).tolist() for cc in c]
ref['rings']['6d3'] = [g.boundary(cc, dens=3).tolist() for cc in c[:10]]
_, ce, _ = None, None, None
# a cell on a face edge and one next to a vertex, dense
from e4 import from_bary
cedge = proj.inverse(np.array([0, 5, 7]), from_bary(np.array([[0, 20, 44], [3, 0, 61], [63, 1, 0]]) / 64.0))
ref['rings']['6edge_d3'] = [g.boundary(cc, dens=3).tolist() for cc in cedge]
_, _, cv = g.point_to_cell(VERTS[:2])
ref['rings']['6pent'] = [g.boundary(cc, dens=1).tolist() for cc in cv]
# optional equal-area pentagons: cells of the same points, and rings at a vertex and next to it
ref['equal_pentagons'] = {}
for res in (2, 6, 13):
    ge = HexGrid(proj, res, equal_pentagons=True)
    near = proj.inverse(np.array([0, 3, 11]), from_bary(np.array([[2 ** res - 1, 1, 0], [1, 2 ** res - 2, 1], [0.4, 0.3, 2 ** res - 0.7]]) / 2.0 ** res))
    pts = np.r_[v[:200], VERTS, near]
    _, _, ce = ge.point_to_cell(pts)
    ref['equal_pentagons'][res] = dict(points=pts.tolist(), center=ce.tolist(), rings=[ge.boundary(cc, dens=2).tolist() for cc in ce[200:]])
# WGS84 lon/lat -> authalic sphere, with the poles, the equator and 45 degrees
ll = np.c_[rng.uniform(-180, 180, 200), np.degrees(np.arcsin(rng.uniform(-1, 1, 200)))]
ll = np.r_[ll, [[0, 90], [10, -90], [-120, 0], [16.37, 48.21], [77, 45], [-33, -45]]]
ref['lonlat'], ref['lonlat_xyz'] = ll.tolist(), lonlat_to_xyz(ll).tolist()
# cell ids: random points, and points on lattice positions of face edges and vertices, where a cell can be written in several faces
edge = [((n - k) * VERTS[u] + k * VERTS[w]) for f in FACES for u, w in ((f[0], f[1]), (f[1], f[2]), (f[2], f[0])) for n, k in ((8, 1), (8, 4), (8, 7))]
edge = np.array(edge) / np.linalg.norm(edge, axis=1)[:, None]
pl = np.r_[ll, xyz_to_lonlat(np.r_[edge, VERTS])]
ref['ids'] = dict(lonlat=pl.tolist(), res={})
for res in (0, 1, 2, 3, 6, 9, 10, 13, 14, 20, 26):
    ids = lonlat_to_id(pl, res)
    ref['ids']['res'][res] = dict(id=[f'{i:016x}' for i in ids], center=id_to_lonlat(ids).tolist())
json.dump(ref, open(HERE.parent / 'test/reference.json', 'w'))
print('ok', len(ref['rings']['6']))
