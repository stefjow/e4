"""Consistency tests: equal area via the Jacobian; closed form vs the general construction in measure/altproj.py;
point lies inside its cell polygon; pentagon areas. usage: python test_grid.py"""
import sys
import numpy as np
from matplotlib.path import Path
from e4 import *
from gridmetrics import laea, cell_metrics
from checks import jac_stats

proj = Projection()
jac_stats(proj, n=20000)
sys.path.insert(0, __file__.rpartition('/')[0] + '/measure' if '/' in __file__ else 'measure')
from altproj import ApexProjection
w = np.random.default_rng(4).normal(size=(200000, 3)); w /= np.linalg.norm(w, axis=1)[:, None]
(f1, xy1), (f2, xy2) = proj.forward(w), ApexProjection('X').forward(w)
print(f"closed form vs general construction: same faces {(f1 == f2).all()}, max difference {np.abs(xy1 - xy2).max():.1e}, "
      f"inverse {np.abs(proj.inverse(f1, xy1) - w).max():.1e}")
g = HexGrid(proj, 6)
rng = np.random.default_rng(3)
v = rng.normal(size=(1500, 3)); v /= np.linalg.norm(v, axis=1)[:, None]
_, _, centers = g.point_to_cell(v)
bad = 0
for p, c in zip(v, centers):
    ring = g.boundary(c, dens=4)
    P = laea(np.vstack([ring, p]), c)
    bad += not Path(P[:-1]).contains_point(P[-1])
print(f"point-in-own-cell failures: {bad}/1500")
hexA = 4 * np.pi / (10 * g.n ** 2) * R_EARTH_KM ** 2   # planar hexagon area -> km2 (pentagons 5/6)
for vi in range(12):
    _, _, c = g.point_to_cell(VERTS[vi][None])
    ring = g.boundary(c[0], dens=8)
    A, ipq, el = cell_metrics(ring, 1)
    if vi < 3:
        print(f"vertex {vi}: {len(ring)//16} corners, area/hexagon {A / hexA:.5f}, elong {el:.3f}")
# ids that must never change (../test/frozen_ids.json, never regenerated)
import json
from pathlib import Path
F = json.loads((Path(__file__).parent.parent / 'test/frozen_ids.json').read_text())
wrong = sum(f'{lonlat_to_id([p["lonlat"]], int(r))[0]:016x}' != i for p in F['points'] for r, i in p['ids'].items())
wrong += sum(f'{lonlat_to_id([c["centre"]], c["res"])[0]:016x}' != c['id'] for c in F['cells'])
print(f"frozen ids: {wrong} wrong of {sum(len(p['ids']) for p in F['points']) + len(F['cells'])}")
assert wrong == 0
