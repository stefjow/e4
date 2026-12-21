"""Consistency tests: point lies inside its cell polygon; pentagon areas; equal-area via Jacobian."""
import sys
import numpy as np
from matplotlib.path import Path
from e4 import *
from gridmetrics import laea, cell_metrics
from checks import jac_stats

flow = Flow(np.load(sys.argv[1]), steps=4) if len(sys.argv) > 1 else Flow()
proj = Projection(flow)
jac_stats(proj, n=20000)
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
