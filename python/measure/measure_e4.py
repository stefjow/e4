"""usage: python measure/measure_e4.py <res> <n-points> [coeffs.npy [steps] | apex:O | apex:X | apex:M]
(no third argument: plain ISEA; apex:* are the comparison maps in altproj.py)"""
import sys, time
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 2)[0])
from e4 import Projection, Flow, HexGrid
from gridmetrics import summarize

res, n = int(sys.argv[1]), int(sys.argv[2])
spec = sys.argv[3] if len(sys.argv) > 3 else ''
if spec.startswith('apex:'):
    from altproj import ApexProjection
    proj = ApexProjection(spec[5:])
else:
    proj = Projection(Flow(np.load(spec), steps=int(sys.argv[4])) if spec else Flow())
flow = proj.flow
g = HexGrid(proj, res)
rng = np.random.default_rng(12345)  # same seed for every grid
v = rng.normal(size=(n, 3)); v /= np.linalg.norm(v, axis=1)[:, None]
t = time.time()
face, lat, centers = g.point_to_cell(v)
keys = g.cell_key(centers)
uniq = {}
for k, c in zip(keys, centers):
    uniq.setdefault(k, c)
# check: every sample point is closer (in the plane) to its own cell centre -> boundary must contain it; spot-check below
rings = [g.boundary(c, dens=4) for c in uniq.values()]
print(f"{len(uniq)} cells, {time.time() - t:.0f}s, grid has {g.n_cells()} cells, nominal area {510065621.7 / g.n_cells():.2f} km2")
name = f"E4 res {res} " + (spec if spec.startswith('apex:') else "ISEA" if flow.zero else spec.split('/')[-1])
m = summarize(name, rings, dens=1)
pent = [i for i, r in enumerate(rings) if len(r) == 5 * 2 * 4]
print("pentagons sampled:", len(pent), [f"{m[i,0]:.1f}" for i in pent])
