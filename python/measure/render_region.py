"""Side-by-side picture: A5 cells vs equal-area hexagon grid(s) over Austria, coloured by elongation.
usage: python measure/render_region.py <a5.json> <res> <out.png> [coeffs.npy ...]
(make the A5 json with: node measure/region_a5.mjs 9 11.0 19.0 45.6 50.0 0.03 <a5.json>)
"""
import json, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
sys.path.insert(0, __file__.rsplit('/', 2)[0])
from gridmetrics import lonlat_to_xyz, laea, cell_metrics, R_EARTH
from e4 import Projection, Flow, HexGrid

LON0, LON1, LAT0, LAT1 = 13.3, 16.7, 46.8, 48.7
C = lonlat_to_xyz(np.array([[15.0, 47.75]]))[0]

a5 = [lonlat_to_xyz(np.array(r)) for r in json.load(open(sys.argv[1]))]
res, out = int(sys.argv[2]), sys.argv[3]
panels = [("A5 (res 9)", a5)]
lon, lat = np.meshgrid(np.arange(LON0, LON1, 0.04), np.arange(LAT0, LAT1, 0.04))
pts = lonlat_to_xyz(np.c_[lon.ravel(), lat.ravel()])
for spec in [None] + sys.argv[4:]:
    flow = Flow(np.load(spec), steps=4) if spec else Flow()
    g = HexGrid(Projection(flow), res)
    _, _, centers = g.point_to_cell(pts)
    uniq = dict(zip(g.cell_key(centers), centers))
    name = f"hexagons res {res}, " + ("ISEA (Snyder)" if spec is None else "E4")
    panels.append((name, [g.boundary(c, dens=3) for c in uniq.values()]))

fig, axes = plt.subplots(1, len(panels), figsize=(6 * len(panels), 5.2))
cmap, norm = plt.get_cmap('magma_r'), matplotlib.colors.Normalize(1.0, 1.8)
for ax, (name, rings) in zip(axes, panels):
    polys, els = [], []
    for r in rings:
        polys.append(laea(r, C) * R_EARTH)
        els.append(cell_metrics(r, 1)[2])
    els = np.array(els)
    pc = PolyCollection(polys, facecolors=cmap(norm(els)), edgecolors="white", linewidths=0.8)
    ax.add_collection(pc)
    ax.set_xlim(-100, 100); ax.set_ylim(-85, 85); ax.set_aspect('equal')
    ax.set_title(f"{name}\nmedian elongation {np.median(els):.2f}", fontsize=11)
    ax.set_xticks([]); ax.set_yticks([])
fig.colorbar(matplotlib.cm.ScalarMappable(norm, cmap), ax=axes, shrink=0.8, label='elongation (1 = round)')
fig.savefig(out, dpi=110, bbox_inches='tight')
print("wrote", out)
