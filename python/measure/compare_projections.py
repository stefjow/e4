"""Shape distortion of equal-area icosahedron face maps: ISEA, RTEA, IVEA (altproj.py) and E4.

For each map: the ratio of the two principal scale factors at random points (= the elongation of a small cell there,
whatever the lattice) and the maximum angular deformation omega. Also how far E4's map is from each of the others.
usage: python measure/compare_projections.py [n-points]"""
import sys
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 2)[0])
from e4 import Projection, Flow, R_IN, R_EARTH_KM
from altproj import ApexProjection

n = int(sys.argv[1]) if len(sys.argv) > 1 else 400000
rng = np.random.default_rng(2026)
v = rng.normal(size=(n, 3)); v /= np.linalg.norm(v, axis=1)[:, None]
e1 = np.cross([0, 0, 1.0], v); e1 /= np.linalg.norm(e1, axis=1)[:, None]
e2 = np.cross(v, e1)
maps = [('ISEA (Snyder 1992), great circles through the face centre straight', ApexProjection('O')),
        ('RTEA, great circles through the edge midpoint straight', ApexProjection('M')),
        ('IVEA, great circles through the vertex straight', ApexProjection('X')),
        ('E4', Projection(Flow(np.load(__file__.rsplit('/', 2)[0] + '/fits/deg2_p4.npy'), steps=4)))]
h, edge = 1e-6, 2 * np.sqrt(3) * R_IN
face_e4, xy_e4 = maps[-1][1].forward(v)
print(f"{n} random points; scale ratio = elongation of a small cell\n")
print(f"{'map':72s} scale ratio median / p90 / p99 / max    omega max   area error   E4 minus this map: median / max")
for name, p in maps:
    face, xy = p.forward(v)
    J, ok = np.zeros((n, 2, 2)), np.ones(n, bool)
    for k, e in enumerate((e1, e2)):                       # central differences; skip points next to a face edge
        fp, xp = p.forward(v + h * e); fm, xm = p.forward(v - h * e)
        ok &= (fp == face) & (fm == face)
        J[:, :, k] = (xp - xm) / (2 * h)
    sv = np.linalg.svd(J[ok], compute_uv=False)
    ratio = sv[:, 0] / sv[:, 1]
    omega = np.degrees(2 * np.arcsin((sv[:, 0] - sv[:, 1]) / (sv[:, 0] + sv[:, 1])))
    det = np.median(np.abs(sv[:, 0] * sv[:, 1] - 1))
    d = np.linalg.norm(xy - xy_e4, axis=1) * R_EARTH_KM
    q = lambda x: np.percentile(ratio, x)
    print(f"{name:72s} {q(50):.3f} / {q(90):.3f} / {q(99):.3f} / {ratio.max():.3f}            {omega.max():5.2f} deg   {det:.1e}      {np.median(d):5.1f} km / {d.max():5.1f} km")
print(f"\n(distances in the face plane, where a face edge is {edge * R_EARTH_KM:.0f} km long)")
