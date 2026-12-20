"""Find an icosahedron orientation that keeps all 12 vertices (the 12 pentagon cells) far from land.
usage: python orient.py <countries.geojson> [n_candidates]
Land mask: Natural Earth countries, rasterised at 0.25 deg; distance = great-circle distance to the nearest land cell."""
import json, sys
import numpy as np
from matplotlib.path import Path
from scipy.spatial import cKDTree

STEP = 0.25
gj = json.load(open(sys.argv[1]))
lon = np.arange(-180 + STEP / 2, 180, STEP); lat = np.arange(-90 + STEP / 2, 90, STEP)
LON, LAT = np.meshgrid(lon, lat)
land = np.zeros(LON.shape, bool)
for feat in gj['features']:
    g = feat['geometry']
    polys = g['coordinates'] if g['type'] == 'MultiPolygon' else [g['coordinates']]
    for poly in polys:
        ring = np.array(poly[0])
        x0, y0 = ring.min(0); x1, y1 = ring.max(0)
        i0, i1 = np.searchsorted(lat, y0), np.searchsorted(lat, y1)
        j0, j1 = np.searchsorted(lon, x0), np.searchsorted(lon, x1)
        if i1 <= i0 or j1 <= j0:
            continue
        sub = np.c_[LON[i0:i1, j0:j1].ravel(), LAT[i0:i1, j0:j1].ravel()]
        land[i0:i1, j0:j1] |= Path(ring).contains_points(sub).reshape(i1 - i0, j1 - j0)
# Antarctica is a feature in the Natural Earth countries file
print(f"land fraction (area weighted): {(land * np.cos(np.radians(LAT))).sum() / np.cos(np.radians(LAT)).sum():.3f}")
xyz = lambda la, lo: np.stack([np.cos(np.radians(la)) * np.cos(np.radians(lo)), np.cos(np.radians(la)) * np.sin(np.radians(lo)), np.sin(np.radians(la))], -1)
tree = cKDTree(xyz(LAT[land], LON[land]))

import e4

def verts(lat0, lon0, az):
    e4.VERT0_LAT, e4.VERT0_LON, e4.VERT0_AZ = lat0, lon0, az
    return e4._icosahedron()[0]

def min_dist_km(V):
    d, _ = tree.query(V)
    return 2 * np.arcsin(d / 2) * 6371.0, d

std = verts(58.28252559, 11.25, 0.0)
km, _ = min_dist_km(std)
print("standard ISEA orientation, distance of each vertex to land (km):", np.round(np.sort(km)).astype(int))

dym = np.array([[64.7, 10.5362], [2.30089, -5.24539], [10.44728, 58.15771], [39.1, 122.3], [50.10304, -143.47849], [23.71704, -67.13233]])
dym = np.r_[dym, dym]
dymx = xyz(dym[:, 0], dym[:, 1]); dymx[6:] = -dymx[:6]
print("Fuller Dymaxion orientation (check), distance to land (km):", np.round(np.sort(min_dist_km(dymx)[0])).astype(int))
rng = np.random.default_rng(0)
n = int(sys.argv[2]) if len(sys.argv) > 2 else 20000
best = (-1, None)
for _ in range(n):
    la = np.degrees(np.arcsin(rng.uniform(-1, 1))); lo = rng.uniform(-180, 180); az = rng.uniform(0, 72)
    m = min_dist_km(verts(la, lo, az))[0].min()
    if m > best[0]:
        best = (m, (la, lo, az))
# local refinement
m0, p = best
for scale in (2.0, 0.5, 0.1):
    for _ in range(2000):
        q = (np.clip(p[0] + rng.normal() * scale, -89.9, 89.9), p[1] + rng.normal() * scale, p[2] + rng.normal() * scale)
        m = min_dist_km(verts(*q))[0].min()
        if m > m0:
            m0, p = m, q
V = verts(*p)
km, _ = min_dist_km(V)
print(f"best orientation: VERT0_LAT={p[0]:.6f} VERT0_LON={p[1]:.6f} VERT0_AZ={p[2]:.6f}")
print("distance of each vertex to land (km):", np.round(np.sort(km)).astype(int))
for v, k in zip(V, km):
    print(f"  {np.degrees(np.arcsin(v[2])):8.3f} {np.degrees(np.arctan2(v[1], v[0])):9.3f}  {k:6.0f} km")
