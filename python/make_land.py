"""Simplified land polygons for the viewer (Douglas-Peucker on Natural Earth 10m countries).
usage: python make_land.py <ne_10m_countries.geojson> <out.geojson> [tolerance_deg]"""
import json, sys
import numpy as np

def dp(pts, tol):
    keep = np.zeros(len(pts), bool); keep[0] = keep[-1] = True
    stack = [(0, len(pts) - 1)]
    while stack:
        a, b = stack.pop()
        if b <= a + 1: continue
        seg = pts[b] - pts[a]; L = np.hypot(*seg)
        v = pts[a + 1:b] - pts[a]
        d = np.abs(seg[0] * v[:, 1] - seg[1] * v[:, 0]) / L if L > 0 else np.hypot(v[:, 0], v[:, 1])
        k = int(np.argmax(d))
        if d[k] > tol:
            m = a + 1 + k; keep[m] = True; stack += [(a, m), (m, b)]
    return pts[keep]

src, out = sys.argv[1], sys.argv[2]
tol = float(sys.argv[3]) if len(sys.argv) > 3 else 0.03
gj = json.load(open(src))
polys, npts = [], 0
for f in gj['features']:
    g = f['geometry']
    for poly in (g['coordinates'] if g['type'] == 'MultiPolygon' else [g['coordinates']]):
        rings = []
        for k, ring in enumerate(poly):
            r = dp(np.array(ring), tol)
            if len(r) < 4:
                if k == 0: break
                continue
            rings.append(np.round(r, 3).tolist()); npts += len(r)
        if rings: polys.append(rings)
json.dump({'type': 'FeatureCollection', 'features': [{'type': 'Feature', 'properties': {}, 'geometry': {'type': 'MultiPolygon', 'coordinates': polys}}]},
          open(out, 'w'), separators=(',', ':'))
print(len(polys), 'polygons', npts, 'points')
