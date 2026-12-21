"""Shape and area metrics for grid cells given as rings of unit vectors on the authalic sphere
(lonlat_to_xyz turns WGS84 lon/lat rings into such vectors, so the areas are areas on the WGS84 ellipsoid).

Each cell is projected to a Lambert azimuthal equal-area plane centred on the cell,
so areas are exact and shapes are undistorted to second order for small cells.

elongation = sqrt(lambda_max / lambda_min) of the polygon's second-moment tensor
             (1.0 for regular hexagons/pentagons/squares)
ipq        = 4*pi*A / P^2, isoperimetric quotient (hexagon 0.907, pentagon 0.865)
"""
import numpy as np
from e4 import lonlat_to_xyz, R_EARTH_KM as R_EARTH  # noqa: F401  (re-exported for the measure scripts)


def densify(xyz, k=8):
    """Insert k-1 great-circle points on each edge of a closed ring (no repeated end point)."""
    out = []
    for a, b in zip(xyz, np.roll(xyz, -1, axis=0)):
        for t in np.arange(k) / k:
            p = (1 - t) * a + t * b
            out.append(p / np.linalg.norm(p))
    return np.array(out)


def laea(xyz, c):
    """Lambert azimuthal equal-area projection of unit vectors xyz around unit vector c."""
    e1 = np.cross(np.eye(3)[np.argmin(np.abs(c))], c)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(c, e1)
    cz = xyz @ c
    k = np.sqrt(2.0 / (1.0 + cz))
    return np.stack([k * (xyz @ e1), k * (xyz @ e2)], axis=1)


def polygon_metrics(P):
    """Area, perimeter, elongation of a planar polygon (n,2), any orientation."""
    x, y = P[:, 0], P[:, 1]
    xn, yn = np.roll(x, -1), np.roll(y, -1)
    cr = x * yn - xn * y
    A = cr.sum() / 2
    cx = ((x + xn) * cr).sum() / (6 * A)
    cy = ((y + yn) * cr).sum() / (6 * A)
    x, y, xn, yn = x - cx, y - cy, xn - cx, yn - cy
    cr = x * yn - xn * y
    Ixx = ((y * y + y * yn + yn * yn) * cr).sum() / 12
    Iyy = ((x * x + x * xn + xn * xn) * cr).sum() / 12
    Ixy = ((x * yn + 2 * x * y + 2 * xn * yn + xn * y) * cr).sum() / 24
    lam = np.linalg.eigvalsh(np.array([[Ixx, Ixy], [Ixy, Iyy]]) * np.sign(A))
    per = np.hypot(np.diff(np.r_[P[:, 0], P[0, 0]]), np.diff(np.r_[P[:, 1], P[0, 1]])).sum()
    A = abs(A)
    return A, per, np.sqrt(lam[1] / lam[0])


def cell_metrics(xyz_ring, dens=8):
    ring = densify(xyz_ring, dens)
    c = ring.mean(axis=0)
    c /= np.linalg.norm(c)
    A, per, el = polygon_metrics(laea(ring, c))
    return A * R_EARTH ** 2, 4 * np.pi * A / per ** 2, el


def summarize(name, rings_xyz, dens=8):
    m = np.array([cell_metrics(r, dens) for r in rings_xyz])
    area, ipq, el = m[:, 0], m[:, 1], m[:, 2]
    q = lambda v, p: np.percentile(v, p)
    print(f"{name:28s} n={len(m):6d}  area mean {area.mean():10.2f} km2  "
          f"min/max {area.min() / area.mean():.4f}/{area.max() / area.mean():.4f}  |  "
          f"elong median {q(el, 50):.3f} p90 {q(el, 90):.3f} max {el.max():.3f}  |  "
          f"IPQ median {q(ipq, 50):.3f} p10 {q(ipq, 10):.3f}")
    return m
