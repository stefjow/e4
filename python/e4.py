# Copyright 2026 Stefan Weingärtner. SPDX-License-Identifier: Apache-2.0
"""E4: equal-area hexagon grid on an icosahedron, aperture 4 (reference implementation of ../src/e4.ts).

Projection: sphere -> face plane, IVEA (vertex-oriented great circles, van Leeuwen & Strebe 2006), equal area.
Grid: aperture-4 hexagons, resolution r has n = 2**r lattice steps per face edge,
      10*4**r + 2 cells; 12 pentagons at the icosahedron vertices (5/6 area).
"""
import numpy as np

# ---------------------------------------------------------------- WGS84 <-> authalic sphere
# Longitude and latitude are WGS84. The grid lives on the authalic sphere (same area as the ellipsoid, radius
# R_EARTH_KM). The authalic latitude maps the ellipsoid onto that sphere without changing areas, so the cells are
# equal area on WGS84 itself. Sine series with the coefficients from authalic_coeffs.py (exact to double precision).
R_EARTH_KM = 6371.0072
TO_AUTHALIC = [-0.00223920983867864, 2.1308606513249166e-06, -2.559257686315982e-09, 3.3701964315252174e-12, -4.6674637084938796e-15, 6.610074204178491e-18]
TO_GEODETIC = [0.002239208996354166, 2.883197804860851e-06, 5.086220739922927e-09, 1.0201812400881678e-11, 2.194465493204508e-14, 4.943893945891761e-17]


def _lat_series(c, lat):
    """lat + sum_k c[k-1] sin(2k lat) in degrees (Clenshaw summation)"""
    x = np.radians(lat)
    c2 = 2 * np.cos(2 * x)
    b1 = b2 = 0.0
    for ck in c[::-1]:
        b1, b2 = ck + c2 * b1 - b2, b1
    return np.degrees(x + b1 * np.sin(2 * x))


def geodetic_to_authalic(lat):
    """authalic latitude of a WGS84 latitude (degrees); they differ by up to 0.128 degrees"""
    return _lat_series(TO_AUTHALIC, lat)


def authalic_to_geodetic(lat):
    """WGS84 latitude of an authalic latitude (degrees)"""
    return _lat_series(TO_GEODETIC, lat)


def lonlat_to_xyz(ll):
    """WGS84 lon/lat in degrees (..., 2) -> unit vectors on the authalic sphere (..., 3)"""
    ll = np.asarray(ll, float)
    lo, la = np.radians(ll[..., 0]), np.radians(geodetic_to_authalic(ll[..., 1]))
    return np.stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)], -1)


def xyz_to_lonlat(v):
    """unit vectors on the authalic sphere (..., 3) -> WGS84 lon/lat in degrees (..., 2)"""
    v = np.asarray(v, float)
    lat = np.degrees(np.arctan2(v[..., 2], np.hypot(v[..., 0], v[..., 1])))
    return np.stack([np.degrees(np.arctan2(v[..., 1], v[..., 0])), authalic_to_geodetic(lat)], -1)


# ---------------------------------------------------------------- icosahedron
# Orientation from orient.py (WGS84 position of vertex 0, azimuth to vertex 1): all 12 vertices (= the 12 pentagon
# cells) >= 190 km from land (Natural Earth 10m). The DGGRID/Snyder standard (58.28252559, 11.25, 0.0) has 3 vertices on or at the coast.
VERT0_LAT, VERT0_LON, VERT0_AZ = 32.897875, 17.200689, 15.320870


def _xyz(lat, lon):
    return lonlat_to_xyz([lon, lat])


def _icosahedron():
    z = 1 / np.sqrt(5)
    v = [np.array([0, 0, 1.0])]
    v += [np.array([np.sqrt(1 - z * z) * np.cos(2 * np.pi * k / 5), np.sqrt(1 - z * z) * np.sin(2 * np.pi * k / 5), z]) for k in range(5)]
    v += [np.array([np.sqrt(1 - z * z) * np.cos(2 * np.pi * (k + .5) / 5), np.sqrt(1 - z * z) * np.sin(2 * np.pi * (k + .5) / 5), -z]) for k in range(5)]
    v += [np.array([0, 0, -1.0])]
    V = np.array(v)
    # rotate: vertex 0 -> (VERT0_LAT, VERT0_LON), vertex 1 at azimuth VERT0_AZ from it
    t0 = _xyz(VERT0_LAT, VERT0_LON)
    north = np.array([0, 0, 1.0]) - t0[2] * t0
    north /= np.linalg.norm(north)
    east = np.cross(north, t0)
    d = np.arctan(2.0)
    az = np.radians(VERT0_AZ)
    t1 = t0 * np.cos(d) + (north * np.cos(az) + east * np.sin(az)) * np.sin(d)

    def frame(a, b):
        b = b - (a @ b) * a
        b /= np.linalg.norm(b)
        return np.stack([a, b, np.cross(a, b)], axis=1)
    R = frame(t0, t1) @ frame(V[0], V[1]).T
    V = V @ R.T
    return V


def _faces():
    """The 20 faces, paired into 10 rhombi for the cell ids (see ../src/e4.ts). Vertex 0 is the "north" end, 1-5 the
    ring around it, 6-10 the ring around vertex 11. Rhombus q: obtuse corner O, axes a (O -> P) and b (O -> Q);
    face 2q = [O, R, P] holds the points with a >= b, face 2q + 1 = [O, Q, R] the rest."""
    faces = []
    for q in range(10):
        k, nxt = q % 5, (q % 5 + 1) % 5
        O, P, Q, R = (1 + k, 0, 6 + k, 1 + nxt) if q < 5 else (6 + k, 1 + nxt, 11, 6 + nxt)
        faces += [[O, R, P], [O, Q, R]]
    return np.array(faces)


VERTS, FACES = _icosahedron(), _faces()
assert (np.linalg.det(VERTS[FACES]) > 0).all()
FA, FB, FC = VERTS[FACES[:, 0]], VERTS[FACES[:, 1]], VERTS[FACES[:, 2]]
FO = FA + FB + FC
FO /= np.linalg.norm(FO, axis=1)[:, None]
# planar face triangle with area pi/5 (sphere area / 20), centre at origin
R_IN = np.sqrt(np.pi / (15 * np.sqrt(3)))       # inradius
R_V = 2 * R_IN                                   # circumradius
PA, PB, PC = (R_V * np.array([np.cos(np.radians(a)), np.sin(np.radians(a))]) for a in (90, 210, 330))
PLANAR = np.stack([PA, PB, PC])                  # (3,2)


def _unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


# ---------------------------------------------------------------- projection
# Each face is split into thirds, one around each vertex X. Azimuths at X are measured from the direction of the face
# centre O: they run over +-36 degrees on the sphere and +-30 degrees in the plane.
_TX = np.stack([FA, FB, FC], 1)                                       # (20, 3, 3): X per face and vertex
_TE = _unit(FO[:, None] - (FO[:, None] * _TX).sum(-1, keepdims=True) * _TX)      # unit tangent at X towards O
_TN = np.cross(_TX, _TE)                                              # 90 degrees counter-clockwise of it
_PE = -PLANAR / R_V                                                   # the same directions in the plane
_PN = np.stack([-_PE[:, 1], _PE[:, 0]], 1)
COS_H, SIN_H = np.sqrt((1 + 1 / np.sqrt(5)) / 2), np.sqrt((1 - 1 / np.sqrt(5)) / 2)   # half an icosahedron edge


def _chord_to_far_side(th):
    """chord from X to the line from edge midpoint M to face centre O, at azimuth th from the face edge"""
    return np.sqrt(2 * (1 - COS_H / np.sqrt(1 + (np.tan(th) * SIN_H) ** 2)))


class Projection:
    """IVEA, the icosahedral vertex-oriented great circle equal-area projection (van Leeuwen & Strebe 2006).

    Great circles through the nearest icosahedron vertex X become straight lines through X'. In the right-angled
    triangle X, M (edge midpoint), O (face centre), with th = angle at X from the edge XM:
      slice: the area between the edge and the great circle, E = th - asin(cos(XM) sin(th)), is kept:
             the line meets M'O' at the fraction t = E / (pi/30)
      dice:  along the line, |X'P'| / |X'Q'| = |XP| / |XQ| (chords), Q = where it meets MO
    """

    def forward(self, xyz):
        """unit vectors (N,3) -> face ids (N,), planar coords (N,2)"""
        xyz = np.atleast_2d(xyz)
        face = np.argmax(xyz @ FO.T, axis=1)
        v = np.argmax(np.einsum('ij,ikj->ik', xyz, _TX[face]), axis=1)
        d = xyz - _TX[face, v]
        az = np.arctan2((d * _TN[face, v]).sum(1), (d * _TE[face, v]).sum(1))
        th = np.pi / 5 - np.abs(az)
        t = (th - np.arcsin(COS_H * np.sin(th))) * 30 / np.pi
        r = np.linalg.norm(d, axis=1) / _chord_to_far_side(th) * R_IN * np.sqrt(3 + t * t)
        a = np.where(az < 0, -1, 1) * (np.pi / 6 - np.arctan(t / np.sqrt(3)))
        return face, PLANAR[v] + (r * np.cos(a))[:, None] * _PE[v] + (r * np.sin(a))[:, None] * _PN[v]

    def inverse(self, face, xy):
        """face ids (N,), planar coords (N,2) -> unit vectors (N,3)"""
        face, xy = np.atleast_1d(face), np.atleast_2d(xy)
        v = planar_third(xy)
        d = xy - PLANAR[v]
        az = np.arctan2((d * _PN[v]).sum(1), (d * _PE[v]).sum(1))
        t = np.sqrt(3) * np.tan(np.pi / 6 - np.abs(az))
        E = t * np.pi / 30
        th = np.arctan2(np.sin(E), np.cos(E) - COS_H)                 # solves E = th - asin(COS_H sin(th))
        chord = np.linalg.norm(d, axis=1) / (R_IN * np.sqrt(3 + t * t)) * _chord_to_far_side(th)
        a = np.where(az < 0, -1, 1) * (np.pi / 5 - th)
        sr = chord * np.sqrt(1 - chord ** 2 / 4)
        return ((1 - chord ** 2 / 2)[:, None] * _TX[face, v] + (sr * np.cos(a))[:, None] * _TE[face, v]
                + (sr * np.sin(a))[:, None] * _TN[face, v])


def planar_third(xy):
    """index of the planar face vertex nearest to each point"""
    return np.argmax(xy @ PLANAR.T, axis=1)


# ---------------------------------------------------------------- hexagon grid (aperture 4)
_BARY_M = np.linalg.inv(np.vstack([PLANAR.T, np.ones(3)]))   # [x,y,1] -> barycentric


def bary(xy):
    return np.c_[xy, np.ones(len(xy))] @ _BARY_M.T


def from_bary(b):
    return b @ PLANAR


class PentagonWarp:
    """Optional: gives the 12 pentagons the same area as the hexagons of one resolution (n = 2**res).

    In the face plane a pentagon has 5/6 of a hexagon's area. This wraps a projection with a map of the face plane
    onto itself. Each third of a face (the part nearest to one vertex X) is mapped onto itself along the rays from X.
    With s = 0 at X and s = 1 on the far side (face centre to edge midpoints), the pentagon is s <= 1/n, and
        s'^2 = 6 n^2 s^2 / (5 n^2 + 1)          inside the pentagon  (areas times 6/5 a)
        s'^2 = (5 n^2 s^2 + 1) / (5 n^2 + 1)    outside              (areas times a),   a = 5 n^2 / (5 n^2 + 1)
    The scaling is constant outside the pentagon, so every cell, hexagon or pentagon, gets exactly the area
    4 pi / (10 n^2 + 2). The map depends on the resolution, so the cells of two resolutions no longer line up exactly.
    """

    def __init__(self, proj, n):
        self.p, self.n = proj, n

    def warp(self, xy, direction):
        """direction +1: lattice plane -> equal-area plane, -1: back"""
        xy = np.atleast_2d(xy)
        v = planar_third(xy)
        d = xy - PLANAR[v]
        # distance from X along the nearer face edge, as a fraction of half the edge
        s = (np.sqrt(3) / 2 * (d * _PE[v]).sum(1) + np.abs((d * _PN[v]).sum(1)) / 2) / (np.sqrt(3) * R_IN)
        n2, k, inv_s2 = self.n ** 2, 5 * self.n ** 2, 1 / np.maximum(s, 1e-150) ** 2
        if direction > 0:
            f = np.sqrt(np.where(s * self.n <= 1, 6 * n2 / (k + 1), (k + inv_s2) / (k + 1)))
        else:
            f = np.sqrt(np.where(s * s * (k + 1) <= 6, (k + 1) / (6 * n2), np.maximum(k + 1 - inv_s2, 0) / k))
        return PLANAR[v] + f[:, None] * d

    def forward(self, xyz):
        face, xy = self.p.forward(xyz)
        return face, self.warp(xy, -1)

    def inverse(self, face, xy):
        return self.p.inverse(face, self.warp(xy, +1))


class HexGrid:
    def __init__(self, proj, res, equal_pentagons=False):
        self.res, self.n = res, 2 ** res
        self.p = PentagonWarp(proj, self.n) if equal_pentagons else proj

    def n_cells(self):
        return 10 * self.n ** 2 + 2

    def lattice_round(self, b):
        """fractional lattice coords (N,3), sum n -> nearest lattice point (hexagon Voronoi)"""
        r = np.rint(b)
        d = np.abs(r - b)
        bad = r.sum(1) != self.n
        i = np.argmax(d, axis=1)
        rows = np.where(bad)[0]
        r[rows, i[rows]] = self.n - (r[rows].sum(1) - r[rows, i[rows]])
        return r.astype(int)

    def point_to_cell(self, xyz):
        face, xy = self.p.forward(xyz)
        lat = self.lattice_round(bary(xy) * self.n)
        centers = self.p.inverse(face, from_bary(lat / self.n))
        return face, lat, centers

    def cell_key(self, centers):
        return [tuple(k) for k in np.rint(centers * 1e9).astype(np.int64)]

    def boundary(self, center, dens=6):
        """closed-ring-free list of unit vectors around the cell with centre `center` (3,)"""
        # faces touching the centre
        cand = [f for f in range(20) if np.linalg.det(np.stack([center, FB[f], FC[f]])) > -1e-12
                and np.linalg.det(np.stack([FA[f], center, FC[f]])) > -1e-12
                and np.linalg.det(np.stack([FA[f], FB[f], center])) > -1e-12]
        tris = []   # (face, lattice vertices (3,3) with p first)
        for f in cand:
            xy = self._planar_in_face(center, f)
            p = np.rint(bary(xy[None])[0] * self.n).astype(int)
            for e in np.eye(3, dtype=int):                    # up triangles with base p - e
                base = p - e
                if base.min() >= 0:
                    tris.append((f, p, base + np.roll(e, 1), base + np.roll(e, 2)))
            for e in np.eye(3, dtype=int):                    # down triangles: p = base + 1 - e ...
                base = p - (1 - e)
                if base.min() >= 0:
                    vs = [base + 1 - ee for ee in np.eye(3, dtype=int)]
                    others = [v for v in vs if not np.array_equal(v, p)]
                    tris.append((f, p, others[0], others[1]))
        # order triangles around the centre by angle of their centroid
        cents = np.array([self.p.inverse(np.array([f]), from_bary(((p + q1 + q2) / 3 / self.n)[None]))[0]
                          for f, p, q1, q2 in tris])
        ax = np.eye(3)[np.argmin(np.abs(center))]           # axis least aligned with the centre
        e1 = _unit(np.cross(ax, center))
        e2 = np.cross(center, e1)
        order = np.argsort(np.arctan2(cents @ e2, cents @ e1))
        tris = [tris[i] for i in order]
        pts_f, pts_xy = [], []
        key = lambda f, q: tuple(np.rint(self.p.inverse(np.array([f]), from_bary((q / self.n)[None]))[0] * 1e9).astype(np.int64))
        for a in range(len(tris)):
            f1, p1, *o1 = tris[a]
            f2, p2, *o2 = tris[(a + 1) % len(tris)]
            k2 = {key(f2, q): q for q in o2}
            shared = [(q, k2[key(f1, q)]) for q in o1 if key(f1, q) in k2]
            q1, q2 = shared[0]
            c1 = from_bary(((p1 + o1[0] + o1[1]) / 3 / self.n)[None])[0]
            c2 = from_bary(((p2 + o2[0] + o2[1]) / 3 / self.n)[None])[0]
            m1 = from_bary(((p1 + q1) / 2 / self.n)[None])[0]
            m2 = from_bary(((p2 + q2) / 2 / self.n)[None])[0]
            for t in np.arange(dens) / dens:
                pts_f.append(f1); pts_xy.append(c1 + t * (m1 - c1))
            for t in np.arange(dens) / dens:
                pts_f.append(f2); pts_xy.append(m2 + t * (c2 - m2))
        return self.p.inverse(np.array(pts_f), np.array(pts_xy))

    def _planar_in_face(self, xyz, f):
        """forward map of a point that lies on face f (possibly on its edge) using face f"""
        nudged = _unit(xyz + 1e-9 * (FO[f] - xyz))
        face, xy = self.p.forward(nudged[None])
        assert face[0] == f
        return xy[0]


# ---------------------------------------------------------------- cell ids (same as cellToId in ../src/e4.ts)
MAX_RES = 26


def _spread(x):
    x = x.astype(np.uint64)
    for s, m in ((16, 0x0000ffff0000ffff), (8, 0x00ff00ff00ff00ff), (4, 0x0f0f0f0f0f0f0f0f), (2, 0x3333333333333333), (1, 0x5555555555555555)):
        x = (x | (x << np.uint64(s))) & np.uint64(m)
    return x


def _squeeze(x):
    x = x & np.uint64(0x5555555555555555)
    for s, m in ((1, 0x3333333333333333), (2, 0x0f0f0f0f0f0f0f0f), (4, 0x00ff00ff00ff00ff), (8, 0x0000ffff0000ffff), (16, 0x00000000ffffffff)):
        x = (x | (x >> np.uint64(s))) & np.uint64(m)
    return x.astype(np.int64)


def _lattice_to_rhombus(face, w, n):
    """face and lattice weights (N,3) -> rhombus q and its coordinates a, b; points on an edge go to the rhombus that owns it"""
    q, odd = face // 2, face % 2 == 1
    a = np.where(odd, w[:, 2], n - w[:, 0])
    b = np.where(odd, n - w[:, 0], w[:, 1])
    k, nxt, up = q % 5, (q % 5 + 1) % 5, q < 5
    an, bn, zero = a == n, b == n, np.zeros_like(a)
    q2, a2, b2 = np.select(
        [up & an & (b == 0), up & an, up & bn, ~up & bn & (a == 0), ~up & bn, ~up & an],
        [np.stack([zero + 10, zero, zero]), np.stack([nxt, n - b, zero]), np.stack([5 + k, a, zero]),
         np.stack([zero + 11, zero, zero]), np.stack([5 + nxt, zero, n - a]), np.stack([nxt, zero, b])],
        np.stack([q, a, b]))
    return q2, a2, b2


def lonlat_to_id(ll, res, chunk=1_000_000):
    """WGS84 lon/lat in degrees (N, 2) -> cell ids (N,) as uint64; f'{i:016x}' is the id that the TypeScript library uses"""
    ll = np.atleast_2d(np.asarray(ll, float))
    if not (0 <= res <= MAX_RES) or not np.isfinite(ll).all() or (np.abs(ll[:, 1]) > 90).any():
        raise ValueError('invalid resolution or lon/lat')
    if len(ll) > chunk:
        return np.concatenate([lonlat_to_id(ll[i:i + chunk], res) for i in range(0, len(ll), chunk)])
    g = HexGrid(Projection(), res)
    face, xy = g.p.forward(lonlat_to_xyz(ll))
    q, a, b = _lattice_to_rhombus(face, g.lattice_round(bary(xy) * g.n), g.n)
    index = (_spread(a) << np.uint64(1)) | _spread(b)
    return (q.astype(np.uint64) << np.uint64(60)) | (((index << np.uint64(1)) | np.uint64(1)) << np.uint64(2 * (MAX_RES - res) + 7))


def id_to_lonlat(ids):
    """cell ids (N,) of one resolution as uint64 -> cell centres as WGS84 lon/lat (N, 2)"""
    ids = np.atleast_1d(np.asarray(ids, np.uint64))
    low = ids & (~ids + np.uint64(1))                                 # lowest set bit = marker
    if len(np.unique(low)) != 1:
        raise ValueError('ids of more than one resolution')
    shift = int(low[0]).bit_length() - 1
    n = 2 ** (MAX_RES - (shift - 7) // 2)
    index = (ids & np.uint64(2 ** 60 - 1)) >> np.uint64(shift + 1)
    q, a, b = (ids >> np.uint64(60)).astype(np.int64), _squeeze(index >> np.uint64(1)), _squeeze(index)
    lower = a >= b
    face = np.where(q == 10, 0, np.where(q == 11, 11, 2 * q + ~lower))
    w0, w1 = np.where(lower, n - a, n - b), np.where(lower, b, b - a)
    w0, w1 = np.where(q >= 10, 0, w0), np.where(q == 10, 0, np.where(q == 11, n, w1))
    return xyz_to_lonlat(Projection().inverse(face, from_bary(np.stack([w0, w1, n - w0 - w1], 1) / n)))
