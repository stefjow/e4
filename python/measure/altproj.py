"""ISEA, RTEA and IVEA from one general construction, for comparison (same interface as e4.Projection).
e4.Projection is the IVEA case in closed form; test_grid.py checks that the two agree.

All of them map each 1/6 face triangle (face centre O, vertex X, edge midpoint M: the fundamental triangle of the
icosahedral symmetry, with angles 60, 36 and 90 degrees) onto the planar 60-30-90 triangle of the unfolded icosahedron.

ApexProjection(apex): Snyder's construction with the great circles through `apex` drawn as straight lines.
  apex 'O' (face centre)   = Snyder (1992), i.e. ISEA
  apex 'X' (vertex)        = vertex-oriented, as in the slice-and-dice maps of van Leeuwen & Strebe (2006)
  apex 'M' (edge midpoint) = oriented on the centres of the rhombic triacontahedron's faces
Along each such great circle the distance from the apex is set so that areas are kept:
  r / r_far = sqrt((1 - cos(apex, P)) / (1 - cos(apex, Q))),   Q = where the great circle meets the far side.
"""
import sys
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 2)[0])
from e4 import FO, FA, FB, FC, PLANAR, _unit

# gnomonic face frame: A at 90 deg, B at 210 deg, C at 330 deg
FE2 = _unit(FA - (FA * FO).sum(1)[:, None] * FO)
FE1 = np.cross(FE2, FO)
# sectors (6 per face): sector k spans planar angle [30+60k, 90+60k]; X = vertex index, (X, Y) = edge
SECT_X, SECT_Y = np.array([0, 0, 1, 1, 2, 2]), np.array([2, 1, 0, 2, 1, 0])


def _sph_excess(a, b, c):
    num = np.abs(np.einsum('ij,ij->i', a, np.cross(b, c)))
    return 2 * np.arctan2(num, 1 + (a * b).sum(1) + (b * c).sum(1) + (c * a).sum(1))


class ApexProjection:
    ORDER = {'O': (0, 1, 2), 'X': (1, 2, 0), 'M': (2, 0, 1)}     # (apex, B, C) as indices into (O, X, M)

    def __init__(self, apex='O'):
        self.order = self.ORDER[apex]

    @staticmethod
    def _sector_planar(xy):
        return np.minimum((((np.degrees(np.arctan2(xy[..., 1], xy[..., 0])) - 30) % 360) // 60).astype(int), 5)

    def _corners(self, face, sect):
        """sphere and plane corners (O, X, M) of the sub-triangles, reordered to (apex, B, C)"""
        V3 = np.stack([FA[face], FB[face], FC[face]], 1)
        idx = np.arange(len(face))
        X = V3[idx, SECT_X[sect]]
        M = _unit(X + V3[idx, SECT_Y[sect]])
        Xp, Mp = PLANAR[SECT_X[sect]], (PLANAR[SECT_X[sect]] + PLANAR[SECT_Y[sect]]) / 2
        sph, pla = (FO[face], X, M), (np.zeros_like(Xp), Xp, Mp)
        return [sph[k] for k in self.order], [pla[k] for k in self.order]

    def forward(self, xyz):
        xyz = np.atleast_2d(xyz)
        face = np.argmax(xyz @ FO.T, axis=1)
        sect = self._sector_planar(np.stack([(xyz * FE1[face]).sum(1), (xyz * FE2[face]).sum(1)], 1))
        (A, B, C), (Ap, Bp, Cp) = self._corners(face, sect)
        with np.errstate(invalid='ignore', divide='ignore'):
            Q = _unit(np.cross(np.cross(A, xyz), np.cross(B, C)))
            Q *= np.sign((Q * (B + C)).sum(1))[:, None]
            t = _sph_excess(A, B, Q) / _sph_excess(A, B, C)
            r = np.sqrt(np.clip(1 - (A * xyz).sum(1), 0, None) / (1 - (A * Q).sum(1)))
            P = Ap + r[:, None] * (Bp + t[:, None] * (Cp - Bp) - Ap)
        at_apex = ~np.isfinite(P).all(1)
        P[at_apex] = Ap[at_apex]
        return face, P

    def inverse(self, face, xy):
        face, xy = np.atleast_1d(face), np.atleast_2d(xy)
        sect = self._sector_planar(xy)
        (A, B, C), (Ap, Bp, Cp) = self._corners(face, sect)
        cr = lambda a, b: a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]
        d, D = xy - Ap, Cp - Bp
        with np.errstate(invalid='ignore', divide='ignore'):
            t = cr(Bp - Ap, d) / -cr(D, d)                        # ray from the apex meets the far side at B' + t D
            r = np.linalg.norm(d, axis=1) / np.linalg.norm(Bp + t[:, None] * D - Ap, axis=1)
        t, r = np.nan_to_num(t), np.nan_to_num(r)
        k = np.tan(t * _sph_excess(A, B, C) / 2)                  # Q on the arc B -> C with excess(A, B, Q) = t * excess(A, B, C)
        W = _unit(C - (C * B).sum(1)[:, None] * B)
        Dd = np.abs(np.einsum('ij,ij->i', A, np.cross(B, W)))
        phi = 2 * np.arctan2(k * (1 + (A * B).sum(1)), Dd - k * (A * W).sum(1))
        Q = B * np.cos(phi)[:, None] + W * np.sin(phi)[:, None]
        cAQ = (A * Q).sum(1)
        rho = np.arccos(np.clip(1 - r * r * (1 - cAQ), -1, 1))
        U = Q - cAQ[:, None] * A
        nU = np.linalg.norm(U, axis=1)
        U = np.where(nU[:, None] > 0, U / np.where(nU > 0, nU, 1)[:, None], 0)
        return A * np.cos(rho)[:, None] + U * np.sin(rho)[:, None]
