import numpy as np, sys
from e4 import *

def jac_stats(proj, n=40000, seed=1):
    rng = np.random.default_rng(seed)
    v = rng.normal(size=(n, 3)); v /= np.linalg.norm(v, axis=1)[:, None]
    face, xy = proj.forward(v)
    back = proj.inverse(face, xy)
    rt = np.abs(back - v).max()
    e1 = np.cross([0, 0, 1.0], v); e1 /= np.linalg.norm(e1, axis=1)[:, None]
    e2 = np.cross(v, e1)
    h = 1e-6
    J = np.zeros((n, 2, 2))
    for k, e in enumerate((e1, e2)):
        fp, xp = proj.forward(v + h * e); fm, xm = proj.forward(v - h * e)
        ok = (fp == face) & (fm == face)
        J[:, :, k] = (xp - xm) / (2 * h)
    ok = np.ones(n, bool)
    for e in (e1, e2):
        ok &= (proj.forward(v + h * e)[0] == face) & (proj.forward(v - h * e)[0] == face)
    sv = np.linalg.svd(J[ok], compute_uv=False)
    det = sv[:, 0] * sv[:, 1]
    ratio = sv[:, 0] / sv[:, 1]
    omega = np.degrees(2 * np.arcsin((sv[:, 0] - sv[:, 1]) / (sv[:, 0] + sv[:, 1])))
    print(f"roundtrip max err {rt:.2e} | det min/max {det.min():.8f}/{det.max():.8f} | "
          f"sigma ratio median {np.median(ratio):.3f} p90 {np.percentile(ratio,90):.3f} max {ratio.max():.3f} | omega max {omega.max():.2f} deg")

if __name__ == '__main__':
    jac_stats(Projection())
