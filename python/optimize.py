"""Fit the stream-function coefficients so that the equal-area map is as conformal as possible.
usage: python optimize.py <deg> <p> <steps> <out.npy>
Objective: (mean over area-uniform samples of log(sigma1/sigma2)^p)^(1/p)  (cell elongation)
"""
import sys, time
import numpy as np
from scipy.optimize import minimize
from e4 import Projection, Flow, PLANAR, R_IN, _unit

deg, p, steps, out = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
N = 4000
rng = np.random.default_rng(7)
a, b = rng.random(N), rng.random(N)
sw = a + b > 1
a[sw], b[sw] = 1 - a[sw], 1 - b[sw]
# canonical triangle (0,0),(1,0),(1,sqrt3) in units of R_IN; uniform samples (= area-uniform on the sphere)
u = a * 1 + b * 1
w = b * np.sqrt(3)

# Snyder Jacobian d(u,w)/d(tangent) at the samples, in face 0, sector 1 (X = A, M = mid AB)
base = Projection()
Xp, Mp = PLANAR[0], (PLANAR[0] + PLANAR[1]) / 2
em = _unit(Mp[None])[0]
ey = _unit((Xp - (Xp @ em) * em)[None])[0]
P = base.inverse(np.zeros(N, int), R_IN * (u[:, None] * em + w[:, None] * ey))
e1 = _unit(np.cross([0, 0, 1.0], P)); e2 = np.cross(P, e1)
h = 1e-7
JS = np.zeros((N, 2, 2))
for k, e in enumerate((e1, e2)):
    _, xp = base.forward(_unit(P + h * e)); _, xm = base.forward(_unit(P - h * e))
    d = (xp - xm) / (2 * h) / R_IN
    JS[:, 0, k], JS[:, 1, k] = d @ em, d @ ey
keep = np.isfinite(JS).all((1, 2))
u, w, JS = u[keep], w[keep], JS[keep]

flow = Flow(deg=deg, steps=steps)
hd = 1e-6


def stats(c):
    flow.set(c.reshape(deg + 1, deg + 1))
    up, wp = flow(u + hd, w); um, wm = flow(u - hd, w)
    uq, wq = flow(u, w + hd); un, wn = flow(u, w - hd)
    JF = np.stack([np.stack([(up - um), (uq - un)], -1), np.stack([(wp - wm), (wq - wn)], -1)], 1) / (2 * hd)
    M = JF @ JS
    if not np.all(np.isfinite(M)):
        return np.full(len(M), np.nan), np.full(len(M), np.nan)
    fro = (M ** 2).sum((1, 2))
    det = np.abs(np.linalg.det(M))
    # sigma1/sigma2 = r with r + 1/r = fro/det
    return np.arccosh(np.maximum(fro / (2 * det), 1.0)), det


def obj(c):
    L, _ = stats(c)
    if not np.all(np.isfinite(L)):
        return 1e3
    return np.mean(L ** p) ** (1 / p)


def report(c, tag):
    L, det = stats(c)
    r = np.exp(L)
    print(f"{tag}: ratio median {np.median(r):.4f} p90 {np.percentile(r, 90):.4f} max {r.max():.4f} "
          f"| det range {det.min():.6f}..{det.max():.6f}", flush=True)


c0 = np.zeros((deg + 1) ** 2)
report(c0, "start (plain ISEA)")
t0 = time.time()
it = [0]
def cb(c):
    it[0] += 1
    if it[0] % 10 == 0:
        print(f"  iter {it[0]}  obj {obj(c):.5f}  ({time.time() - t0:.0f}s)", flush=True)
res = minimize(obj, c0, method='L-BFGS-B', callback=cb, options={'maxiter': 400})
print(res.message, flush=True)
report(res.x, f"optimised deg {deg} p {p}")
np.save(out, res.x.reshape(deg + 1, deg + 1))
