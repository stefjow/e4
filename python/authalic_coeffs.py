"""Series coefficients for the authalic latitude of WGS84 (used in e4.py and ../src/e4.ts).

  authalic = geodetic + sum_k TO_AUTHALIC[k-1] * sin(2k * geodetic)
  geodetic = authalic + sum_k TO_GEODETIC[k-1] * sin(2k * authalic)

Both differences are odd and pi-periodic, so the coefficients are a discrete sine transform of the closed form
(Snyder 1987, authalic latitude), evaluated in extended precision. Six terms reach double precision.
usage: python authalic_coeffs.py"""
import numpy as np

L = np.longdouble
A = L(6378137)                                   # WGS84 semi-major axis (m)
F = 1 / L('298.257223563')                       # WGS84 flattening
E2 = F * (2 - F)
E = np.sqrt(E2)
PI = 4 * np.arctan(L(1))
N, K = 256, 6


def q(phi):
    s = np.sin(phi)
    return (1 - E2) * (s / (1 - E2 * s * s) + np.arctanh(E * s) / E)


QP = q(PI / 2)


def to_authalic(phi):
    return np.arcsin(np.clip(q(phi) / QP, -1, 1))


def to_geodetic(beta):
    phi = beta.copy()
    for _ in range(12):                          # Newton on q(phi) = QP sin(beta)
        s, c = np.sin(phi), np.cos(phi)
        dq = 2 * (1 - E2) * c / (1 - E2 * s * s) ** 2
        phi = phi + np.where(c > 1e-9, (QP * np.sin(beta) - q(phi)) / np.where(c > 1e-9, dq, 1), 0)
    return phi


def sine_coeffs(f):
    th = PI * np.arange(1, N // 2, dtype=L) / N  # (0, pi/2); f(pi - th) = -f(th), f(0) = f(pi/2) = 0
    d = f(th) - th
    return [float(4 / L(N) * np.sum(d * np.sin(2 * k * th))) for k in range(1, K + 1)]


if __name__ == '__main__':
    fwd, inv = sine_coeffs(to_authalic), sine_coeffs(to_geodetic)
    print(f"e^2 = {float(E2)!r}, authalic radius = {float(A * np.sqrt(QP / 2))!r} m")
    print("TO_AUTHALIC =", fwd)
    print("TO_GEODETIC =", inv)
    e2 = float(E2)                               # check the first terms against Snyder's series up to e^6
    print("Snyder, to authalic:", [-(e2 / 3 + 31 * e2**2 / 180 + 59 * e2**3 / 560), 17 * e2**2 / 360 + 61 * e2**3 / 1260, -383 * e2**3 / 45360])
    print("Snyder, to geodetic:", [e2 / 3 + 31 * e2**2 / 180 + 517 * e2**3 / 5040, 23 * e2**2 / 360 + 251 * e2**3 / 3780, 761 * e2**3 / 45360])
    th = np.linspace(L(0), PI / 2, 2001)
    series = lambda c, x: x + sum(L(ck) * np.sin(2 * (k + 1) * x) for k, ck in enumerate(c))
    print(f"max series error (rad): to authalic {float(np.abs(series(fwd, th) - to_authalic(th)).max()):.1e}, "
          f"to geodetic {float(np.abs(series(inv, th) - to_geodetic(th)).max()):.1e}")
    print(f"largest difference: {float(np.degrees(np.abs(to_authalic(th) - th).max())):.4f} deg")
