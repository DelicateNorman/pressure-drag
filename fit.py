"""Exterior point-source fits with exact signed permutation symmetry. Floating point."""

from itertools import permutations, product
import numpy as np
from numpy.polynomial.legendre import leggauss
from math import pi

group = np.array(
    [
        np.eye(3)[list(p)] * np.array(s)[:, None]
        for p in permutations(range(3))
        for s in product([-1, 1], repeat=3)
    ]
)
eye = np.eye(3)


def grid(n, shape, param):
    x, w = leggauss(n)
    a, t = np.meshgrid((x + 1) / 2, (x + 1) / 2)
    d = np.stack([np.ones_like(a), a, a * t], axis=-1).reshape(-1, 3)
    v = np.linalg.norm(d, axis=1)
    z = d / v[:, None]
    weights = (np.outer(w, w) * a / 4).ravel() / v**3
    if shape == "power":
        p = param
        k = (z**p).sum(1)
        r = k ** (-1 / p)
        normal = z ** (p - 1) / k[:, None]
    elif shape == "quartic":
        q = (z**4).sum(1)
        r = 1 + param * (q - 0.6)
        normal = z - 4 * param * (z**3 - q[:, None] * z) / r[:, None]
    elif shape == "smoothed":
        p = param
        eps = 0.18
        vals = z * z + eps**2
        k = (vals ** (p / 2)).sum(1)
        r = k ** (-1 / p)
        h = z * vals ** (p / 2 - 1) / k[:, None]
        normal = z + h - z * (h * z).sum(1)[:, None]
    else:
        raise ValueError(shape)
    return z * r[:, None], normal, weights * r * r


def operators(pts, normal, src):
    n = len(pts)
    m = len(src)
    U = np.zeros((n, 3, 3, m, 3, 3))
    P = np.zeros((n, 3, m, 3, 3))
    H = np.zeros((n, 3, m, 3))
    D = H.copy()
    for R in group:
        r = pts[:, None, :] - (src @ R.T)[None, :, :]
        a = 1 / np.linalg.norm(r, axis=-1)
        b = r * a[:, :, None] ** 3
        stokes = a[:, :, None, None] * eye + np.einsum("mni,mnj->mnij", r, b)
        U += np.einsum("ikpq,jr->ipjkqr", stokes @ R, R)
        P += 2 * np.einsum("ikq,jr->ijkqr", b @ R, R)
        H += np.einsum("ik,jq->ijkq", a, R)
        D += np.einsum("ik,jq->ijkq", np.einsum("ikp,ip->ik", b, normal), R)
    return (
        U.reshape(n * 9, m * 9),
        P.reshape(n * 3, m * 9),
        H.reshape(n * 3, m * 3),
        D.reshape(n * 3, m * 3),
    )


def fit(n, kind, p, scale=0.67):
    src = grid(n, kind, p)[0] * scale
    pts, N, w = grid(n + 4, kind, p)
    area = 48 * N * w[:, None]
    V = np.sum(pts * area) / 3
    U, P, H, D = operators(pts, N, src)
    a = np.tile(eye, (len(pts), 1)).ravel()
    b = N.ravel()
    wu = np.repeat(w**0.5, 9)
    wd = np.repeat(w**0.5, 3)
    F = np.linalg.lstsq(U * wu[:, None], a * wu, rcond=2e-13)[0]
    Q = np.linalg.lstsq(D * wd[:, None], b * wd, rcond=2e-13)[0]
    total = 8 * pi * 48 * np.trace(F.reshape(-1, 3, 3), axis1=1, axis2=2).sum() / 3
    pressure = area.ravel() @ (P @ F) / 3
    added = area.ravel() @ (H @ Q) / (3 * V)
    visc = total - pressure
    return [
        pressure,
        visc,
        added,
        pressure - added * visc,
        np.max(abs(U @ F - a)),
        np.max(abs(D @ Q - b)),
    ]


if __name__ == "__main__":
    for n in (4, 6, 8, 10):
        for kind, par in [
            ("power", 2.0),
            ("quartic", 0.04),
            ("quartic", -0.04),
            ("power", 4.0),
            ("smoothed", 1.4),
        ]:
            print(n, kind, par, *[f"{t:.9g}" for t in fit(n, kind, par)], flush=True)
