"""Exact mode equations, an independent traction calculation, and a quartic control."""

import sympy as s

r, j, A, B, ell = s.symbols("r j A B ell", positive=True)
U = A * r ** (-j) + B * r ** (-j - 2)
W = ((2 - j) * A * r ** (-j) - j * B * r ** (-j - 2)) / (j * (j + 1))
p = 2 * (2 * j - 1) / (j + 1) * A * r ** (-j - 1)


def radial(f):
    return s.diff(f, r, 2) + 2 * s.diff(f, r) / r - j * (j + 1) * f / r**2


def check(a):
    if s.simplify(a) != 0:
        raise ValueError("mode identity")


check(s.diff(r**2 * U, r) - j * (j + 1) * r * W)
check(radial(U) - 2 * U / r**2 + 2 * j * (j + 1) * W / r**2 - s.diff(p, r))
check(radial(W) + 2 * U / r**2 - p / r)
v = W.subs({A: j * (j + 1) / 2, B: -j * (j + 1) / 2})
check(s.diff(v, r).subs(r, 1) + 2 * j)
print("PASS radial system and tangential derivative")
mass = s.Rational(9, 4) * (((ell - 1) ** 2 + (ell + 2) * (ell + 1)) / (2 * ell + 1) - 2)
pressure = 0
for k, weight in [(ell - 1, ell), (ell + 1, ell + 1)]:
    h = (k * (k + 1) + 2 - ell * (ell + 1)) / 2
    pressure += (
        s.Rational(3, 2)
        * (2 * k - 1)
        * h
        / (k + 1)
        * (h - k - 1)
        * weight
        / (2 * ell + 1)
    )
pred = s.Rational(3, 2) * (ell - 1) * (ell - 3) * (2 * ell - 1) / (2 * ell + 1)
check((pressure * s.Rational(3, 2) - 3 * mass) / 3 - pred)
other = (ell * (ell + 1) - 2) + (2 * ell - 5) * (1 - ell) - (ell * ell - 1)
check(-s.Rational(3, 4) * (2 * ell - 1) * other / (2 * ell + 1) - pred)
print("PASS pressure, mass, and shear calculations:", s.factor(pred))

for trial in [pred * 3, pred + 2 * mass / 3, pred.subs(ell, ell - 1)]:
    try:
        check(pred - trial)
    except ValueError:
        continue
    raise RuntimeError("missed alteration")
print("PASS three wrong coefficients rejected")
# Exact spherical moments for the signed-permutation invariant harmonic.
mean_square = 3 * s.Rational(1, 9) + 6 * s.Rational(1, 105) - s.Rational(9, 25)
factor = s.factor(pred.subs(ell, 4) * 4 * s.pi * mean_square)
print("quartic", factor, s.N(factor, 14))
