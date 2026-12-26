"""Compare a centered quartic second coefficient with its exact sphere prediction."""

from fit import fit, pi

for n in [8, 10]:
    y = fit(n, "power", 2.0)[3]
    for t in [0.04, 0.02, 0.01]:
        u = fit(n, "quartic", t)[3]
        v = fit(n, "quartic", -t)[3]
        val = (u + v - 2 * y) / (2 * t * t)
        print(n, t, val, "deviation", val - 32 * pi / 75, flush=True)
