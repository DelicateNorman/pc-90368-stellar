"""Independent shooting diagnostic. Only integrate two undifferentiated profiles."""

from math import log
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def model(P, law):
    # xi=4*pi*r^2*rho(P), pressure and mean density scaled by rho(P).
    scale = law(P)
    center = P / scale
    slope = -(1 + center) * (1 / 3 + center) / 2
    eps = 1e-11

    def rhs(x, v):
        p, y = v
        rho = law(p * scale) / scale
        return [-0.5 * (rho + p) * (y + p) / (1 - 2 * x * y), (rho - 3 * y) / (2 * x)]

    def zero(x, v):
        return v[0]

    zero.terminal = True
    sol = solve_ivp(
        rhs,
        (eps, 8.0),
        (center + eps * slope, 1 / 3),
        method="DOP853",
        rtol=1e-12,
        atol=1e-14,
        dense_output=True,
        events=zero,
    )
    assert sol.success and len(sol.t_events[0])

    def point(pressure=0):
        top = sol.t[-1]
        x = (
            top
            if pressure == 0
            else brentq(
                lambda x: sol.sol(x)[0] - pressure / scale, eps, top, xtol=1e-14
            )
        )
        y = sol.sol(x)[1]
        return np.array([x * y, x * pressure / scale, x / scale])

    return point


def stiff(p):
    return 1 + p


def match(u, t):
    def candidate(P):
        # At a matched point p=t/x, so find x through the equation x*y=u.
        star = model(P, stiff)
        us, _, xs = star()
        if t == 0:
            return us - u
        # On this segment x*p is not necessarily monotone.
        if us < u:
            return -t
        press = brentq(lambda p: star(p)[0] - u, 0, P * (1 - 1e-7))
        return star(press)[1] - t

    P = brentq(candidate, 0.0001, 0.92345978, xtol=2e-13)
    star = model(P, stiff)
    press = 0 if t == 0 else brentq(lambda p: star(p)[0] - u, 0, P * (1 - 1e-7))
    return P, press


def slope(P, law, p, rel):
    def logs(d):
        u, _, x = model(P + d, law)(p)
        return np.array([0.5 * log(x), log(u) + 0.5 * log(x)])

    delta = P * rel
    r, M = (logs(-2 * delta) - 8 * logs(-delta) + 8 * logs(delta) - logs(2 * delta)) / (
        12 * delta
    )
    assert M > 0
    return r / M


def compare(P, law, fraction, sign):
    p = P * fraction
    u, t, x = model(P, law)(p)
    Pc, pc = match(u, t)
    a, b, z = model(Pc, stiff)(pc)
    assert max(abs(a - u), abs(b - t)) < 1e-10
    gap = z - x * (law(p) - p)
    readings = []
    for rel in (0.001, 0.0005):
        orig = slope(P, law, p, rel)
        lum = slope(Pc, stiff, pc, rel)
        readings.append((orig, lum))
    assert np.max(np.abs(np.diff(readings, axis=0))) < 1e-8
    if sign:
        assert gap * sign > 1e-6 and (lum - orig) * sign > 1e-6
    else:
        assert abs(gap) < 1e-9 and abs(lum - orig) < 1e-8
    print(
        f"{P:.2f} {fraction:.2f}: u {u:.9f} t {t:.9f}  Z-z {gap:+.8f}  slopes {orig:.9f} {lum:.9f}"
    )


if __name__ == "__main__":
    for name, P, law, sign in [
        ("luminal equality", 0.80, stiff, 0),
        ("linear soft", 0.30, lambda p: 1 + 2 * p, 1),
        ("nonlinear causal", 0.40, lambda p: 1 + p + 0.65 * p * p, 1),
        ("negative control k<1", 0.20, lambda p: 1 + 0.8 * p, -1),
    ]:
        print(name)
        for fraction in (0.55, 0.15, 0.0):
            compare(P, law, fraction, sign)
    for P in (0.91, 0.94):
        v = slope(P, stiff, 0, 0.0005)
        assert (0.92346 - P) * v > 0
        print(f"boundary control: stiff P={P:g}, S={v:.9f}")
