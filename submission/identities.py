"""Exact symbolic cross-check starting from the fixed-radius variation."""

from sympy import Matrix, symbols, cancel, diff

u, t, z, L, k, m, n = symbols("u t z L k Zu Zt")
W = 1 - 2 * u
H = z + 2 * t
g = (u + t) / W
b = H / W
j = 3 - (z + t) / u
h = t / u
A = 2 / W
B = 1 / (1 + h) + 2 * u / W
pos = Matrix([u, t, z])
flow = Matrix([z + t - u, 2 * t - H * g, 2 * z - (k - 1) * H * g])
# Normalize the fixed-r variation by u_P: z_P=(k-1)t_P.
dv = Matrix([1, L, (k - 1) * L])
fld = flow.jacobian(pos) * dv
dL = fld[1] - L * fld[0]


def check(tag, expr):
    assert cancel(expr) == 0, tag
    print("PASS", tag)


def along(fun):
    return sum(diff(fun, w) * v for w, v in zip(pos, flow)) + diff(fun, L) * dL


def phi(d):
    return (j + d) * (A + B * d) - (3 - j) * d


D = H * g / (u * L) - j
check("D via fixed-radius linearization at arbitrary k", along(D) - phi(D))
check(
    "luminal response", dL.subs(k, 1) - (3 * L - L**2 - 2 * g * L - b * (1 + L + 2 * g))
)
area = L * flow[0] - flow[1]
check(
    "Jacobian transport",
    along(area).subs(k, 1) - (2 - L - 2 * g - b) * area - 2 * z * (L + g),
)
check(
    "radial acceleration", along(flow[0]).subs(k, 1) - (L - 1) * flow[0] - 2 * z + area
)


def X(expr):
    return diff(expr, u) - g * diff(expr, t) + (m - g * n) * diff(expr, z)


lam = m - g * n
check("Xb", X(b) - (lam - 2 * g + 2 * b) / W)
a1 = X(flow[0])
a2 = X(flow[1]) + along(g)
check("bracket u", a1 - (lam - 1 - g))
check("bracket transverse", a2 + g * a1 + 4 * g + (g * (u + t) - 2 * t) / W)

N, F, e = symbols("Xell F e")


def lift(fun):
    return X(fun) + N * diff(fun, L)


Q = u * (D + 3)
formula = lam - g + ((lam - 2 * g) * g + b * (1 + g)) / L - H * g * N / L**2
check("XQ", lift(Q) - formula)
check("source", A + (B + 1) * D + u * lift(D) - (A - 3 + B * D + formula))
check(
    "barrier slack",
    formula.subs({N: 0, m: L + g + g * n}) - (L + g + g / L) - (b - g) * (1 + g) / L,
)
check("causal change", phi(F).subs(z, z - e) - phi(F) - e * (A + (B + 1) * F) / u)
check(
    "inverse",
    (Matrix([[flow[0], flow[1]], [1, L]]).inv() * Matrix([2 * z, 0])).dot(
        Matrix([1, -g])
    )
    - 2 * z * (L + g) / area,
)
check(
    "small-alpha bound",
    (L * (3 - L) - 8 * u * L - 6 * u * (1 + L + 8 * u) - u * (6 * L - 6 - 48 * u)).subs(
        L, 3 - 20 * u
    ),
)
check("scale-invariant crossing", (g - 1) - (3 * u + t - 1) / W)
print("All identities over rational functions; no sampling.")
