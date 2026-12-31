"""Deterministic rational interval certificate for Proposition 19.
The matrix and scalar interval primitives are adapted from the companion
tracking/independent.py. The witness, coverage, grid and sharp-threshold
checks below target the three histories in the joint example. No trajectory simulation.
Run under Python 3.10+ with assertions enabled.
"""

from fractions import Fraction as F
from functools import lru_cache
from math import ceil, factorial

if not __debug__:
    raise RuntimeError("assertions required")


# Terminating decimal literals below are parsed through their printed decimal strings.
def f(x):
    return F(str(x))


def seq(*xs):
    return [f(v) for v in xs]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def trans(a):
    return list(zip(*a))


def prod(a, b):
    return [[dot(r, c) for c in trans(b)] for r in a]


def energy(r, a):
    return dot(r, [dot(x, r) for x in a])


def pos(a):
    # LDL by Schur complements
    while a:
        assert a[0][0] > 0
        a = [
            [v - a[i][0] * a[0][j] / a[0][0] for j, v in enumerate(row) if j]
            for i, row in enumerate(a)
            if i
        ]


def unit(n):
    return [[F(i == j) for i in range(n)] for j in range(n)]


def invert(a):
    n = len(a)
    x = [list(r) + s for r, s in zip(a, unit(n))]
    for i in range(n):
        r = [v / x[i][i] for v in x[i]]
        x = [r if i == j else [t - l[i] * z for t, z in zip(l, r)] for j, l in enumerate(x)]
    return [r[n:] for r in x]


P = [
    seq(1.52873803, 0.58151693, 0.0944375),
    seq(0.58151693, 0.67707963, 0.12948833),
    seq(0.0944375, 0.12948833, 0.03437111),
]
pos(P)
Y = invert(P)
assert prod(P, Y) == unit(3)


def plant(n, c):
    return [seq(0, 4, 0), [-f(4.905) * c, f(-0.4), F(4)], [-20 - 5 * n, -30 - 2 * n, -20]]


for n in [0, 1]:
    for c in seq(0.875, 1):
        V = prod(P, plant(n, c))
        pos([[-V[i][j] - V[j][i] - 5 * P[i][j] for j in range(3)] for i in range(3)])
        for r, lim in [
            (seq(1, 0, 0), 1),
            (seq(0, 4, 0), f(10.36)),
            (seq(0, 0, 16), 166),
            (seq(4, 1.6, 0), f(4.24)),
            ([-16 - 4 * n, -24 - f(1.6) * n, 0], 60),
            ([-16 - 4 * n, -24 - f(1.6) * n, -16], 121),
        ]:
            assert energy(r, Y) < lim**2


@lru_cache(None)
def expneg(x):
    # x <= 20, alternating brackets after argument reduction
    assert 0 <= x <= 20
    t = s = F(1)
    for i in range(1, 32):
        t *= (-x) / (32 * i)
        s += t
    a = s**32
    b = (s - t * x / 1024) ** 32
    return F(int(a * 10**22), 10**22), F(ceil(b * 10**22), 10**22)


def exp1(x):
    return expneg(f(x))[1]


@lru_cache(None)
def radi(t):
    if t <= 0:
        return F(0), F(0)
    x = t / 2
    l, h = expneg(x)
    return tuple(f(0.03) * (1 - (1 + x + x * x / 2) * e) for e in [h, l])


def R(t):
    return radi(f(t))[1]


def r(t):
    return radi(f(t))[0]


def trigon(x, i):
    # i=0 cosine, i=1 sinc
    t = [(-1) ** j * f(x) ** (2 * j) / factorial(2 * j + i) for j in range(7)]
    return sum(t[:-1]), sum(t)


def limits(a, b, dc, dn):
    assert trigon(a, 0)[1] < f(0.979) + dc and trigon(b, 0)[0] > f(0.979) - dc
    l, u = trigon(0.5, 1)
    assert (trigon(a, 1)[1] - l) / (1 - l) < f(0.827) + dn
    assert (trigon(b, 1)[0] - u) / (1 - u) > f(0.827) - dn


limits(0.202, 0.212, f(0.0015), f(0.010))
limits(0.172, 0.242, f(0.009), f(0.065))
assert trigon(0.5, 0)[0] > f(0.875)
j, pm, am, u0, ss = seq(0.00375, 0.008121, 0.004651, 0.181762, 0.000843)
assert 16 * j * exp1(2) < pm
a, b = seq(1.4142135, 1.4142136)
assert a * a < 2 < b * b and 4 * j * ((b - 1) * exp1(2 - b) + (b + 1) * exp1(2 + a)) < am
assert 2 * j + f(20.37) * pm + f(1.9) * am < u0 and P[2][2] * u0 * u0 < (40 * ss) ** 2
assert f(19.62) * f(0.237) + am + f(0.4) * pm + 166 * ss < 5 and 2420 * ss < 3
# Interval matrix representation [a,b]/K. No round-to-nearest operations.
K = 10**52


def multiply(A, B):
    out = []
    for row in A:
        line = []
        for col in trans(B):
            l = h = 0
            for (u, v), (w, x) in zip(row, col):
                y = u * w, u * x, v * w, v * x
                l += min(y)
                h += max(y)
            line.append((l // K, -((-h) // K)))
        out.append(line)
    return out


def mat_exp(A, t):
    H = [[f(x) * t / 8192 for x in row] for row in A]
    z = max(sum(map(abs, row)) for row in H)
    assert z < f(0.1)
    n = 26
    rem = 2 * z ** (n + 1) / factorial(n + 1)
    E = unit(len(A))
    for i in range(n, 0, -1):
        E = [[x / i + F(h == k) for k, x in enumerate(row)] for h, row in enumerate(prod(H, E))]
    W = [[(int((x - rem) * K // 1), ceil((x + rem) * K)) for x in row] for row in E]
    for i in range(13):
        W = multiply(W, W)
    return W


nom = plant(f(0.827), f(0.979))
# Integral: integrate piecewise linear interpolant in absolute value
# using its endpoint triangle bound; interpolation error uses second derivative.
step = F(1, 200)
G = mat_exp(nom, step)
Z = [[(int(x) * K,) * 2 for x in row] for row in unit(3)]
integ = [F(0), F(0)]
for i in range(1001):
    for k in range(2):
        integ[k] += F(max(map(abs, Z[0][k + 1])), K) * (1 if 0 < i < 1000 else F(1, 2)) * step
    Z = multiply(G, Z)
d2 = prod(nom, nom)[0]
assert energy(d2, Y) < 180**2
for k, c in enumerate(seq(0.824, 0.186)):
    assert P[k + 1][k + 1] < c * c
    integ[k] += step**3 * 180 * c / 12 / (1 - exp1(step * f(2.5))) + c * exp1(12.5) / f(2.5)
assert integ[0] < f(0.15) and integ[1] < f(0.029)


def nominal_error(z, dc, dn):
    return (
        f(0.824) * f(4.905) * dc * z + f(0.186) * (dn * f(5.3) * z + f(19.62) * dc * pm / 16)
    ) / f(2.5)


# Nominal source composed segment-by-segment. Order x, z, p, a, constant.
A = [list(v) + seq(0, 0, 0, 0) for v in nom] + [
    seq(0, 0, 0, 0, 1, 0, 0),
    seq(0, 0, 0, 0, 0, 1, 0),
    seq(0, 0, 0, -0.125, -0.75, -1.5, 0.00375),
    seq(0, 0, 0, 0, 0, 0, 0),
]
A[2][3:] = [F(1, 128), (f(0.75) - f(19.62) * f(0.979)) / 16, f(1.1) / 16, -j / 16]


# Scalar support via direct bisection of the crossover, using logarithm-free ratio.
@lru_cache(None)
def extra(D, v):
    assert 0 <= v < D
    a, b = expneg((D - v) / 4)
    # Ratio (x+D)e^{-D/4}/((x+v)e^{-v/4}) decreases with x.
    l, u = F(0), F(12)
    assert (u + D) * b < u + v
    for _ in range(46):
        x = (l + u) / 2
        if (x + D) * a > x + v:
            l = x
        elif (x + D) * b < x + v:
            u = x
        else:
            l = max(l, x - F(1, 10**12))
            u = min(u, x + F(1, 10**12))
            assert (l + D) * a >= l + v and (u + D) * b <= u + v
            break
    return 2 * (R(D + u) - r(D) - r(v + l) + R(v))


def bridge(i):
    # Bernstein polynomial with control points 0,0,0,1,1,1
    z = F(i, 160)
    return z**5 + 5 * z**4 * (1 - z) + 10 * z**3 * (1 - z) ** 2


def smooth(old, new, start):
    vals = []
    for i in range(160):
        a = start + F(i, 400)
        b = a + F(1, 400)
        l = max(old(a), old(b))
        h = max(new(a), new(b))
        vals.append(max((1 - bridge(k)) * l + bridge(k) * h for k in (i, i + 1)))
    return max(vals)


# Supplement the inherited bounds with each number used in the proof.
def dec_hi(x, n=10):
    return f"{ceil(x * 10**n) / 10**n:.{n}f}"


def dec_lo(x, n=10):
    return f"{(x * 10**n // 1) / 10**n:.{n}f}"


def report(label, *xs):
    print(label, *(dec_hi(x) for x in xs))


assert energy(seq(5, 2, 0), Y) < f(5.3) ** 2
assert integ[0] < f(0.145613) and integ[1] < f(0.028422)
E = f(0.00035)
res = f(0.15) * f(4.905) * f(0.009) * ss + f(0.029) * (u0 / 16 + f(0.065) * f(5.3) * ss)
assert res < E
report("kernel integrals, position residual", *integ, res)
assert r(6.88) > f(0.02)
assert R("6.866884") < f(0.02) < r("6.866886")
slew = 16 * f(0.01) ** 3 / (1 - f(0.981) * f(0.01) ** 2)
assert r(6.872) - slew / 2 > f(0.020006)
print("slew lower", dec_lo(r(6.872) - slew / 2))
witnesses = [
    (3.60, 0.359301, 1.437790, 5.36, 0.001070, 0.000477, 0.002193, 0.020049),
    (4.90, 0.844438, 2.523684, 5.31, 0.001557, 0.000487, 0.002238, 0.020040),
    (6.60, 1.625031, 4.014264, 5.28, 0.004189, 0.000479, 0.002217, 0.020031),
]
for row in witnesses:
    a, l, h, b, lim, qmax, vmax, minsep = seq(*row)
    low, high, dc, dn = (
        seq(0.202, 0.212, 0.0015, 0.010) if a < 6 else seq(0.200, 0.214, 0.002, 0.014)
    )
    limits(low, high, dc, dn)

    def W(x):
        return r(x) - 2 * R(x - l) + 2 * r(x - h), R(x) - 2 * r(x - l) + 2 * R(x - h)

    peak = max(abs(y) for i in range(int(20 * a) + 1) for y in W(F(i, 20))) + pm / 20
    assert peak < lim and lim + ss + f(0.0005) < high - f(0.207) == f(0.207) - low
    err = nominal_error(ss, dc, dn)
    state = [[(0, 0)] for _ in range(7)]
    for dt, sign in [(l, 1), (h - l, -1), (a - h, 1)]:
        state[6] = [(sign * K, sign * K)]
        state = multiply(mat_exp(A, dt), state)

    def absbound(i, k, m):
        return max(abs(F(state[i][0][u] + m * state[k][0][u], K)) for u in (0, 1))

    qa = absbound(3, 0, 1) + err
    va = absbound(4, 1, 4) + f(10.36) * err
    w = W(a + b)[0]
    assert qa < qmax < f(0.0005) and va < vmax < f(0.00225) and w > minsep > f(0.02)
    report("witness upper: peak, error, position, velocity", peak, err, qa, va)
    print("separation lower", dec_lo(w))


def caps(g):
    if g < 3600:
        return 6850, 6880
    if g < 4900:
        return 5300, 5360
    if g < 6600:
        return 5250, 5310
    return 5250, 5280


for i in range(1, 138):
    x = 50 * i
    y, z = caps(x)
    if y > 5250:
        assert x < 4900 and x + y <= 10500
    if z > 5310:
        assert x < 4900 and x + z <= 10560
    if x <= 6800:
        assert x + z <= 12080
    if x >= 3600:
        assert y + 12 <= z < y + 50 + 12
print("all grid gap transitions and 136 short-horizon slots passed")


def drive(maxangle, change, length, cap):
    speed = f(1.875) * change / length
    acc = f(5.774) * change / length**2
    jerk = 60 * change / length**3
    u = acc + f(19.62) * maxangle + f(0.4) * speed
    du = jerk + f(19.62) * speed + f(0.4) * acc
    w = u + du / 20
    assert f(5.774) ** 2 > F(100, 3)
    assert all(x < y for x, y in zip([u, w, du], cap))
    report("receiver upper: drive, command, rate", u, w, du)


for row in [
    (6.30, 5.85, 6.24, 0.00149, 0.362, 0.019943),
    (6.45, 6.10, 6.16, 0.00153, 0.012, 0.019733),
]:
    start, period, D, eta, U, cap = seq(*row)
    assert period + U <= D and f(0.03) - r(D) < 8 * eta
    assert U + f(0.4) < f(1.9) < f(2.3) < period < D
    drive(f(0.23785), f(0.03085) + 7 * eta, f(0.4), seq(6.25, 8.42, 43.4))

    def near(v):
        return f(0.0012) + pm * v

    def pred(v):
        return (R(D) + extra(D, v) if v < D else 2 * R(v) - r(D)) + eta + E

    vals = [
        smooth(lambda v: R(start + v) + E, near, U),
        smooth(lambda v: pred(period + v), near, U),
        smooth(near, pred, f(1.9)),
        near(f(1.9)),
        pred(f(2.3)),
        pred(D),
        pred(period + U),
        R(start + U) + E,
    ]
    report("bridge 1a, 1b, 2 and all holds", *vals[:3], max(vals[3:]))
    table = (
        seq(0.019802, 0.019935, 0.019942, 0.019939)
        if start == f(6.30)
        else seq(0.019195, 0.019715, 0.019732, 0.019725)
    )
    assert all(x < y for x, y in zip(vals[:3] + [max(vals[3:])], table))
    assert max(vals) < cap < f(0.02)

# Three-frame comparator. All grid radii are rounded down before differencing.
Q = f(0.207)
e_src = f(0.000844)
A1 = R(6.25) + e_src + f(0.0005)
A2 = R(10) + e_src + f(0.0005)
drive(
    Q + max(f(0.6) * A1, f(0.2) * A1 + f(0.7) * A2),
    f(0.8) * A1 + f(0.7) * A2,
    f(0.6),
    seq(5.13, 5.73, 12.1),
)
scale = 10**14
rr = [int(scale * r(F(k, 100))) for k in range(1371)]
assert all(R(F(k, 100)) - F(v, scale) < F(2, scale) for k, v in enumerate(rr))


def mass(k, i):
    return rr[max(0, k - i)] - rr[max(0, k - i - 1)]


def supp(k, w1, w2):
    m = abs(w1) + abs(w2)
    val = sum(abs(10 * mass(k, i) - w1 * mass(625, i) - w2 * mass(1000, i)) for i in range(k))
    return F(val, 10 * scale) + F(1, 10**8) + pm * F(10 + m, 1000) + F(m, 10) * (e_src + f(0.0005))


def blend(t, start):
    x = min(F(1), max(F(0), (t - start) / f(0.6)))
    return x**3 * (10 - 15 * x + 6 * x * x)


def held(k):
    t = F(k, 100)
    end = t + F(1, 100)
    if end <= f(6.262):
        return R(end) + e_src
    a = supp(k, 6, 0)
    if t < f(6.862):
        u, b, v = R(t), f(6.262), a
    elif end <= f(10.012):
        return a + pm / 100 + e_src
    else:
        u, b, v = a, f(10.012), supp(k, -2, 7)
    return max(u + (v - u) * blend(ti, b) for ti in (t, end)) + pm / 100 + e_src


fixed = max(held(k) for k in range(1370))
report("fixed error upper", fixed)
assert fixed < f(0.019655)
assert pm + f(10.36) * ss < f(0.017)
assert f(0.017) + f(0.001) < 8 * f(0.0025)
assert 8 * 238 + 7 == 1911 and 137 < 2**16
for T, row in [(30, (5, 5, 6)), (100, (15, 17, 19))]:
    for h in seq(6.866884, 6.866886):
        assert (
            1 + ceil((T - h) / f(6.80)),
            2 + ceil((T - f(12.54)) / f(5.85)),
            ceil((T - f(1.66)) / f(5.25)),
        ) == row
    print("T", T, "causal lower, causal upper, fixed lower", row)
print("Proposition 19 interval certificate PASS")
