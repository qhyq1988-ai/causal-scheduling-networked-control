"""Independent verifier, no imports of the proposal, replay code or earlier checker.
Integer interval matrix exponentials, trapezoid interpolation remainder,
separate algebra for the shared P, direct extremum bounds and an exact
integer dynamic program for the fixed-schedule packing argument.
"""

import json
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, factorial
from pathlib import Path

if not __debug__:
    raise RuntimeError("assertions required")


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
        for a in seq(-0.002, 0.002):
            for b in seq(-0.005, 0.005):
                for u in seq(-0.01, 0.01):
                    assert (
                        energy([a, b / 4, (f(19.62) * c * a + f(0.4) * b + u) / 16], P)
                        < f(0.003561) ** 2
                    )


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
j, pm, am, u0, ro, ss = seq(0.00375, 0.008121, 0.004651, 0.181762, 0.003561, 0.000843)
assert 16 * j * exp1(2) < pm
a, b = seq(1.4142135, 1.4142136)
assert a * a < 2 < b * b and 4 * j * ((b - 1) * exp1(2 - b) + (b + 1) * exp1(2 + a)) < am
assert 2 * j + f(20.37) * pm + f(1.9) * am < u0 and P[2][2] * u0 * u0 < (40 * ss) ** 2
assert f(19.62) * f(0.237) + am + f(0.4) * pm + 166 * ro < 12 and 2420 * ro < 44
assert ss + (ro - ss) * exp1(5) < f(0.000863)
assert R(4) + 2 * ro < f(0.01996) and R(5) + ss + 2 * ro * exp1(10) < f(0.01996)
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


diff = nominal_error(ss, f(0.0015), f(0.01))
z = f(0.000863)
res = (
    z * exp1(7.5)
    + integ[0] * f(4.905) * f(0.009) * z
    + integ[1] * (u0 / 16 + f(0.065) * f(5.3) * z)
    + ro * exp1(12.5)
)
assert res < f(0.00035) and diff < f(0.0000065)
# Nominal source composed segment-by-segment. Order x, z, p, a, constant.
A = [list(v) + seq(0, 0, 0, 0) for v in nom] + [
    seq(0, 0, 0, 0, 1, 0, 0),
    seq(0, 0, 0, 0, 0, 1, 0),
    seq(0, 0, 0, -0.125, -0.75, -1.5, 0.00375),
    seq(0, 0, 0, 0, 0, 0, 0),
]
A[2][3:] = [F(1, 128), (f(0.75) - f(19.62) * f(0.979)) / 16, f(1.1) / 16, -j / 16]


def mask(t, a, b, tail):
    x = [[(0, 0)] for _ in range(7)]
    for dt, k in [(a, 1), (b - a, -1), (t - b, 1)]:
        x[6] = [(k * K, k * K)]
        x = multiply(mat_exp(A, dt), x)

    def peak(i, l, m):
        return max(abs(F(x[i][0][ii] + m * x[l][0][ii], K)) for ii in [0, 1])

    p = peak(3, 0, 1) + diff
    v = peak(4, 1, 4) + f(10.36) * diff
    f1 = lambda t: r(t) - 2 * R(t - a) + 2 * r(t - b)
    f2 = lambda t: R(t) - 2 * r(t - a) + 2 * R(t - b)
    assert max(
        max(abs(f1(F(i, 20))), abs(f2(F(i, 20)))) for i in range(int(t * 20) + 1)
    ) + pm / 20 < f(0.003)
    assert p < f(0.0005) and v < f(0.00221)
    assert f1(t + tail) > f(0.02002)
    if t == f(5.35):
        assert f1(t + f(5.33)) > f(0.020009)
    return [float(p), float(v), float(f1(t + tail))]


masks = [mask(*seq(3.8, 0.42, 1.605, 5.36)), mask(*seq(5.35, 1.04, 2.94, 5.35))]
assert r(6.88) > f(0.02002)
assert r(6.872) - F(80, 9999019) > f(0.02)
assert R("6.866884982150") < f(0.02) < r("6.866884982151")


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


def check_curve(m, s, p, D, w, eta, tol=f(0.01996)):
    # w is latest activation offset with full 12ms delay.
    assert p + w <= D and f(0.03) - r(D) + F(1, 10**6) < eta * m

    def near(v):
        return f(0.0012) + pm * v

    def pred(v):
        if v < D:
            return R(D) + extra(D, v) + eta + f(0.00035)
        return 2 * R(v) - r(D) + eta + f(0.00035)

    out = [
        smooth(lambda t: R(s + t) + f(0.00035), near, w),
        smooth(lambda t: pred(p + t), near, w),
        smooth(near, pred, f(1.9)),
    ]
    assert max(out) < tol and near(f(1.9)) < tol
    delta = f(0.03085) + (m - 1) * eta
    v = f(1.875) * delta / f(0.4)
    a = f(5.774) * delta / f(0.16)
    rate = 60 * delta / f(0.064) + f(19.62) * v + f(0.4) * a
    u = a + f(19.62) * f(0.23785) + f(0.4) * v
    assert rate + 2420 * ro * exp1(10) < 44 and u + rate / 20 + 166 * ro * exp1(10) < 12
    return list(map(float, out))


curves = [
    check_curve(8, *seq(6.30, 5.85, 6.24, 0.362, 0.00149)),
    check_curve(8, *seq(6.45, 6.10, 6.16, 0.012, 0.00153)),
    check_curve(16, *seq(6.45, 6.4, 6.46, 0.012, 0.00071)),
]
# Verify prior two-frame nonuniform construction directly with a finer grid.
D = f(6.1)
s = f(6.3)
assert R(s + D) - r(D) < f(0.0108)


def full(v, u):
    return R(s + u) - r(s + D) + R(D) + extra(D, v)


def poly(t):
    x = min(1, max(0, t / f(0.25)))
    return x**3 * (10 - 15 * x + 6 * x * x)


prior = F(0)
for i in range(610):
    v = F(i, 100)
    u = v + f(0.01)
    e = full(v, u)
    for g, err, out in [(f(0.162), f(0.0014), False), (f(0.362), f(0.0013), True)]:
        old = R(s + u)
        if out:
            old = min(old, e + f(0.0052))
        for t in [v, u]:
            y = poly(t - g)
            prior = max(prior, (1 - y) * old + y * (e + err) + f(0.000844))
assert prior < f(0.02)
# Integer DP over 137 possible grid gaps. Transition checks at the maximum delay.
prev = [None] + list(range(1, 138))
for N in range(2, 251):
    end = max(50 * prev[j] + (5360 if j >= 76 else 6880) for j in range(1, 138))
    assert end <= 5300 * N + 1610
    best, short = max(prev[1:]), max(prev[1:76])
    prev = [None] + [k + (best if 50 * k + 12 <= 5360 else short) for k in range(1, 138)]
lead = check_curve(8, *seq(6.298, 5.85, 6.24, 0.364, 0.00149))
out = dict(
    lead2ms=lead,
    integrals_upper=list(map(float, integ)),
    post5=float(res),
    masks=masks,
    peak_enclosures=curves,
    prior_two_peak=float(prior),
    packing_dp_through=250,
)
cert = json.loads(Path("results/certificate.json").read_text())
for k, u in zip(("time8", "payload3", "payload4"), curves):
    assert F(cert[k]["worst"]) < f(0.01996)
for a in cert["budgets"]:
    H = f(a["H"])
    assert (a["causal_UB"] - 2) * f(5.85) + f(12.54) >= H
    assert a["fixed_LB"] == max(
        a["causal_LB"], ceil((H - f(1.61)) / f(5.30)), 3 if H >= f(12.18) else 2
    )
    assert a["causal_LB"] == 1 + ceil((H - f("6.866884982151")) / f(6.8))
Path("results/independent.json").write_text(json.dumps(out, indent=2) + "\n")
print("Independent arithmetic checks passed", out)
