"""Self-contained arithmetic checks for the joint example, Python >=3.9, standard library.
Run normally, without -O. No external files, simulation, or network are used.
Decimal printouts are for reading only. Inequalities use fractions.
"""

from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import factorial, lcm

if not __debug__:
    raise RuntimeError("Please run without -O (all validation uses assert).")


def q(x):
    return F(str(x))


def nums(*xs):
    return tuple(map(q, xs))


def show(label, *xs):
    print(label, *(f"{float(x):.12g}" for x in xs))


@lru_cache(None)
def ex(x):
    """Bounds for exp(-x), x>=0. Positive Taylor series with geometric tail."""
    x = q(x)
    assert 0 <= x <= 20
    u = v = F(1)
    for i in range(1, 101):
        u *= x / i
        v += u
    scale = 10**23
    a = 1 / (v + u * x / 101 / (1 - x / 102))
    b = 1 / v
    return F(int(a * scale), scale), F(int(b * scale) + 1, scale)


@lru_cache(None)
def R(t):
    x = max(F(0), q(t) / 2)
    a, b = ex(x)
    return tuple(q(0.03) * (1 - e * (1 + x + x * x / 2)) for e in (b, a)) if x else (F(0), F(0))


def lo(t):
    return R(t)[0]


def hi(t):
    return R(t)[1]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def tr(A):
    return list(zip(*A))


def mv(A, x):
    return [dot(r, x) for r in A]


def mm(A, B):
    return [mv(tr(B), r) for r in A]


def det(A):
    if len(A) == 1:
        return A[0][0]
    return sum(
        (-1) ** j * b * det([r[:j] + r[j + 1 :] for r in A[1:]]) for j, b in enumerate(A[0])
    )


def pd(A):
    assert all(det([r[:n] for r in A[:n]]) > 0 for n in (1, 2, 3))


def inv(A):
    d = det(A)
    return [
        [
            (-1) ** (i + j) * det([r[:i] + r[i + 1 :] for k, r in enumerate(A) if k != j]) / d
            for j in range(3)
        ]
        for i in range(3)
    ]


def sq(P, x):
    return dot(x, mv(P, x))


# Shared certificate from (20)-(23) with deliberately rounded-up margins.
P = [
    nums(1.52873803, 0.58151693, 0.0944375),
    nums(0.58151693, 0.67707963, 0.12948833),
    nums(0.0944375, 0.12948833, 0.03437111),
]
alpha, beta, J, Q, eps, pm, am, r0, rs = nums(
    19.62, 0.4, 0.00375, 0.207, 0.02, 0.008121, 0.004651, 0.003561, 0.000843
)


def A(n, c):
    return [
        nums(0, 4, 0),
        [-alpha * c / 4, -beta, F(4)],
        [-(16 + 4 * n) / q(0.8), -(6 + beta * n) / q(0.2), F(-20)],
    ]


pd(P)
Pi = inv(P)
assert mm(P, Pi) == [[int(i == j) for j in range(3)] for i in range(3)]
for n, c in product((0, 1), nums(0.875, 1)):
    B = mm(P, A(n, c))
    pd([[-B[i][j] - B[j][i] - 5 * P[i][j] for j in range(3)] for i in range(3)])
    w = [-16 - 4 * n, -4 * (6 + beta * n), 0]
    assert sq(Pi, w) < 60**2 and sq(Pi, w[:2] + [-16]) < (2420 * q(0.05)) ** 2
assert Pi[0][0] < 1 and 16 * Pi[1][1] < q(10.36) ** 2 and 256 * Pi[2][2] < 166**2
assert sq(Pi, nums(4, 1.6, 0)) < q(4.24) ** 2
assert P[1][1] < q(0.824) ** 2 and P[2][2] < q(0.186) ** 2
for a, b, c, k in product((-1, 1), (-1, 1), (-1, 1), nums(0.875, 1)):
    eq, ev, ea = q(0.002) * a, q(0.005) * b, q(0.01) * c
    assert sq(P, [eq, ev / 4, (alpha * k * eq + beta * ev + ea) / 16]) < r0**2
d0, d1 = nums(1.41421356, 1.41421357)
assert d0**2 < 2 < d1**2
assert 16 * J * ex(2)[1] < pm
assert 4 * J * ((d1 - 1) * ex(2 - d1)[1] + (d1 + 1) * ex(2 + d0)[1]) < am
U = 2 * J + q(0.75) * pm + q(1.5) * am + alpha * pm + beta * am
assert P[2][2] * U**2 < (40 * rs) ** 2
Ur = am + alpha * (Q + q(0.03)) + beta * pm
assert Ur + 166 * r0 < 12 and Ur + 60 * r0 < 12 and 2420 * r0 < 48 and Q + q(0.03) + r0 < q(0.5)
res = q(0.000844)
assert rs + 2 * r0 * ex(10)[1] < res
assert hi(4) + 2 * r0 < eps
print("PASS  shared source and receiver bounds")
# Necessary condition for all budgets.
he0, he1 = nums(6.866884982150, 6.866884982151)
assert hi(he0) < eps < lo(he1)
h = q(0.01)
gap = lo(q(6.872)) - 8 * h**3 / (1 - alpha * h * h / 20) - eps
assert gap > q(0.00000658) and he0 + q(6.8) > q(6.872)
show("Physical exclusion margin >=", gap)


# Fixed-schedule witness. The leader is at rest until g-5.35.
def pulse(t, upper):
    a, b = (hi, lo) if upper else (lo, hi)
    return a(t) - 2 * b(t - q(1.04)) + 2 * a(t - q(2.94))


assert lo(6.88) > eps and lo(6.89) > eps
assert pulse(q(10.70), False) > q(0.0200669)
assert pulse(q(10.68), False) > q(0.020009)
# Check over [0,5.35], using distance <=0.1 from a left grid point.
m = max(abs(pulse(F(i, 10), k)) for i in range(54) for k in (0, 1))
assert m + pm / 10 < q(0.003) and q(0.003) + rs + q(0.0005) < q(0.005)


def trig(x, sinc):
    # Alternating series lower and upper, 0<x<=0.5.
    terms = [(-1) ** i * x ** (2 * i) / factorial(2 * i + int(sinc)) for i in range(9)]
    return sum(terms[:8]), sum(terms)


cl, cu = trig(q(0.212), False)[0], trig(q(0.202), False)[1]
c0, n0 = nums(0.979, 0.827)
assert c0 - q(0.0015) < cl < cu < c0 + q(0.0015)
sl, su = trig(q(0.212), True)[0], trig(q(0.202), True)[1]
hl, hu = trig(q(0.5), True)
assert n0 - q(0.01) < (sl - hu) / (1 - hu) < (su - hl) / (1 - hl) < n0 + q(0.01)
d = (
    q(0.824) * alpha / 4 * q(0.0015) * rs
    + q(0.186) * (q(0.01) * q(4.24) * rs / q(0.8) + alpha * q(0.0015) * pm / 16)
) / q(2.5)
assert d < q(0.0000065)
# Nominal augmented system (z,p,a,x1,x2,x3,1) with constant +J.
M = [[F(0)] * 7 for _ in range(7)]
M[0][1] = M[1][2] = F(1)
M[2][:3] = nums(-0.125, -0.75, -1.5)
M[2][6] = J
for i, row in enumerate(A(n0, c0)):
    M[i + 3][3:6] = row
for j in range(7):
    M[5][j] -= (M[2][j] + alpha * c0 * M[0][j] + beta * M[1][j]) / 16


def step(t):
    # exp(t*M)e7 via an integer recurrence. The discarded tail in each
    # component is bounded by the induced infinity norm exponential tail.
    B = [[t * x for x in row] for row in M]
    z = max(sum(map(abs, row)) for row in B)
    D = lcm(*(x.denominator for row in B for x in row))
    K = [[int(x * D) for x in row] for row in B]
    pw = [0] * 6 + [1]
    v = pw[:]
    den = 1
    n = 1400 if t <= q(5.35) else 1900  # allow for a longer history
    for i in range(1, n + 1):
        pw = mv(K, pw)
        v = [u * i * D + w for u, w in zip(v, pw)]
        den *= i * D
    assert z < n + 2 and z ** (n + 1) / factorial(n + 1) / (1 - z / (n + 2)) < F(1, 10**30)
    return [F(u, den) for u in v]


x = [a - 2 * b + c * 2 for a, b, c in zip(step(q(5.35)), step(q(4.31)), step(q(2.41)))]
aq = abs(x[0] + x[3]) + F(25, 10**30) + d
av = abs(x[1] + 4 * x[4]) + F(25, 10**30) + q(10.36) * d
show("Fixed: actual |q1-Q|, |v1| <", aq, av)
show("Fixed: terminal half-separation >", pulse(q(10.70), False))
assert aq < q(0.000354) and av < q(0.002167)
print("PASS  identical admissible bytes at the only regular frame")


# E_s(v;D) includes the future innovation radius, but not quantization
# or either mechanical residual. Bound its positive-part correction.
def correction(D, v):
    assert 0 <= v < D
    b = D - v
    el, eu = ex(b / 4)
    xl = max(F(0), b * el / (1 - el) - v)
    xu = max(F(0), b * eu / (1 - eu) - v)
    if xu == 0:
        return F(0)
    return 2 * (hi(D + xu) - lo(D) - lo(v + xl) + hi(v))


def physical(M, change, L):
    assert M >= Q and change > 0
    vel = F(15, 8) * change / L
    acc = q(5.774) * change / L**2
    assert q(5.774) ** 2 > F(100, 3)
    jerk = 60 * change / L**3
    u = acc + alpha * M + beta * vel
    ud = jerk + alpha * vel + beta * acc
    r = r0 * ex(10)[1]  # all transitions begin after 4 s
    theta, uc, wc, rate = M + r, u + 166 * r, u + q(0.05) * ud + 60 * r, ud + 2420 * r
    show("Bounds on |q|, |u|, |w|, raw slew:", theta, uc, wc, rate)
    assert theta < q(0.5) and uc < 12 and wc < 12 and rate < 48


# First four slots cover |F|>0.0052; the other four cover |F|<=0.0052.
s, D, eta, T, L = nums(6.3, 6.1, 0.0014, 6.462, 0.25)
inner = q(0.0052)
assert T == s + 3 * q(0.05) + q(0.012)
T2 = q(6.662)
assert T2 == s + 7 * q(0.05) + q(0.012)
C = lo(s + D) - hi(D)
assert hi(s + D) - lo(D) < inner + 4 * eta and inner / 4 <= eta


def finite(l, r):
    return hi(s + r) - C + correction(D, l) + eta + res


ef = [finite(F(a), q(b)) for a, b in [(0, 1), (1, 2), (2, 3), (3, 6.1)]]
show("New target task bounds over four age ranges:", *ef)
assert max(ef) < q(0.019882)
old1 = hi(T + q(0.1)) + res
old2 = hi(T + L) + res
assert old1 < q(0.019947) and old2 > ef[0]
b = q(0.4)
weight = 10 * b**3 - 15 * b**4 + 6 * b**5
late = (1 - weight) * old2 + weight * ef[0]
show("Early and late bridge task bounds:", max(old1, ef[0]), late)
assert late < q(0.019947)
# The small-forecast group can wait. Q is safe up to s+0.25 by R.
assert hi(s + q(0.25)) + res < q(0.019947) and T2 + L <= s + q(0.65)
small = max(finite(F(i, 100), F(i + 10, 100)) - eta + inner for i in [25, 35, 45, 55])
show("Delayed group, Q task bound:", small)
assert small < q(0.019947)
physical(Q + inner + 3 * eta, inner + 3 * eta, L)
print("PASS  two causal frames through 12.4 s")
# Multi-epoch policy. Each window optionally uses a virtual Q symbol.
D, eta, P0, s0, L = nums(6.02, 0.00141, 5.2, 5.75, 0.4)
assert q(0.03) - lo(D) < 9 * eta
assert P0 + q(0.412) + L <= D and hi(s0 + q(0.412) + L) + res < q(0.019947)


def far(v):
    return hi(D) + correction(D, v) + eta + res


def near(v):
    return max(pm * v + q(0.0005) + res, q(0.002) + pm * (v - q(0.2))) + res


a, b, c = nums(1.75, 1.9, 2.15)
assert b - a < L / 2 and c - a == L
assert near(b) < far(a)
show(
    "Second bridge: near at 1.9, far at 1.75, near at 2.15, far at 1.9:",
    near(b),
    far(a),
    near(c),
    far(b),
)
assert (near(b) + far(a)) / 2 < eps and max(near(c), far(b)) < q(0.019947)
physical(Q + q(0.031344), q(0.031344) + 8 * eta, L)
assert (q(0.03) - lo(D)) / 15 < eta and F(3, 100) / 15 == q(0.002)
for N in range(2, 20):
    H = s0 + (N - 2) * P0 + D
    if N in [2, 3, 4, 5, 6, 19]:
        show("Upper construction horizon, N=" + str(N), H)
    if N in [3, 4, 5]:
        assert H > he1 + (N - 2) * q(6.8)
# Check integer budgets for the reported horizons.
from math import ceil

for t, info, phys, ub in [
    (8, 2, 2, 2),
    (12, 2, 2, 2),
    (12.18, 2, 2, 2),
    (12.40, 2, 2, 2),
    (13.7, 2, 3, 3),
    (20.5, 3, 4, 4),
    (27.3, 4, 5, 5),
    (30, 5, 5, 6),
    (100, 15, 15, 19),
]:
    for hh in (he0, he1):
        assert 1 + ceil((q(t) - hh) / q(6.85)) == info
        assert 1 + ceil((q(t) - hh) / q(6.8)) == phys
    assert (ub == 2 and q(t) <= q(12.40)) or q(t) <= s0 + (ub - 2) * P0 + D
    print(f"H={t}: information >= {info}, physical >= {phys}, achievable <= {ub}")
assert s0 + 17 * P0 + q(0.2) == q(94.35)
assert s0 + 17 * P0 + D >= 100 and s0 + 4 * P0 + D >= 30
print("PASS  periodic timing code, with optional repeated omission")
# Independent check of a fixed-schedule bound, using an integral partition different
# from the other verification. Each bin takes the absolute value of a signed integral.
# The total correction is <= 0.01 * integral |kernel derivative|.
scale = 10**14
rr = [int(scale * lo(F(k, 100))) for k in range(1371)]
assert all(hi(F(k, 100)) - F(v, scale) < F(2, scale) for k, v in enumerate(rr))


def mass(k, i):
    return rr[max(0, k - i)] - rr[max(0, k - i - 1)]


def supp(k, w1, w2):
    if w1 == 0 and w2 == 0:
        return hi(F(k, 100))
    m = abs(w1) + abs(w2)
    val = sum(abs(10 * mass(k, i) - w1 * mass(625, i) - w2 * mass(1000, i)) for i in range(k))
    return F(val, 10 * scale) + F(1, 10**8) + pm * F(10 + m, 1000) + F(m, 10) * (res + q(0.0005))


def blend(t, start):
    b = min(F(1), max(F(0), (t - start) / q(0.6)))
    return 10 * b**3 - 15 * b**4 + 6 * b**5


def held(k):
    t = F(k, 100)
    r = t + F(1, 100)
    if r <= q(6.262):
        return hi(r) + res
    a = supp(k, 6, 0)
    if t < q(6.862):
        u, b, v = hi(t), q(6.262), a
    elif r <= q(10.012):
        return a + pm / 100 + res
    else:
        u, b, v = a, q(10.012), supp(k, -2, 7)
    return max(u + (v - u) * blend(ti, b) for ti in (t, r)) + pm / 100 + res


fixed = max(held(k) for k in range(400, 1370))
show("Independent conservative 13.7 s fixed-three bound:", fixed)
assert fixed < q(0.01965455)
A1 = hi(6.25) + res + q(0.0005)
A2 = hi(10) + res + q(0.0005)
physical(Q + max(q(0.6) * A1, q(0.2) * A1 + q(0.7) * A2), q(0.8) * A1 + q(0.7) * A2, q(0.6))
print("PASS  original fixed three-frame plan (independent, looser bound)")
print("Arithmetic checks passed.")
