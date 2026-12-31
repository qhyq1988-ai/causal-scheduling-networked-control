"""Auxiliary certificate. Python 3.10+, no packages. Uses prior_bounds for the shared P and exponential primitives."""

import json
from fractions import Fraction as F
from math import ceil, factorial
from pathlib import Path

import prior_bounds as b

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")
q, nums, ex, lo, hi = b.q, b.nums, b.ex, b.lo, b.hi
data = {}


def record(tag, **kw):
    data[tag] = {k: str(v) if isinstance(v, F) else v for k, v in kw.items()}
    print(tag, *(f"{k}={float(v):.10g}" for k, v in kw.items() if isinstance(v, F)))


# Short masked update. The independent verifier uses scaling and squaring.
T, L, R = nums(3.8, 0.42, 1.605)


def W(t, i):
    a, c = (hi, lo) if i else (lo, hi)
    return a(t) - 2 * c(t - L) + 2 * a(t - R)


m = max(abs(W(F(i, 10), k)) for i in range(39) for k in [0, 1]) + b.pm / 10
assert m < q(0.003)
x = [a - 2 * z + 2 * c for a, z, c in zip(b.step(T), b.step(T - L), b.step(T - R))]
aq = abs(x[0] + x[3]) + F(25, 10**30) + b.d
av = abs(x[1] + 4 * x[4]) + F(25, 10**30) + q(10.36) * b.d
assert aq < q(0.000387) and av < q(0.002193)
assert W(T + q(5.36), 0) > q(0.0200278) and lo(6.88) > q(0.0200278)
record(
    "mask_3.8",
    q_upper=F(387, 10**6),
    v_upper=F(2193, 10**6),
    leader_peak_pre=m,
    half_separation_lower=W(T + q(5.36), 0),
)
# Physical gap barrier for fixed plans uses only R(6.88). Pair charging:
assert q(3.75) + q(6.85) == 2 * q(5.30)
assert q(3.75) + q(6.88) <= q(5.3) + q(5.36)
assert q(5.35) + q(0.012) > q(5.36)
# Impulse bound. Left endpoint Riemann sum with analytic total variation correction.
A = b.A(q(0.827), q(0.979))
dT = F(1, 1000)
n = 5000
B = [[x * dT for x in r] for r in A]
z = max(sum(map(abs, r)) for r in B)
assert z < q(0.08)
power = E = [[F(i == j) for j in range(3)] for i in range(3)]
for k in range(1, 15):
    power = [[x / k for x in row] for row in b.mm(B, power)]
    E = [[x + y for x, y in zip(r, s)] for r, s in zip(E, power)]
assert z**15 / factorial(15) / (1 - z / 16) < F(1, 10**26)
scale = 10**21
Ei = [[int(x * scale) for x in r] for r in E]
# Each entry error < 2e-21, component magnitude checked <=20. Local P-norm
# error <= 3*(3*20*2+1)e-21, cumulative component 1 error < 2e-15.
assert sum(map(sum, b.P)) < 9 and n * 3 * (3 * 20 * 2 + 1) < 2 * 10**6


def impulse(j, c):
    v = [scale * int(j == i) for i in range(3)]
    S = 0
    for _ in range(n):
        assert max(map(abs, v)) <= 20 * scale
        S += abs(v[0])
        v = [e // scale for e in b.mv(Ei, v)]
    # Integral per cell <= dt * |left| + 1/2 dt^2 * sup |derivative|.
    assert b.P[j][j] < c * c
    return (
        F(S, scale) * dT
        + F(1, 10**14)
        + dT**2 * q(10.36) * c / 2 / (1 - ex(q(2.5) * dT)[1])
        + c * ex(q(12.5))[1] / q(2.5)
    )


i2, i3 = impulse(1, q(0.824)), impulse(2, q(0.186))
assert i2 < q(0.15) and i3 < q(0.029)
cl = b.trig(q(0.242), False)[0]
cu = b.trig(q(0.172), False)[1]
assert q(0.970) < cl < cu < q(0.988)
hl, hu = b.trig(q(0.5), True)
assert (b.trig(q(0.242), True)[0] - hu) / (1 - hu) > q(0.762)
assert (b.trig(q(0.172), True)[1] - hl) / (1 - hl) < q(0.892)
assert q(0.03) + b.r0 + q(0.0005) < q(0.035)
rho = q(0.000863)
assert b.rs + (b.r0 - b.rs) * ex(5)[1] < rho
assert b.U < q(0.181762)
err = (
    rho * ex(q(7.5))[1]
    + q(0.15) * q(4.905) * q(0.009) * rho
    + q(0.029) * (q(0.181762) / 16 + q(0.065) * q(5.3) * rho)
    + b.r0 * ex(q(12.5))[1]
)
res = q(0.00035)
assert err < res
record("source_after5", integral2=i2, integral3=i3, joint_residual=err)
assert hi(5) + b.res < q(0.0199)


def S(t):
    return t**3 * (10 - 15 * t + 6 * t * t)


def mix(x, y, k):
    return (1 - k) * x + k * y


def design(tag, m, s, p, D, eta, window):
    s, p, D, eta, window = nums(s, p, D, eta, window)
    U = window + q(0.012)
    assert q(0.03) - lo(D) + F(1, 1000000) < m * eta and D >= p + U
    assert (s * 20).denominator == (p * 20).denominator == 1 and (s > 5 and p > q(2.3))
    assert window == 0 or window == F(m - 1, 20)

    def near(v):
        return q(0.0012) + b.pm * v

    def far(v):
        if v < D:
            return hi(D) + b.correction(D, v) + eta + res
        return 2 * hi(v) - lo(D) + eta + res

    # For v>=2.30, far is nonincreasing until D and nondecreasing after D.
    a, c = nums(1.90, 2.30)
    bounds = [hi(s + U) + res, far(c), far(p + U), near(a)]
    for start in [True, False]:
        mx = F(0)
        for j in range(80):
            right = U + F(j + 1, 200)
            old = hi(s + right) + res if start else max(far(p + U), far(p + right))
            mx = max(mx, *(mix(old, near(right), S(F(k, 80))) for k in (j, j + 1)))
        bounds.append(mx)
    bounds.append(
        max(
            mix(near(a + F(j + 1, 200)), far(a + F(j, 200)), S(F(k, 80)))
            for j in range(80)
            for k in (j, j + 1)
        )
    )
    assert max(bounds) < q(0.02)
    assert (m - 1) * eta < q(0.03085)
    b.physical(b.Q + q(0.03085), q(0.03085) + (m - 1) * eta, q(0.4))
    record(
        tag,
        m=m,
        s=s,
        p=p,
        D=D,
        eta=eta,
        window=window,
        quantizer_slack=m * eta - (q(0.03) - lo(D)),
        worst=max(bounds),
        stages=[str(x) for x in bounds],
    )
    return max(bounds)


time8 = design("time8", 8, 6.30, 5.85, 6.24, 0.00149, 0.35)
bits3 = design("payload3", 8, 6.45, 6.10, 6.16, 0.00153, 0)
bits4 = design("payload4", 16, 6.45, 6.40, 6.46, 0.00071, 0)
assert time8 < q(0.01996)
# Preregistered challenge: one less symbol group without any other adjustment
assert 7 * q(0.00149) < q(0.03) - hi(6.24)
# grid-period and gap budget check at listed finite horizons
rows = []
for H in nums(8, 12, 12.18, 12.4, 12.54, 13.7, 18, 20.5, 23, 27.3, 30, 60, 100, 200, 500, 1000):

    def count(name):
        z = data[name]
        s, p, D = map(F, [z["s"], z["p"], z["D"]])
        n = 2 + max(0, ceil((H - s - D) / p))
        assert s + (n - 2) * p + D >= H and n <= 65536
        return n

    phy = 1 + ceil((H - b.he1) / q(6.8))
    fixed = max(phy, ceil((H - q(1.61)) / q(5.30)), 3 if H >= q(12.18) else 2)
    time = count("time8")
    assert phy <= min(time, count("payload3"), count("payload4"))
    rows.append(
        dict(
            H=float(H),
            causal_LB=phy,
            causal_UB=time,
            fixed_LB=fixed,
            guaranteed_saving=max(0, fixed - time),
            bits3_UB=count("payload3"),
            bits4_UB=count("payload4"),
        )
    )
    print(rows[-1])
assert rows[10]["causal_LB"] == rows[10]["causal_UB"] == 5
assert rows[12]["guaranteed_saving"] >= 2
data["budgets"] = rows
Path("results").mkdir(exist_ok=True)
Path("results/certificate.json").write_text(json.dumps(data, indent=2) + "\n")
