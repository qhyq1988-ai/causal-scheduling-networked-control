"""Independent rational endpoint calculations for the joint task.
Uses only the printed witnesses and source/bridge bounds as premises.
Verify both the independent exponential brackets and the article calculation.
The original certificate is rerun separately; only these new endpoint
inequalities and their grid consequences are tested by this script.
"""

from fractions import Fraction as Q
from functools import lru_cache
from math import factorial

assert __debug__
J = Q("0.00375")
tol = Q(".02")
E = Q(".00035")
eta = Q(".00149")


def down(x, n=14):
    k = x.numerator * 10**n // x.denominator
    assert k > 0
    return f"{k // 10**n}.{k % 10**n:0{n}d}"


def up(x, n=14):
    return down(x + Q(1, 10**n), n)


@lru_cache(None)
def R(ms):
    # t in ms, x=t(seconds)/2. 0 <= x/16 < 1.
    if ms <= 0:
        return Q(0), Q(0)
    x = Q(ms, 2000)
    assert x < 16
    u = x / 16
    t = sum((-u) ** i / factorial(i) for i in range(23))
    a = t - u**23 / factorial(23)
    assert 0 < a <= t
    scale = 1 + x + x * x / 2
    return tuple(8 * J * (1 - scale * y**16) for y in (t, a))


def Mhalf(ms):
    v = Q(ms, 1000)
    assert 0 <= v < 1
    return 8 * v**3 / (1 - Q(".981") * v * v)


def Wlow(j, b):
    a, first_switch, h = witness[j]
    q = a + b
    return R(q)[0] - 2 * R(q - first_switch)[1] + 2 * R(q - h)[0]


witness = [
    (3600, Q("359.301"), Q("1437.790")),
    (4900, Q("844.438"), Q("2523.684")),
    (6600, Q("1625.031"), Q("4014.264")),
]
tails = (5350, 5300, 5270)
for i, b in enumerate(tails):
    lb = Wlow(i, b)
    assert lb > tol
    print(i + 1, "tail must be strictly less than", b, "ms, W lower", down(lb))
assert R(6880)[0] > tol
print("R(6.872)-M(0.010)/2 lower", down(R(6872)[0] - Mhalf(10)))
assert R(6872)[0] - Mhalf(10) > tol
assert Wlow(2, 5273) - Mhalf(11) > tol
print("W3(6.60+5.273)-M(0.011)/2 lower", down(Wlow(2, 5273) - Mhalf(11)))


def tail(t):
    return min(
        [6880] + [b for (a, first_switch, h), b in zip(witness, tails) if a <= t]
    )


def next_grid(t):
    return min(6850, 50 * ((tail(t) - 12 - 1) // 50))


# When testing the first gap >=6.60 and second >=5.25, the
# refinement needs T >= first gap + 5.273. Otherwise T <12.073.
xs = range(50, 6801, 50)
assert max(t + tail(t) for t in xs) == 12070
for g in range(50, 6851, 50):
    if next_grid(g) > 5250:
        assert g < 4900 and g + next_grid(g) <= 10400
    if tail(g) > 5300:
        assert g < 4900 and g + tail(g) <= 10430
print(
    "All local gap pairs checked. Short upper cutoff for two truthful fixed frames is strict at 12070 ms."
)
v = {x: x for x in xs}
for n in range(3, 1001):
    # Useful frames only. Choose all permitted regular gaps, then add tail cap.
    gg = {}
    for x, used in v.items():
        q = next_grid(x)
        if n == 3 and x >= 6600:
            q = min(q, 5200)
        gg[q] = max(gg.get(q, 0), used)
    v = {
        y: max(z for limit, z in gg.items() if y <= limit) + y
        for y in range(50, max(gg) + 1, 50)
    }
    val = max(used + tail(g) for g, used in v.items())
    assert val <= 5250 * n + 1550
    if n in (3, 4, 6, 7, 19, 190, 1000):
        print("N", n, "relaxed upper cap ms", val, "new affine cap ms", 5250 * n + 1550)


def B_upper(v):
    # v >= D = 6240 ms, so both kernels decrease on the integration domain.
    assert v >= 6240
    return 2 * R(v)[1] - R(6240)[0] + eta + E


for v in (6240, 6250, 6251):
    print("B upper at age", v, "ms", up(B_upper(v)))
assert B_upper(6250) < tol
assert 2 * R(6251)[0] - R(6240)[1] + eta + E > tol
print("Guaranteed margin at age 6250 ms >=", down(tol - B_upper(6250)))
print(
    "New rational checks PASS. An upper estimate above the tolerance does not prove infeasibility."
)


# Repeat all printed decimal inequalities by the article's step 3 (seconds).
@lru_cache(None)
def printed_radius(ms):
    if ms <= 0:
        return Q(0), Q(0)
    x = Q(ms, 2000)
    assert 0 <= x <= 20
    t = s = Q(1)
    for i in range(1, 32):
        t *= (-x) / (32 * i)
        s += t
    lo = s**32
    hi = (s - t * x / 1024) ** 32
    grid = 10**22
    lo = Q(int(lo * grid), grid)
    hi = Q(-int((-hi * grid) // 1), grid)
    a, b = (Q(".03") * (1 - (1 + x + x * x / 2) * z) for z in (hi, lo))
    assert a <= R(ms)[1] and b >= R(ms)[0]
    return a, b


def printed_w(row, b):
    a, first_switch, h = witness[row]
    t = a + b
    return (
        printed_radius(t)[0]
        - 2 * printed_radius(t - first_switch)[1]
        + 2 * printed_radius(t - h)[0]
    )


for i, v in enumerate((".020020", ".020011", ".020002")):
    assert printed_w(i, tails[i]) > Q(v)
assert printed_radius(6872)[0] - Mhalf(10) > Q(".020006")
assert printed_w(2, 5273) - Mhalf(11) > Q(".0200007082")
assert 2 * printed_radius(6250)[1] - printed_radius(6240)[0] + eta + E < Q(
    ".019998939527"
)
print("Independent recheck, degrees 31/32 and outward 1e-22 rounding PASS")
