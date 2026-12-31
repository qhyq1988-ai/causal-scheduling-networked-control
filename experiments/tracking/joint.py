"""Three new histories. Use rational input and two different matrix algorithms.
Run after certify.py, which prepares the base design."""

import json
import sys
from fractions import Fraction as F
from math import ceil
from pathlib import Path

import independent as b
import prior_bounds as a
from simulate import J, simulate

q = lambda x: F(str(x))
witnesses = [
    (3.6, 0.359301, 1.437790, 5.36),
    (4.9, 0.844438, 2.523684, 5.31),
    (6.6, 1.625031, 4.014264, 5.28),
]


def upper(x):
    return str(F(ceil(x * 10**16), 10**16))


rows = []
for params in witnesses:
    T, l, h, d = map(q, params)
    left, right, dc, dn = map(
        q, (0.200, 0.214, 0.002, 0.014) if T > 6 else (0.202, 0.212, 0.0015, 0.010)
    )
    b.limits(left, right, dc, dn)
    err = b.nominal_error(b.ss, dc, dn)

    def response(t):
        return (
            a.lo(t) - 2 * a.hi(t - l) + 2 * a.lo(t - h),
            a.hi(t) - 2 * a.lo(t - l) + 2 * a.hi(t - h),
        )

    peak = max(abs(x) for k in range(int(T * 20) + 1) for x in response(F(k, 20))) + a.pm / 20
    assert peak + a.rs + q(0.0005) < right - q(0.207) == q(0.207) - left
    z = [u - 2 * v + 2 * w for u, v, w in zip(a.step(T), a.step(T - l), a.step(T - h))]
    pos = abs(z[0] + z[3]) + F(25, 10**30) + err
    vel = abs(z[1] + 4 * z[4]) + F(25, 10**30) + q(10.36) * err
    sep = response(T + d)[0]
    assert pos < q(0.0005) and vel < q(0.00225) and sep > q(0.02)
    x = [[(0, 0)] for _ in range(7)]
    for dt, k in [(l, 1), (h - l, -1), (T - h, 1)]:
        x[6] = [(k * b.K, k * b.K)]
        x = b.multiply(b.mat_exp(b.A, dt), x)

    def radius(i, j, c):
        return max(abs(F(x[i][0][k] + c * x[j][0][k], b.K)) for k in (0, 1))

    sep2 = b.r(T + d) - 2 * b.R(T + d - l) + 2 * b.r(T + d - h)
    pos2 = radius(3, 0, 1) + err
    vel2 = radius(4, 1, 4) + q(10.36) * err
    assert max(abs(sep2 - sep), abs(pos - pos2), abs(vel - vel2)) < F(1, 10**18)
    assert pos2 < q(0.0005) and vel2 < q(0.00225) and sep2 > q(0.02)
    rows.append(
        dict(
            table=list(params),
            pre_peak=str(peak),
            residual=str(err),
            q_bound=upper(pos),
            v_bound=upper(vel),
            half_distance=str(F(int(sep * 10**16), 10**16)),
        )
    )
    print("CERT", params, *map(float, [pos, vel, sep, peak, err]))
# Integer grid packing. Units milliseconds, relaxed terminal bounds.
last = [0] + [50 * j for j in range(1, 138)]


def limits(x):
    return (
        (6850, 6880)
        if x < 3600
        else (5300, 5360)
        if x < 4900
        else (5250, 5310)
        if x < 6600
        else (5250, 5280)
    )


# Verify threshold-to-grid reductions at 12 ms.
for x, d in zip((3600, 4900, 6600), witnesses):
    y, z = limits(x)
    assert q(d[-1]) * 1000 == z and y + 50 + 12 > z
for j in range(1, 138):
    x = 50 * j
    y, z = limits(x)
    if y > 5250:
        assert x <= 5250 and x + y <= 2 * 5250
    if z > 5310:
        assert x <= 5250 and x + z <= 5250 + 5310
dp = []
for n in range(2, 251):
    end = max(last[j] + limits(j * 50)[1] for j in range(1, 138))
    assert end <= 5250 * n + 1660
    dp.append(end)
    top = {
        u: max(last[j] for j in range(1, 138) if limits(j * 50)[0] >= u)
        for u in (6850, 5300, 5250)
    }
    last = [0] + [
        top[5250 if j <= 105 else 5300 if j <= 106 else 6850] + j * 50 for j in range(1, 138)
    ]
# For a mission >=12.08, first transmission beyond 6.80 is excluded by slew.
assert a.gap > 0
assert all(50 * j + limits(50 * j)[1] <= 12080 for j in range(1, 137))
table = []
for H in (12.08, 12.54, 13.7, 18, 23, 30, 33.25, 38.5, 60, 100, 200, 500, 1000):
    t = q(H)
    lo = 1 + ceil((t - a.he1) / q(6.8))
    fx = max(3, lo, ceil((t - q(1.66)) / q(5.25)))
    hi = 2 + max(0, ceil((t - q(12.54)) / q(5.85)))
    table.append([H, lo, hi, fx, fx - hi])
print(table)
Path("results/joint.json").write_text(
    json.dumps(dict(masks=rows, packing_ms=dp, budgets=table), indent=2)
)
if "--math" not in sys.argv:
    cases = []
    for j in range(72, 137):
        g = j / 20
        T, l, h, d = max(r for r in witnesses if r[0] <= g)
        t = round(g - T, 6)

        def sim(sign):
            return simulate(
                "mask",
                12.08,
                [(t, sign * J), (t + l, -sign * J), (t + h, sign * J)],
                "mask_" + str(j),
                noise="-" if sign > 0 else "+",
                gmask=g,
            )

        u, v = sim(1), sim(-1)
        assert [p[2] for p in u["packets"]] == [p[2] for p in v["packets"]]
        assert len(u["packets"]) == 2
        cases.append([j, u["packets"], v["packets"]])
    Path("results/witness_bytes.json").write_text(json.dumps(cases))
    print("identical paired records", len(cases))
