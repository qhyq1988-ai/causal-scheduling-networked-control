"""Exact checks of cross-time example and disturbed tracking experiments."""

import json
import random
from fractions import Fraction as F
from pathlib import Path

T = list(map(F, [0, 1, 2, 3]))
targets = [[0, 1, 2, -1], [0, 0, 0, -3]]
motion = [[0, 0, 1, 0], [0, 0, -1, -2]]
assert all(abs(a - b) <= 2 for a, b in zip(*targets))
for r, x in zip(targets, motion):
    assert all(abs(a - b) <= 1 for a, b in zip(r, x))
    assert all(abs(x[i + 1] - x[i]) <= 1 for i in range(3))
# On each segment errors are affine. Match the ordered times 2 and 3.
D = (T[2] + T[3] - ((targets[0][2] - 1) - (targets[1][3] + 1))) / 2
assert D == 1 and motion[0][:2] == motion[1][:2]
# Disturbance radius 1/5, sample spacing 1/8, reference width 1.5.
# Nominal tolerance .96, reduced speed 1.1, physical speed 1.3.
# y is held to departure, then ramps to 1.04 and returns in 1.5.
w = F(1, 5)
h = F(1, 8)
v = F(13, 10)
A = 2
E = F(24, 25)
R = F(3, 2)
L = max((A - E) / (v - w), R * (1 - E / A))
start = 3 - L
assert start > 2 and L <= R and E + w * h < 1


def sol(t):
    r = A * max(F(0), 1 - abs(t - 3) / R)
    y = (A - E) * max(F(0), 1 - abs(t - 3) / (L if t <= 3 else R))
    return r, y


rng = random.Random(820)
peak = F(0)
for k in range(128):
    e = F(0)
    for j in range(36):
        times = sorted(
            {j * h, (j + 1) * h, start} if j * h < start < (j + 1) * h else {j * h, (j + 1) * h}
        )
        old = e
        for t, s in zip(times, times[1:]):
            d = w * (1 if k == 0 else -1 if k == 1 else rng.choice([-1, 1]))
            r0, y0 = sol(t)
            r1, y1 = sol(s)
            u = (y1 - y0) / (s - t) - old / h
            assert abs(u) <= v
            e += (s - t) * (d - old / h)
            assert abs(e) <= w * h and abs(r1 - y1) <= E
            peak = max(peak, abs(r1 - y1 - e))
assert peak < 1
out = dict(
    cross_time_deadline=str(D),
    start=str(start),
    traces=128,
    peak=str(peak),
    certified_cap=str(E + w * h),
)
print(out)
Path("results/physics.json").write_text(json.dumps(out))
