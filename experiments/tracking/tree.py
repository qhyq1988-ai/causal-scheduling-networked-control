"""Check the two-axis continuous pulse example and the deadline reduction.
A finite tree is checked again by exact backward viability, with no pairwise test."""

import json
import random
from fractions import Fraction as F
from itertools import product
from pathlib import Path

rng = random.Random(250713)


def exact_by_viability(leaves, lo, hi, v):
    # At every integer date action is taken after message, but state is continuous.
    def visit(ids, t):
        low = max(lo[i][t] for i in ids)
        high = min(hi[i][t] for i in ids)
        if t == 0:
            a, b = visit(ids, 1)
            if a > b:
                return 1, 0
            return max(low, a - v), min(high, b + v)
        if t < len(leaves[0]):
            for symbol in {leaves[i][t - 1] for i in ids}:
                group = [i for i in ids if leaves[i][t - 1] == symbol]
                a, b = visit(group, t + 1)
                if a > b:
                    return 1, 0
                low = max(low, a - v)
                high = min(high, b + v)
        return low, high

    a, b = visit(range(len(leaves)), 0)
    return a <= b


def by_deadline(leaves, lo, hi, v):
    for i, j in product(range(len(leaves)), repeat=2):
        d = len(leaves[0]) + 1
        for s, x in enumerate(lo[i]):
            for t, y in enumerate(hi[j]):
                if x - y > v * abs(s - t):
                    d = min(d, F((s + t) * v - x + y, 2 * v))
        if d <= len(leaves[0]) and all(
            a == b or k > d for k, (a, b) in enumerate(zip(leaves[i], leaves[j]), 1)
        ):
            return False
    return True


trials = 3000
passed = 0
for _ in range(trials):
    n = rng.randint(2, 7)
    T = rng.randint(2, 7)
    v = rng.randint(1, 6)
    paths = [tuple(rng.randrange(3) for t in range(T)) for i in range(n)]
    y = [[0] + [rng.randint(-7, 7) for t in range(T)] for i in range(n)]
    e = rng.randint(1, 6)
    l = [[0] + [z - e for z in row[1:]] for row in y]
    u = [[0] + [z + e for z in row[1:]] for row in y]
    ok = exact_by_viability(paths, l, u, v)
    assert ok == by_deadline(paths, l, u, v)
    passed += int(ok)
# Two slots at 1 and 2 (buffered dates); pulse center 3, fixed half width 3/2.
# A=2, epsilon=1. Only first speed varies, second speed is 2.
I = list(product((0, 1), repeat=2))
V = [F(2, 3), F(3, 4), F(1), F(5, 4), F(2)]


def pulse(v, k, bit):
    R = F(3, 2)
    D = 3 - max(R / 2, 1 / v)
    # exact breakpoints. On each segment both actual and target are affine.
    nodes = sorted({F(0), F(1), D, 3 - R, F(2), F(3), 3 + R, F(5)})
    last = None
    for t in nodes:
        ref = 2 * max(0, 1 - abs(t - 3) / R)
        y = max(0, (t - D) / (3 - D)) if t <= 3 else max(0, (3 + R - t) / R)
        assert abs(ref - y) <= 1
        if last:
            assert abs(y - last[1]) <= v * (t - last[0])
        last = t, y
        yield [int(k), float(t), float((1 if bit else -1) * y)]


def enumerate_family(free):
    code = list(product((-1, 0, 1), repeat=2))
    avail = [[p for p in code if free or all(s == -1 or s == a for s, a in zip(p, x))] for x in I]
    count = 0
    result = {}
    for enc in product(*avail):
        count += 1
        if len(set(enc)) != 4:
            continue
        slow_ok = all(x[0] == y[0] or g[0] != h[0] for x, g in zip(I, enc) for y, h in zip(I, enc))
        cost = max(2 - p.count(-1) for p in enc)
        fixed = len({tuple(s >= 0 for s in p) for p in enc}) == 1
        for s in [0, 1]:
            if s and not slow_ok:
                continue
            for f in range(1 + int(fixed)):
                label = ("slow" if s else "fast") + ("_fixed" if f else "_causal")
                if label not in result or result[label][0] > cost:
                    result[label] = [cost, enc]
    assert result["fast_causal"][0] == 1 and result["slow_causal"][0] == (1 if free else 2)
    assert result["fast_fixed"][0] == result["slow_fixed"][0] == 2
    return dict(policies=count, optima=result)


d = dict(
    trees=trials,
    viable=passed,
    truth=enumerate_family(False),
    recode=enumerate_family(True),
    breakpoints=[list(pulse(v, k, bit)) for k, v in enumerate(V) for bit in (0, 1)],
)
print(trials, passed, d["truth"], d["recode"])
Path("results/tree.json").write_text(json.dumps(d, indent=2))
