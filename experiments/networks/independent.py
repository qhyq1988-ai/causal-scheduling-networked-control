"""Independent checks in the original decision variables. Standard library only."""

import json
from collections import deque
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import exp, log
from pathlib import Path


def raw(n, d, free, tail, mask=None):
    """No suffix quotient. Partition complete histories directly, enforcing all due prefixes."""
    if mask is None:
        mask = (1 << (n + 1)) - 1

    @cache
    def cost(prefixes):
        i = len(prefixes[0])
        if i == n:
            if len(prefixes) == 1:
                return 0
            if len(prefixes) == 2 and tail and mask >> n & 1:
                return 1
            return 999
        histories = tuple(p + (x,) for p in prefixes for x in (0, 1))
        opts = [
            ((0, 1, 2) if free else (0, 1 + s[-1])) if mask >> i & 1 else (0,) for s in histories
        ]
        best = 999
        due = max(0, i + 1 - d)
        for z in product(*opts):
            worst = 0
            for y in set(z):
                group = tuple(h for h, a in zip(histories, z) if a == y)
                if len({h[:due] for h in group}) > 1:
                    worst = 999
                    break
                worst = max(worst, (y != 0) + cost(group))
                if worst >= best:
                    break
            best = min(best, worst)
        return best

    return cost(((),))


def flow(g, cap, demand):
    """Integral paths on the compressed network, no subset inequalities used."""
    a = len(g)
    b = len(cap)
    s = a + b
    t = s + 1
    r = [[0] * (t + 1) for _ in range(t + 1)]
    for i, row in enumerate(g):
        r[s][i] = demand
        for j in row:
            r[i][a + j] = demand
    for j, x in enumerate(cap):
        r[a + j][t] = x
    tot = 0
    while True:
        prev = {s: -1}
        q = deque([s])
        while q and t not in prev:
            i = q.popleft()
            for j, x in enumerate(r[i]):
                if x and j not in prev:
                    prev[j] = i
                    q.append(j)
        if t not in prev:
            return tot == demand * a
        k = demand
        i = t
        while i != s:
            k = min(k, r[prev[i]][i])
            i = prev[i]
        i = t
        while i != s:
            j = prev[i]
            r[j][i] -= k
            r[i][j] += k
            i = j
        tot += k


def neighborhoods(g):
    return [
        (A, tuple(sorted(set().union(*(g[i] for i in A)))))
        for k in range(1, len(g) + 1)
        for A in combinations(range(len(g)), k)
    ]


def trial(g, c, n, seed=1, depth=2):
    subsets = neighborhoods(g)
    gamma = min(F(len(v), len(a)) for a, v in subsets)
    assert gamma >= 1
    rows = [seed]
    unlimited = seed
    checks = 0
    budgets = []
    for h in range(1, n + 1):
        new = []
        for b in range(h * max(c) + 1):
            caps = [0 if b < j else rows[min(b - j, len(rows) - 1)] for j in c]
            K = min(sum(caps[y] for y in v) // len(a) for a, v in subsets)
            if h <= depth:
                assert (not K or flow(g, caps, K)) and not flow(g, caps, K + 1)
                checks += 1
            new.append(K)
        assert new == sorted(new)
        rows = new
        unlimited = int(gamma * unlimited)
        assert rows[-1] == unlimited
        budgets.append(next(j for j, t in enumerate(rows) if t >= 1))
        if seed == 1 and gamma < 2:
            assert budgets[-1] == h * budgets[0] and rows[-1] == 1
    return {"gamma": str(gamma), "budgets": budgets, "entries_checked": checks}


def find_rate(g, c):
    """Descriptive floating-point values only. The theorem is analytical."""
    values = []
    for A, ys in neighborhoods(g):
        f = lambda t: (log(len(A)) - log(sum(exp(-t * c[y]) for y in ys))) / t
        lo, hi = 1e-8, 40.0
        for _ in range(110):
            x = (2 * lo + hi) / 3
            y = (lo + 2 * hi) / 3
            if f(x) < f(y):
                lo = x
            else:
                hi = y
        values.append((f(lo), A, lo))
    return max(values), max(r for r in values if len(r[1]) == len(g))


def stress():
    out = {}
    count = 0
    total = 0
    groups = {"low": 0, "equal": 0, "high": 0}
    # All unordered triples of row types containing the sole silent word and
    # any subset of four words costing 1,1,2,2, including repeated rows.
    from itertools import combinations_with_replacement

    alphabet = [{0} | {1 + i for i in range(4) if mask >> i & 1} for mask in range(16)]
    for g in combinations_with_replacement(alphabet, 3):
        a = min(F(len(y), len(x)) for x, y in neighborhoods(g))
        if a < 1:
            continue
        # For 3 inputs and 5 words every feasible graph has gamma<2.
        r = trial(g, [0, 1, 1, 2, 2], 6, depth=2)
        count += 1
        total += r["entries_checked"]
        groups["low"] += 1
    for g in combinations_with_replacement(alphabet, 2):
        a = min(F(len(y), len(x)) for x, y in neighborhoods(g))
        if a < 1:
            continue
        r = trial(g, [0, 1, 1, 2, 2], 6, depth=3)
        count += 1
        total += r["entries_checked"]
        groups["low" if a < 2 else "equal" if a == 2 else "high"] += 1
    out["small_graphs"] = {
        "graphs": count,
        "by_expansion": groups,
        "capacity_entries_vs_flow": total,
    }
    c = [0, 1, 1, 1, 1, 2, 2, 2, 2]
    for label, g in [
        ("proper", [{0, 5, 6}, {0, 6, 7}, {0, 1, 2, 3, 4, 8}]),
        ("different", [{0, 5, 6}, {0, 6, 7}, {0, 1, 2, 3, 4, 8}, {0, 3, 4, 8}]),
        ("full", [set(range(9))] * 4),
    ]:
        r = trial(g, c, 256, depth=12)
        r["costs"] = c
        r["graph"] = [sorted(x) for x in g]
        r["maximizer_estimate"], r["full_set_estimate"] = find_rate(g, c)
        assert all(
            b >= n * r["maximizer_estimate"][0] - 1e-10 for n, b in enumerate(r["budgets"], 1)
        )
        out[label] = r
    assert out["proper"]["maximizer_estimate"][1] == (0, 1)
    assert out["different"]["maximizer_estimate"][1] == (0, 1, 2, 3)
    # Loss of silence: two inputs, each can use any of four paid letters.
    # gamma=2 and rho=b*=1, with equality at every horizon.
    boundary = trial([{0, 1, 2, 3}] * 2, [1] * 4, 50, depth=6)
    assert boundary["budgets"] == list(range(1, 51))
    out["no_silence"] = boundary
    return out


def histories():
    rows = []
    for d, free, tail in product(range(5), (False, True), (False, True)):
        for n in range(1, 7 if d < 2 else 4):
            k = raw(n, d, free, tail)
            assert k == (n if not tail or d == 0 else (n + 1) // 2)
            rows.append([d, free, tail, n, k])
    masks = []
    for n, free in product(range(1, 7), (False, True)):
        all_costs = [raw(n, 1, free, True, m) for m in range(1 << (n + 1))]
        feasible = [(m.bit_count(), b) for m, b in enumerate(all_costs) if b < 999]
        assert min(feasible) == (n, (n + 1) // 2)
        masks.append(
            dict(
                n=n, recoded=free, count=len(all_costs), feasible=len(feasible), best=min(feasible)
            )
        )
    return rows, masks


if __name__ == "__main__":
    r = stress()
    print(r["small_graphs"], flush=True)
    for s in ("proper", "different", "full"):
        a = r[s]
        print(s, a["maximizer_estimate"], a["full_set_estimate"], a["budgets"][-1], flush=True)
    rows, masks = histories()
    r["uncompressed"] = rows
    r["reservations"] = masks
    print(len(rows), sum(x["count"] for x in masks))
    Path("crosscheck.json").write_text(json.dumps(r, indent=2) + "\n")
