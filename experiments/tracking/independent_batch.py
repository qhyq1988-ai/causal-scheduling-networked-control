"""Check by integral augmenting paths on actual truthful message graphs.
No import of batch.py. Extra check by complete causal table search on tiny trees."""

import json
from itertools import product
from pathlib import Path

D = json.loads(Path("results/batch.json").read_text())


def match(q, m, r, cap, s):
    words = list(product(range(q), repeat=m))
    out = list(product(range(-1, q), repeat=r))
    right = [y for y in out for _ in range(min(s * len(words), cap(sum(v != -1 for v in y))))]
    if s * len(words) > len(right):
        return False
    edges = [
        [j for j, y in enumerate(right) if all(a == -1 or a == b for a, b in zip(y, x))]
        for x in words
    ] * s
    owner = {}

    def attempt(i, seen):
        for j in edges[i]:
            if j in seen:
                continue
            seen.add(j)
            if j not in owner or attempt(owner[j], seen):
                owner[j] = i
                return True
        return False

    return all(attempt(i, set()) for i in range(len(edges)))


nodes = 0
for q, m, n in [(2, 1, 8), (3, 1, 5), (2, 2, 5), (3, 2, 3), (2, 3, 3), (3, 3, 2), (2, 4, 2)]:
    A = [1]
    for t in range(1, n + 1):
        Z = []
        for b in range(m * t + 1):
            s = 0
            cap = lambda j: 0 if b < j else A[min(b - j, len(A) - 1)]
            while match(q, m, m, cap, s + 1):
                s += 1
            nodes += s + 1
            Z.append(s)
        A = Z
        assert next(i for i, x in enumerate(A) if x) == D["curves"][f"{q}-{m}"][t - 1]
frontiers = 0
for q in (2, 3):
    for m in range(1, 5):
        for k in range(m + 1):
            a = next((r for r in range(m + 1) if match(q, m, r, lambda j: int(j <= k), 1)), None)
            assert a == D["reservations"][f"{q}-{m}"][k]
            frontiers += 1
# Full table enumeration of binary streaming decisions with no batching for n=3.
# Two actions per observation prefix. Termination must separate all eight paths.
hist = list(product((0, 1), repeat=3))
pfx = sorted({x[:i] for x in hist for i in (1, 2, 3)})
opt = 4
feas = 0
for a in product((False, True), repeat=len(pfx)):
    strategy = dict(zip(pfx, a))
    wire = {tuple(x[i] if strategy[x[: i + 1]] else -1 for i in range(3)) for x in hist}
    if len(wire) == 8:
        feas += 1
        opt = min(opt, max(3 - y.count(-1) for y in wire))
assert opt == 3
# Compare with a noncausal block assignment where all three are revealed at once.
assert not match(2, 3, 3, lambda j: int(j <= 1), 1) and match(2, 3, 3, lambda j: int(j <= 2), 1)
# Independent coefficient computation by enumerating binomial CDF using exact integers.
from math import comb

for name, v in D["curves"].items():
    q, m = map(int, name.split("-"))
    for n in (1, 2, 5, 10, 100, 256):
        B = n * m
        assert sum(comb(B, i) * q**i for i in range(v[n - 1] + 1)) >= q**B
result = dict(
    assignment_checks=nodes,
    reservation_comparisons=frontiers,
    policies=2 ** len(pfx),
    lossless=feas,
    streaming_cost=opt,
)
print(result)
Path("results/check_batch.json").write_text(json.dumps(result))
