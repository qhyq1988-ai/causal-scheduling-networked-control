"""Binary one-step deadlines. Exact finite-horizon DP using finite covers
of permissible outputs, not a trial of selected triggering policies."""

import json
from functools import lru_cache
from itertools import product
from pathlib import Path


def solve(q, m, free, tail, n):
    words = list(product(range(q), repeat=m))
    out = list(product(range(-1, q), repeat=m))
    letters = len(words)
    weights = [sum(x != -1 for x in p) for p in out]
    O = [
        [j for j, c in enumerate(out) if free or all(g == -1 or w == g for w, g in zip(r, c))]
        for r in words
    ]

    @lru_cache(None)
    def transition(t):
        # For one value of the past enumerate supports of encodings
        # of all fresh words with posterior class size at most t[cost].
        L = [t[w] for w in weights]
        masks = {
            sum(1 << i for i in set(a)) for a in product(*O) if all(a.count(i) <= L[i] for i in a)
        }
        masks = {a for a in masks if not any(a != b and a & b == b for b in masks)}
        # Different past labels must use disjoint supports.
        pack = {0}
        for k in range(letters):
            new = {a | b for a in pack for b in masks if not a & b}
            if not new:
                return k
            pack = new
        return letters

    A = [1, 2] if tail else [1]
    budgets = []
    for i in range(1, n + 1):
        A = [
            transition(tuple(0 if b < j else A[min(b - j, len(A) - 1)] for j in range(m + 1)))
            for b in range(len(A) + m)
        ]
        budgets.append(next(b for b, a in enumerate(A) if a > 0))
    return budgets


tests = {}
for m, tail in [(1, 0), (1, 1), (2, 0)]:
    for free in [False, True]:
        R = solve(2, m, free, tail, 128)
        assert R == [(n + 1) // 2 if tail else n for n in range(1, 129)]
        tests[f"{m}-{tail}-{int(free)}"] = R
# Direct replay for all input sequences up to length 12, including termination.
counts = []
for n in range(1, 13):
    traces = set()
    worst = 0
    for x in product((0, 1), repeat=n):
        previous = None
        wire = []
        known = []
        for i, v in enumerate(x):
            send = previous == 1
            wire.append(v if send else -1)
            if previous is not None:
                known.append(int(send))
            if send:
                known.append(v)
                previous = None
            else:
                previous = v
            assert tuple(known) == x[: len(known)] and len(known) >= i
        wire.append(0 if previous == 1 else -1)
        # Decode again using only the public protocol.
        data = []
        pending = False
        for j, c in enumerate(wire):
            if pending:
                data.append(int(c != -1))
            if j < n and c != -1:
                data.append(c)
            pending = c == -1
            assert len(data) >= min(n, j)
        assert tuple(data) == x
        traces.add(tuple(wire))
        worst = max(worst, sum(c != -1 for c in wire))
    assert len(traces) == 2**n and worst == (n + 1) // 2
    counts.append([n, len(traces), worst])
print("six rolling DP tests through 128 batches; wire verification", counts[-1])
Path("results/rolling.json").write_text(json.dumps(dict(tests=tests, trace_counts=counts)))
