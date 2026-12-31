"""Exact certificates for the two nested neighborhoods, with optional single-group controls."""

import json
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from time import perf_counter


def kernel(tag, u, v):
    if tag == 4:
        return (u + 16 * v) // 8
    if tag == 5:
        return (u + 25 * v) // 10
    return min((u + 16 * v) // 8, (u + 25 * v) // 10)


def bands(tag, N, H):
    """d=2b-n. Only parity n is active. Upper/lower boundaries bound the omitted d>H."""
    assert tag in (4, 5, 45) and H >= 3
    base = 4 if tag != 5 else 5
    lo = [int(k % 2 == 0) for k in range(H + 1)] + [0, 0]
    hi = lo[:]
    hi[H + 1] = base ** (H + 1)
    # Entry -1 is the lower boundary. Row 0 has capacity one at all b>=0.
    ans = []
    amb = []
    for n in range(1, N + 1):
        first = n & 1
        for d in range(first, H + 1, 2):
            lo[d] = kernel(tag, lo[d + 1], lo[d - 1])
            hi[d] = kernel(tag, hi[d + 1], hi[d - 1])
        left = next((j for j in range(first, H + 1, 2) if hi[j]), H + 2)
        right = next((j for j in range(first, H + 1, 2) if lo[j]), H + 2)
        if left != right or right > H:
            amb.append(n)
        ans.append((n + right) // 2)
    return ans, amb


def certify(tag, N, H, verbose=False):
    while True:
        if verbose:
            print("testing", tag, N, H, flush=True)
        a, b = bands(tag, N, H)
        if not b:
            return a, H
        if verbose:
            print("unresolved cases", len(b), b[0], b[-1], flush=True)
        H *= 2
        if H > 2 * N + 20:
            raise ArithmeticError("increase certified band limit")


def direct(tag, N):
    # Whole triangular array, indexed by actual transmission budget.
    # Distinct from the two-sided band propagation.
    cells = [1]
    a = []
    out = [(2 * tag, tag * tag)] if tag in (4, 5) else [(8, 16), (10, 25)]
    for n in range(1, N + 1):
        ext = cells + [cells[-1]]
        cells = [
            int(
                min(
                    (Fraction(ext[b], l) + Fraction((ext[b - 1] if b > 0 else 0) * u, l))
                    for l, u in out
                )
            )
            for b in range(n + 1)
        ]
        assert all(y >= x for x, y in zip(cells, cells[1:]))
        a.append(next(i for i, x in enumerate(cells) if x))
    return a


def validate_graph(tag):
    aset = list(range(2 * tag if tag != 45 else 10))
    graph = [set(range(1 + (16 if tag == 4 or (tag == 45 and x < 8) else 25))) for x in aset]
    allrows = set()
    count = 0
    for k in range(1, len(aset) + 1):
        for A in combinations(aset, k):
            y = set().union(*(graph[x] for x in A))
            assert 0 in y
            allrows.add((k, len(y) - 1))
            count += 1
    largest = sorted((max(k for k, n in allrows if n == u), u) for u in set(y for x, y in allrows))
    assert all(l == 2 * int(u**0.5) and l * l == 4 * u for l, u in largest)
    return dict(
        subsets=count,
        maximal_demands=largest,
        gamma=str(min(Fraction(1 + u, k) for k, u in allrows)),
    )


if __name__ == "__main__":
    import sys

    tag, N, H = map(int, sys.argv[1:])
    t = perf_counter()
    a, w = certify(tag, N, H, True)
    assert a[: min(256, N)] == direct(tag, min(256, N))
    print(
        "seconds",
        round(perf_counter() - t, 2),
        "band",
        w,
        "graph",
        validate_graph(tag),
        flush=True,
    )
    print([(2**i, 2 * a[2**i - 1] - 2**i) for i in range(N.bit_length())])
    Path("generated_" + str(tag) + ".json").write_text(json.dumps([w, a]))
