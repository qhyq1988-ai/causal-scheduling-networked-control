"""Direct prescription enumeration on unordered binary history trees. Standard library.
No zeta transform, encoded budget thresholds, or numerical optimization."""

from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import product
from struct import pack

INF = 10**6


@cache
def children(h):
    if h == 0:
        return ((), (1,))
    return tuple((i, j) for j in range(len(children(h - 1))) for i in range(j + 1))


def join(i, j):
    if i > j:
        i, j = j, i
    return j * (j + 1) // 2 + i


@cache
def bysize(h):
    if not h:
        return (0, 1)
    a = bysize(h - 1)
    return tuple(a[i] + a[j] for i, j in children(h))


@cache
def classify(h, subset):
    if not h:
        return subset
    rows = 1 << (h - 1)
    return join(classify(h - 1, subset >> rows), classify(h - 1, subset % (1 << rows)))


@cache
def choices(h, state, free):
    # Triple of successor tree identifiers, one per actual output.
    if h == 0:
        if state == 0:
            return {(0, 0, 0)}
        opts = product(range(3), repeat=2) if free else product((0, 1), (0, 2))
        return {tuple(join(int(a == y), int(b == y)) for y in range(3)) for a, b in opts}
    i, j = children(h)[state]
    A = choices(h - 1, i, free)
    B = choices(h - 1, j, free)
    return {(join(a, x), join(b, y), join(c, z)) for a, b, c in A for x, y, z in B}


def bellman(d, v, free):
    # Group old histories by the due bit. For each group retain the best
    # achievable cost separately at every exact output support.
    row = []
    w = [INF if a >= INF else a + 1 for a in v]
    w[0] = 0
    for i in range(len(children(d - 1))):
        best = [INF] * 8
        for a, b, c in choices(d - 1, i, free):
            u = int(a > 0) + 2 * int(b > 0) + 4 * int(c > 0)
            cost = max(v[a], w[b], w[c])
            if cost < best[u]:
                best[u] = cost
        row.append(best)
    return [
        min(max(row[i][u], row[j][z]) for u in range(8) for z in range(8) if not u & z)
        for i, j in children(d)
    ]


def run(d, free, tail, expected=None):
    assert 1 <= d <= 4
    sizes = bysize(d)
    v = [0 if s < 2 else 1 if s == 2 and tail else INF for s in sizes]
    seen = {}
    hist = []
    out = []
    for n in range(128):
        norm = tuple((u - v[1]) if 0 < u + 1 <= INF else -1 for u in v[1:])
        hist.append(v[1])
        x = tuple([-1] + [norm[classify(d, i) - 1] for i in range(1, 1 << (1 << d))])
        if expected is not None:
            raw = [-1] + [
                v[classify(d, i)] if v[classify(d, i)] < INF else -1
                for i in range(1, 1 << (1 << d))
            ]
            assert raw == expected[n], (d, free, tail, n)
        out.append((v[1], sha256(pack("<%di" % len(x), *x)).hexdigest()))
        if norm in seen:
            t = seen[norm]
            return {
                "entry": t,
                "period": n - t,
                "increment": v[1] - hist[t],
                "rate": str(Fraction(v[1] - hist[t], n - t)),
                "vectors": out,
                "classes": len(sizes) - 1,
            }
        seen[norm] = n
        v = bellman(d, v, free)
    raise AssertionError("No repeat detected")


if __name__ == "__main__":
    for d, free, tail in product(range(1, 5), (False, True), (False, True)):
        r = run(d, free, tail)
        print(d, free, tail, r["rate"], r["entry"], r["period"], r["classes"], flush=True)
