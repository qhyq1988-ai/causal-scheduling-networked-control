"""Integer rate-comparison certificates. No extraction of the truthful period is needed."""

from fractions import Fraction
from functools import cache

from tree_shapes import bysize, children, choices, classify

INF = 10**8


def update(d, v, q, free=False):
    # Values nonnegative on W. Outside W set infinity.
    # A zero tree index means an unused output.
    row = []
    for i in range(len(children(d - 1))):
        b = [INF] * 8
        for a, c, e in choices(d - 1, i, free):
            use = int(a > 0) + 2 * int(c > 0) + 4 * int(e > 0)
            b[use] = min(b[use], max(v[a], v[c] + q if c else 0, v[e] + q if e else 0))
        row.append(b)
    return [
        min(max(row[i][u], row[j][z]) for u in range(8) for z in range(8) if not u & z)
        for i, j in children(d)
    ]


def split(d, v, q, free=False):
    # Independent direct Q on every actual suffix subset. D<=3.
    L = 1 << d
    M = 1 << L
    half = 1 << (L // 2)
    allow = [M - 1, M - 1 if free else (M - 1) // 3, M - 1 if free else 2 * (M - 1) // 3]

    @cache
    def part(C, A):
        if not A:
            return 0
        if not C:
            return INF
        y = C.bit_length() - 1
        m = A & allow[y]
        a = m
        b = INF
        while True:
            c = v[a] + q * int(y != 0) if a else 0
            b = min(b, max(c, part(C ^ (1 << y), A - a)))
            if a == 0:
                return b
            a = (a - 1) & m

    U = [sum(3 << (2 * i) for i in range(L // 2) if s >> i & 1) for s in range(half)]
    return [
        min(max(part(C, U[s % half]), part(7 - C, U[s // half])) for C in range(8))
        for s in range(M)
    ]


def test(d, tail, threshold, free=False):
    p, q = threshold.numerator, threshold.denominator
    W = [i <= 1 + int(tail) for i in bysize(d)]

    def step(v, q):
        a = update(d, v, q, free)
        if d <= 3:
            full = lambda z: [z[classify(d, s)] for s in range(1 << (1 << d))]
            assert full(a) == split(d, full(v), q, free)
        return a

    J = 0
    while True:
        v = step([0 if w else INF for w in W], 0)
        nw = [x < INF for x in v]
        assert all(y or not x for x, y in zip(W, nw))
        if nw == W:
            break
        W = nw
        J += 1
    L = J + int(tail)
    limit = q * L
    v = [0 if w else INF for w in W]
    maxhistory = [0]
    while True:
        update_v = step(v, q)
        u = [max(y, x - p) for x, y in zip(update_v, v)]
        assert all((z == INF) == (not w) for z, w in zip(u, W))
        peak = max(x for x in u if x < INF)
        maxhistory.append(peak)
        if peak > limit or u == v:
            break
        v = u
    return dict(
        D=d,
        heartbeat=tail,
        recoded=free,
        threshold=str(threshold),
        J=J,
        span_bound=L,
        scaled_bound=limit,
        classes=sum(W) - 1,
        peaks=maxhistory,
        passes=u == v,
        final_values=[None if x == INF else x for x in u[1:]],
    )


def run():
    rows = []
    for d in range(1, 5):
        for tail in (False, True):
            target = (
                (Fraction(1, 2), Fraction(1, 2), Fraction(2, 5), Fraction(1, 3))[d - 1]
                if tail
                else Fraction(1)
            )
            a = test(d, tail, target)
            assert a["passes"] == (not tail or d != 3)
            rows.append(a)
    # Additional boundary tests with both descriptions of the D=3 rule.
    for f, r, expect in [
        (True, Fraction(2, 5), True),
        (True, Fraction(3, 8), False),
        (False, Fraction(3, 7), True),
        (False, Fraction(5, 12), False),
    ]:
        a = test(3, True, r, f)
        assert a["passes"] == expect
        rows.append(a)
    return rows


if __name__ == "__main__":
    for a in run():
        print(
            a["D"],
            a["heartbeat"],
            a["recoded"],
            a["threshold"],
            a["J"],
            a["classes"],
            a["scaled_bound"],
            len(a["peaks"]) - 1,
            a["peaks"][-1],
            a["passes"],
        )
