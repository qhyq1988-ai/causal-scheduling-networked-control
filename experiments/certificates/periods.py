"""Recheck Propositions 15 and 18 on full masks, without symmetry reduction.

Compare subset transforms, maximal families and direct partitions.
The empty mask is bookkeeping only and has different sentinel conventions.
"""

import hashlib
from fractions import Fraction
from functools import cache

import numpy as np

if not __debug__:
    raise SystemExit("Run without -O.")
INF = 10**6


def transform(x, sign):
    """Subset zeta (+) or inverse (-)."""
    v = x.copy()
    j = 1
    while j < len(v):
        a = v.reshape(-1, 2 * j)
        a[:, j:] += sign * a[:, :j]
        j *= 2
    return v


def doubled(u):
    return sum(3 << (2 * i) for i in range(u.bit_length()) if u >> i & 1)


def iterate(D, free, tail):
    # Include empty successor as a bookkeeping entry for an unused output only.
    assert 1 <= D <= 4
    L = 1 << D
    M = 1 << L
    half = 1 << (L // 2)
    idx = np.arange(M, dtype=np.int64)
    sizes = np.array([i.bit_count() for i in range(M)])
    expand = np.array([doubled(i) for i in range(half)])
    masks = [M - 1] + ([M - 1, M - 1] if free else [(M - 1) // 3, 2 * (M - 1) // 3])
    inf = 10**6
    val = np.where(sizes == 1, 0, np.where((sizes == 2) & tail, 1, inf))
    val[0] = inf

    def step(b):
        # Output 0 is silence. Outputs 1,2 either report current bit 0,1
        # respectively, or both are unrestricted when free=True.
        z = []
        for y in range(3):
            ok = ((val <= b - int(y > 0)) & ((idx & masks[y]) == idx)) | (idx == 0)
            z.append(transform(ok.astype(np.int64), 1))

        # Each factor is <=2^16. Inverse intermediates are partial union
        # counts, also <=2^48. No floating point or wraparound.
        def union_set(C):
            if not C:
                return expand == 0
            a = np.ones(M, dtype=np.int64)
            for y in range(3):
                if C >> y & 1:
                    a *= z[y]
            f = transform(a, -1)
            assert np.all(f >= 0)
            return f[expand] > 0

        possible = [union_set(C) for C in range(8)]
        # Assign every output to one due bit, even if unused. Use high
        # half for bit 1 and low half for bit 0.
        return np.logical_or.reduce(
            [np.outer(possible[7 - C], possible[C]) for C in range(8)]
        ).reshape(-1)

    seen = {}
    records = []
    vectors = []
    for n in range(256):
        finite = val < inf
        base = int(val[1])
        assert val[finite].min() == base
        norm = np.where(finite, val - base, -1).astype("<i4")
        key = norm.tobytes()
        rec = dict(
            n=n,
            known=base,
            finite=int(finite.sum()),
            span=int(norm.max()),
            normalized_sha256=hashlib.sha256(key).hexdigest(),
        )
        records.append(rec)
        vectors.append(np.where(finite, val, -1).tolist())
        if key in seen:
            j = seen[key]
            period = n - j
            inc = base - records[j]["known"]
            assert vectors[n] == [x + inc if x >= 0 else -1 for x in vectors[j]]
            return dict(
                delay=D,
                recoding=free,
                heartbeat=tail,
                entry=j,
                period=period,
                increment=inc,
                rate=str(Fraction(inc, period)),
                records=records,
            ), vectors
        seen[key] = n
        nxt = np.full(M, inf, dtype=np.int64)
        for b in range(base, int(val[finite].max()) + 2):
            ok = step(b)
            nxt[ok & (nxt == inf)] = b
        nxt[0] = inf
        assert np.all(nxt[finite] < inf)
        val = nxt
    raise AssertionError("No repeat in search window")


def binary_with_heartbeat(delay, free, vectors):
    """Independent check of the complete value vectors, using maximal feasible suffix sets.

    Families of possible successors are downward closed. Each output is
    assigned to one due bit. For that due bit, combine maximal feasible
    sets by union. When sets overlap, select any admissible word on the
    overlap. Restricting the remaining sets cannot harm feasibility.
    """
    n = 1 << delay
    count = 1 << n
    half = 1 << (n // 2)
    idx = np.arange(count, dtype=np.int32)
    # Each old suffix must be covered for both realizations of the new bit.
    expand = np.array(
        [sum(3 << (2 * i) for i in range(n // 2) if s >> i & 1) for s in range(half)],
        dtype=np.int32,
    )
    size = np.array([s.bit_count() for s in range(count)])
    values = np.where(size == 2, 1, np.where(size <= 1, 0, INF))
    seen, base = {}, []

    def maximal(family):
        out = family.copy()
        for i in range(n):
            view = out.reshape(-1, 2, 1 << i)
            view[:, 0, :] &= ~family.reshape(-1, 2, 1 << i)[:, 1, :]
        return idx[out]

    def join(a, b):
        union = np.zeros(count, dtype=bool)
        step = max(1, 1_000_000 // len(b))
        for j in range(0, len(a), step):
            union[a[j : j + step, None] | b] = True
        for i in range(n):
            view = union.reshape(-1, 2, 1 << i)
            view[:, 0, :] |= view[:, 1, :]
        return union

    for t in range(32):
        assert np.array_equal(np.where(values[1:] >= INF, -1, values[1:]), vectors[t][1:]), (
            delay,
            free,
            t,
        )
        x = int(values[1])
        assert x == min(values[1:])
        norm = np.where(values[1:] == INF, INF, values[1:] - x)
        key = norm.astype(np.int32).tobytes()
        if key in seen:
            j = seen[key]
            p, r = t - j, x - base[j]
            assert j <= 14
            periods, offset = divmod(14 - j, p)
            return (j, p, r), base[j + offset] + periods * r
        seen[key] = t
        base.append(x)

        # Nonnegative costs and restriction to any known prefix imply the
        # next minimum is at least x. A step costs at most one extra frame.
        new = np.full(count, INF, dtype=np.int32)
        for b in range(x, int(max(values[values < INF])) + 2):
            silence = values <= b
            paid = (values < b) | (idx == 0)
            even = (count - 1) // 3
            bit0 = paid if free else paid & ((idx & (2 * even)) == 0)
            bit1 = paid if free else paid & ((idx & even) == 0)
            sets = [idx == 0, silence, bit0, None, bit1, None, None, None]
            a, u, v = map(maximal, (silence, bit0, bit1))
            sets[3] = join(a, u)
            sets[5] = sets[3] if free else join(a, v)
            sets[6] = join(u, v)
            if np.all(sets[6]) or np.all(silence):
                sets[7] = np.ones(count, dtype=bool)
            else:
                sets[7] = join(maximal(sets[6]), a)
            possible = [s[expand] for s in sets]
            ok = np.zeros((half, half), dtype=bool)
            for c in range(8):
                ok |= possible[c][:, None] & possible[7 - c]
            new[(new == INF) & ok.ravel()] = b
        new[0] = 0  # bookkeeping for unused words only
        values = new
    raise AssertionError("No vector repetition within the test range")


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


def price(d, free, p, q):
    """Full-state integer iteration with a charged heartbeat."""
    W = [s.bit_count() <= 2 for s in range(1 << (1 << d))]
    J = 0
    while True:
        nxt = [x < INF for x in split(d, [0 if w else INF for w in W], 0, free)]
        assert all(u or not w for w, u in zip(W, nxt))
        if W == nxt:
            break
        W, J = nxt, J + 1
    bound = q * (J + 1)
    h = [0 if w else INF for w in W]
    for i in range(1, (sum(W) - 1) * bound + 2):
        nxt = [max(old, new - p) for old, new in zip(h, split(d, h, q, free))]
        assert all((x < INF) == w for x, w in zip(nxt, W))
        peak = max(x for x in nxt if x < INF)
        if peak > bound or nxt == h:
            return J, sum(W) - 1, bound, i, peak, nxt == h
        h = nxt
    raise AssertionError("integer iteration did not terminate")


def main():
    checked = 0
    expected = {
        (1, 0): (0, 2, 1, "011"),
        (2, 0): (1, 2, 1, "0112"),
        (3, 0): (6, 7, 3, "01122334445566"),
        (3, 1): (5, 5, 2, "01122334445"),
        (4, 0): (11, 3, 1, "011223344455566"),
        (4, 1): (7, 3, 1, "01122334445"),
    }
    budgets = []
    for d in range(1, 5):
        for free in (False, True):
            cert, v = iterate(d, free, True)
            jp, b14 = binary_with_heartbeat(d, free, v)
            j, p, r = jp
            assert jp == tuple(cert[k] for k in ("entry", "period", "increment"))
            assert (j, p, r, "".join(str(row[1]) for row in v)) == expected[
                d, free if d >= 3 else 0
            ]
            assert len(v) == j + p + 1
            assert all(
                (a == b == -1) or (a >= 0 and b == a + r) for a, b in zip(v[j][1:], v[j + p][1:])
            )
            checked += (len(v[0]) - 1) * len(v)
            print(
                "D",
                d,
                "free" if free else "truthful",
                "j,p,r",
                jp,
                "all vectors match, states",
                len(v[0]) - 1,
                "values",
                [row[1] for row in v],
            )
            if d <= 3:
                for old, new in zip(v, v[1:]):
                    nxt = split(d, [x if x >= 0 else INF for x in old], 1, free)
                    assert [x if x < INF else -1 for x in nxt[1:]] == new[1:]
            if d == 3:
                seq = [
                    v[n][1] if n < j else v[j + (n - j) % p][1] + r * ((n - j) // p)
                    for n in range(15)
                ]
                assert seq[14] == b14
                budgets.append(seq)
                if not free:
                    contrast = next(
                        (n, a, b, row[a], row[b])
                        for n, row in enumerate(v)
                        for a in range(1, len(row))
                        for b in range(a + 1, len(row))
                        if a.bit_count() == b.bit_count() and 0 <= row[a] < row[b]
                    )
                    print("Equal-size witness (n, two masks, two values)", contrast)
    assert budgets[0][:14] == budgets[1][:14] and [b[14] for b in budgets] == [7, 6]
    print("Total nonempty state-horizon comparisons", checked)
    for free, p, q, ok in [(False, 2, 5, False), (True, 2, 5, True), (False, 3, 7, True)]:
        result = price(3, free, p, q)
        print(
            "D3 free",
            free,
            "target",
            Fraction(p, q),
            "J, states, bound, iterations, peak, feasible",
            result,
        )
        assert result[-1] == ok
        if not ok:
            assert (result[0], *result[2:-1]) == (6, 35, 192, 36)
    print("Full vectors, singleton transients and integer price PASS")


if __name__ == "__main__":
    main()
