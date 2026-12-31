"""Exact binary rolling-deadline budgets. No symmetry reduction. Python 3 + NumPy."""

import hashlib
import json
from fractions import Fraction
from itertools import product
from pathlib import Path

import numpy as np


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


def budget(a, n):
    j, l, t = a["entry"], a["period"], a["increment"]
    k = 0 if n < j else (n - j) // l
    return a["records"][n - l * k]["known"] + k * t


def main():
    data = []
    for d, free, tail in product(range(1, 5), (False, True), (False, True)):
        a, v = iterate(d, free, tail)
        print(
            d,
            free,
            tail,
            a["entry"],
            a["period"],
            a["increment"],
            a["rate"],
            [r["known"] for r in a["records"]],
            a["records"][-1]["finite"],
            flush=True,
        )
        assert (
            all(budget(a, n) == n for n in range(100))
            if not tail
            else all((n + 1) // 2 >= budget(a, n) >= (n + d) // (d + 1) for n in range(100))
        )
        data.append(a)
    return data


if __name__ == "__main__":
    Path("rolling_results.json").write_text(json.dumps(main(), indent=2) + "\n")
