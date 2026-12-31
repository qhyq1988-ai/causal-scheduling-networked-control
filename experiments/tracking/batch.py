"""Finite exact batch-budget tables. Integer arithmetic, no probabilities."""

import json
from math import comb, log
from pathlib import Path


def density(q):
    l, r = 0, q / (q + 1)
    for _ in range(60):
        t = (l + r) / 2
        if -t * log(t) - (1 - t) * log(1 - t) + t * log(q) < log(q):
            l = t
        else:
            r = t
    return (l + r) / 2


def row(q, m, n, tail=0, pilot=False):
    # suffix of tail slots. Optional pilots reveal an arbitrary q-ary symbol.
    # Default raw suffix has only one fixed, known payload per slot.
    A = [
        sum(comb(tail, i) * (q if pilot else 1) ** i for i in range(b + 1))
        for b in range(tail + 1)
    ]
    total = q**m
    C = [comb(m, j) * q**j for j in range(m + 1)]
    first = 0
    for i in range(1, n + 1):
        x = [0] * m + A + [A[-1]] * m
        A = [sum(x[b + m - j] * c for j, c in enumerate(C)) // total for b in range(len(A) + m)]
        while A[first] == 0:
            first += 1
        if tail == 0:
            if sum(C) < 2 * total:
                assert first == m * i and A[-1] == 1
            else:
                assert first <= (m - 1) * i and A[-1] >= 2**i
        yield first, A


def reserve(q, m, k):
    # Single batch. r slots pre-reserved. Fixed-size choice of those slots.
    return next(
        (r for r in range(m + 1) if sum(comb(r, j) * q**j for j in range(min(r, k) + 1)) >= q**m),
        None,
    )


def main():
    curves = {}
    for q, m in [
        (3, 1),
        (2, 1),
        (2, 2),
        (2, 3),
        (2, 4),
        (3, 2),
        (3, 3),
        (4, 3),
        (4, 4),
        (8, 5),
        (8, 6),
    ]:
        R = [k for k, A in row(q, m, 256)]
        curves[f"{q}-{m}"] = R
        print(q, m, round(density(q), 6), [R[i - 1] for i in [1, 2, 5, 10, 20, 50, 100, 200, 256]])
    suffix = {}
    for q in (2, 3, 4, 5, 8):
        for f in [False, True]:
            for t in range(4):
                K = [k for k, A in row(q, 1, 100, t, f)]
                suffix[f"{q}-{int(f)}-{t}"] = K
                if (q + 1 if f else 2) ** t < q:
                    assert K == list(range(1, 101))
    frontier = {
        f"{q}-{m}": [reserve(q, m, k) for k in range(m + 1)] for q in (2, 3) for m in range(1, 13)
    }
    out = dict(
        curves=curves,
        suffix=suffix,
        reservations=frontier,
        density={str(q): density(q) for q in [2, 3, 4, 5, 8]},
    )
    Path("results").mkdir(exist_ok=True)
    Path("results/batch.json").write_text(json.dumps(out))


if __name__ == "__main__":
    main()
