"""Small exact diagnostics for physical and common-closure claims."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations, product

if not __debug__:
    raise SystemExit("Run without -O.")


def physical():
    u, v = (0, 1, 2, -1), (0, 0, 0, -3)
    x, y = (0, 0, 1, 0), (0, 0, -1, -2)
    assert max(abs(a - b) for a, b in zip(u, v)) == 2
    for pos, ref in ((x, u), (y, v)):
        assert max(abs(a - b) for a, b in zip(pos, ref)) <= 1
        assert max(abs(a - b) for a, b in zip(pos, pos[1:])) <= 1
    assert x[:2] == y[:2]
    sep = (u[2] - 1) - (v[3] + 1)
    assert F(2 + 3 - sep, 2) == 1 and sep > abs(2 - 3)
    assert 2 + 3 - 2 * (1 + F(1, 1000)) < sep
    print("Theorem 1: simultaneous overlap, cross-time cutoff 1, failure at 1.001")


def enumerate_graphs():
    # Permute the inputs only. Word order is fixed. Three distinct double
    # reports, two singleton masks, and silence are the six available words.
    masks = (0, 1, 2, 3, 3, 3)
    cost = [x.bit_count() for x in masks]
    assignments = sorted(
        (max(cost[i] for i in p), len({masks[i] for i in p}) == 1, tuple(1 << i for i in p))
        for p in permutations(range(6), 3)
    )
    stats = Counter()
    for a, b, c in combinations_with_replacement(range(1, 64), 3):
        # Seven Hall ratios, computed independently of the assignments.
        n1 = min(a.bit_count(), b.bit_count(), c.bit_count())
        n2 = min((a | b).bit_count(), (a | c).bit_count(), (b | c).bit_count())
        n3 = (a | b | c).bit_count()
        six_gamma = min(6 * n1, 3 * n2, 2 * n3)
        one = fixed = 3
        for value, same, (x, y, z) in assignments:
            if (a & x) and (b & y) and (c & z):
                one = min(one, value)
                if same:
                    fixed = value
                    break
        assert (one <= 2) == (six_gamma >= 6)
        if six_gamma < 6:
            stats["infeasible"] += 1
        elif six_gamma < 12:
            if fixed <= 2:
                assert fixed == one
                stats["low-fixed-feasible"] += 1
            else:
                stats["low-fixed-impossible"] += 1
        else:
            stats["high"] += 1
    assert sum(stats.values()) == 43680 and len(stats) == 4
    print("Theorem 8: 43680 graphs up to input ordering", sorted(stats.items()))


def capacity(n, m, rows):
    # Each row gives the denominator |A| and the neighbor counts by cost.
    prev = [1] * (n * m + 1)
    for _ in range(n):
        prev = [
            min(
                sum(x * prev[b - j] for j, x in enumerate(cnt) if j <= b) // size
                for size, cnt in rows
            )
            for b in range(n * m + 1)
        ]
    return next(b for b, k in enumerate(prev) if k), prev


def cases():
    small = list(product(range(1, 4), repeat=2))
    whole = small + [(4, 4), (5, 5)]

    def sizes(X):
        return [1, len({x for x, _ in X}) + len({y for _, y in X}), len(X)]

    assert sizes(small) == [1, 6, 9] and sizes(whole) == [1, 10, 11]
    assert 16 < 2 * 9 and 22 == 2 * 11
    # gamma=1, silence and three single-payment masks shared by four inputs.
    assert capacity(8, 3, [(4, [1, 3])])[0] == 8
    assert max(Counter([0, 1, 2, 4]).values()) < 4
    # At gamma=2, four common paid letters, no silence. No improvement.
    b, v = capacity(8, 1, [(2, [0, 4])])
    assert b == 8 and v[-1] == 2**8
    # Two old labels can be identified by one truthful binary reading
    # if only (a,0),(b,1) are possible. Product support would need four words.
    assert len({x for _, x in [("a", 0), ("b", 1)]}) == 2
    assert capacity(1, 1, [(2, [1, 2])])[1][1] == 1
    print("Subset obstruction, fixed infeasibility, gamma=2 and product-support checks PASS")
    nested = [(8, [1, 16]), (10, [1, 25])]
    assert capacity(256, 1, nested)[0] == 134
    assert capacity(4, 1, nested)[0] == 4
    assert [capacity(4, 1, [row])[0] for row in nested] == [3, 3]
    for k in (4, 5):
        s = F(1, k)
        assert (1 + k * k * s * s) / (2 * k) == s
    z = F(1, 4)
    assert (1 + 16 * z * z) / 8 == (1 + z + 16 * z * z) / 9 == z
    assert capacity(8, 2, [(2, [1, 0, 4]), (1, [0, 2])])[0] == 9
    print("Distinct contacts: B4=4 vs 3,3 separately. B256=134. Shared contact z=1/4.")
    print("Constant excess example B8=9. Zero excess example B8=8.")


if __name__ == "__main__":
    physical()
    enumerate_graphs()
    cases()
