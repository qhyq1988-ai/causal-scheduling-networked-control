"""Exact audits for two-command ordinary termination, D <= 2.
All rates, comparisons and recurrences use integers or fractions. Python >= 3.10.
A mask is an integer slot bitset. Its word list gives one binary eligibility
bitset per DISTINCT letter (1 = input 0, 2 = input 1, 3 = either).
The fixed schedule is optimized using the backward families in the fixed schedule recursion.
The causal computation uses covers of extended histories. For short tasks
an independent check uses capacities and enumeration of fixed mask strings.
"""

from itertools import product, combinations_with_replacement
from functools import lru_cache
from fractions import Fraction
from collections import Counter

assert __debug__
INF = 10**7


def expansion(words):
    return min(
        Fraction(sum(bool(t & x) for t in words), x.bit_count()) for x in (1, 2, 3)
    )


def maximal(bags):
    out = []
    for x in sorted(bags, key=int.bit_count, reverse=True):
        if all(x & y != x for y in out):
            out.append(x)
    return tuple(out)


class BinaryGraph:
    def __init__(self, masks, D):
        self.d = D
        self.groups = masks
        self.words = [(s.bit_count(), t) for s, w in masks.items() for t in w]
        self.H = 2**D
        self.states = range(1, 1 << self.H)
        self.unit = sum(1 << (1 << i) for i in range(self.H))
        self.ex = {
            s: sum(3 << (2 * i) for i in range(self.H) if (s >> i) & 1)
            for s in self.states
        }

    @lru_cache(None)
    def one(self, family, permission):
        # One word may cover extended histories with ONE due letter.
        masks = {0}
        for i in (0, 1):
            for t in self.states:
                if (family >> t) & 1:
                    candidate = t << (i * self.H)
                    if all(
                        not ((candidate >> z) & 1) or (permission & (1 << (z & 1)))
                        for z in range(2 * self.H)
                    ):
                        masks.add(candidate)
        return maximal(masks)

    @lru_cache(None)
    def cover(self, options):
        # Downward closure permits dropping duplicate covers after taking unions.
        use = (0,)
        for f, t in options:
            use = maximal({x | y for x in use for y in self.one(f, t)})
        return sum(
            1 << s
            for s, extended in self.ex.items()
            if any(extended & u == extended for u in use)
        )

    def fixed(self):
        # Each vertex is an entire feasible family for ONE COMMON tail schedule.
        vertices = [self.unit]
        arcs = {}
        for f in vertices:
            assert (f & self.unit) == self.unit
            arcs[f] = {}
            for mask, items in self.groups.items():
                nxt = self.cover(tuple((f, x) for x in items))
                if nxt:
                    if nxt not in vertices:
                        vertices.append(nxt)
                    arcs[f][nxt] = min(mask.bit_count(), arcs[f].get(nxt, INF))
        v = {f: 0 for f in vertices}
        costs = []
        seen = {}
        for n in range(10000):
            val = v[self.unit]
            norm = tuple(val - v[f] for f in vertices)
            assert min(norm) >= 0 and max(norm) <= max(self.groups).bit_length() * (
                len(vertices) - 1
            )
            if norm in seen:
                j = seen[norm]
                return (costs, j, n - j, val - costs[j], len(vertices))
            costs.append(val)
            seen[norm] = n
            v = {f: min(w + v[g] for g, w in arcs[f].items()) for f in vertices}
        raise RuntimeError("no full return before test limit")

    def causal(self):
        v = {s: 0 if (self.unit >> s) & 1 else INF for s in self.states}
        costs = []
        seen = {}
        for n in range(10000):
            val = v[1]
            norm = tuple(v[s] - val if v[s] < INF else INF for s in self.states)
            if norm in seen:
                j = seen[norm]
                return (costs, j, n - j, val - costs[j], len(self.states))
            costs.append(val)
            seen[norm] = n
            u = {s: INF for s in self.states}
            for b in range(
                val,
                max(x for x in v.values() if x < INF)
                + max(self.groups).bit_length()
                + 1,
            ):
                ff = {
                    c: sum(1 << s for s, z in v.items() if z <= b - c)
                    for c, t in self.words
                }
                family = self.cover(tuple((ff[c], t) for c, t in self.words))
                for s in self.states:
                    if (family >> s) & 1:
                        u[s] = min(b, u[s])
            v = u
        raise RuntimeError("no full return before test limit")

    def common(self, n):
        @lru_cache(None)
        def k(length, b):
            if b < 0:
                return 0
            if length == 0:
                return 1
            return min(
                sum(k(length - 1, b - c) for c, t in self.words if t & x)
                // x.bit_count()
                for x in (1, 2, 3)
            )

        def good(sched):
            v = 1
            for a in reversed(sched):
                v = int(ratios[a] * v)
            return v > 0

        ratios = {m: expansion(w) for m, w in self.groups.items()}
        fixed = min(
            sum(s.bit_count() for s in seq)
            for seq in product(self.groups, repeat=n)
            if good(seq)
        )
        causal = next(b for b in range(fixed + 1) if k(n, b))
        return fixed, causal


def value(test, n):
    costs, j, p, r, _ = test
    if n < j:
        return costs[n]
    a, b = divmod(n - j, p)
    return costs[j + b] + a * r


def rate(test):
    return Fraction(test[3], test[2])


def check(m, d):
    z = BinaryGraph(m, d)
    f = z.fixed()
    b = z.causal()
    assert rate(f) >= rate(b)
    for n in range(1, d + 2):
        assert (value(f, n), value(b, n)) == z.common(n)
    for n in range(1, 36):
        assert value(f, n) >= value(b, n)
    z.one.cache_clear()
    z.cover.cache_clear()
    return f, b


def beats_fixed(m, k, b):
    """Exact test b/k < f. The zero-expansion masks are unusable."""
    data = [(expansion(w), s.bit_count()) for s, w in m.items() if expansion(w) > 0]
    G = max(g for g, c in data)
    assert G >= 1
    if any(b >= k * c for g, c in data if g >= 1):
        return False
    if G < 2:
        return True
    return all(
        g ** (k * cr - b) * r ** (b - k * cg) > 1
        for r, cr in data
        for g, cg in data
        if r < 1 < g
    )


def thresholds(m):
    """Exact calculation on the tiny incidence graphs used below."""
    if max(expansion(w) for w in m.values()) < 1:
        return "fixed infeasible"
    js = max(
        min(s.bit_count() for s, w in m.items() if any(t & x for t in w))
        for x in (1, 2)
    )
    if expansion(sum(m.values(), ())) < 2 or any(
        s.bit_count() == js and expansion(w) >= 1 for s, w in m.items()
    ):
        return "never"
    k = 1
    z = BinaryGraph(m, 0)
    while not beats_fixed(m, k, z.common(k)[1]):
        k += 1
    flags = []
    for d in range(k):
        f, b = check(m, d)
        flags.append(rate(f) > rate(b))
    assert flags[-1]
    return (
        flags.index(True),
        1 + max((d for d, x in enumerate(flags) if not x), default=-1),
        k,
    )


# G=2, r=1/2, g=2, costs 0 and 1. Mixed rate is exactly one half.
equal = {0: (3,), 1: (3,) * 4}
assert not beats_fixed(equal, 2, 1)
assert beats_fixed(equal, 3, 1) and not beats_fixed(equal, 3, 2)
print("Mixed vertex: strict rational test on both sides and at equality PASS")
for L in range(2, 4):
    m = {0: (3,), 1: (3,) * (2**L - 1)}
    thresholds_L = thresholds(m)
    assert thresholds_L == (L - 1, L - 1, L)
    print("L", L, "D_min, D_all, k", thresholds_L)
    for d in range(L):
        f, b = check(m, d)
        print(
            "paid",
            2**L - 1,
            "D",
            d,
            "fixed",
            str(rate(f)),
            "causal",
            str(rate(b)),
            "fixed states",
            f[4],
            "F1..9",
            [value(f, n) for n in range(1, 10)],
        )
        assert (rate(f) > rate(b)) == (d == L - 1)
        for n in range(1, 300):
            assert value(b, n) == (n + d) // (d + 1)
            if d < L - 1:
                assert value(f, n) == value(b, n)
print("Exact thresholds and returns for the illustrative cases PASS")
# Three masks, size 0/1/2, varying incidence on two paid words per mask.
# A disabled silent symbol is represented by omitting the corresponding mask.

sets = list(combinations_with_replacement((1, 2, 3), 2))
tally = Counter()
skipped = 0
for silent, u, v in product((0, 1, 2, 3), sets, sets):
    m = {1: u, 3: v}
    if silent:
        m[0] = (silent,)
    if max(expansion(w) for w in m.values()) < 1:
        skipped += 1
        continue
    allwords = sum(m.values(), ())
    jstar = max(
        min(s.bit_count() for s, w in m.items() if any(t & x for t in w))
        for x in (1, 2)
    )
    test = expansion(allwords) >= 2 and not any(
        s.bit_count() == jstar and expansion(w) >= 1 for s, w in m.items()
    )
    result = [check(m, d) for d in range(3)]
    for d, (f, b) in enumerate(result):
        if d:
            assert rate(f) <= rate(result[d - 1][0]) and rate(b) <= rate(
                result[d - 1][1]
            )
        if not test:
            assert rate(f) == rate(b)
            assert all(
                value(f, n) == value(b, n)
                for n in range(1, max(f[1], b[1]) + f[2] * b[2] + 1)
            )
    first = next((d for d, (f, b) in enumerate(result) if rate(f) > rate(b)), None)
    result_exact = thresholds(m)
    assert (result_exact == "never") == (not test)
    if test:
        assert result_exact[0] == first
        assert all(rate(f) > rate(b) for f, b in result[result_exact[1] :])
    tally[
        "never"
        if not test
        else ("unresolved" if first is None else "first D=" + str(first))
    ] += 1
assert skipped == 16 and tally == {"never": 88, "first D=0": 16, "first D=1": 24}
print(
    "144 incidence patterns, fixed infeasible", skipped, "other patterns", dict(tally)
)
print(
    "Check D=0,1,2 against common closure up to D+1, full-vector returns, delay monotonicity of each rate and equality branch PASS"
)

# Reconstruct the four specified families and every entry of the transition table.
z = BinaryGraph({0: (3,), 1: (3,) * 7}, 2)
families = [
    z.unit,
    sum(1 << i for i in z.states if i.bit_count() <= 3),
    sum(1 << i for i in z.states),
    sum(1 << i for i in z.states if i & 3 == 0 or i & 12 == 0),
]
expected = [[None, 1], [0, 2], [3, 2], [0, 2]]
for i, f in enumerate(families):
    for mask, words in z.groups.items():
        u = z.cover(tuple((f, x) for x in words))
        assert (families.index(u) if u else None) == expected[i][mask]
v = [0] * 4
for target in ([1, 0, 0, 0], [1, 1, 0, 1], [2, 1, 1, 1]):
    v = [
        min(mask + v[j] for mask, j in enumerate(row) if j is not None)
        for row in expected
    ]
    assert v == target
    print("four-vertex example, fixed vector", v)
assert Fraction(7, 2) ** -1 * Fraction(1, 2) ** -2 == Fraction(8, 7)
print("Four families, eight transitions, periodic return, mixed vertex 8/7 PASS")
