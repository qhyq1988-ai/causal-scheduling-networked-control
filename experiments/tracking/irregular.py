"""Check integer graph formula against independent capacitated flow by augmentation."""

import itertools
import json
import random
from fractions import Fraction as F
from pathlib import Path


def graph(X, m, free=False, q=2):
    return [
        {
            w
            for w in itertools.product(range(-1, q), repeat=m)
            if free or all(a == -1 or a == b for a, b in zip(w, x))
        }
        for x in X
    ]


def masks(Y):
    return {tuple(i for i, x in enumerate(y) if x != -1) for y in Y}


def sets(G):
    V = []
    for k in range(1, len(G) + 1):
        for subset in itertools.combinations(G, k):
            V.append((k, set().union(*subset)))
    return V


def capacity(G, cap):
    return min(sum(cap[y] for y in S) // k for k, S in sets(G))


def match(G, cap, h):
    # Clone on right via owners. Number of actual clones bounded by left size.
    left = G * h
    owner = {y: [] for y in cap}

    def augment(i, used):
        for y in left[i]:
            if y in used:
                continue
            used.add(y)
            if len(owner[y]) < cap[y]:
                owner[y].append(i)
                return True
            for j, v in enumerate(owner[y]):
                if augment(v, used):
                    owner[y][j] = i
                    return True
        return False

    return all(augment(i, set()) for i in range(len(left)))


def one(G):
    opts = sets(G)
    m = len(next(iter(G[0])))
    output = set().union(*G)
    gam = min(F(len(S), k) for k, S in opts)
    c = next(
        b
        for b in range(m + 1)
        if all(sum((m - y.count(-1) <= b) for y in S) >= k for k, S in opts)
    )
    fixed = next(
        b
        for b in range(m + 1)
        if any(
            all(
                sum(tuple(i for i, x in enumerate(y) if x != -1) == mask for y in S) >= k
                for k, S in opts
            )
            for mask in masks(output)
            if len(mask) == b
        )
    )
    return [len(G), len(output), str(gam), c, fixed]


rng = random.Random(2901)
checks = 0
for n in range(1, 7):
    for i in range(18):
        Y = list(itertools.product([-1, 0, 1], repeat=2))
        G = [{y for y in Y if rng.randrange(4)} for _ in range(n)]
        for _ in range(3):
            cap = {y: rng.randrange(4) for y in Y}
            k = capacity(G, cap)
            assert match(G, cap, k) and not match(G, cap, k + 1)
            checks += 1
X = list(itertools.product(range(3), repeat=2)) + [(3, 3), (4, 4)]
L = graph(X, 2, False, 5)
obs = [one(L), one(graph(X, 2, True, 5))]
assert obs == [[11, 22, "16/9", 2, 2], [11, 36, "36/11", 1, 2]]
# Exact values for nonuniform set and one-step hypotheses.
print(checks, obs)
Path("results/irregular.json").write_text(json.dumps(dict(tests=checks, local=obs)))
