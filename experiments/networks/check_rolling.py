"""Verify all rolling states and small graph capacities.
Creates fresh result files; the shipped reference/ folder is read-only to this script."""

import json
import platform
from fractions import Fraction
from functools import cache
from itertools import product
from pathlib import Path

import numpy as np
from independent import histories, stress
from rolling_exact import budget, iterate
from tree_shapes import run as shapes

root = Path(__file__).resolve().parent


def direct(d, free, tail, stop):
    """Implement Q in the manuscript verbatim, for D <= 3."""
    L = 2**d
    limit = 2**L
    half = 2 ** (L // 2)

    def U(mask):
        return sum(3 * 4**i for i in range(L // 2) if mask >> i & 1)

    inf = 10**6
    v = [i.bit_count() - 1 if 1 <= i.bit_count() <= 1 + int(tail) else inf for i in range(limit)]
    legal = [
        limit - 1,
        limit - 1 if free else (limit - 1) // 3,
        limit - 1 if free else 2 * (limit - 1) // 3,
    ]
    out = [v]
    for _ in range(stop):

        @cache
        def Q(C, group):
            if group == 0:
                return 0
            if C == 0:
                return inf
            lowest = C & -C
            y = lowest.bit_length() - 1
            allowed = group & legal[y]
            A = allowed
            best = inf
            while True:
                x = (int(y > 0) + v[A]) if A else 0
                best = min(best, max(x, Q(C - lowest, group - A)))
                if not A:
                    break
                A = (A - 1) & allowed
            return best

        v = [inf] + [
            min(max(Q(C, U(S % half)), Q(7 - C, U(S // half))) for C in range(8))
            for S in range(1, limit)
        ]
        out.append(v)
        Q.cache_clear()
    return [[a if a < inf else -1 for a in x] for x in out]


def run():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    folder = Path.cwd() / "rolling"
    folder.mkdir()
    arrays = {}
    allcases = []
    total = 0
    distinct = 0
    third = 0
    table = []
    expected = [(1, 2, 1, 2), (1, 2, 1, 2), (3, 7, 2, 5), (1, 3, 1, 3)]
    for d, free, tail in product(range(1, 5), (False, True), (False, True)):
        a, v = iterate(d, free, tail)
        # Column zero is unused, all other columns are raw membership masks.
        arrays[f"d{d}_free{int(free)}_tail{int(tail)}"] = np.asarray(v, dtype="<i4")
        b = shapes(d, free, tail, expected=v)
        assert all(a[k] == b[k] for k in ["entry", "period", "rate", "increment"])
        assert b["vectors"] == [(z["known"], z["normalized_sha256"]) for z in a["records"]]
        j, p, r = a["entry"], a["period"], a["increment"]
        assert all(
            (x < 0 and y < 0) or (x >= 0 and y == x + r) for x, y in zip(v[j][1:], v[j + p][1:])
        )
        total += sum(len(u) - 1 for u in v)
        distinct += len(v)
        if d <= 3:
            assert direct(d, free, tail, len(v) - 1) == v
            third += sum(len(u) - 1 for u in v)
        rate = Fraction(*expected[d - 1][2 * free : 2 * free + 2]) if tail else Fraction(1)
        assert Fraction(a["rate"]) == rate
        if not tail:
            assert all(budget(a, n) == n for n in range(513))
        if tail:
            if d <= 2:
                assert all(budget(a, n) == (n + 1) // 2 for n in range(513))
            table.append([d, int(free), j, p, r, "".join(str(z["known"]) for z in a["records"])])
        allcases.append(a)
    assert next(n for n in range(513) if budget(allcases[9], n) != budget(allcases[11], n)) == 14
    assert [budget(allcases[i], 14) for i in (9, 11)] == [7, 6]
    # Verify the complete scalar D=4 budgets up to an entire joint eventual period.
    assert all(budget(allcases[13], n) == budget(allcases[15], n) for n in range(15))
    assert table == [
        [1, 0, 0, 2, 1, "011"],
        [1, 1, 0, 2, 1, "011"],
        [2, 0, 1, 2, 1, "0112"],
        [2, 1, 1, 2, 1, "0112"],
        [3, 0, 6, 7, 3, "01122334445566"],
        [3, 1, 5, 5, 2, "01122334445"],
        [4, 0, 11, 3, 1, "011223344455566"],
        [4, 1, 7, 3, 1, "01122334445"],
    ]
    print("Full-vector equality", distinct, total, "Direct Q", third, flush=True)
    np.savez_compressed(folder / "states.npz", **arrays)
    g = stress()
    raw, m = histories()
    assert g["proper"]["budgets"][-1] == 109
    assert 4 * 19**3 < 32**3
    summary = dict(
        cases=len(allcases),
        vectors=distinct,
        entries=total,
        direct_entries=third,
        small_graphs=g["small_graphs"],
        raw_history_problems=len(raw),
        reservation_masks=sum(u["count"] for u in m),
        heartbeat_table=table,
    )
    g["uncompressed"] = raw
    g["reservations"] = m
    # Rate approximations are descriptive and never enter exact certificate comparisons.
    nums = {
        k: {key: g[k].pop(key) for key in ("full_set_estimate", "maximizer_estimate")}
        for k in ("proper", "different", "full")
    }

    def write(f, obj):
        (folder / f).write_text(json.dumps(obj, indent=2) + "\n", encoding="utf-8", newline="\n")

    write("approx.json", nums)
    for key, data in [("binary.json", allcases), ("integer.json", g), ("summary.json", summary)]:
        write(key, data)
        ref = root.parents[1] / "reference" / "rolling" / key
        assert ref.is_file()
        assert json.loads(ref.read_text()) == json.loads((folder / key).read_text())
    write("versions.json", dict(python=platform.python_version(), numpy=np.__version__))
    print("PASS", str(folder.name), flush=True)


if __name__ == "__main__":
    run()
