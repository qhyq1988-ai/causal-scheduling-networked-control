"""Integer capacity, contact and rate certificates."""

import csv
import json
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

from contact import certify, direct, validate_graph
from independent import flow
from price import run as price_checks

ROOT = Path(__file__).resolve().parent
REF = ROOT.parents[1] / "reference" / "contacts"


def graphs():
    core = set(range(17))
    yield "8_16", [core] * 8, [0] + [1] * 16
    yield "10_25", [set(range(26))] * 10, [0] + [1] * 25
    yield "nested", [core] * 8 + [set(range(26))] * 2, [0] + [1] * 25
    yield "same_contact", [core] * 8 + [core | {17}], [0] + [2] * 16 + [1]
    # A finite contact and a limiting tight inequality at t=infinity.
    yield "endpoint_and_contact", [core] * 8 + [{17, 18}], [0] + [2] * 16 + [1, 2]
    yield "constant", [set(range(5))] * 2 + [{5, 6}], [0] + [2] * 4 + [1, 1]
    yield "zero", [{0, 1}, {2, 3}, {4, 5}], [1] * 6


def test_rows(g, c, N=256):
    # Work with all subsets, compress only demands with identical cost histograms.
    m = max(c)
    d = {}
    count = 0
    for s in range(1, len(g) + 1):
        for A in combinations(range(len(g)), s):
            u = set().union(*(g[i] for i in A))
            h = tuple(sum(c[k] == j for k in u) for j in range(m + 1))
            d[h] = max(s, d.get(h, 0))
            count += 1
    gamma = min(F(sum(h), l) for h, l in d.items())
    assert gamma >= 2
    row = [1]
    B = []
    checks = 0
    initial = []
    prev = 1
    for n in range(1, N + 1):
        ext = [0] * m + row + [row[-1]] * m
        a = []
        for b in range(m * n + 1):
            vv = tuple(ext[m + b - j] for j in range(m + 1))
            k = min(sum(x * y for x, y in zip(h, vv)) // l for h, l in d.items())
            if n <= 12:
                caps = [vv[j] for j in c]
                assert (not k or flow(g, caps, k)) and not flow(g, caps, k + 1)
                checks += 1
            a.append(k)
        prev = int(gamma * prev)
        assert max(a) == a[-1] == prev
        assert all(w <= z for w, z in zip(a, a[1:]))
        row = a
        B.append(next(i for i, x in enumerate(row) if x))
        if n <= 4:
            initial.append(row)
    return dict(
        subsets=count,
        histograms=[(h, l) for h, l in sorted(d.items())],
        gamma=str(gamma),
        budgets=B,
        flow_entries=checks,
        first_layers=initial,
    )


def algebra():
    # Exact coefficients after substituting w=sqrt(z) for the one-slot examples.
    for a in (4, 5):
        f = [1, -2 * a, a * a]
        assert sum(F(c, a**i) for i, c in enumerate(f)) == 0
        assert sum(F(i * c, a ** (i - 1)) for i, c in enumerate(f) if i) == 0
    for size, one in [(8, 0), (9, 1)]:
        # 1 + one*z + 16*z^2 - size*z = (1-4z)^2
        assert [1, one - size, 16] == [1, -8, 16]
    # On the nested graph, the two tilted laws on costs are fair coins.
    for a in (4, 5):
        assert F(a, 2 * a) == F(1, 2)
        assert F(a * a, 2 * a * a) == F(1, 2)
    # Exact representative checks for the quadratic potential proof.
    count = 0
    for D in range(17):
        # For the nine-input common-contact example, t=ln(4), Z=+/-1 equally likely on the 8 inputs.
        # 1<t<2 permits larger integral R=4+3D and smaller s=1/(32R^2).
        R = 4 + 3 * D
        assert 7 * 4**R > 8 * 9**D
        s = F(1, 32 * R * R)
        for i in range(65):
            z = F(i * R, 64)
            f = lambda x: 1 - x * x / (8 * R**2)
            avg = (f(z + s - 1) + f(z + s + 1)) / 2
            assert avg / f(z) == 1 - (2 * z * s + 1 + s * s) / (8 * R * R - z * z)
            assert avg / (f(z) * (1 - 2 * s)) < 1  # exp(ts) < 1/(1-2s)
            count += 1
    return count


def run():
    if not __debug__:
        raise RuntimeError("Please enable assertions.")
    a = {name: test_rows(g, c) for name, g, c in graphs()}
    assert a["zero"]["budgets"] == list(range(1, 257))
    assert a["constant"]["budgets"] == list(range(2, 258))
    assert [a[k]["budgets"][3] for k in ["8_16", "10_25", "nested"]] == [3, 3, 4]
    assert a["nested"]["first_layers"][2] == [0, 0, 0, 8]
    assert all(
        a[k]["budgets"][j] >= j + 1
        for j in range(256)
        for k in ["same_contact", "endpoint_and_contact"]
    )
    print("Exact flow checks", sum(r["flow_entries"] for r in a.values()), flush=True)
    tests = algebra()
    rates = price_checks()
    print("Rate comparisons", len(rates), flush=True)
    results = []
    for tag, name in [(4, "8_16"), (5, "10_25"), (45, "nested")]:
        v = validate_graph(tag)
        assert v["gamma"] == a[name]["gamma"]
        B, H = certify(tag, 16384, 768)
        assert H == 768 and B[:256] == direct(tag, 256) == a[name]["budgets"]
        results.append(B)
        print(tag, H, B[-1], flush=True)
    assert all(y >= max(u, v) for u, v, y in zip(*results))
    rows = list(zip(range(1, 16385), *results))
    assert rows[-1] == (16384, 8199, 8198, 8206)
    dst = Path.cwd() / "contacts"
    dst.mkdir()
    with (dst / "budgets.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["N", "8_by_16", "10_by_25", "nested"])
        w.writerows(rows)
    assert (dst / "budgets.csv").read_text() == (REF / "budgets.csv").read_text()
    out = dict(
        total_graphs=len(a),
        subsets=sum(x["subsets"] for x in a.values()),
        flow_entries=sum(x["flow_entries"] for x in a.values()),
        potential_checks=tests,
        rate_tests=len(rates),
        direct_horizons=256,
        band=768,
        certified_budgets=3 * 16384,
    )
    for name, data in [("graphs.json", a), ("rates.json", rates), ("validation.json", out)]:
        f = dst / name
        f.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8", newline="\n")
        assert (REF / name).is_file()
        assert json.loads(f.read_text()) == json.loads((REF / name).read_text())
    print("PASS", dst.name, out)


if __name__ == "__main__":
    run()
