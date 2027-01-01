"""Export reproducible CSV tables from fresh runs. Invoked inside the run directory."""

import csv
import hashlib
import json
from fractions import Fraction
from itertools import product
from pathlib import Path

import numpy as np

INF = 10**6


def two_bits_one_batch_delay():
    """Two simultaneous bits per release, truthful slots, ordinary closure.

    Each suffix state consists of k possible old commands. Its value depends
    only on k because the legality of a word depends only on the new command.
    Words 0, 1..2, 3..4, 5..8 denote silence, first bit, second bit, both.
    """
    words = [(0, 1 + x // 2, 3 + x % 2, 5 + x) for x in range(4)]
    cost = [0, 1, 1, 1, 1, 2, 2, 2, 2]
    values = [0, 0, INF, INF, INF]  # index zero unused
    layers = []
    for n in range(1, 4):
        # For each old command, keep the best mapping for every word set.
        best = {}
        for f in product(*words):
            image = set(f)
            mask = sum(1 << y for y in image)
            price = max(cost[y] + values[f.count(y)] for y in image)
            if price < INF:
                best[mask] = min(best.get(mask, INF), price)

        # Due old commands must be assigned disjoint sets of output words.
        prior = {0: 0}
        values = [0]
        for _ in range(4):
            current = {}
            for s, a in prior.items():
                for t, b in best.items():
                    if not s & t:
                        current[s | t] = min(current.get(s | t, INF), max(a, b))
            values.append(min(current.values(), default=INF))
            prior = current
        layers.append(values[1:])
        if n >= 2:
            assert values[1:] == [n, n + 1, n + 1, INF]
    # V3 = V2 + 1 everywhere, hence this repeats by additive homogeneity.

    assert layers[0] == [1, 2, INF, INF]
    return layers


def common_close():
    """Exact integer capacity comparisons from Section III, no truncation."""
    pair = [1] * 513
    causal = [1] * 257
    fixed = [1] * 257
    rows = []
    expected = {4: (4, 4), 100: (77, 55), 256: (197, 134)}
    for n in range(1, 257):
        pair = [
            (u + 4 * v + 4 * w) // 4 for u, v, w in zip(pair, [0] + pair, [0, 0] + pair)
        ]
        causal = [
            min((u + 16 * v) // 8, (u + 25 * v) // 10)
            for u, v in zip(causal, [0] + causal)
        ]
        fixed = [max(u // 10, 2 * v) for u, v in zip(fixed, [0] + fixed)]
        for b in range(n + 1):
            assert fixed[b] == (1 << b) // (10 ** (n - b))
        bf = next(i for i, x in enumerate(fixed) if x)
        bc = next(i for i, x in enumerate(causal) if x)
        rows.append([n, bf, bc, bf - bc, str(Fraction(2 * bc - n, 2))])
        if n in expected:
            bf = next(i for i, x in enumerate(fixed) if x)
            bc = next(i for i, x in enumerate(causal) if x)
            assert (bf, bc) == expected[n]
            print(
                "nested: N, fixed, causal, saving, excess",
                n,
                bf,
                bc,
                bf - bc,
                bc - Fraction(n, 2),
            )
    assert pair[122:124] == [0, 2]
    return rows


def write(name, header, rows):
    with (Path("tables") / (name + ".csv")).open(
        "w", encoding="utf8", newline=""
    ) as file:
        wr = csv.writer(file, lineterminator="\n")
        wr.writerow(header.split())
        wr.writerows(rows)


def read(name):
    return json.loads(Path(name + ".json").read_text("utf8"))


def pulse():
    data = read("results/tree")
    assert (data["trees"], data["viable"]) == (3000, 709)
    inputs = list(product((0, 1), repeat=2))
    rows = []
    for speed in (
        Fraction(2, 3),
        Fraction(3, 4),
        Fraction(999, 1000),
        Fraction(1),
        Fraction(1001, 1000),
        Fraction(4, 3),
        Fraction(2),
    ):
        deadline = 3 - max(1 / speed, Fraction(3, 4))
        for free in [False, True]:
            laws = [
                list(product((-1, 0, 1), repeat=2))
                if free
                else list(product((-1, a), (-1, b)))
                for a, b in inputs
            ]
            fixed = causal = 3
            for y in product(*laws):
                if len(set(y)) != 4:
                    continue
                if deadline < 2 and {y[0][0], y[1][0]} & {y[2][0], y[3][0]}:
                    continue
                masks = {tuple(bit >= 0 for bit in w) for w in y}
                cost = max(map(sum, masks))
                causal = min(causal, cost)
                if len(masks) == 1:
                    fixed = min(fixed, cost)
            ref = data["recode" if free else "truth"]["optima"]
            case = "slow" if speed < 1 else "fast"
            assert (fixed, causal) == (
                ref[case + "_fixed"][0],
                ref[case + "_causal"][0],
            )
            assert fixed == 2 and causal == (2 if speed < 1 and not free else 1)
            rows.append(
                [
                    str(speed),
                    str(deadline),
                    "free" if free else "truthful",
                    fixed,
                    causal,
                ]
            )
    write("E1_pulses", "first_speed first_deadline payload fixed causal", rows)


def graphs():
    data = read("results/batch")
    layers = two_bits_one_batch_delay()
    write(
        "E2_delay_one",
        "N k1 k2 k3 k4",
        [
            [n] + [x if x != INF else "inf" for x in row]
            for n, row in enumerate(layers, 1)
        ],
    )
    pair = data["curves"]["2-2"]
    assert pair[-1] == 123
    assert read("results/rolling")["tests"]["2-0-0"] == list(range(1, 129))
    write(
        "E2_matched",
        "N D fixed causal saving",
        [[256, d, 512, b, 512 - b] for d, b in [(0, 256), (1, 256), (255, pair[-1])]],
    )
    nested = common_close()
    assert [r[2] for r in nested] == read("contacts/graphs")["nested"]["budgets"]
    write("E2_nested", "N fixed causal saving excess", nested)
    write(
        "E3_cube",
        "q m N gamma fixed causal",
        (
            [q, m, n, str(Fraction((q + 1) ** m, q**m)), m * n, b]
            for key, curve in data["curves"].items()
            for q, m in [map(int, key.split("-"))]
            for n, b in enumerate(curve, 1)
        ),
    )
    small = read("rolling/summary")["small_graphs"]
    assert small["by_expansion"] == {"low": 835, "equal": 60, "high": 32}
    write("E3_threshold", "regime graphs", small["by_expansion"].items())
    with Path("contacts/budgets.csv").open() as f:
        src = list(csv.reader(f))[1:]
    assert len(src) == 16384
    # Interleave the two parities in the data. Restrict only the plot to even N.
    write(
        "E4_excess",
        "N twice_excess_8_16 twice_excess_10_25 twice_excess_nested",
        ([n, *[2 * int(b) - n for b in row[1:]]] for row in src for n in [int(row[0])]),
    )


def deadlines():
    rows = []
    costs = []
    total = 0
    with np.load("rolling/states.npz", allow_pickle=False) as data:
        assert len(data) == 16
        for e in read("rolling/binary"):
            d, free, tail = e["delay"], int(e["recoding"]), int(e["heartbeat"])
            raw = data[f"d{d}_free{free}_tail{tail}"]
            j, p, r = [e[k] for k in ("entry", "period", "increment")]
            assert raw.shape == (j + p + 1, 1 << (1 << d))
            for rec, v in zip(e["records"], raw):
                support = v >= 0
                assert (v[1], support.sum()) == (rec["known"], rec["finite"])
                norm = np.where(support, v - v[1], -1).astype("<i4")
                assert (
                    hashlib.sha256(norm.tobytes()).hexdigest()
                    == rec["normalized_sha256"]
                )
                total += len(v) - 1
            assert np.array_equal(raw[j + p], np.where(raw[j] < 0, -1, raw[j] + r))
            rows.append(
                [
                    d,
                    free,
                    tail,
                    j,
                    p,
                    r,
                    e["rate"],
                    int(sum(raw[j] >= 0)),
                    int(sum(raw[-1] >= 0)),
                ]
            )
            for n in range(257):
                k = max(0, (n - j) // p)
                b = int(raw[n - k * p, 1]) + k * r
                costs.append([d, free, tail, n, b])
    root = Path(__file__).resolve().parent
    with (
        np.load("rolling/states.npz", allow_pickle=False) as live,
        np.load(root / "reference/rolling/states.npz", allow_pickle=False) as saved,
    ):
        assert set(live.files) == set(saved.files)
        for key in live.files:
            assert np.array_equal(live[key], saved[key]), key
    assert total == 1973655
    write("E5_periods", "D free heartbeat j p r rate finite_j finite_jp", rows)
    write("E5_costs", "D free heartbeat N causal", costs)
    assert [v[-1] for v in costs if v[0] == 3 and v[2:4] == [1, 14]] == [7, 6]


def joint():
    cases = read("results/witness_bytes")
    assert [case[0] for case in cases] == list(range(72, 137))
    for index, u, v in cases:
        assert [p[:3] for p in u] == [p[:3] for p in v]
        assert u[-1][0] == 150000 * index and len(bytes.fromhex(u[-1][2])) == 10
    record = read("results/wire_audit")
    assert (record["records"], record["packets"], record["identical_wire_pairs"]) == (
        314,
        1102,
        32,
    )
    bounds = read("results/joint")["budgets"]
    for t, lo, hi, fl, gap in bounds:
        assert lo <= hi and gap == fl - hi
    # The original joint.json is an independent, conservative regression.
    # Strict T < 5.25*N + 1.55 for N >= 3 requires floor plus one, also at equality.
    from math import ceil

    archived = {int(1000 * Fraction(str(row[0]))): row[1:] for row in bounds}
    revised = []
    for ms in sorted(set(archived) | {12070, 12550, 12551, 17300, 18390, 18400, 18401}):
        assert 12070 <= ms <= 1000000
        lo = 1 + ceil((ms - Fraction("6866.886")) / 6800)
        assert lo == 1 + ceil((ms - Fraction("6866.884")) / 6800)
        hi = 2 + max(0, ceil(Fraction(ms - 12550, 5850)))
        fl = max(3, 1 + (ms - 1550) // 5250)
        if ms in archived:
            old_lo, old_hi, old_fl, _ = archived[ms]
            assert lo == old_lo and hi <= old_hi and fl >= old_fl
        assert lo <= hi
        revised.append([f"{ms // 1000}.{ms % 1000:03d}", lo, hi, fl, fl - hi])
    write(
        "E6_bounds",
        "seconds causal_lower causal_upper fixed_lower saving_lower",
        revised,
    )
    exp = read("results/ablation")["experiments"]
    assert len(exp) == 17
    write(
        "E6_ablation",
        "profile method seconds frames sample_peak",
        (
            [
                e["profile"],
                e["variant"],
                e["H"],
                e["packet_count"],
                format(e["task_peak"], ".7f"),
            ]
            for e in exp
        ),
    )
    trials = read("results/replays")
    assert len(trials) == 314 and sum(len(r["packets"]) for r in trials) == 1102
    tracking = [r for r in trials if r["method"] != "mask"]
    nominal = [r for r in tracking if not any(r["ic"])]
    assert len(trials) - len(tracking) == 64 and len(tracking) - len(nominal) == 79
    assert [
        sum(r["method"] == m for r in nominal)
        for m in ["time8", "bits3", "fixed3", "lead2", "bits4"]
    ] == [51, 35, 15, 35, 35]
    write(
        "E6_trials",
        "case tag method seconds mesh equilibrium frames purpose",
        (
            [
                i,
                z["tag"],
                z["method"],
                z["H"],
                z["mesh"],
                int(not any(z["ic"])),
                len(z["packets"]),
                "ambiguity" if z["method"] == "mask" else "tracking",
            ]
            for i, z in enumerate(trials, 1)
        ),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Require assertions")
    Path("tables").mkdir(exist_ok=False)
    pulse()
    graphs()
    deadlines()
    joint()
    print("Verified and wrote E1-E6 tables")
