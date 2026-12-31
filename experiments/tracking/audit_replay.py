"""Verify wire transcripts and decisions without importing the simulator/codec."""

import json
import math
import statistics
import struct
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path

if not __debug__:
    raise RuntimeError


def forecast(changes, t, d):
    # superposition of past steps, distinct from exact state recursion in the simulator
    def W(x):
        return 8 * (1 - math.exp(-x / 2) * (1 + x / 2 + x * x / 8))

    a = 0
    prev = 0
    for u, val in changes:
        if u > t:
            break
        a += (val - prev) * (W((t - u) / 3000000 + d) - W(d))
        prev = val
    return a


data = json.loads(Path("results/replays.json").read_text())
count = frac = bridge = 0
duo = defaultdict(list)
slots = set()
times = []
extrema = defaultdict(float)
counts = defaultdict(set)
corners = set()
lags = set()
worst = 0
bycase = defaultdict(list)
wire_u = 0
D = {
    "time8": (8, 6300, 5850, 6.24, 0.00149, 0, 0),
    "lead2": (8, 6300, 5850, 6.24, 0.00149, 0, 2),
    "bits3": (8, 6450, 6100, 6.16, 0.00153, 3, 0),
    "bits4": (16, 6450, 6400, 6.46, 0.00071, 4, 0),
}
for row in data:
    mode = row["method"]
    tag = row["tag"]
    bycase[tag, mode].append(row)
    H = round(row["H"] * 3000000)
    assert row["grid"] == H // 150000 + 1
    if tag == "corner":
        corners.add(tuple(row["ic"]))
    if mode == "mask" or tag.startswith("prefix_"):
        duo[tag].append(row)
    if mode != "mask":
        assert max(row["peaks"][:2]) < 0.02
        extrema[mode] = max(extrema[mode], *row["peaks"][:2])
        counts[mode + "_" + str(row["H"])].add(len(row["packets"]))
    assert row["peaks"][3] < 0.5 and max(row["peaks"][4:6]) < 12 and row["peaks"][6] < 48
    if mode in D:
        M, S, P, d, eta, bits, lead = D[mode]
        expected = 2 + max(0, math.ceil((H - 3000 * (S - lead) - round(d * 3e6)) / (P * 3000)))
        assert len(row["packets"]) == expected == 1 + len(row["choices"])
    else:
        bits = 0
    prev = 0
    targets = []
    first = None
    old = 0.207
    for i, (g, t, raw, q, v, er) in enumerate(row["packets"]):
        h = bytes.fromhex(raw)
        assert len(h) == 10
        count += 1
        frac += bool(t % 3)
        lags.add(t - g)
        assert 30000 <= t - g <= 36000 and 0 <= g < H and g % 150000 == 0 and abs(er) <= 1
        if i == 0:
            code, x, seq = struct.unpack(">iIH", h)
            assert x == g == seq == 0
        else:
            code, gap, cv, seq = struct.unpack(">iHhH", h)
            assert gap > 0 and prev + 150000 * gap == g and seq == i
            assert cv == round((F(v) + F(er, 1000)) * 400)
            if bits:
                code, k = divmod(code, 2**bits)
        assert round(1000 * F(q)) == code
        prev = g
        if not i:
            continue
        if mode == "fixed3":
            value = 0.207 + 0.001 * (
                0.6 * (code - 207) if i == 1 else -0.2 * (first - 207) + 0.7 * (code - 207)
            )
            targets.append((g + 36000, value, 0.6))
            if i == 1:
                first = code
        if mode not in D:
            continue
        start = (S + P * (i - 1)) * 3000
        if not bits:
            k = (g - start) // 150000
            assert g == start + 150000 * k
        else:
            assert g == start
        now, hat, idx, gen, ns = row["choices"][i - 1]
        times.append(ns)
        assert 0 <= k < M and now == start - lead * 3000 and idx == k and g == gen
        true = forecast(row["switches"], now, d)
        assert abs(true - hat) < 1e-12 and abs(true - (2 * k + 1 - M) * eta) < eta + 1e-10
        if mode == "time8":
            slots.add(k)
        a = start + 36000 + (0 if bits else 1050000)
        assert t <= a
        targets.extend(
            [(a, code / 1000, 0.4), (now + 5700000, 0.207 + (2 * k + 1 - M) * eta, 0.4)]
        )
    targets = [x for x in targets if x[0] <= H]
    assert len(targets) == len(row["bridges"])
    for (t, q, d), (u, o, v, du) in zip(targets, row["bridges"]):
        assert t == u and abs(old - o) < 1e-12 and abs(q - v) < 1e-12 and d == du
        old = q
        bridge += 1
assert len(corners) == 64 and slots == set(range(8)) and len(duo) == 40
half = []
for label, pair in duo.items():
    assert len(pair) == 2
    a, b = pair
    if label.startswith("prefix"):
        assert a["choices"][0][:4] == b["choices"][0][:4]
    else:
        assert [x[:3] for x in a["packets"]] == [x[:3] for x in b["packets"]]
        assert abs(a["final"][3] - b["final"][3]) < 1e-12
        v = abs(a["final_leader"] - b["final_leader"]) / 2
        assert v > 0.02
        half.append(v)
maxfin = maxpeak = 0
for mode in (*D, "fixed3"):
    group = bycase["mesh", mode]
    assert len(group) == 3
    fine = group[-1]
    for row in group:
        assert [x[:3] for x in row["packets"]] == [x[:3] for x in fine["packets"]]
        maxfin = max(maxfin, max(abs(a - b) for a, b in zip(row["final"], fine["final"])))
        maxpeak = max(
            maxpeak, max(abs(a - b) for a, b in zip(row["peaks"][:2], fine["peaks"][:2]))
        )
assert (
    len(half) == 32
    and len(data) == 2 * 32 + 64 + 2 * 8 + (7 * 4 + 3) * 5 + 5 * 3
    and all(len(x) == 1 for x in counts.values())
)
assert counts["time8_30"] == {5} and counts["time8_100"] == {17}
out = dict(
    records=len(data),
    packets=count,
    fractional_us=frac,
    activations=bridge,
    choices=len(times),
    decision_ns=[min(times), statistics.median(times), max(times)],
    distinct_lags=sorted(lags),
    corners=len(corners),
    identical_wire_pairs=len(half),
    min_final_halfsep=min(half),
    nonanticipation_pairs=8,
    slots=sorted(slots),
    counts={k: min(v) for k, v in counts.items()},
    sample_peaks=dict(extrema),
    mesh_groups=5,
    mesh_max_final=maxfin,
    mesh_max_peak=maxpeak,
)
Path("results/wire_audit.json").write_text(json.dumps(out, indent=2) + "\n")
print(out)
