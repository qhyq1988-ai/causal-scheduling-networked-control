"""Finite ablation experiments; failure of one controller excludes only that controller."""

import csv

from simulate import Decoder, Encoder, F, J, Path, Q, Receiver, json, simulate, ticks

if not __debug__:
    raise RuntimeError


class NoNear(Receiver):
    def bridge(self, t, data):
        # Retain the old reference until the second bridge.
        if (t - ticks(6.3)) % ticks(5.85) == ticks(1.9):
            super().bridge(t, data)


class NoFar(Receiver):
    def bridge(self, t, data):
        # Use only the angle update and ignore the forecast.
        if (t - ticks(6.3)) % ticks(5.85) == ticks(0.362):
            super().bridge(t, data)


class NoUpdate(Receiver):
    def bridge(self, t, data):
        pass


class WrongIndex(Receiver):
    def bridge(self, t, data):
        if (t - ticks(6.3)) % ticks(5.85) == ticks(1.9):
            data = (2 * Q - data[0], data[1])
        super().bridge(t, data)


res = []
for name, profile in [
    ("extreme", [(0, J)]),
    ("sign_flip", [(0, -J), (5.9, J), (13, -J), (24, J)]),
    ("forecast_edge", [(0, 1e-8), (6.3, J), (12, -J), (21, J)]),
]:
    base = None
    for ctrl in [Receiver, NoNear, NoFar, NoUpdate, WrongIndex]:
        z = simulate("time8", 30, profile, name, 0.001, receiver=ctrl)
        wire = [p[:3] for p in z["packets"]]
        if base is None:
            base = wire
        assert base == wire
        res.append(
            dict(
                profile=name,
                variant=ctrl.__name__,
                H=30,
                packet_count=len(wire),
                task_peak=max(z["peaks"][:2]),
                slew=z["peaks"][-1],
            )
        )
with open("evidence/public_eta_50ms.csv") as f:
    profile = [(F(row["time_seconds"]), float(F(row["eta_exact"]))) for row in csv.DictReader(f)]
for ctrl in [Receiver, NoUpdate]:
    z = simulate("time8", 100, profile, "public_v2", 0.002, receiver=ctrl)
    res.append(
        dict(
            profile="public_v2",
            variant=ctrl.__name__,
            H=100,
            packet_count=len(z["packets"]),
            task_peak=max(z["peaks"][:2]),
            slew=z["peaks"][-1],
        )
    )
# Codec boundary checks: explicit F generation ticks, header, leap over one unused slot.
e = Encoder()
h = e.emit(0, 207)
p = e.emit(6300000, 207, 0)


def rejects(raw, t):
    dec = Decoder()
    dec.receive(h, 10000)
    try:
        dec.receive(raw, t)
    except ValueError:
        return 1
    return 0


tests = [
    rejects(p, 6312001),
    rejects(p, 6309999),
    rejects(p[:4] + b"\0\0" + p[6:], 6310000),
    rejects(p[:-1], 6310000),
    rejects(p[:-1] + b"\2", 6310000),
]
assert sum(tests) == 5
# Slot changes can be valid on the wire; the protocol cannot detect an untruthful sender by itself.
Path("results/ablation.json").write_text(
    json.dumps({"negative_codec_tests": sum(tests), "experiments": res}, indent=2) + "\n"
)
print([(v["profile"], v["variant"], round(v["task_peak"], 7)) for v in res])
