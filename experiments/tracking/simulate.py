"""Event-aligned numerical validation. Integer event ticks of 1/3 us.
The leader propagates between innovation switches. No look-ahead at selection.
The receiver has no access to source state, decision records, or generation log.
Runtime format for 'time8' and 'lead2' is the 80-bit slot codec.
"""

import heapq
import itertools
import json
import math
import time
from fractions import Fraction as F
from pathlib import Path

from wire_codec import Decoder, Encoder, quantize_angle, quantize_velocity

if not __debug__:
    raise RuntimeError
Q = 0.207
J = 0.00375
U = 3000000
SLOT = 150000


def ticks(s):
    return round(float(s) * U)


def sat(x, z):
    return min(z, max(-z, x))


def premise(c):
    y = 0.001 * c
    return max(
        0.0,
        min(
            1.0,
            ((math.sin(y) / y if y else 1.0) - 2 * math.sin(0.5))
            / (1 - 2 * math.sin(0.5)),
        ),
    )


# Exact constant-input propagation of the transformed leader (rounded in binary64).
def flow(x, t, w):
    z, b, c = x
    u = t * 0.5
    e = math.exp(-u)
    return (
        e * (z + t * (b + t * c / 2)) + 8 * w * (1 - e * (1 + u + u * u / 2)),
        e * (b + t * c) + 4 * w * (1 - e * (1 + u)),
        e * c + 2 * w * (1 - e),
    )


def predict(x, d):
    z, b, c = x
    return math.exp(-0.5 * d) * (z + d * (b + d * c / 2))


def choose(x, m, d, e):
    y = predict(x, d)
    k = min(m - 1, max(0, math.floor(y / (2 * e) + m / 2)))
    return k, y


# m, first grid, period, prediction horizon, halfwidth, payload bits, lookback
spec = {
    "time8": (8, 6.30, 5.85, 6.24, 0.00149, 0, 0),
    "lead2": (8, 6.30, 5.85, 6.24, 0.00149, 0, 0.002),
    "bits3": (8, 6.45, 6.10, 6.16, 0.00153, 3, 0),
    "bits4": (16, 6.45, 6.4, 6.46, 0.00071, 4, 0),
}


def nframes(method, H):
    m, s, p, d, e, a, lookback = spec[method]
    # Prediction age stays at 6.24 s. Only the final hold of time8 is extended.
    last = ticks(d) + (ticks(0.01) if method == "time8" else 0)
    return 2 + max(
        0, (ticks(H) - ticks(s - lookback) - last + ticks(p) - 1) // ticks(p)
    )


def sig(t):
    return max(0, min(1, t))


class Receiver:
    def __init__(self, method, emit):
        self.method = method
        self.dec = Decoder()
        self.emit = emit
        self.ref = (0, Q, Q, 0)
        self.reg = []
        self.activations = []

    def value(self, tt):
        t, y, n, d = self.ref
        if not d:
            return n, 0.0, 0.0, 0.0
        u = sig((tt - t) / (U * d))
        b = n - y
        return (
            y + b * u**3 * (10 + u * (-15 + 6 * u)),
            b * 30 * u * u * (1 - u) ** 2 / d,
            b * 60 * u * (1 - u) * (1 - 2 * u) / d**2,
            b * (60 + u * (-360 + 360 * u)) / d**3,
        )

    def arrive(self, now, raw):
        msg = self.dec.receive(raw, F(now, 3))
        g = msg["generation_tick"] * 3
        if g == 0 or self.method == "mask":
            return
        code = msg["angle_code"]
        if self.method == "fixed3":
            self.reg.append(code)
            z = (
                0.6 * (code - 207)
                if len(self.reg) == 1
                else 0.7 * (code - 207) - 0.2 * (self.reg[0] - 207)
            ) * 0.001
            self.emit(g + 36000, 5, "bridge", (Q + z, 0.6))
            return
        m, s, p, d, e, a, lead = spec[self.method]
        j = (g - ticks(s)) // ticks(p)
        grid = ticks(s) + j * ticks(p)
        if a:
            assert g == grid
            code, k = divmod(code, 2**a)
        else:
            k = (g - grid) // SLOT
            assert 0 <= k < m
        start = grid - ticks(lead)
        self.emit(
            grid + (0 if a else (m - 1) * SLOT) + 36000,
            5,
            "bridge",
            (code * 0.001, 0.4),
        )
        self.emit(start + ticks(1.9), 5, "bridge", (Q + (2 * k + 1 - m) * e, 0.4))

    def bridge(self, t, data):
        n, d = data
        y = self.value(t)[0]
        self.ref = (t, y, n, d)
        self.activations.append([t, y, n, d])
        self.emit(t + ticks(d), 6, "hold", n)

    def hold(self, t, n):
        self.ref = (t, n, n, 0)


def simulate(
    method,
    H,
    switches,
    tag,
    mesh=0.002,
    ic=(0,) * 6,
    delay="max",
    noise="alt",
    gmask=None,
    receiver=Receiver,
    *,
    feedback=True,
    diagnostics=None,
):
    end = ticks(H)
    step = ticks(mesh)
    queue = []
    serial = 0

    def emit(t, p, k, v=None):
        nonlocal serial
        if t <= end:
            heapq.heappush(queue, (t, p, serial, k, v))
            serial += 1

    tx = Encoder()
    rx = receiver(method, emit)
    for t in range(0, end + 1, SLOT):
        emit(t, 1, "grid")
    changes = [[ticks(t), float(w)] for t, w in switches if ticks(t) <= end]
    assert all(abs(w) <= J for t, w in changes) and changes == sorted(
        changes, key=lambda x: x[0]
    )
    for t, w in changes:
        emit(t, 0, "innovation", w)
    emit(0, 3, "send", 0)
    emit(end, 8, "end")
    if method in spec:
        m, s, p, d, e, a, lookback = spec[method]
        for j in range(nframes(method, H) - 1):
            emit(ticks(s - lookback) + j * ticks(p), 2, "decide", j)
    elif method == "mask":
        emit(ticks(gmask), 3, "send", 0)
    elif method == "fixed3":
        for t in (6.25, 10):
            emit(ticks(t), 3, "send", 0)
    else:
        raise ValueError
    x = (0.0, 0.0, 0.0)
    w = 0.0
    origin = 0

    def leader(t):
        return flow(x, (t - origin) / U, w)

    def joint_init(i):
        q = Q + 0.002 * ic[i]
        v = 0.005 * ic[i + 1]
        return (q, v, 19.62 * math.sin(q) + 0.4 * v + 0.01 * ic[i + 2])

    y = joint_init(0) + joint_init(3)
    gains = (0, 0)
    peak = [0.0] * 7
    now = 0

    def rhs(t, y):
        q, v, u, b, vv, uu = y
        z, c, f = leader(t)
        r = Q + z
        dr = c - 0.5 * z
        acc = f - c + 0.25 * z
        Y, D, E, F3 = rx.value(t)
        if diagnostics is not None:
            diagnostics["ideal_stage"] = max(
                diagnostics.get("ideal_stage", 0.0), abs(Y - r), abs(Y - q)
            )
        n, h = gains
        a1 = (
            acc
            + 19.62 * math.sin(r)
            + 0.4 * dr
            - (16 + 4 * n) * (q - r)
            - (6 + 0.4 * n) * (v - dr)
        )
        a2 = (
            E
            + 19.62 * math.sin(Y)
            + 0.4 * D
            + 0.05 * (F3 + 19.62 * math.cos(Y) * D + 0.4 * E)
        )
        if feedback:
            a2 = a2 - (16 + 4 * h) * (b - Y) - (6 + 0.4 * h) * (vv - D)
        s1 = (sat(a1, 12.0) - u) * 20
        s2 = (sat(a2, 12.0) - uu) * 20
        for i, z1 in enumerate(
            (
                abs(b - r),
                abs(b - q),
                abs(q - r),
                max(abs(q), abs(b)),
                max(abs(u), abs(uu)),
                max(abs(a1), abs(a2)),
                max(abs(s1), abs(s2)),
            )
        ):
            if z1 > peak[i]:
                peak[i] = z1
        return (
            v,
            u - 19.62 * math.sin(q) - 0.4 * v,
            sat(s1, 48.0),
            vv,
            uu - 19.62 * math.sin(b) - 0.4 * vv,
            sat(s2, 48.0),
        )

    packets = []
    decisions = []
    sample_count = 0
    while queue:
        at, pri, _, typ, item = heapq.heappop(queue)
        assert at >= now
        while now < at:
            h = min(step, at - now)
            dt = h / U
            a1 = rhs(now, y)
            a2 = rhs(now + h / 2, [v + 0.5 * dt * q for v, q in zip(y, a1)])
            a3 = rhs(now + h / 2, [v + 0.5 * dt * q for v, q in zip(y, a2)])
            a4 = rhs(now + h, [v + dt * q for v, q in zip(y, a3)])
            y = tuple(
                v + dt * (a0 + 2 * b0 + 2 * c0 + d0) / 6
                for v, a0, b0, c0, d0 in zip(y, a1, a2, a3, a4)
            )
            now += h
            if diagnostics is not None:
                r_after = Q + leader(now)[0]
                target = rx.value(now)[0]
                for key, angle in (("accepted", y[3]), ("ideal_accepted", target)):
                    diagnostics[key] = max(
                        diagnostics.get(key, 0.0),
                        abs(angle - r_after),
                        abs(angle - y[0]),
                    )
        if typ == "innovation":
            x = leader(now)
            origin = now
            w = item
        elif typ == "grid":
            ca, cb = quantize_angle(y[0]), quantize_angle(y[3])
            gains = premise(ca), premise(cb)
            sample_count += 1
        elif typ == "decide":
            snap = leader(now)
            before = time.perf_counter_ns()
            idx, forecast = choose(snap, m, d, e)
            ns = time.perf_counter_ns() - before
            gen = now + ticks(lookback) + (0 if a else idx * SLOT)
            emit(gen, 3, "send", idx if a else 0)
            decisions.append([now, forecast, idx, gen, ns])
        elif typ == "send":
            assert now % SLOT == 0 and now < end
            er = {"alt": 1 if (now // SLOT) % 2 == 0 else -1, "+": 1, "-": -1, "0": 0}[
                noise
            ]
            code = ca * (2**a) + item if now > 0 and method in spec and a else ca
            vel = quantize_velocity(y[1], F(er, 1000)) if now else None
            raw = tx.emit(now // 3, code, vel)
            lag = {
                "min": 30000,
                "max": 36000,
                "fraction": 34000,
                "sweep": 30000 + 1000 * ((now // SLOT) % 7),
            }[delay]
            emit(now + lag, 4, "arrive", raw)
            packets.append([now, now + lag, raw.hex(), y[0], y[1], er])
        elif typ == "arrive":
            rx.arrive(now, item)
        elif typ == "bridge":
            rx.bridge(now, item)
        elif typ == "hold":
            rx.hold(now, item)
    assert max(peak[3:4]) < 0.5 and max(peak[4:6]) < 12 and peak[6] < 48
    if method != "mask" and receiver == Receiver:
        assert max(peak[0:2]) < 0.02
    return dict(
        tag=tag,
        method=method,
        H=H,
        mesh=mesh,
        ic=ic,
        delay=delay,
        noise=noise,
        packets=packets,
        choices=decisions,
        switches=changes,
        bridges=rx.activations,
        grid=sample_count,
        peaks=peak,
        final=y,
        final_leader=Q + leader(end)[0],
    )


def main():
    rec = []

    def add(*args, **kw):
        rec.append(simulate(*args, **kw))

    # Under opposite innovations each pair has the same received bytes, different admissible noise.
    for j in range(107, 138):
        for sign in [-1, 1]:
            t = j / 20 - 5.35
            add(
                "mask",
                12.18,
                [(t, sign * J), (t + 1.04, -sign * J), (t + 2.94, sign * J)],
                "long_mask_" + str(j),
                noise="-" if sign > 0 else "+",
                gmask=j / 20,
            )
    for sign in [-1, 1]:
        add(
            "mask",
            9.16,
            [(0, sign * J), (0.42, -sign * J), (1.605, sign * J)],
            "short_mask",
            noise="-" if sign > 0 else "+",
            gmask=3.8,
        )
    print("masks", len(rec), flush=True)
    for i, ic in enumerate(itertools.product((-1, 1), repeat=6)):
        add(
            "time8",
            12.54,
            [(0, J if i % 2 else -J)],
            "corner",
            ic=ic,
            delay=["min", "max", "fraction", "sweep"][i // 2 % 4],
            noise=["-", "+"][i // 8 % 2],
        )
    # Deliberate coverage of all eight bins. Also change future immediately after snapshot.
    for i, target in enumerate(
        [-0.01043, -0.00745, -0.00447, -0.00149, 0.00149, 0.00447, 0.00745, 0.01043]
    ):
        cap = predict(flow((0, 0, 0), 6.3, J), 6.24)
        for sign in [-1, 1]:
            add(
                "time8",
                12.54,
                [(0, min(1.0, max(-1.0, target / cap)) * J), (6.3, sign * J)],
                "prefix_" + str(i),
            )
    for H in (12.18, 12.4, 12.54, 18, 23, 30, 100):
        for name, changes in [
            ("plus", [(0, J)]),
            ("minus", [(0, -J)]),
            ("zero", [(0, 0)]),
            ("flip", [(i * 5.833, (-1) ** i * J) for i in range(int(H / 5.833) + 1)]),
            (
                "stressed",
                [(0, 1e-8), (6.3, J), (12, -J), (21, J), (39, -J), (57, J), (87, -J)],
            ),
        ]:
            for method in ("time8", "lead2", "bits3", "bits4", "fixed3"):
                if method == "fixed3" and H > 13.7:
                    continue
                add(
                    method, H, changes, name, delay="sweep" if name == "flip" else "max"
                )
        print("horizon", H, "runs", len(rec), flush=True)
    for method in ("time8", "lead2", "bits3", "bits4", "fixed3"):
        for m in [0.002, 0.001, 0.0005]:
            add(
                method,
                12.4 if method == "fixed3" else 30,
                [(0, -J), (2.94, J), (6.19, -J), (10.33, J), (22.765, -J)],
                "mesh",
                mesh=m,
                ic=(1, 1, -1, -1, -1, 1),
                delay="fraction",
            )
    Path("results/replays.json").write_text(
        json.dumps(rec, separators=(",", ":")) + "\n"
    )
    print("Replays completed", len(rec))


if __name__ == "__main__":
    main()
