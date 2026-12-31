"""Confirmed C1-slot80 codec. No protocol-version autodetection or sequence wrap."""

import struct
from fractions import Fraction as F

SLOT_TICKS = 50000


def signed(value, bits):
    if type(value) is not int or not -(1 << (bits - 1)) <= value < (1 << (bits - 1)):
        raise ValueError("signed field out of range")


def quantize_angle(q):
    return round(F(q) / F(".001"))


def quantize_velocity(v, noise=0):
    if abs(F(noise)) > F(".001"):
        raise ValueError("velocity noise exceeds contract")
    return round((F(v) + F(noise)) / F(".0025"))


class Encoder:
    def __init__(self):
        self.last_generation = None
        self.next_sequence = 0

    def emit(self, generation_tick, angle_code, velocity_code=None):
        if type(generation_tick) is not int or generation_tick < 0 or generation_tick % SLOT_TICKS:
            raise ValueError("not on original source grid")
        signed(angle_code, 32)
        if self.next_sequence > 65535:
            raise ValueError("sequence wrap not authorized")
        if self.last_generation is None:
            if generation_tick != 0:
                raise ValueError("initial generation must be zero")
            data = struct.pack(">iIH", angle_code, generation_tick, 0)
        else:
            k = (generation_tick - self.last_generation) // SLOT_TICKS
            if not 1 <= k <= 65535:
                raise ValueError("slot gap out of range")
            signed(velocity_code, 16)
            data = struct.pack(">iHhH", angle_code, k, velocity_code, self.next_sequence)
        self.last_generation = generation_tick
        self.next_sequence += 1
        assert len(data) == 10
        return data


class Decoder:
    def __init__(self):
        self.generation = None
        self.sequence = None

    def receive(self, data, arrival_tick):
        if len(data) != 10:
            raise ValueError("invalid frame")
        try:
            arrival_tick = F(arrival_tick)
        except (TypeError, ValueError, OverflowError):
            raise ValueError("invalid clock")
        if self.generation is None:
            q, g, s = struct.unpack(">iIH", data)
            v = None
            k = None
            if g != 0 or s != 0:
                raise ValueError("initialization required")
        else:
            q, k, v, s = struct.unpack(">iHhH", data)
            if not 1 <= k <= 65535:
                raise ValueError("invalid slot count")
            if self.sequence == 65535 or s != self.sequence + 1:
                raise ValueError("bad sequence or unauthorized wrap")
            g = self.generation + k * SLOT_TICKS
        if not 10000 <= arrival_tick - g <= 12000:
            raise ValueError("delay outside contract")
        self.generation = g
        self.sequence = s
        return dict(generation_tick=g, angle_code=q, velocity_code=v, sequence=s, slot_gap=k)
