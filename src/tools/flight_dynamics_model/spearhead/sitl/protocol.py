"""Pinned ArduPilot JSON servo packet format (little endian, 16 or 32 PWM)."""

from dataclasses import dataclass
import json
import struct


@dataclass(frozen=True)
class ServoFrame:
    rate: int
    count: int
    pwm: tuple[int, ...]

    @classmethod
    def decode(cls, packet: bytes):
        layout = _SERVO_LAYOUTS.get(len(packet))
        if layout is None:
            raise ValueError("Servo packet must contain 40 or 72 bytes")
        expected_magic, unpack = layout
        magic, rate, count, *pwm = unpack(packet)
        if magic != expected_magic or not 1 <= rate <= 2000:
            raise ValueError("Invalid servo magic or frame rate")
        for value in pwm:
            if value != 0 and not 800 <= value <= 2200:
                raise ValueError("PWM outside supported range")
        return cls(rate, count, tuple(pwm))


# Packet length -> (magic, precompiled unpacker) for 16 and 32 channels.
_SERVO_LAYOUTS = {40: (18458, struct.Struct("<HHI16H").unpack), 72: (29569, struct.Struct("<HHI32H").unpack)}


def encode_sensor(sensor: dict) -> bytes:
    # allow_nan=False also checks nested arrays: firmware must never receive NaN.
    return ("\n" + json.dumps(sensor, allow_nan=False, separators=(",", ":")) + "\n").encode()
