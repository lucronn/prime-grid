"""Check the F29 GCD certificate with FLINT, using ordinary modular reduction.

nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B confirm_difference.py
"""
from hashlib import sha256
import json
from time import monotonic

from flint import fmpz

from difference import CERT, ROWS, WORD
from endpoints import FACTOR, HERE, WIDTH, check, path


def confirm():
    start = monotonic()
    saved = json.loads(ROWS.read_bytes())
    row = saved["result"]
    check(row["n"] == 29 and row["cut"] == 32, "unexpected exponent")
    check(sha256((HERE/"stage.cpp").read_bytes()).hexdigest() == saved["source"], "source changed")
    archive = json.loads((HERE/"endpoints.json").read_bytes())["29"]
    raw = path(29).read_bytes()
    check(len(raw) == WIDTH and sha256(raw).hexdigest() == archive["sha256"] == row["endpoint"],
          "different archived power")
    a = fmpz(int.from_bytes(raw, "little"))
    del raw
    cert = CERT.read_bytes()
    check(sha256(cert).hexdigest() == row["certificate"], "certificate digest mismatch")
    coefficient = fmpz(int.from_bytes(cert[:WIDTH+1], "little"))
    divisor = fmpz(int.from_bytes(cert[WIDTH+1:], "little"))
    del cert
    t = 1 << 29
    parent = (fmpz(1) << t)+1
    check(0 < a < parent and 0 < coefficient < parent and 0 < divisor < parent, "bad range")
    check(parent % FACTOR == 0 and int(a % FACTOR) == pow(3, pow(2, t, FACTOR-1), FACTOR),
          "F29 projections")
    b = fmpz(3) ** (1<<28)
    check(b < parent, "first reduction too early")
    for _ in range(4):
        b = b*b % parent
    check(int(b % FACTOR) == pow(3, 1<<32, FACTOR), "short-power projection")
    check(int(b % WORD) == int(row["low_B"], 16) and b.bit_length() == row["bits_B"],
          "different short power")
    # If d divides both inputs and a linear combination equals d, then d is the GCD.
    check(parent % divisor == 0 and (a-b) % divisor == 0, "common divisor")
    check((a-b)*coefficient % parent == divisor, "Bezout identity failed")
    check(divisor.bit_length() == row["gcd_bits"] and int(divisor % WORD) == row["gcd_low"],
          "wrong reported divisor")
    print("verified", divisor.bit_length(), int(divisor % WORD), "short mod q", int(b % FACTOR),
          "elapsed", round(monotonic()-start, 3))


if __name__ == "__main__":
    confirm()
