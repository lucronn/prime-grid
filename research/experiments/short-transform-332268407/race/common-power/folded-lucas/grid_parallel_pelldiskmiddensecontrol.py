"""Cross-check the 27-byte tail on the full 2^27 grid at q=4."""

from hashlib import sha256
from math import isqrt
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np

from grid_scalar_double import compile_native

R = 0x1CE66D7D283A28F0F803658E48FD96EA27250CBD74DB780D65C880D
TAIL = 27


def control(exe, bits):
    data = run(
        ["rtk", "proxy", exe, str(bits), f"{R:x}"], check=True, capture_output=True
    )
    print(data.stderr.decode().strip())
    assert len(data.stdout) == (1 << (bits - 3)) + TAIL
    return data.stdout[:-TAIL], int.from_bytes(data.stdout[-TAIL:], "little")


def literal(n):
    count = 0
    for y in range(1, isqrt(n // 12) + 1, 2):
        x2, rem = divmod(n - 12 * y * y, 5)
        if not rem and x2 % 2 and isqrt(x2) ** 2 == x2:
            count += 1
    return count & 1


def reduced(exe):
    bits = 12
    mask, tail = control(exe, bits)
    width = 1 << bits
    dividend = sum(literal(17 + 480 * j) << j for j in range(width))
    assert int.from_bytes(mask, "little") == dividend
    quotient = 0
    for j in range(width):
        if dividend & 1:
            quotient |= 1 << j
            dividend ^= R
        dividend >>= 1
    assert quotient >> (width - 8 * TAIL) == tail
    print("Literal pairs and bitwise division checked", width)


def replay():
    assert R.bit_length() == 217 and R & 1
    with TemporaryDirectory() as folder:
        exe = compile_native(folder, "grid_parallel_pelldiskmiddensecontrol")
        reduced(exe)
        mask, tail = control(exe, 27)
    start = process_time()
    count = int(np.bitwise_count(np.frombuffer(mask, dtype=np.uint8)).sum())
    digest = sha256(mask).hexdigest()
    print("Full marks", count)
    print("Low-bit-first mask SHA-256", digest)
    print(f"V = 0x{tail:054x}")
    print("Python count and digest CPU seconds", process_time() - start)
    assert count == 22_569_904
    assert digest == "ecbcf77cfa230c533ea3ea8676b1e254cff44dac37d3fce456989054716a12d8"
    assert tail == 0xD1947BE118B490D1B90F8BB9355DA738C15729501D377747DB8359
    return count, digest, tail


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    replay()
