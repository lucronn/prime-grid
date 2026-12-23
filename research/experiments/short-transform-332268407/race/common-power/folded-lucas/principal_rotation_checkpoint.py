"""Exclude short shifted ratios from checked base-3 states without computing another step."""

from hashlib import sha256
from json import loads
from math import gcd
from pathlib import Path

from gmpy2 import mpz


P = 332_268_407
ROOT = Path(__file__).resolve().parents[3] / "idle-stream"


def window(data, p, start, length):
    """Read a circular substring of the p-bit big-endian integer, ignoring high padding."""
    first = min(length, p - start)
    left = 8 * len(data) - p + start
    end = left + first
    part = int.from_bytes(data[left // 8:(end + 7) // 8], "big")
    part = (part >> (-end % 8)) & ((1 << first) - 1)
    if first == length:
        return part
    return (part << (length - first)) | window(data, p, 0, length - first)


def certificate(prefix, w, length, margin):
    """Find a sufficiently close higher-denominator rational, then check by determinant."""
    m = mpz(1) << length
    upper = mpz(1) << w
    previous, remainder = m, mpz(prefix)
    before, b = 0, 1
    while abs(b).bit_length() <= w + 8:
        if not remainder:
            return False
        q, rest = divmod(previous, remainder)
        previous, remainder = remainder, rest
        before, b = b, before - q * b

    # Recheck everything from integers. This needs no optimality of the convergent.
    a, leftover = divmod(b * prefix - remainder, m)
    assert not leftover
    assert gcd(a, b) == 1 and abs(b) > upper
    error = abs(b * prefix - a * m)
    allowance = upper + (mpz(1) << (length - w - margin))
    return upper * error + abs(b) * allowance < m


def verify_windows(data, p, w, stride, margin):
    length = 2 * w + 64
    assert length <= p
    positions = range(0, p, stride)
    misses = []
    for start in positions:
        prefix = window(data, p, start, length)
        if not certificate(prefix, w, length, margin):
            misses.append(start)
    return len(positions), misses


def controls():
    # Enumerate all rotations and small multipliers, including the wraparound.
    p, w, stride, margin = 127, 4, 9, 24
    modulus = (1 << p) - 1
    floor = 1 << (p - stride - w - margin)
    trials = [int.from_bytes(sha256(bytes([i])).digest(), "big") % modulus for i in range(40)]
    for sign in (-1, 1):
        for numerator in (1, floor - 1):
            for denominator in (1, 3, 15):
                for rotation in (0, 1, 8, 17, p - 1):
                    trials.append((sign * numerator << rotation) * pow(denominator, -1, modulus) % modulus)
    passed = 0
    for x in trials:
        data = x.to_bytes((p + 7) // 8, "big")
        for start in range(p):
            prefix = window(data, p, start, 2 * w + 64)
            assert prefix == ((x << start) % modulus << (2 * w + 64)) // modulus
        _, missed = verify_windows(data, p, w, stride, margin)
        smallest = min(min(y, modulus - y)
                       for v in range(1, 2**w + 1) for start in range(p)
                       for y in [(v * x << start) % modulus])
        if not missed:
            assert smallest >= floor
            passed += 1
        if smallest < floor:
            assert missed
    assert passed == 40
    print("Controls", len(trials), "certified", passed, "planted short forms", len(trials) - passed)


def check(step):
    record = loads((ROOT / f"checked-{step:09d}.json").read_text())
    data = (ROOT / f"segment-{step}.bin").read_bytes()
    assert len(data) == (P + 7) // 8 and data[0] < 128
    digest = sha256(data).hexdigest()
    assert digest == record["hashes"]["x"] and record["step"] == step
    report = loads((ROOT.parent / "race/cuda-tune/report.json").read_text())
    for trial in report["trials"]:
        assert trial["hashes"][str(step)]["x"] == digest
    w, stride, margin = 4096, 1 << 18, 48
    count, misses = verify_windows(data, P, w, stride, margin)
    print("Step", step, "sha256", digest, "windows", count, "uncertified", len(misses))
    assert not misses
    bound = P - stride - w - margin + 1
    print("Minimum numerator bits", bound, "fraction of p", bound / P)


if __name__ == "__main__":
    controls()
    check(17527)
    check(19575)
