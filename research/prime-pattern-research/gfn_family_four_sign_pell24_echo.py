"""Reproduce the first two reductions shown on the Pell page.

Run with Python 3.12, gmpy2, python-flint and numpy, from the directory
containing the page and the original interval check. --emit prints the
two display records instead of comparing them to the embedded records.
"""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import re
from time import process_time

from flint import arb, ctx
from gmpy2 import mpz
import numpy as np

from gfn_family_four_sign_pell24_wrap import L, M, floor, replay, signed_values


CASES = (
    (96010, 938000, 22000, 0, 264583558, 865465),
    (188806, 134000, 663000, 2, 255073028, 20644),
)
WINDOW = 256
BIN = 65536


def candidate(x, y, sign, block):
    # Compute the radical coefficient after removing the decimal scale.
    assert x % 1000 == y % 1000 == 0
    a, b = mpz(x//1000), mpz(y//1000)
    trace, norm = 2*a, a*a-2*b*b
    for _ in range(22):
        b *= trace
        trace, norm = trace*trace-2*norm, norm*norm
    norm *= block*block
    radical = 2*b*block
    p = (norm-sign*radical)**2+(radical+sign)**2
    # Check expansion using the underlying quadratic ring, prior to taking norm.
    for q in (1000000007, 1000000009, 2147483647):
        u, v = x, y
        for _ in range(22):
            u, v = (u*u+2*v*v) % q, 2*u*v % q
        real = u*u+2*v*v+2*sign*v+1
        side = 2*u*v+sign*u
        assert p % q == (real*real-2*side*side) % q
    assert p % block == 1
    return p


def divide(power, p, block):
    quotient, residue = divmod(power, p)
    assert 0 <= residue < p and quotient*p+residue == power
    suffix = residue % block
    assert (power-quotient) % block == suffix
    return quotient, residue, suffix.digits().zfill(L)


def reductions(x, y, sign, exponent, bits, block):
    p = candidate(x, y, sign, block)
    whole = (p-1)//2
    assert whole.bit_length() == bits
    assert whole >> (bits-exponent.bit_length()-1) == 2*exponent+1
    assert mpz(3)**(exponent//2) < p
    quotient, residue, first = divide(mpz(3)**exponent, p, block)
    assert quotient > 0
    _, _, second = divide(3*(residue*residue), p, block)
    return quotient, first, second


def analyze(group, step, left, right):
    assert len(left) == len(right) == L
    equal = np.frombuffer(left.encode(), 'u1') == np.frombuffer(right.encode(), 'u1')
    counts = equal.reshape(-1, BIN).sum(axis=1).tolist()
    matches = sum(counts)
    assert matches == sum(a == b for a, b in zip(left, right, strict=True))
    prefix = int(np.argmax(~equal))
    streak = max(re.finditer(b"\x01+", equal.tobytes()), key=lambda m: m.end()-m.start())
    start, stop = streak.span()
    assert left[:prefix] == right[:prefix] and left[prefix] != right[prefix]
    assert left[start:stop] == right[start:stop]
    assert not start or left[start-1] != right[start-1]
    assert stop == L or left[stop] != right[stop]
    print(group, step, "matches, different, prefix, longest, starts at (one-based)",
          matches, L-matches, prefix, stop-start, start+1, flush=True)
    print("Suffix hashes", sha256(left.encode()).hexdigest(), sha256(right.encode()).hexdigest())
    return dict(matches=matches, prefix=prefix, longest=stop-start, start=start, bins=counts)


def example(group, x, y, shift, exponent, minimum):
    u, v = x, y
    for _ in range(shift):
        u, v = u+2*v, u+v
    expected = replay(x, y, shift, u, v)
    assert expected.exponent == exponent and expected.prefix_bits == exponent.bit_length()
    block = mpz(10)**L
    minus, first_minus, second_minus = reductions(u, v, -1, exponent, expected.bits, block)
    plus, first_plus, second_plus = reductions(u, v, 1, exponent, expected.bits, block)
    gap = plus-minus
    assert 0 < gap < block
    assert (mpz(first_minus, 10)-mpz(first_plus, 10)) % block == gap
    with ctx.workprec(4*expected.decimal_log_floor+256):
        a, b, distance = signed_values(x, y, shift)
        bound = floor(arb(3)**exponent*distance/(a*b))
    assert gap in (bound, bound+1)
    print(group, "gap from floor, last 12", int(gap)-bound, gap % 10**12, flush=True)
    first = analyze(group, 1, first_minus, first_plus)
    second = analyze(group, 2, second_minus, second_plus)
    assert L-first["matches"] >= minimum
    offsets = [L-WINDOW, first["prefix"]-WINDOW//2, second["start"]-WINDOW//2]
    for result, a, b in ((first, first_minus, first_plus), (second, second_minus, second_plus)):
        result["samples"] = []
        for offset in offsets:
            assert 0 <= offset <= L-WINDOW
            result["samples"].append([a[offset:offset+WINDOW], b[offset:offset+WINDOW]])
    return dict(group=group, offsets=offsets, last=int(gap % 10), steps=[first, second])


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    start = process_time()
    records = [example(*case) for case in CASES]
    if args.emit:
        print("const exactReductions = " + json.dumps(records, separators=(",", ":")) + ";")
    else:
        page = Path(__file__).with_name("gfn_family_four_sign_pell24.html").read_text()
        assert json.loads(page.split("const exactReductions = ", 1)[1].split(";", 1)[0]) == records
        print("Both displayed pairs match the exact reductions")
    print("CPU seconds", round(process_time()-start, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
