"""Uniform index bound for short pairs of mixed-power prefixes on the GFN grid."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from math import ceil, gcd, isqrt, log2
from time import process_time

from gmpy2 import gcd as mp_gcd, jacobi, mpq, mpz, powmod

from gfn_prefix_period_cf import center
from gfn_transcript_order import has_order
from structure import primes_through


LOW = 166096403
HIGH = 166596420
BITS = 2940
ONE = mpz(1)


def certificate(residue, modulus, limit):
    """Seek an approximation to residue/modulus from a short binary prefix."""
    cap = limit << 40
    places = 2 * cap.bit_length() + 8
    top = (residue << places) // modulus
    approx = mpq(top, ONE << places).limit_denominator(int(cap))
    return approx.numerator, approx.denominator


def verifies(residue, modulus, limit, radius, numerator, denominator):
    error = abs(residue * denominator - modulus * numerator)
    return (denominator >= limit and mp_gcd(numerator, denominator) == 1
            and error * limit + denominator * radius < modulus)


def strip(primes, width):
    bands = (HIGH - LOW + width - 1) // width
    right = LOW + width * (bands - 1) - 456
    assert right + 456 < HIGH <= right + 456 + width
    limit = ONE << BITS
    radius = limit << width
    target = width + 2 * BITS + 96
    checked = 0
    minimum = target
    worst = -target
    digest = sha256()
    for prime in primes:
        modulus = mpz(prime)**ceil(target / log2(prime))
        assert target < modulus.bit_length() <= target + 11
        residue = powmod(2, -right, modulus)
        assert powmod(2, right, modulus) * residue % modulus == 1
        for band in reversed(range(bands)):
            p, s = certificate(residue, modulus, limit)
            assert verifies(residue, modulus, limit, radius, p, s), (prime, band)
            minimum = min(minimum, s.bit_length())
            error = abs(s * residue - p * modulus)
            worst = max(worst, (error * limit + s * radius).bit_length() - modulus.bit_length())
            digest.update(int(s).to_bytes(384, "big"))
            checked += 1
            if band:
                residue = (residue << width) % modulus
        assert powmod(2, LOW - 456, modulus) * residue % modulus == 1
    assert checked == bands * len(primes)
    print("Width, bands, primes, checked, shortest denominator bits, worst relative bits, SHA256",
          width, bands, len(primes), checked, minimum, worst, digest.hexdigest())


def pilot():
    for width in (16384, 32768, 65536, 131072):
        start = process_time()
        strip([5, 101, 839, 2017], width)
        print("Pilot CPU", process_time() - start)


def small_rectangles():
    counts = Counter()
    for modulus in range(13, 200, 2):
        for residue in range(1, modulus):
            if gcd(modulus, residue) != 1:
                continue
            for limit, radius in ((3, 4), (4, 7), (6, 3)):
                hit = any(min(residue * a % modulus, -residue * a % modulus) < radius
                          for a in range(1, limit))
                # Test bounded rational witnesses even when there are actual hits.
                approx = mpq(residue, modulus).limit_denominator(2 * limit)
                p, s = approx.numerator, approx.denominator
                valid = verifies(residue, modulus, limit, radius, p, s)
                assert not (valid and hit)
                counts["cases"] += 1
                counts["hits"] += hit
                counts["certified"] += valid
                if valid:
                    assert not verifies(residue, modulus, limit, radius, p * 2, s * 2)
    assert counts["hits"] and counts["certified"]
    print("Rectangles", dict(counts))


def periods():
    counts = Counter()
    example = {}
    for h in range(3, 4096, 2):
        digits = bin(h)[2:]
        length = len(digits)
        for x in range(1, length - 1):
            j = length - x
            for gap in range(1, min(6, j - 1) + 1):
                e = (h >> (j - gap)) - (h >> j)
                tau = (e & -e).bit_length() - 1
                g = gcd(e, h)
                r = e // (g << tau)
                diff = ((1 << gap) - 1) * h - (e << j)
                assert diff % 2 and diff % g == 0 and abs(diff) < (1 << j)
                tail = diff // g
                assert (r << (j + tau)) + tail == ((1 << gap) - 1) * (h // g)
                assert g * g * r * abs(tail) << tau < 1 << (length + gap)
                padded = "0" * (gap + 1) + digits
                start = x + gap + 1 - tau
                assert start > 0
                assert padded[start:start + tau] == padded[start + gap:start + gap + tau]
                assert padded[start - 1] != padded[start + gap - 1]
                counts["pairs"] += 1
                if tau >= 3 and g >= 5:
                    counts["periodic large gcd"] += 1
                    example.setdefault(tail > 0, (h, x, gap, e, tau, g, r, tail))
    assert len(example) == 2
    print("Periodic controls", dict(counts), example)


def field(level, core, q):
    n = (2 * core)**level
    p = n + 1
    assert all(p % a for a in range(2, isqrt(p) + 1))
    assert has_order(3, n, p, (2, q))
    m = 2 * q
    size = n // m
    h = core**level // q
    seq = [h >> j for j in reversed(range(1, h.bit_length()))]
    counts = Counter()
    for x, left in enumerate(seq):
        for right in seq[x + 1:]:
            e = right - left
            index = m * gcd(e, size)
            y = pow(3, e, p)
            step = pow(3, index, p)
            cells = Counter()
            for _ in range(n // index):
                minus, plus = jacobi(y - 1, p), jacobi(y + 1, p)
                cells[minus, plus] += 1
                y = y * step % p
            assert y == pow(3, e, p) and all(a * b != 0 for a, b in cells)
            if 32 * index < isqrt(n):
                assert len(cells) == 4
                counts["inside"] += 1
            counts["all four"] += len(cells) == 4
            counts["pairs"] += 1
    print("Field", p, dict(counts))


def anchored_fibers():
    """Check the conditional second moment in a small field for three signs."""
    p, step = 470597, 14
    size = (p - 1) // step
    roots = [pow(3, 1 + step * i, p) for i in range(size)]
    patterns = [tuple(jacobi(pow(x, j, p) - 1, p) for j in range(1, 4))
                for x in roots]
    literal = patterns[0]
    for exponent in (1, 7, 49):
        g = gcd(exponent, size)
        distinct = size // g
        seen = set()
        for x, pattern in zip(roots, patterns, strict=True):
            if pattern == literal:
                y = pow(x, exponent, p)
                seen.add((jacobi(y - 1, p), jacobi(y + 1, p)))
        for mask in range(1, 8):
            signs = []
            for pattern in patterns:
                a = 1
                for bit, value in enumerate(pattern):
                    if mask >> bit & 1:
                        a *= value
                signs.append(a)
            squares = sum(sum(signs[i::distinct])**2 for i in range(distinct))
            correlations = sum(sum(a * b for a, b in zip(signs, signs[k:] + signs[:k],
                                                          strict=True))
                               for k in range(0, size, distinct))
            assert squares == correlations
        print("Fiber, moments, conditional cells", g, 7, len(seen))
        if exponent == 1:
            assert len(seen) == 1


def controls():
    assert center(16 * 52097788600, 22) >= LOW
    assert center(16 * 56583591575, 22) < HIGH
    small_rectangles()
    periods()
    field(2, 73, 73)
    field(2, 343, 7)
    anchored_fibers()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = ArgumentParser()
    parser.add_argument("--pilot", action="store_true")
    parser.add_argument("--width", type=int, choices=(16384, 32768, 65536, 131072))
    args = parser.parse_args()
    if args.pilot:
        pilot()
    elif args.width:
        strip([int(q) for q in primes_through(2017) if q >= 5], args.width)
    else:
        controls()
