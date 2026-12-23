"""Recover signed modular roots from low quotient bits on Riesel inputs."""

from fractions import Fraction
from itertools import islice
import json
from math import isqrt
from pathlib import Path
from random import Random
from runpy import run_path
import sys

from flint import fmpz


HERE = Path(__file__).resolve().parent
lattice_points = run_path(str(HERE.parent / "folded-lattice/check.py"))["lattice_points"]


def odd_lift(value, bits):
    """Choose the unique x = 1 mod 4 below 2**(bits-1) with this square."""
    assert bits >= 3 and value % 8 == 1
    x, precision = 1, 3
    while precision < bits:
        extra = min(precision - 2, bits - precision)
        modulus = 1 << extra
        error = ((value - x * x) >> precision) % modulus
        adjustment = error * pow(x, -1, modulus) % modulus
        x += adjustment << (precision - 1)
        precision += extra
    return x


def slices(x, residue, signed, width, high, bits):
    """Approximate A/n and B/n from bounded windows without forming x squared."""
    guard = bits + 4
    b = high.bit_length()
    assert width >= guard + b and guard >= b
    top_x = x >> (width - guard)
    top_p = residue >> (width - guard - b)
    top_s = signed >> (2 * width - guard)
    first = 2 * top_x
    second = top_x**2 - (top_s << guard) - ((high * top_p) << (guard - b))
    slope = (first + 8) >> 4
    offset = (second + (1 << (guard + 3))) >> (guard + 4)
    return slope, offset


def strip(high, slope, offset, bits):
    """Return zero, one or the first two compatible signed high parts."""
    radius = (1 << high.bit_length()) + 2
    points = lattice_points(-high, high - 1, 2 * radius, 1 << bits, slope, offset + radius)
    return [j for j, _ in islice(points, 2)]


def convergent(slope, scale, limit):
    """Find d <= limit with |d*slope - e*scale| <= scale/limit."""
    left, right = scale, slope % scale
    previous, coefficient = 0, 1
    while right * limit > scale:
        quotient, remainder = divmod(left, right)
        left, right = right, remainder
        previous, coefficient = coefficient, previous - quotient * coefficient
    d = abs(coefficient)
    e = (d * slope + scale // 2) // scale
    assert 1 <= d <= limit and abs(d * slope - e * scale) * limit <= scale
    return d, e


def quadratic(n, high, first, second, slope, bits):
    """All solutions reduce to one ordinary quadratic, including clustered strips."""
    bound = 1 << high.bit_length()
    limit = 16 * bound
    d, e = convergent(slope, 1 << bits, limit)
    linear = d * first - e * n
    constant = d * second % n
    if constant > n // 2:
        constant -= n
    assert 2 * (abs(linear) * bound + d * bound**2) < n
    if abs(linear) > 2 * d * bound**2:
        return [(-2 * constant + linear) // (2 * linear)]
    if abs(constant) > abs(linear) * bound + d * bound**2:
        return []
    discriminant = linear**2 - 4 * d * constant
    if discriminant < 0:
        return []
    root = isqrt(discriminant)
    if root**2 != discriminant:
        return []
    return [u // (2 * d) for u in sorted({-linear + root, -linear - root}) if u % (2 * d) == 0]


def decode(m, k, signed, residue, omitted, bits):
    """Return all odd roots with the specified quotient residue."""
    n = (k << m) - 1
    width = m - omitted - 1
    high = k << (omitted + 1)
    bound = 1 << high.bit_length()
    scale = 1 << bits
    assert 0 <= residue < (2 << width) and 0 <= omitted < m
    assert scale >= 512 * bound**2 and n > 128 * bound**3
    assert (abs(signed) >> (2 * width)) + 2 < n // (4 * scale)
    if (signed - residue) % 8 != 1:
        return [], 0
    x = odd_lift(signed - residue, width + 1)
    slope, offset = slices(x, residue, signed, width, high, bits)
    proposals = strip(high, slope, offset, bits)
    count = len(proposals)
    if not proposals:
        return [], 0
    carry = (x**2 - signed + residue) >> width
    first = 2 * high * x
    second = high * (carry - high * residue)
    assert abs(first * scale - slope * n) < n and abs(second * scale - offset * n) < n
    if count == 2:
        proposals = quadratic(n, high, first, second, slope, bits)
    result = []
    for j in proposals:
        r = abs(x + (j << width))
        if 0 < r < n and (j**2 + first * j + second) % n == 0:
            result.append(r)
    return sorted(result), count


def wheel(n, height, signed, residue, primes):
    """Filter a signed quotient interval by 64-way local square checks."""
    base = signed + n * residue
    step = n * height
    start = -(base // step)
    stop = (n**2 - 1 - base) // step + 1
    assert stop - start <= (n + height - 1) // height
    # This small control builds the periodic masks directly for each challenge.
    masks = []
    for prime in primes:
        squares = {i**2 % prime for i in range(prime)}
        word = sum(1 << i for i in range(prime + 63) if (base + step * i) % prime in squares)
        masks.append((prime, word))
    roots = []
    for block in range(start, stop, 64):
        active = (1 << min(64, stop - block)) - 1
        for prime, mask in masks:
            active &= mask >> (block % prime)
            if not active:
                break
        while active:
            index = (active & -active).bit_length() - 1
            value = base + step * (block + index)
            root = isqrt(value)
            if root * root == value and root % 2:
                roots.append(root)
            active &= active - 1
    return roots


def shared_controls():
    """Directly compare low quotients on two small coprime Riesel positions."""
    height = 64
    left, right = 3 * height - 1, 5 * height - 1
    period = left * right
    limit = 1 << 18
    assert period < limit < period * height // 2
    inverse = pow(left, -1, right)
    counts = []
    for sign in (1, -1):
        matches = 0
        for x in range(1, left, 2):
            for y in range(1, right, 2):
                first = x*x % left
                seed = first + left * ((sign*y*y - first) * inverse % right)
                hits = 0
                for value in range(seed, limit, period):
                    u = (x*x - value) // left
                    v = (y*y - sign*value) // right
                    equal = (u - v) % height == 0
                    assert equal == ((x*x - y*y - (1 - sign)*value) % height == 0)
                    if sign == 1:
                        assert equal == (x % 32 in (y % 32, -y % 32))
                    hits += int(equal)
                if sign == -1:
                    assert hits <= 1
                matches += hits
        counts.append(matches)
    return counts


def controls():
    lift_checks = 0
    for bits in range(3, 13):
        half = 1 << (bits - 1)
        for r in range(1, 2 * half, 2):
            x = odd_lift(r**2 % (2 * half), bits)
            assert 0 < x < half and x % 4 == 1 and r % half in (x, half - x)
            lift_checks += 1

    rng = Random(360866)
    sizes = ((640, 5), (752, 83), (1024, 1_073_741_825), (2048, 1_879_048_187))
    cases = [0, 0, 0]
    short_checks = 0
    for m, k in sizes:
        n = (k << m) - 1
        for omitted, bits in ((0, 128), (0, 192), (32, 192)):
            height = 1 << (m - omitted)
            for sign in (-1, 1):
                for r in (1, n - 2, *(rng.randrange(1, n, 2) for _ in range(3))):
                    seed = (sign * r**2) % n + n * rng.getrandbits(m + 185)
                    signed = sign * seed
                    correct = ((r**2 - signed) // n) % height
                    for residue in (correct, (correct + 8) % height):
                        roots, count = decode(m, k, signed, residue, omitted, bits)
                        cases[count] += 1
                        assert (r in roots) == (residue == correct)
                        assert all((v**2 - signed - n * residue) % (n * height) == 0 for v in roots)
                        if omitted == 0 and k < 100:
                            expected = wheel(n, height, signed, residue, (7, 11, 13, 17, 19, 23))
                            assert roots == expected
                            short_checks += 1
    assert all(cases)
    # A nonunit convergent denominator makes the centered linear term zero.
    # One of the two solutions of the scaled equation is extraneous.
    n = 100005
    first = n // 5
    second = -2 * first - 4
    candidates = quadratic(n, 5, first, second, (1 << 64) // 5, 64)
    assert candidates == [-2, 2]
    assert [j for j in candidates if (j*j + first*j + second) % n == 0] == [2]
    return dict(lift_checks=lift_checks, zero_one_multiple_strips=cases,
                height_bits=[m for m, _ in sizes], wheel_comparisons=short_checks,
                zero_linear_term_candidates=candidates, shared_sign_matches=shared_controls())


def bounds():
    m = json.loads((HERE / "sieve.json").read_bytes())["m"]
    assert m == 332192808
    rows = []
    for omitted, bits in ((0, 128), (0, 192), (32, 192)):
        b = 32 + omitted
        bound = 1 << b
        assert bits >= 2 * b + 9 and 3 * b + 7 < m
        assert 224 + 2 * omitted + bits + 3 < m
        eta = Fraction(4 * bound + 4, 1 << bits) + Fraction(4 * bound**2, 1 << 512)
        lost = 4 * bound * eta + Fraction(1, 1 << 512)
        exponent = bits - 2 * b - 5
        assert lost < Fraction(1, 1 << exponent)
        rows.append(dict(omitted=omitted, slice_bits=bits, quotient_unknown_bits=m-omitted-3,
                         extra_strip_probability_log2_ceiling=-exponent))
    primes = list(islice((v for v in range(32769, 65536, 2) if fmpz(v).is_prime()), 180))
    assert len(primes) == 180 and 3 * 15 > 31
    ratio = Fraction(32769, 65536)
    tv = Fraction(1, 1 << (4096 - 2881))
    false_neighbor = 2**32 * (ratio**178 + tv) + Fraction(1, 1 << 512)
    assert false_neighbor < Fraction(1, 1 << 145)
    assert m - 32 > 512 and 2 * m + 60 + 511 > 2 * m + 222
    collision = 2**47 * (Fraction(8, 1 << 512) + Fraction(2, 1 << 160))
    assert collision < Fraction(1, 1 << 111)
    return dict(plans=rows, wheel_primes=len(primes), first_prime=primes[0], last_prime=primes[-1],
                wheel_word_blocks=2**25, extra_wheel_survivor_probability_log2_ceiling=-145,
                shared_low_quotient_collision_log2_ceiling=-111)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record for first run only")
    result = dict(controls=controls(), target=bounds())
    path = HERE / "root_quotient.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert json.loads(path.read_bytes()) == result
