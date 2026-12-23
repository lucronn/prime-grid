"""Independent exact checks for five unsigned sums per GFN inverse seed."""

from fractions import Fraction
from hashlib import sha256
from math import ceil, gcd, prod
from random import Random


R = 1 << 87
STEP = 1 << 24
SCALE = R << 12
WIDTHS = (18, 18, 18, 18, 27)
ENDPOINTS = (
    527523052675081, 527523052683247,
    27554068160954385, 27554068160962548,
    702656393867886616, 702656393867894782,
)
SEED_SHA = "080eafaf9192addcf0855f247146478829c8c57b8193f2aa9dceeb9279502da3"
POWER_SHA = "65d2859e7b66ce1e416d281e7d9160e775de1e61ce377319effcf053af29e953"


def inputs():
    """Recompute the two shift-four axes independently of the FLINT planner."""
    limit = 247389
    largest = [0] * (limit + 1)
    for p in range(2, limit + 1):
        if not largest[p]:
            largest[p::p] = [p] * (limit // p)

    def factors(lo, hi):
        pool = (x for x in range(lo, hi + 1) if x % 3 and x % 16 and largest[x] < x)
        chosen = sorted(pool, key=lambda x: (largest[x], x))[:2400]
        assert len(chosen) == 2400
        result = set()
        for x in chosen:
            while x > 1:
                result.add(largest[x])
                x //= largest[x]
        return result

    shared = sorted((factors(237377, 247389) & factors(219468, 228725)) - {2})
    assert len(shared) == 254 and max(shared) < 8192
    wheel = prod(p for p in range(3, 8192) if largest[p] == p)
    return [shared[i::8] for i in range(8)], wheel


def controls(wheel):
    rng = Random(20261221543)
    positions = list(ENDPOINTS)
    for bits in range(73, 85):
        for _ in range(2):
            while True:
                k = rng.randrange(1 << (bits - 25), 1 << (bits - 24))
                if gcd(1 + STEP * k, wheel) == 1:
                    positions.append(k)
                    break
    assert len(set(positions)) == 30
    assert all(gcd(1 + STEP * k, wheel) == 1 for k in positions)
    return positions


def plan(primes):
    """Prove the error and accumulator bounds over all nonzero input digits."""
    reciprocal = [(SCALE + p // 2) // p for p in primes]
    errors = [Fraction(d * p - SCALE, p) for p, d in zip(primes, reciprocal)]
    extrema = [(e, (p - 1) * e) for p, e in zip(primes, errors)]
    bias = ceil(-sum(min(pair) for pair in extrema))
    slack = 1 + (bias + sum(max(pair) for pair in extrema)) / 4096
    assert bias >= 0 and slack < Fraction(2689301, 1000000)
    assert 281 <= prod(primes).bit_length() <= 291
    columns = []
    carry = bias + 4095
    peak = 0
    for j, width in enumerate(WIDTHS):
        column = [(d >> (18 * j)) & ((1 << width) - 1) for d in reciprocal]
        columns.append(column)
        upper = carry + sum((p - 1) * c for p, c in zip(primes, column))
        peak = max(peak, upper)
        carry = upper >> 18
    assert peak < 1 << 32
    return reciprocal, columns, bias, slack, peak


def seed(k, digits, columns, bias):
    """Accumulate five columns and keep bits 12 through 98 of their sum."""
    carry = bias + 4095
    packed = 0
    for j, (column, width) in enumerate(zip(columns, WIDTHS)):
        total = carry + sum(g * c for g, c in zip(digits, column))
        assert 0 <= total < 1 << 32
        packed |= (total & ((1 << width) - 1)) << (18 * j)
        carry = total >> 18
    h = packed >> 12
    return (h + (((k * h) & ((1 << 63) - 1)) << 24)) % R


def check(k, primes, product, table):
    reciprocal, columns, bias, _, _ = table
    q = 1 + STEP * k
    assert 1 << 72 <= q < 1 << 84
    digits = [pow(q * (product // p), -1, p) for p in primes]
    x = seed(k, digits, columns, bias)
    whole = sum(g * d for g, d in zip(digits, reciprocal))
    assert x == q * ((whole + bias + 4095) >> 12) % R
    crt = sum((-R * g % p) * (product // p) for g, p in zip(digits, primes)) % product
    canonical = R * pow(product, -1, q) % q
    assert crt * q + R == canonical * product
    assert x % q == canonical and 100 * x < 269 * q and x * x < q * R
    inverse = pow(-q, -1, R)
    z = x
    for _ in range(23):
        square = z * z
        z = (square + (square * inverse % R) * q) >> 87
        assert z < 2 * q
    assert z % q == R * pow(product, -(1 << 23), q) % q
    return x, z % q


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    groups, wheel = inputs()
    positions = controls(wheel)
    raw, powered = sha256(), sha256()
    ratios = []
    for index, primes in enumerate(groups):
        product = prod(primes)
        table = plan(primes)
        _, _, bias, slack, peak = table
        print(index, len(primes), product.bit_length(), bias, float(slack), peak)
        for k in positions:
            x, power = check(k, primes, product, table)
            ratios.append(Fraction(x, 1 + STEP * k))
            if k in ENDPOINTS:
                raw.update(x.to_bytes(12, "little"))
                powered.update(power.to_bytes(12, "little"))
    assert raw.hexdigest() == SEED_SHA and powered.hexdigest() == POWER_SHA
    print("Cases, >= q, >= 2q, max ratio", len(ratios), sum(r >= 1 for r in ratios),
          sum(r >= 2 for r in ratios), float(max(ratios)))
    print("Raw seeds", raw.hexdigest())
    print("Canonical powers", powered.hexdigest())


if __name__ == "__main__":
    main()
