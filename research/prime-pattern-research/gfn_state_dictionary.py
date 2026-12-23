"""Check the changing-dictionary bound for simultaneous GFN powers."""

from collections import Counter
from decimal import Decimal
from itertools import combinations, product
from math import gcd, isqrt, prod

from flint import fmpz

import gfn_doubled_order as grid
from gfn_bases import YEAR
from gfn_dither_results import MIN_STEPS, PLANS
from structure import progression_primes


COEFF_BITS = 40
BLOCK = 8


def physical_pair():
    assert grid.L == 2**23 and grid.SHIFT == 8
    assert grid.HIGH - grid.LOW < 2**29
    assert 2**39 < grid.LOW << grid.SHIFT < grid.HIGH << grid.SHIFT < 2**40
    energy = grid.L << (2 * COEFF_BITS)
    assert energy == 2**103
    assert isqrt(energy) + 1 + 3 * energy < 2**105 < 2**(3 * 39)
    assert 2**(2**(BLOCK - 1)) > energy

    primes = progression_primes(2 * grid.L, 2**32 - 1)
    assert len(primes) == 24
    bases = []
    for x, y in ((63631, 53026), (63637, 53021)):
        assert x in grid.LEFT and y in grid.RIGHT
        d = x * y
        assert grid.LOW <= d <= grid.HIGH
        assert gcd(*grid.factors(d).values()) == 1
        base = d << grid.SHIFT
        assert all(pow(base, grid.L, q) != q - 1 for q in primes)
        bases.append(base)

    centre = sum(bases) // 2
    offset = (bases[0] - bases[1]) // 2
    assert {centre - b for b in bases} == {-offset, offset}
    assert 0 < offset < 2**32 and centre < 2**COEFF_BITS
    for multiplier in (1, 3):
        target = multiplier * offset**2
        assert target < 2**COEFF_BITS
        assert all(multiplier * (centre - b)**2 == target for b in bases)
    print("Physical bases, centre, offset, square", bases, centre, offset, offset**2)


def exact_controls():
    # X^4 = -1 suffices to check Parseval's energy inequality by coefficients.
    checked = 0
    for a in product((-1, 0, 1), repeat=4):
        if not any(a):
            continue
        square = [0] * 4
        for i, x in enumerate(a):
            for j, y in enumerate(a):
                wrap, k = divmod(i + j, 4)
                square[k] += (-1 if wrap else 1) * x * y
        for factor in (1, 3):
            energy = sum((factor * t)**2 for t in square)
            assert energy >= factor**2 * sum(t*t for t in a)**2
            checked += 1

    # 1 + i attains six exact squarings inside the coefficient box.
    a, b = 1, 1
    for _ in range(6):
        a, b = a*a - b*b, 2*a*b
        assert max(abs(a), abs(b)) < 2**COEFF_BITS
    assert (a, b) == (2**32, 0) and a*a >= 2**COEFF_BITS
    for word in range(128):
        coefficient = 1
        for bit in range(6, -1, -1):
            coefficient **= 2
            if (word >> bit) & 1:
                coefficient *= 3
        assert coefficient == 3**word
        assert (coefficient < 2**COEFF_BITS) == (word <= 25)
    print("Energy checks, rotation words", checked, 128)


def digits(value, base, length):
    if value == base**length:
        return (-1,) + (0,) * (length - 1)
    result = []
    for _ in range(length):
        value, digit = divmod(value, base)
        result.append(digit)
    assert value == 0
    return tuple(result)


def common_entry(base, other, left, right, stride, bound):
    """Return the length of the consistent carry prefix and any shared entry."""
    initial = (right[0] - left[0] + 3) % stride - 3
    if initial > 3:
        return -1, None
    difference = initial
    previous = 0
    entry = []
    for index, (c, d) in enumerate(zip(left, right, strict=True)):
        # At most one u in this range works, since 3*abs(base-other) < other.
        target = d - c - difference
        for u in range(-2, 2):
            v, remainder = divmod(base * u - target, other)
            if remainder == 0:
                break
        else:
            return index, None
        if not -2 <= v <= 1:
            return index, None
        entry.append(c + base * u - previous)
        previous = u
        difference = v - u
    entry[0] += previous
    if difference != -initial or max(map(abs, entry)) >= bound:
        return len(entry), None
    return len(entry), tuple(entry)


def exhaustive_pairs():
    # Enumerate the entire box independently, then check every residue pair.
    base, other, stride, bound = 24, 32, 8, 32
    expected = {}
    for a, b in product(range(1 - bound, bound), repeat=2):
        key = ((a + b*base) % (base**2 + 1), (a + b*other) % (other**2 + 1))
        assert key not in expected
        expected[key] = (a, b)
    left = [digits(x, base, 2) for x in range(base**2 + 1)]
    right = [digits(x, other, 2) for x in range(other**2 + 1)]
    for i, c in enumerate(left):
        for j, d in enumerate(right):
            _, entry = common_entry(base, other, c, d, stride, bound)
            assert entry == expected.get((i, j))
    print("Exhaustive pairs, shared entries", len(left) * len(right), len(expected))


def trajectories(j, shift, first):
    length = 1 << j
    wheel = prod(progression_primes(2 * length, 255))
    last = shift * length - 1
    times = range(-64, last + 1)
    tables = [[] for _ in times]
    rotations = [0] * len(times)
    raw = live = winners = 0
    for d in range(first, first + 256, 2):
        if d % 3 == 0:
            continue
        raw += 1
        base = d << shift
        modulus = base**length + 1
        if gcd(modulus, wheel) != 1:
            continue
        live += 1
        assert d < 2**shift
        orbit = {sign * base**i % modulus for i in range(length) for sign in (-1, 1)}
        odd = d**length
        value = pow(3, odd >> 64, modulus)
        for i, time in enumerate(times):
            if i:
                multiply = time <= 0 and (odd >> -time) & 1
                value = value**2 * (3 if multiply else 1) % modulus
            rotations[i] += value in orbit
            tables[i].append((base, digits(value, base, length)))
        assert value == pow(3, (modulus - 1) // 2, modulus)
        assert (value == modulus - 1) == bool(fmpz(modulus).is_prime())
        winners += value == modulus - 1
    before = len(times) - (j + 1)
    shared = sum(live - len({c for _, c in table}) for table in tables[:before])
    bound = 1 << (2 * shift)
    stride = 1 << shift
    assert bound // 2 + 1 < first * stride and (first + 255) * stride < bound
    assert 3 * 255 < first
    prefix = Counter()
    modular = [0] * 4
    matches = 0
    for table in tables[:before]:
        for (base, left), (other, right) in combinations(table, 2):
            count, entry = common_entry(base, other, left, right, stride, bound)
            prefix[count] += 1
            matches += entry is not None
            if count >= 0:
                for digit in range(4):
                    if (right[digit] - left[digit] + 3) % stride > 6:
                        break
                    modular[digit] += 1
    assert sum(prefix.values()) == before * live * (live - 1) // 2
    print("Grid j,s, raw, live, winners", j, shift, raw, live, winners)
    print("Early states, rotations, duplicate slots", before * live, sum(rotations[:before]), shared)
    print("Low residue matches at one through four digits", modular)
    print("Carry prefix histogram, shared pairs", sorted(prefix.items()), matches)
    print("Last rotation counts", rotations[before:])
    return raw, live, winners, sum(rotations[:before]), shared, matches


def prefix_bounds():
    width = 333_192_839
    pair_count = grid.LIVE * (grid.LIVE - 1) // 2
    # Include the special -1 digit string in addition to ordinary prefixes.
    numerator = pair_count * width * (7 * 4**4 + 1)
    denominator = (grid.LOW << grid.SHIFT)**4
    assert numerator << 75 < denominator
    assert numerator * width << 46 < denominator
    assert numerator * width * 1000 < 2**122
    print("Aligned and asynchronous union numerators, uniform denominator",
          numerator, numerator * width, denominator)


def ceil_sqrt(n):
    return isqrt(n - 1) + 1


def cost():
    jobs = PLANS["nominal"][0]
    # Align by the number of remaining binary steps. Omit the final 24 states.
    plain = (grid.PLAIN + 1 - 24) // BLOCK
    mixed = (MIN_STEPS - grid.PLAIN - 1) // BLOCK
    mixed_states = mixed * ceil_sqrt(jobs)
    plain_states = plain * ceil_sqrt(2 * jobs)
    total = mixed_states + plain_states
    print("Quota, mixed and plain blocks", jobs, mixed, plain)
    print("Mixed, plain, total entry occurrences", mixed_states, plain_states, total)
    print("One-year microseconds per occurrence, suffix and full",
          *(round(YEAR * 1e6 / count, 6) for count in (plain_states, total)))
    # An illustrative transfer of the lower of the two displayed phase prices.
    price = Decimal("0.005348248477")
    print("Sensitivity in years, suffix and full",
          *(round(count * price / YEAR, 6) for count in (plain_states, total)))
    record = (COEFF_BITS + 1) * grid.L // 8
    print("Distinct entries per block, mixed and plain",
          ceil_sqrt((jobs + 3) // 4), ceil_sqrt((jobs + 1) // 2))
    print("Bytes per dense entry, capacity at 16 GiB, one write per occurrence in years",
          record, 2**34 // record, round(record * total / (320 * 10**9 * YEAR), 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    physical_pair()
    exact_controls()
    exhaustive_pairs()
    assert trajectories(3, 11, 1025) == (86, 37, 5, 0, 0, 0)
    assert trajectories(4, 12, 2049) == (85, 60, 4, 0, 0, 0)
    prefix_bounds()
    cost()
