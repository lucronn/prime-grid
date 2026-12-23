"""Check dyadic lift words, their affine ranks and iterated sign differences."""

from collections import Counter
from math import gcd

from prime_prefix_character import binary_rank, legendre_bit, valuation
from structure import primes_through, strong_prime_check


SMALL_PRIMES = primes_through(97)


def prime_label(p, base):
    """Full predecessor certificate with a possibly different witness for each q."""
    unresolved = {q for q in SMALL_PRIMES if base % q == 0}
    remainder = base
    for q in unresolved:
        while remainder % q == 0:
            remainder //= q
    if remainder > 1:
        assert remainder < 97**2
        unresolved.add(remainder)
    for a in SMALL_PRIMES:
        if pow(a, p - 1, p) != 1:
            return False
        for q in tuple(unresolved):
            if gcd(pow(a, (p - 1) // q, p) - 1, p) == 1:
                unresolved.remove(q)
        if not unresolved:
            return True
    return None


def lifts(p, a, width, odd, dyadic):
    """Vary an actual witness, preserving its full odd projection and order."""
    root = pow(3, (p - 1) // (a * width), p)
    assert pow(root, a * width // 2, p) == p - 1
    odd_image = pow(3, dyadic, p)
    projected = pow(root, width, p)
    inverse = pow(odd, -1, dyadic)
    z = root
    multiplier = 1
    for _ in range(width):
        exponent = 1 + odd * ((multiplier - 1) * inverse % dyadic)
        assert gcd(exponent, p - 1) == 1
        witness = pow(3, exponent, p)
        assert pow(witness, dyadic, p) == odd_image
        assert pow(witness, (p - 1) // (a * width), p) == z
        assert pow(z, width, p) == projected
        yield z
        z = pow(z, 1 + a, p)
        multiplier = multiplier * (1 + a) % dyadic
    assert z == root


def rank_check(p, a, width, odd, dyadic):
    all_ones = (1 << width) - 1
    columns = [all_ones]
    period = width
    roots = list(lifts(p, a, width, odd, dyadic))
    assert len(set(roots)) == width
    while period:
        bits = sum(legendre_bit(1 - z, p) << i for i, z in enumerate(roots))
        if period == width:
            v = valuation(bits, width)
        else:
            assert bits == (previous ^ (previous >> period)) & ((1 << period) - 1)
            assert valuation(bits, period) == min(period, v)
        repeated = bits * all_ones // ((1 << period) - 1)
        columns.append(repeated)
        assert (bits == 0) == (v >= period)
        assert (repeated == all_ones) == (v == period - 1)
        previous = bits
        period //= 2
        roots = [z * z % p for z in roots[:period]]
    assert previous == 0
    rank = binary_rank(columns) - 1
    assert rank == sum((width >> j) > v + 1 for j in range(width.bit_length()))
    return v, rank


def actual(length, previous_inputs):
    survivors = unknown = 0
    fresh_rows = fresh_survivors = 0
    values = Counter()
    fresh_values = Counter()
    ranks = Counter()
    first_exception = full = None
    for base in range(16, 4096, 16):
        if base % 3 == 0:
            continue
        p = base**length + 1
        fresh = p not in previous_inputs
        previous_inputs.add(p)
        fresh_rows += fresh
        if any(p % q == 0 for q in SMALL_PRIMES if q <= 43):
            continue
        survivors += 1
        fresh_survivors += fresh
        label = prime_label(p, base)
        if not label:
            unknown += label is None
            continue
        if p < 3_474_749_660_383:
            assert strong_prime_check(p)
        a = 2 * length
        dyadic = (base & -base) ** length
        odd = (p - 1) // dyadic
        v, rank = rank_check(p, a, 64, odd, dyadic)
        values[v] += 1
        if fresh:
            fresh_values[v] += 1
        ranks[rank] += 1
        if v > 1 and first_exception is None:
            first_exception = (base, p, v)
        if length <= 4 and base % 32 == 16 and full is None:
            width = dyadic // a
            observed, total_rank = rank_check(p, a, width, odd, dyadic)
            assert min(observed, 64) == v
            full = (base, width, observed, total_rank)
    print("L, survivors, primes, unresolved", length, survivors, values.total(), unknown)
    print("Valuations and ranks", sorted(values.items()), sorted(ranks.items()))
    print("Fresh inputs, survivors and values", fresh_rows, fresh_survivors, sorted(fresh_values.items()))
    print("First exception, complete word", first_exception, full)


def differences(width):
    words = range(1 << width)
    image = set(words)
    mask = (1 << width) - 1
    for c in range(1, width + 1):
        image = {w ^ (((w << 1) & mask) | (w >> (width - 1))) for w in image}
        assert image == {w for w in words if valuation(w, width) >= c}
        assert len(image) == 1 << (width - c)
        periods = [1 << j for j in range(width.bit_length()) if 1 << j > c]
        signs = Counter()
        for word in image:
            path = tuple(sum((word >> i) & 1 for i in range(0, width, k)) % 2 for k in periods)
            signs[path] += 1
        assert len(signs) == 1 << len(periods)
        assert len(set(signs.values())) == 1
    print("Complete difference layers", width)


def comparison():
    census = Counter()
    values = Counter()
    kept = 0
    for p in range(161, 2**28, 960):
        if not strong_prime_check(p) or pow(3, (p - 1) // 5, p) == 1:
            continue
        z = pow(3, (p - 1) // 32, p)
        assert pow(z, 16, p) == p - 1
        if legendre_bit(1 - pow(z, 8, p), p):
            continue
        bits = 0
        for i in range(8):
            bits |= legendre_bit(1 - z, p) << i
            z = pow(z, 5, p)
        assert bits.bit_count() % 2 == 0
        census[bits] += 1
        values[valuation(bits, 8)] += 1
        kept += 1
        if kept == 4096:
            break
    print("Last p, kept, support, min, max", p, kept, len(census), min(census.values()), max(census.values()))
    print("Comparison valuations", sorted(values.items()))
    assert kept == 4096 and len(census) == 128


if __name__ == "__main__":
    previous_inputs = set()
    for length in (2, 4, 8, 16):
        actual(length, previous_inputs)
    for width in (4, 8):
        differences(width)
    comparison()
