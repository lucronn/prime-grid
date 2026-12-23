"""Fixed-width collision energy and the binary split on its low offsets."""

from collections import Counter
from itertools import product
from math import gcd, prod
from time import process_time

from flint import ctx, fmpz


def divisors(factors):
    """All nontrivial divisors paired with their Euler weights."""
    terms = [(1, 1)]
    for p, e in factors:
        assert fmpz(p).is_prime()
        powers = [(p**j, (p-1)*p**(j-1)) for j in range(1, e+1)]
        terms += [(d*q, weight*phi) for d, weight in terms for q, phi in powers]
    return terms[1:]


def high_points(radix, length):
    strides = [radix**j for j in range(1, 6)]
    return [sum(c*y for c, y in zip(digits, strides))
            for digits in product(range(length), repeat=5)]


def occupancy(starts, width, modulus):
    """Squared occupancy from interval endpoints on the residue circle."""
    laps, tail = divmod(width, modulus)
    base = len(starts)*laps
    events = Counter({0: 0, modulus: 0})
    for start in starts:
        left = start % modulus
        right = left + tail
        if right > modulus:
            base += 1
            right -= modulus
        events[left] += 1
        events[right] -= 1
    energy = 0
    last = 0
    for edge in sorted(events):
        energy += (edge-last)*base**2
        base += events[edge]
        last = edge
    return energy - width*len(starts)


def direct_checks():
    checked = 0
    for radix, s in [(8, 1), (8, 7), (8, 1855), (16, 3)]:
        n = 1 + 928*s*s*radix**6
        terms = divisors([(int(p), e) for p, e in fmpz(n).factor()])
        starts = high_points(radix, 2)
        for width in range(6):
            points = [a+i for a in starts for i in range(width)]
            direct = sum(gcd(n, x-y)-1 for x in points for y in points if x != y)
            assert direct == sum(phi*occupancy(starts, width, d) for d, phi in terms)
            checked += 1
    print("Direct width checks", checked)


def sparse_check():
    radix, length, edge, block = 2**28, 4, 2**27, 128
    n = 1 + 928*radix**6
    primes = (81217931, 13036586040945494257, 327922676982250790388199507)
    assert prod(primes) == n
    terms = divisors([(p, 1) for p in primes])
    starts = high_points(radix, length)
    strides = [radix**j for j in range(1, 6)]
    diffs = {}
    for digits in product(range(1-length, length), repeat=5):
        value = sum(c*y for c, y in zip(digits, strides))
        diffs[value] = prod(length-abs(c) for c in digits)
    assert len(diffs) == (2*length-1)**5
    assert sum(diffs.values()) == len(starts)**2

    offsets = Counter()
    for d, phi in terms:
        if d in primes:
            residues = sorted(value % d for value in diffs)
            min_gap = min(b-a for a, b in zip(residues, residues[1:]+[d]))
            assert min_gap >= block
            print("Prime, minimum circular gap", d, min_gap)
        for diff, multiplicity in diffs.items():
            first = -diff % d
            assert first or diff == 0
            for t in range(first or d, edge+1, d):
                offsets[t] += phi*multiplicity
    assert min(offsets) >= block
    rows = Counter(t//block for t in offsets if t < edge)
    columns = {t % block for t in offsets if t < edge}
    assert max(rows.values()) == 1
    assert len(columns) == block
    print("Offset count, first, last, rank", len(offsets), min(offsets),
          max(offsets), len(columns))
    for width in (edge//3, edge, edge+1):
        count = 2*sum((width-t)*a for t, a in offsets.items() if t < width)
        before = process_time()
        sweep = sum(phi*occupancy(starts, width, d) for d, phi in terms)
        assert count == sweep
        print("Width, ordered excess, sweep seconds", width, count,
              round(process_time()-before, 6))


def bounds():
    """Bit inequalities for the full-size estimates."""
    low, high, radix = 49_365_167, 1_000_000, 55_365_467
    block, least = 8_000_000, 48_500_000
    assert 7*least > 332_192_870
    assert 5*68 + 6*(block+1) < least
    assert high + 4 < block
    assert high + radix + 1 < least + block
    sparse_exponent = 3 + 5*(high+1) + low - least
    assert low - sparse_exponent - 1 == 43_499_991


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    bounds()
    direct_checks()
    sparse_check()
    print("CPU seconds", round(process_time()-start, 6))
