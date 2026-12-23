"""Complete small signed cells and bounds for square-divisor corrections."""

from collections import Counter
from itertools import combinations, product
from math import log, prod

from flint import fmpz


TAGS = (1, 5, 13, 17, 25, 29)
STEP = 9 * 32
PRIMES = (17, 23, 31)


def residues(tag):
    # One root with physical sign +1 modulo four, and its negative.
    root = next(i for i in range(1, STEP, 32) if i % 36 == tag)
    return root, STEP - root


def count_squares(center, stop, tag):
    """Inclusion-exclusion for the union after screening at seven."""
    total = 0
    roots = {m: [i for i in range(m) if (center - i*i) % m == 0]
             for m in (7, *(p*p for p in PRIMES))}
    assert all(len(pair) == 2 for pair in roots.values())
    for size in range(1, len(PRIMES) + 1):
        for subset in combinations(PRIMES, size):
            for extra in ((), (7,)):
                moduli = tuple(p*p for p in subset) + extra
                period = STEP * prod(moduli)
                for base in residues(tag):
                    for choice in product(*(roots[m] for m in moduli)):
                        value, stride = base, STEP
                        for mod, root in zip(moduli, choice):
                            value += stride * ((root-value) * pow(stride, -1, mod) % mod)
                            stride *= mod
                        total += (-1)**(size + len(extra) + 1) * ((stop-value)//period + 1)
    return total


def small_row(n):
    center = 1 << (n + 2)
    stop = int(fmpz(center).isqrt())
    # The only proper lift has square nine modulo sixteen.
    older, trace = 2, 1
    for _ in range(1, n):
        older, trace = trace, trace - 2*older
    assert trace*trace % 16 == 9
    cells = {tag: Counter() for tag in TAGS}
    seen = {}
    collision = None
    for base in (1, 31):
        for w in range(base, stop + 1, 32):
            if w % 3 == 0:
                continue
            value = center - w*w
            if value % 7 == 0:
                continue
            tag = (w if w % 4 == 1 else -w) % 36
            row = cells[tag]
            number = fmpz(value)
            factors = number.factor()
            prime = int(number.is_prime())
            raw = prod(e + 1 for _, e in factors) // 2 % 2
            primitive = int(len(factors) == 1)
            flags = tuple((value % p == 0) + (value % (p*p) == 0) for p in PRIMES)
            hits = flags.count(2)
            single = raw * (1 - hits % 2)
            masked = raw * (hits == 0)
            assert prime == (primitive and factors[0][1] == 1)
            assert prime <= masked <= single <= raw
            row.update(positions=1, raw=raw, single=single, masked=masked,
                       primitive=primitive, prime=prime, squares=int(hits > 0),
                       multi=int(hits >= 2), marked_squares=raw - masked)
            key = tag, raw, flags
            other, status = seen.setdefault(key, (w, prime))
            if status != prime and collision is None:
                collision = n, key, other, w
    totals = Counter()
    for tag, row in cells.items():
        assert row['squares'] == count_squares(center, stop, tag)
        totals.update(row)
        for key in ('raw', 'single', 'masked', 'primitive'):
            totals[key + '_miss'] += (row[key] - row['prime']) % 2
        totals['unweighted_miss'] += (row['squares'] - row['marked_squares']) % 2
    print(n, sorted(totals.items()), 'collision', collision)
    return totals


def bounds():
    wheel_count = 1_031_727
    new_count = 1_978_665 - wheel_count
    period_bits = wheel_count * 25 + 2*26*new_count
    print('new primes, period exponent, spare bits',
          new_count, period_bits, 110_712_666 - period_bits)
    # Use log(2) > .69314, with all endpoints entered as powers of two.
    def upper(bits):
        return 4 / (2**bits * (bits - 3) * .69314)

    assert .69314 < log(2)
    pair = upper(25)**2 / 2
    for bits in (25, 31, 54):
        print('bits, single tail, pair bound, block sum',
              bits, upper(bits), pair, 2**23 * (upper(bits) + pair))
    assert 2**23 * (upper(31) + pair) < .001
    for q in (10900583, 10901183, 10902209, 10902473, 10905989):
        for d in (61, 67):
            for offset in (0, 1 << 27):
                n = d*q + offset
                u = (n+2)//3
                log_length = (n+2)//2 - 35
                assert log_length - 25*wheel_count - u > 80_000_000
                assert log_length - 25*wheel_count - (n+2 - 2*u) > 80_000_000


if __name__ == '__main__':
    bounds()
    for group in ((19, 23, 29), (31, 37, 41)):
        result = Counter()
        for height in group:
            result.update(small_row(height))
        print('total', group, sorted(result.items()))
