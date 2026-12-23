"""Compress a Proth coefficient using a Legendre-symbol matrix with free diagonal."""
from math import prod
from random import Random
from statistics import median
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import gcd, legendre, powmod, primorial

from grid_strip_holdout import small_primes


def compress(primes):
    """One binary linear solve, choosing each free diagonal bit at its pivot."""
    n = len(primes)
    values = np.asarray(primes, dtype=np.uint32)
    odd_exponent = values % 3 == 2
    rows = []
    # All modular squares in this small replay fit uint32.
    assert 5 <= min(primes) <= max(primes) <= 65_536
    for p in primes:
        roots = np.arange(1, p//2+1, dtype=np.uint32)
        nonsquare = np.ones(p, dtype=np.bool_)
        nonsquare[roots*roots % p] = False
        entries = nonsquare[values % p]
        if p % 8 in (3, 5):
            entries ^= odd_exponent
        row = int.from_bytes(np.packbits(entries, bitorder="little"), "little")
        rows.append(row | ((p % 4 == 1) << n))

    # Eliminate nine columns per table, indexed by their current bit pattern.
    width = 9
    for start in range(0, n, width):
        end = min(start + width, n)
        combinations = [0]
        for i in range(start, end):
            rows[i] |= 1 << i
            for j in range(i+1, end):
                if rows[j] >> i & 1:
                    rows[j] ^= rows[i]
            combinations += [value ^ rows[i] for value in combinations]
        mask = (1 << (end-start)) - 1
        table = [0] * len(combinations)
        for value in combinations:
            table[(value >> start) & mask] = value
        for j in range(end, n):
            rows[j] ^= table[(rows[j] >> start) & mask]

    solution = 1 << n
    for i in range(n-1, -1, -1):
        solution |= ((rows[i] & solution).bit_count() & 1) << i
    coefficient = prod(p for i, p in enumerate(primes) if solution >> i & 1)
    discriminant = -coefficient * (2 if coefficient % 3 == 2 else 1)
    assert all(legendre(discriminant, p) != 1 for p in primes)
    return coefficient, solution.bit_count() - 1


def compare(primes, cap):
    """Longest ordinary primorial prefix and its exact complete-period loss."""
    coefficient = 1
    last = 3
    for p in primes:
        if (coefficient * p).bit_length() > cap:
            break
        coefficient *= p
        last = p
    discriminant = -coefficient * (2 if coefficient % 3 == 2 else 1)
    extra = [p for p in primes if legendre(discriminant, p) == 1]
    keep = prod(1 - arb(2)/p for p in extra)
    print("Ordinary cap, last prime, bits, extra two-root primes, yield multiplier",
          cap, last, coefficient.bit_length(), len(extra), (1/keep).str(15))
    return coefficient


def choose_small():
    primes = list(small_primes(251))[2:]
    rng = Random(573)
    choices = []
    for _ in range(96):
        rng.shuffle(primes)
        choices.append(compress(primes)[0])
    return min(choices)


def exponent_for(k, high):
    """Fixed 320-bit ceiling, exponent parity selected for the base-three proof."""
    largest = k * (high-1)**2
    e = 320 - largest.bit_length()
    e -= (e - (k % 3 == 2)) % 2
    assert largest < 1 << e and (k << e) % 3 == 1
    return e


def labels(k, e, low, high):
    for t in range(low, high):
        if t % 6 in (1, 5):
            yield 1 + (k*t*t << e)


def test_labels(k, low, high):
    e = exponent_for(k, high)
    screens = [primorial(y) for y in (251, 4096, 65_536)]
    counts = [0] * len(screens)
    tested = hits = 0
    for label in labels(k, e, low, high):
        assert label % 24 == 17 and label.bit_length() <= 320
        prime = powmod(3, (label-1)//2, label) == label-1
        for i, screen in enumerate(screens):
            if gcd(label, screen) != 1:
                assert not prime
                break
            counts[i] += 1
        else:
            assert prime == bool(fmpz(label).is_probable_prime())
        if tested % 512 == 0:
            assert prime == bool(fmpz(label).is_prime())
        tested += 1
        hits += prime
    print("Coefficient bits, exponent, t range, labels, certified primes",
          k.bit_length(), e, (low, high), tested, hits)
    print("Survivors and prime percentages through 251, 4096, 65536",
          counts, [round(100*hits/c, 5) for c in counts])
    return hits, counts[-1]


def timed_panel():
    """Charge each coefficient setup, one common screen and only surviving powers."""
    elapsed = [[], []]
    for order in ((0, 1), (1, 0), (0, 1)):
        for index in order:
            start = process_time()
            k = choose_small() if index else int(primorial(97)) // 6
            e = exponent_for(k, 2**17)
            screen = primorial(4096)
            hits = tested = 0
            for n in labels(k, e, 2**15, 2**17):
                if gcd(n, screen) == 1:
                    tested += 1
                    hits += powmod(3, (n-1)//2, n) == n-1
            elapsed[index].append(process_time() - start)
            assert (tested, hits) == ((18_589, 1233), (22_470, 1541))[index]
    ordinary, compressed = map(median, elapsed)
    print("4096 median CPU seconds, compressed/ordinary primes per second",
          ordinary, compressed, 1541*ordinary/(1233*compressed))


def replay():
    primes = list(small_primes(65_536))[2:]
    before = process_time()
    large, used = compress(primes)
    elapsed = process_time() - before
    assert (len(primes), used, large.bit_length()) == (6540, 3220, 46_374)
    ordinary = primorial(65_536) // 6
    assert ordinary.bit_length() == 94_024
    print("Rows, selected, ordinary and compressed bits, CPU seconds",
          len(primes), used, ordinary.bit_length(), large.bit_length(), elapsed)
    compare(primes, large.bit_length())

    small = [p for p in primes if p <= 251]
    baseline = compare(small, 119)
    best = choose_small()
    assert best == 359_581_119_739_996_341_494_993_418_695
    panels = (
        (2**12, 2**14, ((141, 1706), (185, 2129))),
        (2**15, 2**17, ((1233, 13_849), (1541, 16_906))),
        (2**17, 2**17 + 3 * 2**15, ((1252, 13_943), (1477, 16_932))),
    )
    for low, high, expected in panels:
        pair = tuple(test_labels(k, low, high) for k in (baseline, best))
        assert pair == expected
    timed_panel()

    # Full-size exponent budget and dense matrix lower bound, without big labels.
    exponent = 332_192_811 - (large.bit_length()-1) - 2*200_000
    exponent += ((large % 3 == 2) - exponent) % 2
    assert exponent > large.bit_length() + 2*200_001
    assert arb(2).log()*332_192_811 > arb(10).log()*100_000_000
    print("Prize-size exponent, dense bytes at 150M", exponent,
          (8_444_394 * 8_444_395 + 7)//8)


if __name__ == "__main__":
    ctx.prec = 160
    ctx.threads = 1
    replay()
