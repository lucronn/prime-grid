"""Share binary words across a Mersenne batch and measure the exact scan width."""
from collections import defaultdict
from functools import reduce
from math import gcd, prod
from operator import xor
from time import process_time

from flint import ctx, fmpz

from grid_census import YEAR, extended_labels, range_data
from principal_mersenne import individual
from unit_rank import binary_rank


def flags(exponents):
    """All nonunit positions in the low half, with no padding entries stored."""
    result = {}
    for p in exponents:
        m = (1 << p) - 1
        result[p] = [x for x in range(1 << (p-1)) if gcd(x, m) > 1]
    return result


def shared(exponents):
    """A common product screens one word against every active width."""
    active = [(1 << p) - 1 for p in exponents]
    start = answer = corrected = 0
    for index, p in enumerate(exponents):
        stop = 1 << (p-1)
        common = prod(active[index:])
        if index == len(exponents) - 1:
            parity = sum(gcd(x, common) > 1 for x in range(start, stop)) % 2
            answer ^= parity << index
            break
        for x in range(start, stop):
            if gcd(x, common) == 1:
                continue
            for j in range(index, len(exponents)):
                corrected += 1
                if gcd(x, active[j]) > 1:
                    answer ^= 1 << j
        start = stop
    return answer, stop, corrected


def cut(hits, tags, width):
    """Binary rows indexed by prefix, with (suffix, tag coordinate) columns."""
    bits = max(tags.values()).bit_length()
    rows = defaultdict(int)
    for p, positions in hits.items():
        for x in positions:
            i, j = divmod(x, width)
            rows[i] ^= tags[p] << (bits*j)
    return binary_rank(rows.values())


def reduced():
    exponents = [p for p in range(3, 24, 2) if fmpz(p).is_prime()]
    start = process_time()
    hits = flags(exponents)
    separate = process_time() - start
    start = process_time()
    answer, visits, extra = shared(exponents)
    elapsed = process_time() - start
    start = process_time()
    repeats = 1_000
    for _ in range(repeats):
        primes = individual(exponents)
    standard = (process_time() - start) / repeats
    assert primes == [p for p in exponents if fmpz((1 << p) - 1).is_prime()]
    assert primes == [p for i, p in enumerate(exponents) if (answer >> i) & 1]
    assert primes == [p for p in exponents if len(hits[p]) % 2]
    print("Exponents, LL prime labels, nonunit counts", exponents, primes, list(map(len, hits.values())))
    print("Separate visits, shared visits, extra checks",
          sum(1 << (p-1) for p in exponents), visits, extra)
    print("Separate, shared, LL per batch (CPU s)", separate, elapsed, standard)

    codes = [
        {p: 1 for p in exponents},
        {p: i+1 for i, p in enumerate(exponents)},
        {p: 1 << i for i, p in enumerate(exponents)},
    ]
    composite = [p for p in exponents if p not in primes]
    for p in composite:
        assert all(gcd((1 << p) - 1, x) == 1 for x in range(1, 17))
    for tags in codes:
        expected = reduce(xor, (tags[p] for p in primes), 0)
        word = reduce(xor, (tags[p] for p in exponents if len(hits[p]) % 2), 0)
        assert expected == word
        tag_rank = binary_rank(tags[p] for p in composite)
        ranks = [cut(hits, tags, 1 << i) for i in range(7)]
        assert ranks[1] >= 2 * tag_rank
        print("Result, composite tag rank, cut ranks at H=1..64 by powers of two",
              word, tag_rank, ranks)


def archive():
    labels, depth, legacy, _ = range_data()
    labels, depth = extended_labels(labels, depth, legacy)
    minimum = int(depth.min())
    assert len(labels) == 2_329_806 and minimum == 76
    width = 1 << (minimum-3)
    print("Archive size, min depth, max depth", len(labels), minimum, int(depth.max()))
    for rank in (1, (len(labels)-1).bit_length(), len(labels)-1):
        bits = rank * width
        print("Tag rank, width lower bound, years for one explicit bit per coordinate",
              rank, bits, bits / (8 * 320_000_000_000 * YEAR))
    tail = [int(p) for p in labels[-6:]]
    print("Largest six exponents", tail)
    gap = tail[-1] - tail[-2]
    assert gap > 2
    print("Raw relative excess strictly below 2^", 1-gap)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    reduced()
    archive()
