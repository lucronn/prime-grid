"""Cost and out-of-sample checks for signs of sums of two power prefixes and one."""

from collections import Counter
from hashlib import sha256
from itertools import combinations, count, product
from math import comb, gcd, prod

from flint import fmpz
from gmpy2 import jacobi, mpz, powmod

from gfn_base_twists import SIEVE, predecessor, ranks
from structure import primes_through


PILOT = 256
BLOCK = 3072
ARMS = (
    (1, 7, 16, 350005, "a5bb0aaad26d6fa38ab0c7223005027f80a1f809d31aba8f27fcebcc99b537e8"),
    (4, 11, 8, 2550001, "ac1789d8c8d6d64552a3e4cc387e6504675a1c0285d00ce84c13f352bba2a635"),
)
FEATURES = [(i, j, b, c) for j in range(1, 5) for i in range(j)
            for b, c in product((0, 1), repeat=2)]
SAVINGS = (0, 64, 46, 27, 14)


def prefix_values(base, odd, length, k, n, check):
    w = prod(int(p) for p, _ in fmpz(odd).factor())
    h = odd**length // w
    m = h.bit_length() // 4
    # Read the same binary prefix through progressively longer blocks.
    exponent = h >> (3 * m)
    x = int(powmod(3, exponent, n))
    values = [x]
    for remaining in (2 * m, m, 0):
        following = h >> remaining
        block = following - (exponent << m)
        assert 0 <= block < 1 << m
        x = int(powmod(x, 1 << m, n) * powmod(3, block, n) % n)
        values.append(x)
        exponent = following
    values.append(int(powmod(x, 1 << k, n)))
    if check:
        expected = [h >> (3 * m), h >> (2 * m), h >> m, h, h << k]
        assert values == [pow(3, e, n) for e in expected]
    shifted = [base * value % n for value in values]
    lookup = values, shifted
    terms = [1 + lookup[b][i] + lookup[c][j] for i, j, b, c in FEATURES]
    return terms, [int(jacobi(term, n)) for term in terms]


def collect(shift, r, length, start, pilot_digest):
    k = (shift * length - length.bit_length()) // 2
    sieve = prod(mpz(p) for p in primes_through(2**20)
                 if p > 4095 and p % (2 * length) == 1)
    digest = sha256()
    parts = [[], [], []]
    zeros = []
    tested = survivors = 0
    for u in count(start + (1 - start) % 6, 6):
        if u % r == 0:
            continue
        tested += 1
        odd = r * u
        base = odd << shift
        n = base**length + 1
        if gcd(n, SIEVE) != 1 or gcd(n, int(sieve % n)) != 1:
            continue
        prime = predecessor(n, base)
        terms, signs = prefix_values(base, odd, length, k, n, survivors < PILOT)
        digest.update(u.to_bytes(8, "little"))
        digest.update(bytes(value + 1 for value in signs))
        block = int(survivors >= PILOT) + int(survivors >= PILOT + BLOCK)
        if 0 in signs:
            indices = [i for i, value in enumerate(signs) if not value]
            divisors = [gcd(terms[i], n) for i in indices]
            assert all(divisor > 1 for divisor in divisors)
            proper = any(divisor < n for divisor in divisors)
            assert not (prime and proper)
            zeros.append((block, u, n, prime, proper, indices))
        else:
            bits = sum(1 << i for i, value in enumerate(signs) if value < 0)
            parts[block].append((bits, prime))
        survivors += 1
        if survivors == PILOT:
            assert digest.hexdigest() == pilot_digest
        if survivors in (PILOT, PILOT + BLOCK, PILOT + 2 * BLOCK):
            print("Block, last u, inspected through, nonzero, primes, cumulative digest",
                  block, u, tested, len(parts[block]), sum(label for _, label in parts[block]),
                  digest.hexdigest())
        if survivors == PILOT + 2 * BLOCK:
            break
    print("Zero rows", len(zeros))
    if zeros:
        extra = [p for p in primes_through(2**22) if p > 2**20 and p % (2 * length) == 1]
        for block, u, n, prime, proper, indices in zeros:
            removed = any(n % p == 0 for p in extra)
            print("Zero block, u, prime, proper, indices, removed at 22 bits",
                  block, u, prime, proper, indices, removed)
    return parts[1:]


def columns(records):
    masks = [bytearray((len(records) + 7) // 8) for _ in FEATURES]
    for index, (row, _) in enumerate(records):
        while row:
            bit = (row & -row).bit_length() - 1
            masks[bit][index // 8] |= 1 << (index % 8)
            row &= row - 1
    return [int.from_bytes(mask, "little") for mask in masks]


def label_mask(records):
    return sum(1 << i for i, (_, prime) in enumerate(records) if prime)


def split_cells(bits, indices, n):
    parts = [(1 << n) - 1]
    for i in indices:
        parts = [block & side for block in parts for side in (~bits[i], bits[i])]
    return parts


def score(records):
    n = len(records)
    positive = [row for row in records if row[1]]
    hits = len(positive)
    mask = label_mask(records)
    bits = columns(records)
    assert mask.bit_count() == hits
    print("Rows, primes, prime ranks", n, hits, ranks(columns(positive), hits))
    checks = Counter()
    gains = Counter()
    minima = {}
    best = {}
    for width in (1, 2, 3):
        for indices in combinations(range(len(bits)), width):
            stage = FEATURES[indices[-1]][1]
            savings = SAVINGS[stage]
            cells = split_cells(bits, indices, n)
            assert sum(cell.bit_count() for cell in cells) == n
            for word, cell in enumerate(cells):
                size = cell.bit_count()
                assert size > 0
                lost = (mask & cell).bit_count()
                checks[stage] += 1
                if 100 * n * lost < savings * size * hits:
                    gains[stage] += 1
                if stage not in minima or lost * minima[stage][1] < size * minima[stage][0]:
                    minima[stage] = lost, size
                work = 100 * n - savings * size
                if stage not in best or (hits - lost) * best[stage][1] > best[stage][0] * work:
                    best[stage] = hits - lost, work, indices, word, lost, size
    assert sum(checks.values()) == sum(2**w * comb(40, w) for w in (1, 2, 3))
    for stage in sorted(best):
        kept, cost, indices, word, lost, size = best[stage]
        low, total = minima[stage]
        print("Stage, cells, gains, minimum, best indices/word, lost, size, yield ratio",
              stage, checks[stage], gains[stage], round(n * low / (hits * total), 8),
              indices, word, lost, size, round(100 * n * kept / (hits * cost), 8))
    return best


def shuffled(n, hits, size, observed):
    """Central random-label interval and lower tail at a fixed rejected count."""
    low = max(0, size + hits - n)
    high = min(size, hits)
    total = comb(n, size)
    mass = comb(hits, low) * comb(n - hits, size - low)
    cumulative = tail = 0
    left = right = None
    for j in range(low, high + 1):
        cumulative += mass
        if j == observed:
            tail = cumulative
        if left is None and 40 * cumulative >= total:
            left = j
        if right is None and 40 * cumulative >= 39 * total:
            right = j
        if j < high:
            mass = mass * (hits - j) * (size - j) // ((j + 1) * (n - hits - size + j + 1))
    assert cumulative == total and tail > 0
    return (left, right), tail / total


def confirm(selected, records):
    n = len(records)
    mask = label_mask(records)
    hits = mask.bit_count()
    bits = columns(records)
    for stage in sorted(selected):
        _, _, indices, word, _, _ = selected[stage]
        cell = split_cells(bits, indices, n)[word]
        size = cell.bit_count()
        lost = (cell & mask).bit_count()
        recall = 1 - lost / hits
        enrichment = recall / (1 - size / n)
        ratio = recall / (1 - SAVINGS[stage] * size / (100 * n))
        interval, tail = shuffled(n, hits, size, lost)
        print("Test stage, total, positives, lost, size, recall, enrichment, yield ratio, null 95%, lower tail",
              stage, n, hits, lost, size, *(round(x, 8) for x in (recall, enrichment, ratio)),
              interval, round(tail, 8))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    for arm in ARMS:
        print("Arm", arm[:4])
        train, test = collect(*arm)
        print("Selection")
        chosen = score(train)
        confirm(chosen, test)
        print("Combined diagnostic")
        score(train + test)
