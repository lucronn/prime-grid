"""Rank the 596 censused prime lines under a dyadic reference shuffle.

Run from the directory containing prime_thirteen.csv. Prime labels on
the known progression terms are fixed. Within each dyadic block, other
prime labels are exchangeable on sites surviving divisors through 719.
The block shuffles are independent. This is a descriptive model.
"""
import csv
from bisect import bisect_right
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import comb, isqrt, perm

LIMIT = 536_838_145
CUT = 719
SMALLEST = 727
BOUND = LIMIT // SMALLEST + 1
SAVED = (14_933_623, 30_030)


def prime_table():
    flags = bytearray([1]) * (BOUND + 1)
    flags[:2] = b'\0\0'
    for p in range(2, isqrt(BOUND) + 1):
        if flags[p]:
            flags[p*p::p] = bytes((BOUND-p*p)//p + 1)
    return [p for p in range(BOUND+1) if flags[p]]


PRIMES = prime_table()
SMALL = bisect_right(PRIMES, CUT)
assert PRIMES[SMALL] == SMALLEST and SMALLEST**4 > LIMIT


def pi(n):
    """Count primes through n by sieving on distinct floor quotients."""
    if n <= BOUND:
        return bisect_right(PRIMES, n)
    root = isqrt(n)
    values = [n // j for j in range(1, root+1)] + list(range(n//root - 1, 0, -1))
    counts = {v: v-1 for v in values}
    for p in PRIMES:
        if p > root:
            break
        base = counts[p-1]
        for v in values:
            if v < p*p:
                break
            counts[v] -= counts[v//p] - base
    return counts[n]


def prefix(n):
    """Count primes above 719 and eligible integers above 719 through n.

    Count composites by enumerating p <= q and p <= q <= r. In each
    case use a table lookup for the last prime, including repetitions.
    """
    assert CUT < n <= LIMIT
    count = pi(n) - SMALL
    eligible = count
    for i in range(SMALL, len(PRIMES)):
        p = PRIMES[i]
        if p*p > n:
            break
        eligible += bisect_right(PRIMES, n//p) - i
        if p**3 > n:
            continue
        for j in range(i, len(PRIMES)):
            q = PRIMES[j]
            if p*q*q > n:
                break
            eligible += bisect_right(PRIMES, n//p//q) - j
    return count, eligible


def band(n):
    return n.bit_length() - 1


def census():
    fixed = set()
    windows = []
    with open('prime_thirteen.csv', newline='') as source:
        for row in csv.DictReader(source):
            length, first, step, last = map(int, row.values())
            assert last == first + (length-1)*step
            fixed.update(range(first, last+1, step))
            windows.extend((first+k*step, step) for k in range(length-12))
    assert len(windows) == len(set(windows)) == 596
    assert len(fixed) == 6524
    return fixed, windows


def dyadic_pools(fixed, windows):
    fixed_count = Counter(map(band, fixed))
    first_band = min(band(a-6) for a, d in windows)
    previous = prefix(2**first_band - 1)
    pools = {}
    for k in range(first_band, band(LIMIT)+1):
        top = prefix(min(LIMIT, 2**(k+1)-1))
        pools[k] = tuple(t-u-fixed_count[k] for t, u in zip(top, previous))
        previous = top
    print('pi(N)', top[0]+SMALL, 'known primes', len(fixed), 'saved block', pools[23])
    return pools


def survives(n):
    assert CUT < n <= LIMIT
    return all(n % p for p in PRIMES[:SMALL])


def is_prime(n):
    for p in PRIMES:
        if p*p > n:
            return True
        if n % p == 0:
            return False
    raise AssertionError('insufficient prime table')


def distribution(sites, known, pools):
    """Convolve exact hypergeometric probabilities over dyadic blocks."""
    counts = [1]
    denominator = 1
    mean = Fraction(13 + known)
    for k, draws in Counter(map(band, sites)).items():
        successes, size = pools[k]
        mean += Fraction(draws*successes, size)
        denominator *= comb(size, draws)
        coeff = [comb(successes, j)*comb(size-successes, draws-j)
                 for j in range(draws+1)]
        updated = [0] * (len(counts)+draws)
        for i, u in enumerate(counts):
            for j, v in enumerate(coeff):
                updated[i+j] += u*v
        counts = updated
    assert sum(counts) == denominator
    return mean, Fraction(sum(counts[22-known:]), denominator)


def components(sites):
    """Connect windows when they share at least one shuffled side site."""
    parent = list(range(len(sites)))

    def root(i):
        while parent[i] != i:
            i = parent[i]
        return i

    seen = {}
    for i, values in enumerate(sites):
        for n in values:
            if n in seen:
                parent[root(i)] = root(seen[n])
            seen[n] = i
    parts = defaultdict(list)
    for i in range(len(sites)):
        parts[root(i)].append(i)
    print('Distinct shuffled sites', len(seen))
    return list(parts.values())


def pair_hit(left, right, known_left, known_right, pools):
    """Exact probability at least one window in this pair reaches 35.

    Within one block, each specified pattern with r successes among u
    sites has probability (K)_r (N-K)_(u-r) / (N)_u using falling
    factorials. Count its placements on shared, left-only, right-only
    sites, then convolve counts independently over magnitude blocks.
    """
    regions = [Counter(map(band, s)) for s in (left & right, left-right, right-left)]
    counts = {(0, 0): 1}
    denominator = 1
    for k in sorted(set(map(band, left | right))):
        wins, size = pools[k]
        shared, a, b = (r[k] for r in regions)
        draws = shared + a + b
        denominator *= perm(size, draws)
        weights = [perm(wins, r) * perm(size-wins, draws-r) for r in range(draws+1)]
        block = defaultdict(int)
        for h, x, y in product(range(shared+1), range(a+1), range(b+1)):
            ways = comb(shared, h) * comb(a, x) * comb(b, y)
            block[h+x, h+y] += ways * weights[h+x+y]

        updated = defaultdict(int)
        for (i, j), count in counts.items():
            for (u, v), value in block.items():
                updated[i+u, j+v] += count*value
        counts = updated
    assert sum(counts.values()) == denominator
    favorable = sum(n for (i, j), n in counts.items()
                    if i+known_left >= 22 or j+known_right >= 22)
    probability = Fraction(favorable, denominator)
    for index, (sites, known) in enumerate(((left, known_left), (right, known_right))):
        hits = sum(n for key, n in counts.items() if key[index]+known >= 22)
        assert Fraction(hits, denominator) == distribution(sites, known, pools)[1]
    return probability


def group_hit(group, sites, known, pools):
    if len(group) == 1:
        i, = group
        return distribution(sites[i], known[i], pools)[1]
    i, j = group
    return pair_hit(sites[i], sites[j], known[i], known[j], pools)


def remaining(pools, used, upper):
    """Extreme remaining prime counts compatible with revealing used sites."""
    out = {}
    for k, (wins, size) in pools.items():
        left = size - used[k]
        assert left >= 0
        low = max(0, wins-used[k])
        high = min(wins, left)
        out[k] = (high if upper else low, left)
    return out


def main():
    fixed, windows = census()
    pools = dyadic_pools(fixed, windows)
    rows = []
    sites = []
    for a, d in windows:
        side = {a+r*d+x for r in range(13) for x in range(-6, 7) if x}
        known = len(fixed & side)
        eligible = {n for n in side-fixed if survives(n)}
        mean, tail = distribution(eligible, known, pools)
        actual = sum(map(is_prime, eligible)) + known + 13
        sites.append(eligible)
        rows.append((known+len(eligible), mean, tail, actual, known, a, d))

    focal, = (row for row in rows if row[-2:] == SAVED)
    for j, field in enumerate(['live', 'mean', 'tail', 'total', 'known']):
        print(field, float(focal[j]), 'better', sum(r[j] > focal[j] for r in rows),
              'tied', sum(r[j] == focal[j] for r in rows))
    for j in (1, 2):
        print('Ranking by', ('mean', 'tail')[j-1])
        for row in sorted(rows, key=lambda row: row[j], reverse=True)[:6]:
            print(*(float(x) if isinstance(x, Fraction) else x for x in row))

    active = [i for i, row in enumerate(rows) if row[2] > 0]
    sites = [sites[i] for i in active]
    known = [rows[i][4] for i in active]
    starts = [rows[i][5] for i in active]
    groups = components(sites)
    assert len(sites) == 24 and Counter(map(len, groups)) == {1: 16, 2: 4}
    nominal = {tuple(g): group_hit(g, sites, known, pools) for g in groups}
    used = Counter()
    low_miss = high_miss = Fraction(1)
    for group, chance in sorted(nominal.items(), key=lambda item: -item[1]):
        # Given any earlier labels, the remaining labels are uniform in
        # each block and independent across blocks. Success is increasing
        # in each block's prime count. The same bounds apply after averaging
        # over earlier assignments compatible with all earlier misses.
        low = group_hit(group, sites, known, remaining(pools, used, upper=False))
        high = group_hit(group, sites, known, remaining(pools, used, upper=True))
        assert low <= chance <= high
        high_miss *= 1-low
        low_miss *= 1-high
        used.update(map(band, set().union(*(sites[i] for i in group))))
        if len(group) == 2:
            i, j = group
            print('Pair', starts[i], starts[j], 'shared', len(sites[i] & sites[j]),
                  'union', float(chance))

    low_hit = 1-high_miss
    high_hit = 1-low_miss
    print('Sites', sum(used.values()), 'active windows', len(sites), 'groups', len(groups))
    print('Bounds by conditioning', float(low_hit), float(high_hit))
    assert Fraction(139963, 10**6) < low_hit <= high_hit < Fraction(139968, 10**6)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable checks')
    main()
