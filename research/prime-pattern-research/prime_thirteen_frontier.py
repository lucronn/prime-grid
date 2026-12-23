"""Classify the densest local layouts and count actual translations in the grid."""
from collections import Counter
from functools import cache
from itertools import combinations
from math import gcd, isqrt, prod

from flint import fmpz

from prime_thirteen_compatibility import GRID, STEP, original
from structure import primes_through

END = 536_838_145
LIMIT = (END - 13) // (12 * STEP)
SITES = tuple((r, c) for r in range(13) for c in range(13))
MASK = (1 << len(SITES)) - 1
PRIMES = tuple(primes_through(61))
LARGE = tuple(p for p in PRIMES if p > 13)
LINE = tuple(sum(1 << (13*r+c) for r in range(13)) for c in range(13))
CENTER = LINE[6]
FIVE = sum(LINE[c] for c in (0, 4, 6, 10, 12))
SAVED = sum(1 << ((GRID[z][0]-1)*13 + GRID[z][1]+6) for z in original())


def marks(mask):
    return [(r+1, c-6) for i, (r, c) in enumerate(SITES) if (mask >> i) & 1]


@cache
def classes(p, delta):
    """Bits in each forbidden residue class of the top left entry."""
    bins = [0]*p
    for i, (r, c) in enumerate(SITES):
        bins[(-r*delta-c) % p] |= 1 << i
    return bins


def allowed(mask, step, p):
    return tuple(a for a, cut in enumerate(classes(p, step % p)) if not mask & cut)


def extend(pool, keep, step, floor):
    """When a residue is already absent, no further loss at this prime is needed."""
    for p in LARGE:
        cuts = [cut for cut in classes(p, step % p) if not cut & keep]
        if not cuts:
            return set()
        children = set()
        for mask in pool:
            if any(not mask & cut for cut in cuts):
                children.add(mask)
            else:
                for cut in cuts:
                    child = mask & ~cut
                    if child.bit_count() >= floor:
                        children.add(child)
        pool = children
        if not pool:
            break
    return pool


def best(pool):
    size = max(map(int.bit_count, pool), default=0)
    return {m for m in pool if m.bit_count() == size}


def check(mask, step):
    """Direct residue census followed by a full CRT witness independent of bit masks."""
    entries = [(r-1)*step+c+6 for r, c in marks(mask)]
    a, period = 0, 1
    for p in PRIMES:
        residues = {n % p for n in entries}
        assert len(residues) < p
        while -a % p in residues:
            a += period
        period *= p
    assert all(gcd(a+n, period) == 1 for n in entries)


def fixed_step():
    # All wheel patterns, including the four-column patterns for an odd offset.
    wheel = {MASK}
    for p in PRIMES[:6]:
        wheel = {m & ~cut for m in wheel for cut in classes(p, 0)}
    assert max(map(int.bit_count, wheel)) == 65
    table = {}
    for x in (None, *range(-6, 7)):
        keep = 0 if x is None else LINE[6+x]
        floor = 59 if x is None else 48 if x % 2 else 58
        pool = {m for m in wheel if m & keep == keep and m.bit_count() >= floor}
        feasible = extend(pool, keep, STEP, floor)
        if x is None:
            high = feasible
        top = best(feasible)
        for m in top:
            check(m, STEP)
        table[x] = next(iter(top)).bit_count(), len(top)
        if x == 0:
            centered = top
    print("Column to (ceiling, number of maxima)", table)
    assert [table[x] for x in range(-6, 0)] == [table[x] for x in range(6, 0, -1)]
    assert [table[x] for x in range(7)] == [(58, 8), (48, 2), (60, 1), (48, 5),
                                            (58, 34), (48, 6), (60, 1)]
    assert table[None] == (60, 8)
    assert Counter(sum(m & line == line for line in LINE) for m in best(high)) == {0: 4, 1: 4}
    target, = (m for m in centered if m & SAVED == SAVED)
    sides = [1 << i for i in range(169) if (SAVED & ~CENTER) >> i & 1]
    matches = {b: {m for m in centered if m & b} for b in sides}
    assert all(len(ms) > 1 for ms in matches.values())
    pair, = (a+b for a, b in combinations(sides, 2) if matches[a] & matches[b] == {target})
    print("Pair identifying the 58", marks(pair))
    assert marks(pair) == [(7, 4), (12, 6)]
    near = {}
    for count in (59, 60):
        masks = {m for m in high if m.bit_count() == count}
        # Include nonmaximal 59-subsets of a 60 if relevant to the comparison.
        if count == 59:
            masks.update(m ^ (1 << i) for m in best(high) for i in range(169) if m >> i & 1)
        overlap = max((m & SAVED).bit_count() for m in masks)
        near[count] = sorted(m for m in masks if (m & SAVED).bit_count() == overlap)
        print("Size, overlap, omissions", count, overlap, [marks(SAVED & ~m) for m in near[count]])
        assert (overlap, len(near[count])) == ({59: (34, 3), 60: (32, 3)})[count]
    return target, pair, near


def varying():
    """Verify the first spacing and all counts, using exact cuts to prune large steps."""
    earliest = {}
    counts = Counter()
    blocked = 0
    ceiling = {}
    for k in range(1, 42_637):
        d = k*STEP
        floor = 58 if k <= LIMIT else 64
        if k > LIMIT and not any(not (cut & SAVED) and (cut & FIVE).bit_count() <= 1
                                 for cut in classes(17, d % 17)):
            continue
        if k <= LIMIT and any(not allowed(SAVED, d, p) for p in LARGE):
            blocked += 1
            continue
        solutions = best(extend({FIVE}, SAVED, d, floor))
        if not solutions:
            continue
        size = next(iter(solutions)).bit_count()
        if k <= LIMIT:
            ceiling[k] = size
        if (size >= 63 and k <= LIMIT) or size > max(earliest, default=58):
            print("Multiplier, ceiling, possible losses", k, size, [marks(FIVE & ~m) for m in solutions])
        for m in solutions:
            check(m, d)
        for n in range(59, size+1):
            earliest.setdefault(n, k)
            if k <= LIMIT or n >= 64:
                counts[n] += 1
    print("First k by size", earliest, "counts", counts, "blocked", blocked)
    assert LIMIT == 1489 and blocked == 911
    assert [earliest[i] for i in range(59, 66)] == [7, 17, 17, 17, 437, 4522, 42636]
    assert [counts[i] for i in range(59, 66)] == [308, 148, 69, 21, 2, 19, 1]
    return ceiling


def finite_crt(d, wheel):
    """Build a wheel in decreasing order of the proportion eliminated."""
    limit = END-12*d-12
    qs = sorted(((p, allowed(SAVED, d, p)) for p in LARGE), key=lambda t: len(t[1])/t[0])
    starts, period = wheel, STEP
    for p, good in qs:
        if not good:
            return set()
        if period <= limit:
            inverse = pow(period, -1, p)
            starts = [s for a in starts for b in good
                      if (s := a+period*((b-a)*inverse % p)) <= limit]
            period *= p
        else:
            good = set(good)
            starts = [s for s in starts if s % p in good]
    assert period > limit
    return set(starts)


@cache
def repetitions(p):
    # One shifted word per allowed start residue, with a full extra period.
    length = END//STEP + 2*p
    return ((1 << (length-length % p))-1)//((1 << p)-1)


def finite_bits(d, wheel, required):
    """Sieve all starts a + t*30030 as a bit string indexed by t."""
    rows = []
    for p in LARGE:
        forbidden = {-(i*d+j) % p for i, j in required}
        if len(forbidden) == p:
            return set()
        inv = pow(STEP, -1, p)
        phases = sum(1 << (r*inv % p) for r in range(p) if r not in forbidden)
        rows.append((phases*repetitions(p), p, inv))
    result = set()
    for a in wheel:
        count = (END-12*d-12-a)//STEP + 1
        if count <= 0:
            continue
        bits = (1 << count)-1
        for word, p, inv in rows:
            bits &= word >> (a*inv % p)
            if not bits:
                break
        while bits:
            index = (bits & -bits).bit_length()-1
            result.add(a+index*STEP)
            bits &= bits-1
    return result


def finite(ceiling):
    required = [(r-1, x+6) for r, x in marks(SAVED)]
    columns = {c for _, c in required}
    wheel = [a for a in range(STEP) if all(gcd(a+c, STEP) == 1 for c in columns)]
    assert len(wheel) == 96 and 0 not in wheel
    product = prod(PRIMES)
    trial = primes_through(isqrt(END))
    result = []
    for k in range(1, LIMIT+1):
        d = k*STEP
        starts = finite_crt(d, wheel)
        assert starts == finite_bits(d, wheel, required)
        # Positive starts at or below 61 could have a small divisor equal to the entry.
        for a in PRIMES:
            if all(gcd(a+r*d+c, product) == 1 or a+r*d+c in PRIMES for r, c in required):
                starts.add(a)
        for a in sorted(starts):
            values = [a+r*d+c for r, c in SITES]
            assert 1 <= values[0] and values[-1] <= END
            live = sum(1 << i for i, v in enumerate(values) if gcd(v, product) == 1 or v in PRIMES)
            assert live & SAVED == SAVED
            if a > 61:
                assert live.bit_count() <= ceiling.get(k, 57)
            true = sum(1 << i for i, v in enumerate(values) if fmpz(v).is_prime())
            assert true & live == true
            for i, value in enumerate(values):
                if (live >> i) & 1:
                    assert bool((true >> i) & 1) == (value > 1 and all(
                        value % p for p in trial if p*p <= value))
            result.append((live.bit_count(), (true & SAVED).bit_count(), true.bit_count(),
                           (true & CENTER).bit_count(), a, k))
    print("Finite placements, steps, small", len(result), len({t[-1] for t in result}),
          sum(t[-2] <= 61 for t in result))
    print("Local survivors", sorted(Counter(t[0] for t in result).items()))
    assert len(result) == 316 and len({t[-1] for t in result}) == 140
    assert min(t[-2] for t in result) > 61
    assert sum(t[0] == 60 for t in result) == 3 and max(t[0] for t in result) == 60
    assert [t for t in result if t[1] > 24] == [(48, 35, 35, 13, 14_933_617, 1)]
    assert [t for t in result if t[1] == 24 or t[2] >= 36] == [(54, 24, 36, 10, 46_878_277, 501)]
    for i in range(4):
        high = max(t[i] for t in result)
        leaders = [t for t in result if t[i] == high]
        print("Maxima by metric", i, len(leaders), leaders[:6])
        print("Best alternatives", sorted((t for t in result if t[-2:] != (14_933_617, 1)),
                                          key=lambda t: -t[i])[:3])
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all layout and arithmetic checks")
    fixed_step()
    finite(varying())
