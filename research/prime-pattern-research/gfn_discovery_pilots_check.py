"""Independent scalar check of the two fixed pilot-count panels."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import isqrt, prod
from struct import pack
from time import process_time

from flint import fmpz
from gmpy2 import gcd, powmod
from numpy.random import PCG64


def primes(limit):
    sieve = bytearray([1])*(limit+1)
    for p in range(2, isqrt(limit)+1):
        if sieve[p]:
            for n in range(p*p, limit+1, p):
                sieve[n] = 0
    return [p for p in range(2, limit+1) if sieve[p]]


def digest(products):
    result = sha256()
    for d in products:
        result.update(pack("<Q", d))
    return result.hexdigest()


def screen(d, power, moduli):
    return all(pow(16*d, power, p) != p-1 for p in moduli)


def prime(factors, power):
    """FLINT rejects composites. Prove each survivor using the odd part of N-1."""
    odd = prod(factors)
    m = (16*odd)**power
    n = m+1
    if not fmpz(n).is_probable_prime():
        return False
    assert len(set(factors)) == len(factors) and odd**(2*power) > n
    needed = set(factors)
    for a in range(2, 65):
        assert powmod(a, m, n) == 1
        needed = {p for p in needed if gcd(powmod(a, m//p, n)-1, n) != 1}
        if not needed:
            return True
    raise AssertionError(f"unproved probable prime {odd}, {power}")


def prepare(power, seeds, small):
    # For a power of two L, every prime divisor gives 16d order 2L.
    pilot_screen = [p for p in small if p <= 257 and p % 4 == 1]
    common = [p for p in small if p <= 257 and p % (2*power) == 1]
    extra = [p for p in small if p > 257 and p % (2*power) == 1]
    priorities = PCG64(20261221950+power).random_raw(40*1024).tolist()
    assert len(set(priorities)) == len(priorities)
    strata = defaultdict(list)
    targets, pilots, pilot_hits = {}, set(), []
    pilot_survivors = 0
    started = process_time()
    for block in range(40):
        keys = seeds[56*block:56*(block+1)]
        xs = list(product(keys[:4], keys[4:12]))
        ys = list(product(keys[12:16], keys[16:24]))
        score = {}
        for axis, reserved in ((xs, keys[24:40]), (ys, keys[40:56])):
            for key in axis:
                hits = survivors = 0
                for z in reserved:
                    factors = (*key, z)
                    d = prod(factors)
                    pilots.add(d)
                    if screen(d, 2, pilot_screen):
                        survivors += 1
                        if prime(factors, 2):
                            hits += 1
                            pilot_hits.append(d)
                score[key] = Fraction(hits+1, survivors+8)
                pilot_survivors += survivors

        for x, y in product(xs, ys):
            factors = x+y
            d = prod(factors)
            priority = priorities[len(targets)]
            targets[d] = factors
            if screen(d, power, common):
                bits = ((16*d)**power+1).bit_length()
                strata[block, bits].append((priority, score[x]+score[y], d))

    assert len(pilots) == len(targets) == 40960 and pilots.isdisjoint(targets)
    print("L, pilots, survivors, prime pilots, digest",
          power, len(pilots), pilot_survivors, len(pilot_hits), digest(pilot_hits))
    picks = {"uniform": [], "rank": [], "direct": []}
    eligible, deep = {}, set()
    for group, rows in sorted(strata.items()):
        quota = len(rows)//4
        random = sorted(rows)
        ranked = sorted(rows, key=lambda row: (-row[1], row[0]))
        direct = [row for row in random if screen(row[2], power, extra)]
        for _, _, d in rows:
            eligible[d] = group
        deep.update(d for _, _, d in direct)
        for name, order in (("uniform", random), ("rank", ranked), ("direct", direct)):
            picks[name].extend(d for _, _, d in order[:quota])
    print("L, targets, survivors, deep, strata", power, len(targets), len(eligible),
          len(deep), len(strata))
    frozen = {name: tuple(chosen) for name, chosen in picks.items()}
    for name, chosen in frozen.items():
        print("L, arm, selected, digest", power, name, len(chosen), digest(chosen))
    print("CPU seconds through selection", round(process_time()-started, 4))
    return power, targets, eligible, deep, strata, frozen


def verify(power, targets, eligible, deep, strata, frozen):
    started = process_time()
    positives = [d for d, factors in targets.items() if d in eligible and prime(factors, power)]
    flags = set(positives)
    assert flags <= deep
    expected = sum(Fraction((len(rows)//4)*sum(d in flags for _, _, d in rows), len(rows))
                   for rows in strata.values())
    print("L, prime targets, digest, expected", power, len(flags), digest(positives),
          round(float(expected), 9))
    for name, chosen in frozen.items():
        hits = flags.intersection(chosen)
        occupied = len({eligible[d][0] for d in hits})
        print("L, arm, hits, blocks, missed, lift", power, name, len(hits), occupied,
              len(flags)-len(hits), round(float(len(hits)/expected), 9))
    print("CPU seconds for independent target labels", round(process_time()-started, 4))


def check():
    table = primes(50000)
    seeds = [p for p in table if p > 4096][:4480]
    assert len(set(seeds)) == 4480 and all(fmpz(p).is_prime() for p in seeds)
    small = [p for p in table if p <= 2048]
    panels = [prepare(4, seeds[:2240], small), prepare(8, seeds[2240:], small)]
    # All six ordered selections are now frozen. Label targets in raw generation order.
    for panel in panels:
        verify(*panel)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable proof and ordering checks")
    check()
