"""Measure the incidence of thin prime divisors on the actual quadratic candidate pool."""

from collections import Counter, defaultdict
from hashlib import sha256
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_fareygenus import POOL_FACTOR
from proth_diffusion_fareyphase import valuation
from proth_diffusion_fareypool import FIRST, SIZE, U, independent, labels
from proth_diffusion_fareyraw import ELIGIBLE, SIEVE_HASH

BASE = 10
CAP = 1 << 30
DEPTHS = (10, 12, 14)
ENDS = (1 << 26, 1 << 28, CAP)


def thin_primes():
    """Represented primes only. At each type the second coordinate is a multiple of 1024."""
    for g in (1, 29):
        w = 58//g
        for c in range(1 << BASE, isqrt(CAP//w)+1, 1 << BASE):
            first = w*c*c
            for b in range(1, isqrt((CAP-first)//g)+1, 2):
                p = g*b*b+first
                if gcd(b, c) == 1 and fmpz(p).is_prime():
                    yield p, g*b, c


def new_roots(p):
    """Independent modular roots by the multiplier-29 formula."""
    residue = -pow(29*pow(2, 2*U+1, p), -1, p) % p
    r = int(fmpz(residue).sqrtmod(p))
    return sorted((x-FIRST)*pow(6, -1, p) % p for x in (r, -r))


def replay():
    mask = independent(SIEVE_HASH)
    earlier = {i for start in new_roots(POOL_FACTOR)
               for i in range(start, SIZE, POOL_FACTOR) if mask[i]}
    assert len(earlier) == 262
    seen = set()
    found = {}
    totals = defaultdict(Counter)
    for p, k, c in thin_primes():
        assert p > 2**21 and p not in seen
        seen.add(p)
        starts = sorted(labels(p, k, c, U, FIRST))
        assert starts == new_roots(p)
        raw = live = 0
        for start in starts:
            for i in range(start, SIZE, p):
                raw += 1
                if not mask[i]:
                    continue
                live += 1
                found[i] = min(found.get(i, p), p)
        end = next(bound for bound in ENDS if p < bound)
        for depth in DEPTHS:
            if valuation(c) >= depth:
                stats = totals[depth, end]
                stats["primes"] += 1
                stats["raw"] += raw
                stats["live"] += live
                stats["model"] += 2*ELIGIBLE/(p-1)
    for depth in DEPTHS:
        combined = Counter()
        for end in ENDS:
            stats = totals[depth, end]
            combined.update(stats)
            print("H, upper limit, primes, raw, eligible, modeled", depth, end,
                  stats["primes"], stats["raw"], stats["live"], round(stats["model"], 5))
        print("Aggregate", depth, dict(combined), combined["live"]/combined["model"])
    digest = sha256()
    for i, p in sorted(found.items()):
        assert mask[i] and 1 < p < CAP and fmpz(p).is_prime()
        assert (1+29*pow(2, 2*U+1, p)*(FIRST+6*i)**2) % p == 0
        digest.update(i.to_bytes(4, "little")+p.to_bytes(4, "little"))
    print("Distinct primes scanned, distinct labels, overlap with earlier prime",
          len(seen), len(found), len(earlier.intersection(found)))
    print("Factor witness SHA-256", digest.hexdigest())
    all_extra = earlier.union(found)
    pending = ELIGIBLE-len(all_extra)
    print("Additional distinct exclusions, total exclusions, unresolved",
          len(all_extra), SIZE-pending, pending)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    replay()
    print("CPU seconds", round(process_time()-start, 4))
