"""Independent sign sampling on 32- and 40-bit survivors using live ranks."""

from bisect import bisect_right
from collections import Counter
from hashlib import sha256
from itertools import accumulate
from math import isqrt
from random import Random
from struct import pack

from flint import arb, ctx, fmpz
from gmpy2 import is_prime, jacobi, powmod

from gfn_family_square_check import N, check, column_join, eager_geometry, valuation


SEED = 20261223672
SEED40 = 20261223682
DRAWS = 1 << 20
WINDOWS = 442_688_211_600
LIMITS = (WINDOWS << 44, WINDOWS << 45, 1 << 84)
FIRST = 9
LAST = 60
BANDS = LAST-FIRST+1
HITS = (18_899, 19_151, 19_222)
DIGEST = "5e02e6f465f558518dce60b9dc769eaa830b3b21e3e13587bd947cd51ef2795a"
HITS40 = (17_295, 17_601, 17_691)
DIGEST40 = "3484e82585783fcb404a48a423e609abc9c45559d11b85714c8003cb1ec0a4db"


def select(mask, rank):
    """Index the zero-based rank-th set bit by bisection on population."""
    lo = 0
    hi = mask.bit_length()
    while hi-lo > 1:
        middle = (hi+lo)//2
        if (mask & ((1 << middle)-1)).bit_count() <= rank:
            lo = middle
        else:
            hi = middle
    assert mask >> lo & 1 and (mask & ((1 << lo)-1)).bit_count() == rank
    return lo


def interval(hits, population, *, first=FIRST):
    """Enclose the first Chernoff threshold and Jensen floor with Arb."""
    assert 0 < hits < DRAWS

    def mark(u):
        return u-hits-hits*(arb(u)/hits).log()

    with ctx.workprec(192):
        lo, hi = hits, 2*hits
        assert mark(hi) >= 27
        while hi-lo > 1:
            mid = (lo+hi)//2
            if mark(mid) < 27:
                lo = mid
            else:
                hi = mid
        assert mark(hi-1) < 27 <= mark(hi)
        start = 1 << first
        multiplier = arb((LAST-first+1)*hi*start)/(DRAWS*(start-1))
        fraction = (-multiplier).exp()
        mean = population*fraction
        return hi, fraction.str(18), mean.str(18), int(mean.floor().unique_fmpz())


def sample(rows, columns, live, *, depth=32):
    seed, first, count = {32: (SEED, FIRST, 5_164_853), 40: (SEED40, 17, 4_179_360)}[depth]
    rng = Random(seed)
    digest = sha256()
    prefix = list(accumulate((mask.bit_count() for mask in live), initial=0))
    population = prefix[-1]
    assert len(rows) == len(live) and population == count
    assert 4*N << first == 1 << depth
    assert 4*N << (LAST+1) == LIMITS[-1]
    proposals = Counter()
    retained = 0
    probable = [0]*len(LIMITS)
    hits = [0]*len(LIMITS)
    controls = Counter()
    for _ in range(DRAWS):
        band = rng.randrange(first, LAST+1)
        proposals[band] += 1
        base = 1 << band
        t = base + rng.getrandbits(band)
        if rng.randrange(t) >= base:
            continue
        retained += 1
        r = 1+4*N*t
        if not is_prime(r):
            continue
        if probable[-1] < 64:
            assert fmpz(r).is_prime()
        rank = rng.randrange(population)
        i = bisect_right(prefix, rank)-1
        j = select(live[i], rank-prefix[i])
        c = rows[i][0]*columns[j]
        s = valuation(c)
        a = isqrt(c >> s)
        assert a % 2 and (a*a << s) == c

        # The hit definition uses direct exponentiation of the full radix.
        # Check the quadratic and quartic decomposition on every probable prime.
        power = int(powmod(c, (r-1)//4, r))
        quartic = int(powmod(2, (r-1)//4, r))
        assert quartic in (1, r-1) and power in (1, r-1)
        symbol = int(jacobi(a, r))
        assert power == symbol*pow(quartic, s, r) % r
        match = power == (r-1 if t % 2 else 1)
        digest.update(pack("<QI?", t, i*len(columns)+j, match))
        dropped = symbol == (-1 if t % 2 else 1)
        if dropped != match:
            assert s % 2 and quartic == r-1
            controls["misses" if match else "false hits"] += 1
        controls["twice-square" if s % 2 else "square"] += 1
        for k, limit in enumerate(LIMITS):
            if r < limit:
                probable[k] += 1
                hits[k] += match

    assert len(proposals) == LAST-first+1 and proposals.total() == DRAWS
    assert controls["misses"] > 0 and controls["false hits"] > 0
    if depth == 32:
        assert tuple(hits) == HITS and digest.hexdigest() == DIGEST
    else:
        assert tuple(hits) == HITS40 and digest.hexdigest() == DIGEST40
    print("Rank sample SHA-256", digest.hexdigest())
    print("Seed, proposals, retained, probable", seed, DRAWS, retained, probable)
    print("Negative control without quartic, sampled cells", sorted(controls.items()))
    for limit, h in zip(LIMITS, hits, strict=True):
        upper, fraction, mean, lower = interval(h, population, first=first)
        print("Cutoff, H, U, fraction, conditional mean bound, floor",
              limit, h, upper, fraction, mean, lower)
    return tuple(hits)


def replay():
    geometry, ys = eager_geometry()
    divisors, strikes = column_join(geometry, ys)
    masks = check(geometry, ys, divisors, strikes)
    return sample(geometry, ys, masks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all checks")
    replay()
