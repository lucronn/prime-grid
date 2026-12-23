"""Bounds for adaptive neighboring screens on a translated Pell grid."""
from collections import Counter
from math import prod
from time import process_time

from flint import arb, ctx

from grid_pell_six import forms, primes_through, splitting, value


def boundary_check():
    """Check the product cutoff brackets at every binary strike vector."""
    primes = [47, 53, 103, 163, 199, 257, 263, 269, 271]
    terms = []
    for mask in range(1 << len(primes)):
        d = prod(p for j, p in enumerate(primes) if mask >> j & 1)
        sign = (-1)**mask.bit_count()
        if d <= 10_000:
            terms.append((mask, sign, sign))
        elif d//primes[mask.bit_length()-1] <= 10_000:
            terms.append((mask, min(0, sign), max(0, sign)))
    for hits in range(1 << len(primes)):
        low = high = 0
        for mask, a, b in terms:
            if hits & mask == mask:
                low += a
                high += b
        assert low <= int(not hits) <= high
    print("Strike vectors checked", 1 << len(primes))


def transcript_check():
    """Compare an adaptive transcript against local counts over a full period."""
    primes = (47, 53, 103)
    roots = {p: {i for i in range(p) if value((1+10*i) << 8) % p == 0}
             for p in primes}
    assert all(len(r) == 6 for r in roots.values())

    def reply(i):
        for p in primes:
            if i % p in roots[p]:
                return p
        return 0

    counts = Counter()
    for i in range(prod(primes)):
        first = reply(i+1)
        second = reply(i+(2 if first else 3))
        if not reply(i+(5 if second else 0)):
            counts[first, second] += 1
    for first in (0, *primes):
        for second in (0, *primes):
            probes = [(1, first), (2 if first else 3, second), (5 if second else 0, 0)]
            expected = 1
            for p in primes:
                allowed = set(range(p))
                for offset, hit in probes:
                    forbidden = {(r-offset) % p for r in roots[p]}
                    if hit == p:
                        allowed &= forbidden
                    elif not hit or p < hit:
                        allowed -= forbidden
                expected *= len(allowed)
            assert expected == counts[first, second]
    print("Period, nonempty leaves, screened targets", prod(primes), len(counts), sum(counts.values()))


def small_primes():
    points = forms()
    product = arb(1)
    moment = arb(0)
    bits = arb(0)
    log2 = arb(2).log()
    primes = primes_through(1 << 20)
    for p in primes:
        if p > 1 << 19:
            break
        degree, count = splitting(p, points)
        product /= (1-arb(p)**(-degree))**count
        if p in points:
            moment += 6*arb(p).log()/p
            bits += arb(p).log()/log2
    print("Pinned bits, local ideal product, strike moment", bits, product, moment)
    assert bits < 126_000 and product > arb("7.4") and moment > 9
    for p in primes:
        if p > 1 << 19 and p in points:
            bits += arb(p).log()/log2
    assert bits < 252_000
    z = 3_720_000
    assert 2*z+10*(1+z*log2).log()/log2 < 7_700_024-252_000-1000
    rate = (1+arb(2)**-500)*arb("7.8")*(arb(3)/2**20).exp()/(arb("0.31559")*z*log2-1)
    minimum = (-log2/(1-rate).log()).ceil().unique_fmpz()
    print("Complete 20-bit map, pinned bits, rate cap, draws", bits, rate, minimum)


def bounds():
    log2 = arb(2).log()
    b = 128*log2
    t = arb("1.8")
    for q, d, z in [(1024, 830_000, 3_300_000), (4096, 3_180_000, 1_910_000),
                    (6144, 4_760_000, 980_000), (8000, 6_200_000, 140_000)]:
        remaining = 7_700_024-126_000-128*q
        peak = arb(6*(q+1))/(1 << 19)
        assert peak < 1
        mean = (q+1)*(arb(97)/arb("7.4")).log()
        cost = -mean*(1-peak).log()/peak
        moment = (q+1)*(106-9)/b
        log_tail = (mean+cost+(t.exp()-1)*moment-t*(d-128)/128)/log2
        log_round = d+2*z-remaining+(mean+cost+10*(1+z*log2).log())/log2
        assert log_tail < -1000 and log_round < -1000
        rate = (1+arb(2)**-500)*97*(arb(3)/2**128).exp()/(arb("0.31559")*z*log2-1)
        minimum = (-log2/(1-rate).log()).ceil().unique_fmpz()
        print("Queries, log2 relative errors, rate cap, required independent tests",
              q, log_tail, log_round, rate, minimum)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec, ctx.threads = 160, 1
    start = process_time()
    boundary_check()
    transcript_check()
    small_primes()
    bounds()
    print("CPU seconds", round(process_time()-start, 3))
