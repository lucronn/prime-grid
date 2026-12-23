"""Prime odds after prescribing a pattern of small-prime exclusions."""
from collections import Counter
from fractions import Fraction
from math import comb, gcd, prod

from flint import arb, ctx, fmpz
import numpy as np

from grid_order_new_theta36_line import K_BITS, N
from grid_strip_holdout import small_primes


SLOTS = 320_000
FIXED = 24
P_BITS = 24_678_239
GAP_BITS = 221_460_643
TWO = arb(2)


def mertens(bits, sign):
    log_bound = bits*TWO.log()
    return arb.const_euler().exp()*log_bound*(1+sign*arb('0.2')/log_bound**2)


def harmonic_lower(start, stop):
    """Lower bound on the sum of 1/p for 2^start < p <= 2^stop."""
    return (mertens(stop, -1)/mertens(start, 1)).log()-1/(2*(TWO**start-1))


def bounds(bits, level, pins, deep, guesses, ceiling):
    log2 = TWO.log()
    mu = SLOTS*(mertens(bits, 1)/mertens(FIXED, -1)).log()
    log_weight = SLOTS*sum(b*(mertens(b, 1)/mertens(b-1, -1)).log()
                           for b in range(FIXED+1, bits+1))
    tilt = (level/log_weight).log()
    assert tilt > 0
    log_tail = (log_weight*(tilt.exp()-1)-level*tilt)/(bits*log2)
    log_mass = -mu/((1-SLOTS/TWO**FIXED)*log2)
    population = K_BITS-P_BITS-pins-1
    log_error = 2*(level+deep+mu/log2)-population-log_mass
    assert log_tail < -1450 and log_tail+bits < -1150
    assert log_error < -1_000_000 and 1+(1 << bits)*SLOTS < 1 << (bits+20)
    assert bits+20 < 2*deep and level < N and deep < N
    prime = (1+TWO**-990)*mertens(bits, 1)*(1+TWO**-492)/(deep*log2)
    assert prime < arb(ceiling)
    assert (guesses-1)*prime+TWO**-1400 < arb(1)/2
    assert guesses*prime > arb(1)/2
    print("Bits, log-weight, log2 mass lower, log2 tail upper, log2 error upper",
          bits, *(n.str(12) for n in (log_weight, log_mass, log_tail, log_error)))
    print("Prime upper, 14-guess upper, guesses needed",
          prime.str(12), (14*prime+TWO**-1400).str(12), guesses)
    if pins:
        assert pins == level+bits and 124*TWO**log_tail*(1+TWO**-1000)**124 < TWO**-1400
        return
    assert population+log_mass-1 > 195_450_000
    pairs = comb(SLOTS, 2)*GAP_BITS/(45*TWO**45)
    arbitrary = (SLOTS*harmonic_lower(45, bits)-pairs)/log2
    straight = SLOTS*(harmonic_lower(28, bits)-GAP_BITS/(28*TWO**28))/log2
    assert arbitrary > arb('792177.1') and straight > arb('1007795.1')
    print("All-clear cost bits, arbitrary and straight",
          arbitrary.str(12), straight.str(12))


def bracket():
    """Check both squares and the lower bracket on all binary strike masks."""
    primes = [11, 13, 17, 19, 23, 29, 31]
    tests = 0
    for ranks in ([1]*7, [6]*7, [5, 2, 6, 1, 4, 5, 3]):
        rates = [Fraction(r, p) for r, p in zip(ranks, primes, strict=True)]
        size = 1 << len(primes)

        def table(values):
            return [prod(x for i, x in enumerate(values) if (a >> i) & 1)
                    for a in range(size)]

        moduli = table(primes)
        alpha = table(rates)
        h = table([r/(1-r) for r in rates])
        v = prod(1-r for r in rates)
        for level in (1, 30, 280, 12_000, prod(primes)):
            supported = [i for i, d in enumerate(moduli) if d <= level]
            total = sum(h[i] for i in supported)
            tail = 1-v*total
            weights = {}
            for i in supported:
                subtotal = sum(h[j] for j in supported if not i & j
                               and moduli[i]*moduli[j] <= level)
                weights[i] = Fraction((-1)**i.bit_count()*h[i]*subtotal, total*alpha[i])
                assert abs(weights[i]) <= 1
            upper = lower = 0
            for mask in range(size):
                square = sum(w for i, w in weights.items() if i & mask == i)**2
                below = (1-mask.bit_count())*square
                assert below <= int(mask == 0) <= square
                upper += v*h[mask]*square
                lower += v*h[mask]*below
                tests += 1
            assert upper == v/(1-tail)
            assert v-len(primes)*(upper-v) <= lower <= v
    print("Exhaustive independent bracket checks", tests)


PRIMES = tuple(p for p in small_primes(127) if p > 7)


def templates():
    """Choose offsets on the basis of the ideal survivor probability only."""
    def weight(positions):
        return prod(p-len({t % p for t in positions}) for p in PRIMES)

    straight = max((list(range(0, 6*d, d)) for d in range(1, 820)), key=weight)
    picked = [0]
    for _ in range(5):
        picked.append(max((t for t in range(4096) if t not in picked),
                          key=lambda t: weight(picked+[t])))
    return [[0], list(range(6)), straight, picked]


def reduced(patterns):
    x = 1 << 43
    wheel = 35
    totals = Counter()
    for q in (32_771, 32_779, 32_783):
        step = 24*q
        k = (x+step-1)//step
        first = k+(17-k) % wheel
        starts = np.arange(first, 2*k, wheel, dtype=np.int64)
        labels = 1+12*q+step*starts
        assert fmpz(q).is_prime() and labels[0] > x
        assert labels[-1]+step*wheel*4095 < 3*x < q**3
        assert np.all(labels % wheel == 1)
        primes = np.array([bool(fmpz(int(n)).is_prime()) for n in labels])
        for row, offsets in enumerate(patterns):
            ok = np.ones(len(starts), dtype=bool)
            expected = float(len(starts))
            for p in PRIMES:
                roots = {(-int(labels[0])*pow(step*wheel, -1, p)-t) % p for t in offsets}
                expected *= 1-len(roots)/p
                for root in roots:
                    ok[root::p] = False
            period = prod(PRIMES)
            for j in range(0, len(labels), 113):
                check = all(gcd(int(labels[j])+t*step*wheel, period) == 1 for t in offsets)
                assert check == ok[j]
            totals[row, "starts"] += len(starts)
            totals[row, "clear"] += int(ok.sum())
            totals[row, "primes"] += int(primes[ok].sum())
            totals[row, "expected"] += expected
    for row, offsets in enumerate(patterns):
        print("Offsets, starts, predicted clear, actual clear, first primes",
              offsets, totals[row, "starts"], round(totals[row, "expected"], 3),
              totals[row, "clear"], totals[row, "primes"])


if __name__ == "__main__":
    ctx.prec = 192
    assert N-511*216_697 == GAP_BITS and K_BITS == 221_243_920
    assert sum(p.bit_length() for p in small_primes(1 << FIXED) if p > 19) == P_BITS
    bounds(256, 82_000_000, 0, 14_000_000, 15_353, "0.00003257")
    bounds(128, 37_000_000, 37_000_128, 40_000_000, 87_726, "0.000005700")
    bracket()
    reduced(templates())
