"""Local information in the earlier powers of one generalized Fermat base."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import log, prod

import gmpy2 as mp
import numpy as np

from gfn_residue_oracle import LIVE
from structure import progression_primes


L = 1 << 22
HEIGHT = 333_192_839
TAIL = 1 << 17
PLAN = 1_866_438
ORDERS = range(1000, 24001, 1000)


def event(d, level, q):
    hits = [i for i in range(level+1) if pow(d, 1 << i, q) == q-1]
    assert len(hits) <= 1
    if not hits:
        return False, False
    return hits[0] < level, hits[0] == level


def controls():
    total = patterns = 0
    for level, pair in ((1, (5, 13)), (2, (17, 41)), (3, (17, 97)), (4, (97, 193))):
        length = 1 << level
        tables = []
        for q in pair:
            outcomes = [event(d, level, q) for d in range(q)]
            counts = Counter(outcomes)
            assert counts[True, False] == length-1 and counts[False, True] == length
            # A direct target observation can simulate the earlier-hit flag.
            simulated = Fraction(q-length, q)*Fraction(length-1, q-length)
            assert simulated == Fraction(length-1, q)
            tables.append(outcomes)
        both = Counter()
        for d in range(prod(pair)):
            first, last = (table[d % q] for table, q in zip(tables, pair))
            both[(first[0], last[0]), not (first[1] or last[1])] += 1
            total += 1
        for pattern in product((False, True), repeat=2):
            good = both[pattern, True]
            raw = good+both[pattern, False]
            prior = prod(Fraction(q-length, q) for q in pair)
            predicted = Fraction(1)
            for hit, q in zip(pattern, pair):
                u = Fraction(length, q-length)
                predicted *= 1+u if hit else 1-u*Fraction(length-1, q-length+1)
            assert Fraction(good, raw) == prior*predicted
            patterns += 1
    # A tiny interval need not have even the one-coordinate uniform law.
    sample = [event(d, 3, 17) for d in range(1, 17, 2)]
    print("Complete residues, two-prime patterns, short period", total, patterns, Counter(sample))


def physical_cap(primes):
    bound = (HEIGHT-1)//40
    wheel, per_block = 3*5*7*11*13, 2*4*6*10*12
    # Give the prefix in full even if that duplicates some of the factor budget.
    blocks, extra = divmod(bound, per_block)
    with mp.context(precision=96, round=mp.RoundUp):
        one = mp.mpfr(1)
        prefix = sum(mp.log(one*q/(q-L)) for q in primes)
        tail = sum(one*per_block/(2*(TAIL+i*wheel)-1) for i in range(blocks))
        tail += one*extra/(2*(TAIL+blocks*wheel)-1)
        print("Distinct tail hit cap, wheel, blocks, prefix, log tail, product cap",
              bound, wheel, blocks, mp.exp(prefix), tail, mp.exp(prefix+tail))


def tail_bound(k, t):
    """Upper bound on the log moment over every eligible k' >= k."""
    one = mp.mpfr(1)
    u = one/(2*k-1)
    variance = u**3+u**2/4
    return (one*t*(t-1)/2)*mp.exp((t-2)*u)*variance


def upper_moment(primes, t):
    """MPFR upper evaluation with each rational factor written using positive terms."""
    one = mp.mpfr(1)
    value = tail_bound(TAIL, t)
    for q in primes:
        positive = (one*q/(q-L))**t
        negative = (one*q*(q-2*L+1)/((q-L)*(q-L+1)))**t
        moment = ((L-1)*positive+(q-L+1)*negative)/q
        assert moment >= 1
        value += mp.log(moment)
    return value


def evaluate(primes):
    q = np.array(primes, dtype=np.float64)
    prob = (L-1)/q
    u = L/(q-L)
    v = u*(L-1)/(q-L+1)
    trials = []
    for t in ORDERS:
        change = prob*np.expm1(t*np.log1p(u))+(1-prob)*np.expm1(t*np.log1p(-v))
        price = np.log1p(change).sum()+float(tail_bound(TAIL, t))
        trials.append((t, price))
    with mp.context(precision=96, round=mp.RoundUp):
        one = mp.mpfr(1)
        selected = {m:min(trials, key=lambda row: (log(LIVE/m)+row[1])/row[0])[0]
                    for m in (12, PLAN)}
        tail_t = min(trials, key=lambda row: row[1]-row[0]*log(1.01))[0]
        bounds = {t:upper_moment(primes, t) for t in sorted({tail_t, *selected.values()})}
        rate = mp.mpfr('1.781072417990198')*32/HEIGHT
        for m, t in selected.items():
            excess = mp.expm1((mp.log(one*LIVE/m)+bounds[t])/t)
            print("Slots, t, log moment, excess lift, union hit cap",
                  m, t, bounds[t], excess, (1+excess)*m*rate)
        tail = mp.exp(mp.log(one*LIVE)+bounds[tail_t]+tail_t*mp.log(one*100/101))
        print("Any score at least 1.01, order, upper", tail_t, tail)
        for depth in (61, 70):
            k = 1 << (depth-23)
            t = 4*k
            extra = mp.expm1((mp.log(one*LIVE/12)+tail_bound(k, t))/t)
            print("Deeper depth, order, excess lift", depth, t, extra)
        print("Largest variance ratio at first prime", one*L*(L-1)/((primes[0]-L)*(primes[0]-L+1)))


if __name__ == "__main__":
    controls()
    band = [q for q in progression_primes(2*L, 1 << 40) if q > 1 << 32]
    assert len(band) == 9704 and all(mp.is_prime(q) for q in band)
    print("Band size and extrema", len(band), band[0], band[-1])
    physical_cap(band)
    evaluate(band)
