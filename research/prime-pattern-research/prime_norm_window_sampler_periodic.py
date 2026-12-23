"""A sieve comparison for signed sums with unrelated individual periods."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, gcd, lcm, prod

from flint import arb, ctx

from prime_norm_window_sampler_bulk import START_BITS
from prime_norm_window_sampler_occupancy import BLOCKS, SLOTS, WIDTH, interval
from quadratic_line_radius_strip_ternary_line import trial


ROWS = 8
ORDER = 800_000
LEVEL = 92_000_000
COST = 10_000_000
VOTES = 150_001


def physical():
    ctx.prec = 160
    two = arb(2)
    log2 = two.log()
    e = arb(1).exp()
    slots = WIDTH*ROWS
    lo, _ = interval(32)
    assert -lo.log() < arb(".472")
    assert arb("1.25506")*two**32/(32*log2) < two**28
    tail = ORDER*(2*e*slots*arb(".472")/ORDER).log()/log2
    size = ORDER*(2*e*slots*two**28/ORDER).log()/log2 + arb(ORDER+1).log()/log2
    assert tail < -190_000 and size < 23_201_000
    paths = BLOCKS**ROWS
    assert paths < 2**66
    assert BLOCKS*paths*SLOTS < 2**100
    endpoint = 23_201_000+COST+2*LEVEL+1-START_BITS
    assert endpoint < -1_700_000
    print("tail, terms, endpoint log2 bounds", float(tail), float(size), endpoint)

    assert arb("1.782")*(1+1/(2*(32*log2)**2)) < arb("1.784")
    assert VOTES*(64+1) <= COST
    margin = (-arb(VOTES)/(2*48**2)).exp()
    assert SLOTS*margin < arb("1e-7")
    print("one threshold error, summed error", float(margin), float(SLOTS*margin))
    for bits, error in ((8_000_000, F(0)), (8_000_000, F(".02")), (64, F("1e-7"))):
        fraction = F("1.784")*bits/LEVEL
        debit = error*(1+fraction)+F(1, 2**200)
        three = 3*fraction+debit
        cascade = (BLOCKS*F(".005")*fraction+debit)/(1-fraction)
        print("support bits, gate error, sieve fraction, three, cascade",
              bits, float(error), float(fraction), float(three), float(cascade))
        assert three < F(".49") and cascade < F(".31")
        if bits == 64:
            assert three < F("3.83e-6") and cascade < F("2e-6")
    for bits, calls in ((64, 8), (333_333, 30)):
        assert bits*calls <= COST
        fraction = F("1.784")*bits/LEVEL
        chance = (SLOTS*fraction*F(".4")**calls+F(1, 2**200))/((1-fraction)*F(".6")**calls)
        print("individual vote budget, repetitions, upper on any prime", bits, calls, float(chance))
        assert chance < F(".48")


def small_square():
    """Build the Ramanujan square and its divisibility expansion separately."""
    primes = [p for p in range(2, 223) if trial(p)]
    factors = {}
    for d in range(1, 223):
        support = [p for p in primes if d % p == 0]
        if prod(support) == d and all(p > 11 for p in support):
            factors[d] = support
    assert factors[221] == [13, 17]
    inv_phi = {d: F(1, prod(p-1 for p in support)) for d, support in factors.items()}
    total = sum(inv_phi.values())
    weights = {}
    for d, support in factors.items():
        restricted = sum(v for t, v in inv_phi.items() if d*t <= 222 and gcd(t, d) == 1)
        weights[d] = (-1)**len(support)*d*inv_phi[d]*restricted/total
        assert abs(weights[d]) <= 1
    average = sum(weights[d]*weights[t]/lcm(d, t) for d, t in product(factors, repeat=2))
    assert average == 1/total
    squares = []
    for x in range(143):
        n = 229+6*x
        ramanujan = sum(inv_phi[d]*prod(1-p*int(n % p == 0) for p in support)
                        for d, support in factors.items())
        value = sum(w for d, w in weights.items() if n % d == 0)
        assert ramanujan == value*total and value**2 >= int(trial(n))
        squares.append(value**2)
    print("square support, Gram pairs, toy labels", len(weights), len(weights)**2, len(squares))
    return average, squares


PERIODS = (4, 6, 7, 9, 25, 121)


def gate(record, x):
    phase = sum(p+residue for p, residue in record)
    score = sum(2*int((x+phase) % r < r//2)-1 for r in PERIODS)
    return F(1, 2)+F(score, 2*len(PERIODS))


def transcript_checks(mean, square):
    """Compare the truncated finite differences directly on toy hit sets."""
    assert lcm(*PERIODS) > len(square)
    stats = Counter()
    for slope in (0, 1, 5):
        for order in range(1, 5):
            excess = F(0)
            remainder = F(0)
            for x, value in enumerate(square):
                record = [(p, x % p) for p in (5, 7, 11)
                          if any((229+6*(x+i*slope)) % p == 0 for i in range(3))]
                actual = gate(record, x)
                truncated = F(0)
                for size in range(order):
                    for hits in combinations(record, size):
                        for selected in range(size+1):
                            sign = (-1)**(size-selected)
                            truncated += sign*sum(gate(sub, x) for sub in combinations(hits, selected))
                tail = 2**order*comb(len(record), order)
                assert abs(truncated-actual) <= tail
                stats["checks"] += 1
                stats["changed"] += truncated != actual
                stats["exact"] += len(record) < order
                excess += (actual-truncated)*(value-mean)
                remainder += tail*(value+mean)
            assert abs(excess) <= remainder
    assert stats["changed"] and stats["exact"]
    print("joint period, finite differences", lcm(*PERIODS), dict(stats))


def endpoint_checks():
    stats = Counter()
    for start, length in ((0, 143), (4, 23), (17, 1)):
        for period, hit, large in product(PERIODS, (1, 5, 7, 35, 55, 77), (13, 17, 221)):
            cells = Counter()
            strikes = Counter()
            for x in range(start, start+length):
                key = (x % period, x % hit)
                cells[key] += 1
                strikes[key] += (229+6*x) % large == 0
            for key, count in cells.items():
                assert abs(large*strikes[key]-count) < large
                stats["cells"] += 1
                stats["overlap"] += gcd(period, hit) > 1
                stats["occupied"] += strikes[key] > 0
    # A period sharing the comparison prime invalidates the single-cell error.
    bad = [x for x in range(143) if (229+6*x) % 13 == 0]
    assert len(set(x % 13 for x in bad)) == 1 and len(bad)*12 > 13
    print("CRT endpoint controls", dict(stats))


def majority_checks():
    """Evaluate a small majority independently as products of unrelated tables."""
    size = 5
    samples = list(product(PERIODS, repeat=size))
    assert max(lcm(*sample) for sample in samples) == lcm(*PERIODS)
    distinct = set()
    for x in range(31):
        p = gate([], x)
        expected = sum(comb(size, j)*p**j*(1-p)**(size-j) for j in range(3, size+1))
        won = sum(sum((x % r) < r//2 for r in sample) >= 3 for sample in samples)
        assert F(won, len(samples)) == expected
        distinct.add(expected)
    print("majority outcomes, values", 31*len(samples), len(distinct))


if __name__ == "__main__":
    physical()
    endpoint_checks()
    transcript_checks(*small_square())
    majority_checks()
