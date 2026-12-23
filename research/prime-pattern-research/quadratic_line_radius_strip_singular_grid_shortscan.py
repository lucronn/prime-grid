"""Finite contiguous-scan variance controls and conservative capacity bounds."""

from decimal import Decimal, getcontext
from fractions import Fraction
from itertools import combinations, product
from math import ceil, factorial, log1p, log, prod

getcontext().prec = 45


def finite_window(primes, gaps, offset):
    """Compare exact partial-period counts with rounded CRT intersections."""
    starts = range(13, 330)
    forbidden = [{0, gap, -offset % p, (gap-offset) % p}
                 for p, gap in zip(primes, gaps)]
    masks = [{u for u in starts if u % p in bad}
             for p, bad in zip(primes, forbidden)]
    survivors = len(starts)-len(set.union(*masks))
    periodic = prod(Fraction(p-len(bad), p) for p, bad in zip(primes, forbidden))
    expected = exact = len(starts)
    rounding = 0
    for order in range(1, len(primes)+1):
        for subset in combinations(range(len(primes)), order):
            classes = prod(len(forbidden[j]) for j in subset)
            modulus = prod(primes[j] for j in subset)
            predicted = Fraction(len(starts)*classes, modulus)
            observed = len(set.intersection(*(masks[j] for j in subset)))
            assert abs(observed-predicted) < classes
            rounding += classes
            expected += (-1)**order*predicted
            exact += (-1)**order*observed
        if order % 2:
            assert expected-rounding <= exact <= survivors
        else:
            assert expected+rounding >= exact >= survivors
    assert exact == survivors and expected == len(starts)*periodic
    return expected != survivors


def tiny():
    count = independent_errors = 0
    partial = changed = 0
    primes = (7, 17, 23)
    period = prod(primes)
    density = prod(Fraction(p-2, p) for p in primes)
    for gaps in product((1, 2, 4), repeat=3):
        for offset in (0, 1, 11, 35, 129):
            changed += finite_window(primes, gaps, offset)
            partial += 1
        good = [all(i % p not in (0, h) for p, h in zip(primes, gaps))
                for i in range(period)]
        assert sum(good) == period*density
        for length in (2, 11, 35, 129):
            value = sum(good[:length])
            counts = []
            for i in range(period):
                counts.append(value)
                value += good[(i+length) % period]-good[i]
            moment = Fraction(sum(n*n for n in counts), period)
            predicted = 0
            for diff in range(1-length, length):
                numerator = 1
                for p, h in zip(primes, gaps):
                    collision = len({0, h} & {diff % p, (diff+h) % p})
                    numerator *= p-4+collision
                predicted += (length-abs(diff))*numerator
            assert moment == Fraction(predicted, period)
            variance = moment-(length*density)**2
            assert 0 <= variance <= length
            independent_errors += variance != length*density*(1-density)
            count += 1
    assert independent_errors
    assert changed
    print("Complete periods checked, failures of independent variance", count, independent_errors)
    print("Partial periods checked, nonzero rounding", partial, changed)


def bounds():
    ln2 = Decimal(2).ln()
    prefix = Decimal(265801708855961769)/2**61
    mass = Decimal(602572685212723356)/2**58
    assert Decimal(".11527") < prefix and mass < Decimal("2.091")
    first = (Decimal(43)/26).ln()+8*3*Decimal("2.072")/(2**13*26*ln2)
    tail = 2/(42*ln2)+2*(Decimal(42)/40).ln()
    assert first < Decimal(".50345") and tail < Decimal(".16629")
    assert mass+first+tail < Decimal("2.77")
    lower = prefix*(-(first+tail)/(1-Decimal(2)/2**26)).exp()
    assert lower > Decimal(".0589")
    print("Prefix, mass, two extensions, lower product", prefix, mass, first, tail, lower)

    slots = 1 << 26
    required = 2_872_907
    rounding = Fraction(1, 1 << 159)
    one = Fraction(277, 100)**40/factorial(40)+rounding
    two = Fraction(554, 100)**41/factorial(41)+rounding
    floor = Fraction(589, 10_000)
    minimum = slots*(floor-one)
    variance = slots+slots**2*(two+2*one)
    risk = variance/(minimum-required)**2
    assert risk < Fraction(6, 100_000)
    print("Errors, mean floor, variance ceiling, redraw risk",
          float(one), float(two), float(minimum), float(variance), float(risk))
    refined_bounds(prefix, one, two, slots)
    return float(risk)


def refined_bounds(prefix, one, two, slots):
    """Post-audit two-sided product, then sensitivity under the density model."""
    ln2 = Decimal(2).ln()
    low, high = 43*ln2, 45*ln2
    first = 12*Decimal("2.072")/(2**13*26*ln2)
    last = (1/low-1/high+3/(2*low**2)+1/(2*high**2))/40
    nonlinear = Decimal(2)/(2**26-2)
    lower = prefix*26/45*(-first-last-nonlinear).exp()
    upper = (prefix+Decimal(1_978_665)/2**61)*26/45*(first+last).exp()
    print("Two-sided product, log errors", lower, upper, first, last, nonlinear)
    assert Decimal(".0665848") < lower < upper < Decimal(".0666197")

    # Independent decimal computation of the absolutely convergent correction.
    limit = 65_536
    composite = bytearray(limit+1)
    correction = Decimal(1)
    for p in range(2, limit+1):
        if composite[p]:
            continue
        for j in range(p*p, limit+1, p):
            composite[j] = 1
        if p >= 5:
            chi = 1 if p % 8 in (1, 7) else -1
            correction *= 1-Decimal(chi)/((p-1)*(p-chi))
    root = Decimal(2).sqrt()
    constant = 9*root*correction/(4*(1+root).ln())
    error = Decimal(2)/(limit-2)
    assert Decimal("3.6999") < constant*(-error).exp()
    assert constant*error.exp() < Decimal("3.7003")
    log_size = 332_192_807*ln2
    p_low = Decimal("3.6999")/(upper*log_size)
    p_high = Decimal("3.7003")/(lower*(log_size+(Decimal(31)/32).ln()))
    trials = [ceil(-ln2/(1-p).ln()) for p in (p_high, p_low)]
    print("Local constant, conditional rates, trials", constant, p_low, p_high, trials)
    required = 2_873_800
    assert max(trials) <= required
    minimum = slots*(Fraction(665848, 10_000_000)-one)
    variance = slots+slots**2*(two+2*one)
    risk = variance/(minimum-required)**2
    assert risk < Fraction(27, 1_000_000)
    print("Expanded target, mean floor, redraw risk", required, float(minimum), float(risk))


def price(risk):
    slots = 1 << 26
    primes = 5.83356e11
    root_days = primes*.85106e-6/86400
    segment_days = (1 << 24)*.003496/86400
    other = ((1 << 44)*1e-8+slots*.001+(6*slots+2*primes)*5e-8)/86400
    print("Segment pilot, roots, other allowance, serialized days", segment_days,
          root_days, other, (root_days+other)/(1-risk))
    h = 332_192_807
    prob = 1.781072417990198*45/h
    tests = ceil(log(.5)/log1p(-prob))
    assert tests == 2_872_907
    for linear in (0, .001):
        # Charge the more expensive of the two linear bounds on both paths.
        path = ((h+7*2048+4)*.0066899224+(h+19*2048+17)*linear)/86400
        for extra in (0, 10e-6, 100e-6):
            roots = root_days if not extra else extra*primes/86400
            sieve = (other+roots)/(1-risk)
            median_days = 75+sieve+(tests+1)*path
            capacity = max(0, int((290-sieve)/path)-1)
            chance = 1-(1-prob)**capacity
            target = 1-.5**(1/capacity) if capacity else None
            print("Linear, fee, sieve, path, median years, capacity, annual, p needed",
                  linear, extra or .85106e-6, sieve, path, median_days/365.25,
                  capacity, chance, target)


if __name__ == "__main__":
    tiny()
    price(bounds())
