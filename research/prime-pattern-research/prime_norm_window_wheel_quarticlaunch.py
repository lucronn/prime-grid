"""Early GPU tests on the first quartic delivery, using only recorded costs."""

from decimal import Decimal as D, getcontext
from itertools import combinations, product
from math import comb, isqrt

getcontext().prec = 60
YEAR = 31_557_600
POPULATION, QUOTA, EXCEPTIONS = 351_844, 97_100, 40
EARLY = 2440
SQUARE = D("0.01169784824054")
EXTRA = D("99.420782430025")
FIXED = D("34716269.888104852520375")
ENDS = (1, 2, 4, 7, 11, 18, 23, 26)
QUARTERS = (216, 220, 238, 240, 240, 240, 244, 244)
TESTS = (97100, 95313, 174244, 257626, 339714, 585201, 403734, 227850)
WORD_US = (9, 10, 18, 14, 17, 49, 25, 20)
SCORES = (D(".500091575862"), D(".500077743383"), D(".500078437838"))
FLOORS = (D(".500087571661"), D(".500077664091"), D(".500078353981"))


def tail(n, good, trials, debit):
    """Largest credit g with Pr(H < g) <= 1/debit. Check both adjacent tails."""
    assert trials <= min(good, n-good)
    denominator = comb(n, trials)
    term = comb(n-good, trials)
    cumulative = 0
    for g in range(trials+1):
        if (cumulative+term)*debit > denominator:
            assert cumulative*debit <= denominator
            assert term == comb(good, g)*comb(n-good, trials-g)
            return g, D(cumulative)/denominator, D(cumulative+term)/denominator
        cumulative += term
        numerator = term*(good-g)*(trials-g)
        term, rem = divmod(numerator, (g+1)*(n-good-trials+g+1))
        assert rem == 0
    raise AssertionError("missing probability threshold")


def small():
    # 0 is a later exclusion, 1 an ordinary survivor, 2 a deferred survivor.
    n, quota, maximum, early = 7, 4, 1, 3
    checks = 0
    for labels in product(range(3), repeat=n):
        if labels.count(2) > maximum:
            continue
        for block in combinations(range(n), early):
            order = list(block)+[i for i in range(n) if i not in block]
            target = [i for i in order if labels[i]][:quota]
            retained = [i for i in block if labels[i] == 1]
            rest = [i for i in target if i not in retained]
            assert set(retained).isdisjoint(rest)
            assert sorted(retained+rest) == sorted(target)
            # Build the worst reference set by adding or removing ordinary labels.
            ordinary = {i for i, label in enumerate(labels) if label == 1}
            required = quota-maximum
            if len(ordinary) < required:
                ordinary.update([i for i in range(n) if i not in ordinary][:required-len(ordinary)])
            reference = sorted(ordinary)[:required]
            assert len(rest) <= quota-len(set(block).intersection(reference))
            checks += 1
    return checks


def clocks():
    cpu = []
    gpu = []
    for depth, end, count, us in zip(QUARTERS, ENDS, TESTS, WORD_US):
        bound = D(1+isqrt(isqrt((1 << depth)-1)))
        primes = (bound/(bound.ln()-D("1.1"))).to_integral_value(rounding="ROUND_CEILING")
        cpu.append((5*bound+primes*(10000+1000*us))/10**9)
        gpu.append((4*(83_048_201+4096*end)-1)*count*SQUARE)
    serial = FIXED+EXTRA*sum(TESTS)
    cuts = [sum(cpu[:i+1])+sum(gpu[i:])+serial for i in range(8)]
    old = max(cuts)
    assert round(old/YEAR, 6) == D("269042.561566")
    unit = gpu[0]/QUOTA
    assert EARLY*(unit+EXTRA) < cpu[0]
    print("First CPU deadline, test time and reservable tests", cpu[0]/YEAR, unit/YEAR, cpu[0]//(unit+EXTRA))
    print("Later cut slack in years", *(round((old-v)/YEAR, 5) for v in cuts[1:]))
    for trials in (0, 500, 1000, 1500, 2000, EARLY):
        if not trials:
            continue
        credit, risk, next_risk = tail(POPULATION, QUOTA-EXCEPTIONS, trials, 10**12)
        # One day for population preparation, one extra serial hour per attempt.
        # Every early trial also pays its normal setup from the idle GPU window.
        overhead = 86400+3600*trials
        revised = max(cuts[0]-credit*unit, *cuts[1:])+overhead
        ready = done = D(0)
        for i in range(8):
            ready += cpu[i]
            done = max(ready, done)+gpu[i]-(credit*unit if i == 0 else 0)
        assert abs(done+serial+overhead-revised) < D("1e-40")
        assert all(a-D("1e-12")-D("1e-12") > b for a,b in zip(SCORES, FLOORS))
        print("Trials, credit, risks, years, saved, extra full-test equivalents",
              trials, credit, f"{risk:.5E}", f"{next_risk:.5E}",
              round(revised/YEAR, 6), round((old-revised)/YEAR, 6), trials-credit)
    print("Worst overlap mean for fixed early subset size at quota",
          D(EARLY)*(QUOTA-EXCEPTIONS)/POPULATION)
    print("Idle-time upper saving in years for fixed order and no interim evidence",
          D(EARLY)*QUOTA/POPULATION*unit/YEAR)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    print("Small coupling checks", small())
    clocks()
