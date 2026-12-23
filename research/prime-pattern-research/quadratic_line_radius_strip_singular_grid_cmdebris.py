"""Five-selected ordinary false marks, interval sieve and continuation bounds."""
from collections import Counter
from fractions import Fraction as F
from math import isqrt, log, pi, prod
from sys import argv

from quadratic_line_radius_strip_singular_grid_cmcapacity import ACTIVE, H, UPPER, shapes

COUNTS = (28471879, 28471879, 28471879, 14235939, 7117969, 7117969)
OMISSION = (0., .000000073, .008604727, .004302362, .002151178, .002151178)
REFERENCE = 21090281
RATIO = .06999124405
M = 1180672-75
LOW = 1 << 18
HIGH = 1 << 46


def medium():
    assert prod(ACTIVE[:9]) < HIGH < prod(ACTIVE[:10])
    assert prod(p/(p-1) for p in ACTIVE[:9])*4/pi < 1.861
    level = M//2-512
    harmonic = .6232*.6931*(level-20)/2
    endpoint = 2*level-M+2*log(1+level*log(2), 2)+46
    assert endpoint < -930
    mid = 1.861/harmonic*(1/LOW+1/(2*LOW**2))+2.**-930
    direct = 1/HIGH+1/(2*HIGH**2)+2.**-128
    print("Selberg level, harmonic, rounding, per slot", level, harmonic, endpoint, mid, direct)
    assert COUNTS[0]*mid < .002
    assert (H-M+64) % 2 == 0
    print("Exceptional square-prime exponents", M-128-46, (H-M+64)//2)
    return mid+direct


def prove_charge():
    checks = 0
    for z in range(12):
        for false in range(7):
            for v in (0., .25, .5, .75):
                response = v if (z+false) % 2 == 0 else float(z == 1 and not false)
                assert response >= v+(1-v)*z*(2-z)-max(v, 1-v)*false
                checks += 1
    print("Charge checks", checks)


def floor(mean_error, false, revised=True, counts=COUNTS, omissions=OMISSION):
    value = 0.
    assert len(counts) == len(omissions) == len(false)
    for n, debit, f in reversed(list(zip(counts, omissions, false))):
        linear = (1-mean_error)*3.6999*n/(H*log(2))
        second = (1+mean_error)*UPPER**2*(n*n+3*n/.0665848**2)*(1+3e-12)
        assert value <= .75
        cost = max(value, 1-value) if revised else 1.
        value = max(0., value+(1-value)*(linear-second)-cost*f-debit)
    return value-.002


def max_parameter(response, high):
    low = 0.
    assert response(low) >= .50 > response(high)
    for _ in range(46):
        mid = (low+high)/2
        if response(mid) >= .50:
            low = mid
        else:
            high = mid
    return low


def ideal_lag_search(scaled):
    """Optimistic dynamic program. Give every group zero omission cost."""
    data = []
    for lag in range(23):
        edge = isqrt(32 << (2*lag))
        n = sum((edge-r)//5-(-edge-1-r)//5 for r in range(5)
                if pow(2, (H-3)//2-lag-1, 5)*r % 5 in (0, 1, 4))
        p = .95*3.6999*n/(H*log(2))-1.05*UPPER**2*(n*n+3*n/.0665848**2)*(1+3e-12)
        data.append((lag, p, .04*n/REFERENCE if scaled else .04))
    best = (0., ())
    for budget in range(1, 26):
        v, tail = best
        assert v < .75
        options = [best]
        for lag, p, f in data:
            if lag+1 <= budget:
                options.append((p-f, (lag,)))
            if lag+2 <= budget:
                options.append((v+(1-v)*p-max(v, 1-v)*f, (lag,)+tail))
        best = max(options)
    return best[0]-.002, best[1]


def twenty_five(bound, small):
    short = 1.05*small+bound
    for scaled in (False, True):
        print("Optimistic 25, scaled, best", scaled, ideal_lag_search(scaled))
    for lag in (19, 18):
        edge = isqrt(32 << (2*lag))
        assert F(edge, 2**(lag+1))+F(1, 2**60) < F(3)
        assert 8-(F(edge, 2**(lag+1))+F(1, 2**60))**2 > F(8, 2**25)
        assert (F(edge+1, 2**(lag+1))-F(1, 2**60))**2 > 8
    base = shapes(20, 15)
    for lags in ((22,22,21,20,20), (22,22,21,20,19,19), (22,22,21,20,19,18,18)):
        omissions, counts = [], []
        for i, lag in enumerate(lags):
            gap = 4 if not i else 5
            assert min(i+1, len(lags)-1)+lag-gap+6 == 25
            bins = shapes(lag, lag-gap)
            n = sum(num*len(row) for row, num in bins.items())
            counts.append(n)
            if lag >= 20:
                omissions.append(OMISSION[1 if i == 0 else 24-lag])
            else:
                ratio = max(F(num, base[row]) for row, num in bins.items())
                omissions.append(float(ratio)*OMISSION[-1]+2.**-499)

        def value(rate, charges):
            return floor(rate, charges, counts=counts, omissions=omissions)

        print("Plan, debits", lags, omissions)
        for scaled in (False, True):
            cap = [n/REFERENCE if scaled else 1. for n in counts]
            print("25 scaled, floor, cap, giant budget", scaled,
                  value(.05, [.04*t for t in cap]),
                  max_parameter(lambda x: value(.05, [x*t for t in cap]), .1),
                  max_parameter(lambda x: value(.05, [short*n+2.**-64+x*t
                                                      for n,t in zip(counts,cap)]), .1))
            if len(lags) == 5:
                print("Prime tolerance", max_parameter(
                    lambda x: value(x, [.04*t for t in cap]), .1))
        print("25 short and medium", value(.05, [short*n+2.**-64 for n in counts]))
    print("25 prices", [(290-.78913-d)/25 for d in (60.932, 52.7231)])


def schedule():
    bound = medium()
    prove_charge()
    small = RATIO*3.7003/((H-25-36)*log(2))
    for scaled in (False, True):
        basis = [n/REFERENCE if scaled else 1. for n in COUNTS]
        false = [.04*x for x in basis]
        print("Scaled, old, new, largest moment error, largest cap", scaled,
              floor(.05, false, False), floor(.05, false),
              max_parameter(lambda x: floor(x, false), .18),
              max_parameter(lambda x: floor(.05, [x*y for y in basis]), .2))
    finite = [n*(1.05*small+bound)+2.**-64 for n in COUNTS]
    print("Small and medium bounds", [(n, n*small*1.05, n*bound) for n in sorted(set(COUNTS))])
    print("No exceptional cases, additional per group, additional per 21M",
          floor(.05, finite), max_parameter(lambda x: floor(.05, [t+x for t in finite]), .2),
          max_parameter(lambda x: floor(.05, [t+x*n/REFERENCE for t, n in zip(finite, COUNTS)]), .2))
    print("Common short-cofactor multiple absent exceptions",
          max_parameter(lambda x: floor(.05, [n*(x*small+bound)+2.**-64 for n in COUNTS]), 4.))
    print("Per-group tolerances", min(.04-t for t in finite),
          min(.04*n/REFERENCE-t for n, t in zip(COUNTS, finite)))
    twenty_five(bound, small)


def finite():
    from flint import fmpz
    from quadratic_line_radius_strip_singular_grid_blocksample import square_roots
    table = square_roots(ACTIVE)
    correction = {h: prod(p*(p-4+2*(h % p == 0)+((2048-h*h) % p == 0))/(p-2)**2
                          for p in ACTIVE) for h in range(1, 45)}
    totals = Counter()
    for k in (18, 22, 26, 28, 32, 34):
        origin = next(1+8*(9+18*u) for u in range(5) if (1+8*(9+18*u)) % 5 == 0)
        starts = min(512, 1 << (k-14))
        stride = 1 << (k-3)
        center = 1 << (2*k+3)
        right = origin+720*(starts-1)
        assert right < stride and (22*stride+right)**2 < center < (23*stride-right)**2
        indices = [i for i in range(-22, 23) if (i*stride) % 5 in (0, 1, 4)]
        assert len(indices) == 27
        data = Counter()
        for v in range(starts):
            estimates = []
            count = 0
            for j in indices:
                x = origin+720*v+j*stride
                n = center-x*x
                assert n % 5 in (2, 3) and n > 127**3
                estimate = 3.7001/log(n)
                data["mean"] += estimate
                data["pairs"] += 2*estimate*sum(correction[j-i]*a for i, a in estimates)
                estimates.append((j, estimate))
                factors = fmpz(n).factor()
                prime = len(factors) == 1 and factors[0][1] == 1
                count += prime
                mark = prod(e+1 for _, e in factors) % 4 == 2
                if prime:
                    assert mark and fmpz(n).is_prime()
                elif mark:
                    z = prod(int(p)**(e//2) for p, e in factors)
                    core = n//(z*z)
                    assert z > 1 and core*z*z == n and fmpz(core).is_prime()
                    data["small" if z <= 127 else "large"] += 1
                for z, (_, multiplier) in table.items():
                    if n % (z*z) == 0:
                        plain = 3.7001/log(n//(z*z))
                        data["raw"] += plain
                        data["adjusted"] += multiplier*plain
            data["Z"] += count
            data["Q"] += count*(count-1)
        if k >= 28:
            totals.update(data)
        print("K, starts, count audit", k, starts, dict(data),
              "passes", data["Z"] >= .95*data["mean"], data["Q"] <= 1.05*data["pairs"],
              data["small"] <= 1.05*data["adjusted"])
    print("Fresh", dict(totals))


if __name__ == "__main__":
    schedule()
    if "--census" in argv:
        finite()
