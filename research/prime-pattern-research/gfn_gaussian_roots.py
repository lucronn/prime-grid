"""Lower traffic for explicit two-list root matching after a common dyadic cut."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import gcd, isqrt
from random import Random
from struct import pack

from flint import arb, ctx, fmpz
from gmpy2 import is_prime

from gfn_gaussian_check import M
from gfn_gaussian_conjugate import root
from gfn_gaussian_pivots import JOBS
from gfn_gaussian_smooth_gate import MIN_PRIMES
from gfn_gaussian_sparse import N

N0 = JOBS-290326
PROPOSALS = 1 << 19
START = 4096
STOP = 5 << 57
GRID = 10**12
RANK = Fraction(3176120340, 10**6)
SCREEN = Fraction("1953.673723792")/13246
BANDWIDTH_YEAR = 320*10**9*31557600
RATES = (("112353.622917", "3870.098130", "105874.679189"),
         ("125907.975915", "3957.714209", "119615.954345"))


def controls():
    subsets = conjugates = 0
    for g in (4, 8, 16):
        for parity in (0, 1):
            images = [(x, (parity-x+2*t) % g, z)
                      for x, t, z in product(range(g), range(g//2), range(g))]
            for shift in range(g):
                hits = sum((x-y+shift) % g == 0 for x, y, _ in images)
                assert hits*g == (0 if (shift-parity) % 2 else 2*len(images))
                conjugates += 1
            outcomes = Counter()
            for x, y, z in images:
                words = (x, x+1, y, y+1, z, z+x, z+y)
                outcomes[sum((a % g == 0) << i for i, a in enumerate(words))] += 1
            for selected in range(1, 128):
                n = selected.bit_count()
                strikes = [((mask & selected).bit_count(), count) for mask, count in outcomes.items()]
                assert sum(z*k for z, k in strikes)*g == len(images)*n
                second = sum(z*z*k for z, k in strikes)
                assert second*g*g <= len(images)*n*(n+4*g)
                mean = sum(arb(z).sqrt()*k for z, k in strikes)/len(images)
                assert mean**2 > arb(n*n)/(g*(n+4*g))
                subsets += 1
    tables = tight = 0
    for b in range(8):
        d = 1 << b
        for a in range(b+1):
            left = range(1 << a)
            right = range(0, d, 1 << a)
            assert {(x+y) % d for x in left for y in right} == set(range(d))
            for h, w in product(range(1, 10), repeat=2):
                records = h*len(left)+w*len(right)
                assert records**2 >= 4*d*h*w
                tight += records**2 == 4*d*h*w
                tables += 1
    print("Conjugate, subset, table and tight checks", conjugates, subsets, tables, tight)


def folded_controls():
    checks = 0
    for q in (97, 193, 257):
        j = root(q)
        m = 8

        def canonical(z):
            return min(z % q, -z % q)

        for b in range(4):
            d = 1 << b
            targets = [r for r in range(1, q) if pow(r, d, q) == j]
            assert len(targets) == d
            for y in range(1, q):
                inverse = pow(y, -(m//d), q)
                keys = {canonical(r*inverse) for r in targets}
                assert len(keys) == max(1, d//2)
                for x in range(1, q):
                    found = canonical(pow(x, m//d, q)) in keys
                    actual = pow(x*y, m, q)
                    assert found == (actual == j or (b == 0 and actual == q-j))
                    checks += 1
    print("Sign-folded comparisons", checks)


def sample():
    rng = Random(20261221611)
    hist = Counter()
    digest = sha256()
    for _ in range(PROPOSALS):
        k = rng.randrange(START, STOP)
        q = 1+4*M*k
        if is_prime(q):
            assert fmpz(q).is_prime()
            g = 4*(k & -k)
            assert g == gcd(4*k, 1 << 62)
            hist[g] += 1
            digest.update(pack("<Q", k))
    print("Primes, index SHA, dyadic histogram", hist.total(), digest.hexdigest(), sorted(hist.items()))
    return hist


def lower_kl(numerator):
    """Lower endpoint for independent [0,1] draws with a rounded-down sample mean."""
    x = arb(numerator)/(GRID*PROPOSALS)

    def clears(t):
        p = arb(t)/GRID
        entropy = x*(x/p).log()+(1-x)*((1-x)/(1-p)).log()
        return entropy*PROPOSALS

    low, high = 1, numerator//PROPOSALS
    while high-low > 1:
        mid = (low+high)//2
        if clears(mid) > 14:
            low = mid
        else:
            high = mid
    assert clears(low) > 14 > clears(high)
    return low


def weighted_records(hist, refined):
    log_risk = N*arb(2).log()-2*arb(MIN_PRIMES)/32000**2
    assert log_risk < -1_800_000
    numerator = 0
    direct = arb(0)
    for g, count in hist.items():
        penalty = g+276 if refined else 10202*g
        score = isqrt((4*GRID**2*N0)//(g*(N0+penalty)))
        assert 0 <= score <= GRID
        numerator += score*count
        direct += 2*count/(arb(g)*(1+arb(penalty)/N0)).sqrt()
    assert abs(direct*GRID-numerator) < hist.total()
    endpoint = lower_kl(numerator)
    # Bound the loss by every proposal position, even composite ones.
    total_weight = (STOP-START)*(Fraction(endpoint, 2*GRID)-Fraction(1, 32000))
    lower_sqrt = Fraction(isqrt(N0*GRID**2), GRID)
    records = 2*lower_sqrt*total_weight
    print("Refined, log risk, observed, lower, records at b=0", refined,
          float(log_risk), float(direct/PROPOSALS), endpoint/GRID, float(records))
    return records


def compare(records, folded=False):
    traffic = []
    for b in range(23):
        targets = 1 << max(0, b-int(folded))
        factor = Fraction(isqrt(targets*GRID**2), GRID)
        table_cost = 2*records*factor/BANDWIDTH_YEAR
        work = RANK*max(0, Fraction(16707, 1000)-b)*SCREEN
        traffic.append((work, table_cost))
    for rate in RATES:
        old, fixed, initial = map(Fraction, rate)
        budget = old-fixed-initial
        first = next(i for i, (work, _) in enumerate(traffic) if work <= budget)
        assert first == 12
        print("Reference, margin, first b, maximum bytes", float(old), float(budget),
              first, float(budget/traffic[first][1]))
        for size in ((12, 13, 14) if folded else (12, 11, 8)):
            best, cut = min((max(work, size*entry), b)
                            for b, (work, entry) in enumerate(traffic))
            total = initial+fixed+best
            print("Bytes, b, b=11 work, b=12 traffic, total, saving %, speedup",
                  size, cut, round(float(traffic[11][0]), 6),
                  round(float(size*traffic[12][1]), 6), round(float(total), 6),
                  round(float(100*(1-total/old)), 6), round(float(old/total), 8))


def main():
    with ctx.workprec(160):
        controls()
        folded_controls()
        hist = sample()
        compare(weighted_records(hist, False))
        records = weighted_records(hist, True)
        compare(records)
        print("Refined with free sign folding")
        compare(records, folded=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable root checks")
    main()
