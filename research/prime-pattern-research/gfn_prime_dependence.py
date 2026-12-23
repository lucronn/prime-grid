"""Finite prime-count moments and correlated local strikes after screening."""

from contextlib import redirect_stdout
from decimal import Decimal as D, ROUND_CEILING, localcontext
from fractions import Fraction
from functools import cache
from itertools import product
from math import comb

import gmpy2 as mp
from flint import fmpz

import gfn_cost_order as aggregate
import gfn_doubled_order as grid
import gfn_survival_product as units
import gfn_valuation_order as order
from gfn_bases import DEBIT, FLOOR, YEAR
from gfn_joint_quota import Terms


ALPHA = D(".3712")
VARIANCE = D(".769")
DEBITS = 2*DEBIT+order.EXTRA+units.RISK
TAIL = D(169)/((1 << 55)-1)
RATES = ((D(1), 1660855, D("110229.84819169"), D("110437.91")),
         (D(".99"), 1677632, D("111315.97479306"), D("111575.65")))


def local_controls():
    xs = (64513, 64553)
    ys = (52009, 52021)
    k = (1 << 55)+8
    q = 1+(k << 24)
    assert fmpz(q).is_prime() and all(fmpz(r).is_prime() for r in xs+ys)
    shallow = grid.progression_primes(2*grid.L, 1 << 32)
    assert len(shallow) == 24
    for x, y in product(xs, ys):
        d = x*y
        assert x in grid.LEFT and y in grid.RIGHT and grid.LOW <= d <= grid.HIGH
        assert all(pow(d << grid.SHIFT, grid.L, r) != r-1 for r in shallow)
        assert mp.jacobi(d, q) == 1
    # In a four-cycle the last edge is forced by any three consistent equalities.
    tested = 0
    for h in (3, 4, 5, 7, 8):
        counts = [0]*16
        for a, b, c, d in product(range(h), repeat=4):
            mask = sum(1 << i for i, z in enumerate((a+c, a+d, b+c, b+d)) if z % h == 0)
            counts[mask] += 1
        for other in range(16):
            actual = sum(count for mask, count in enumerate(counts) if (mask & other) == other)
            independent = h**(4-other.bit_count())
            assert actual == (h if other == 15 else independent)
            assert abs(actual-independent) <= h*h
            tested += 1
    assert TAIL < D("4.7e-15")
    print("Cycle, masks, tail bound", q, tested, TAIL)


def polynomial(t, p, degree, epsilon):
    """Bonferroni lower polynomial for the specified one-sided moment errors."""
    return sum(((-1)**(j+1)-epsilon)*comb(t, j)*p**j for j in range(1, degree+1))


def inversion_controls():
    cases = moments = failures = 0
    p = Fraction(1, 19)
    for d, eps in product((2, 4, 6, 8, 10), (Fraction(0), Fraction(1, 200))):
        scores = []
        for t in range(14):
            target = [Fraction(1)]+[(1+(-1)**j*eps)*comb(t, j)*p**j for j in range(1, d+1)]
            law = [sum((-1)**(j-i)*comb(j, i)*target[j] for j in range(i, d+1))
                   for i in range(d+1)]
            assert min(law) >= 0 and sum(law) == 1
            for j in range(d+1):
                assert sum(comb(i, j)*law[i] for i in range(d+1)) == target[j]
                moments += 1
            score = polynomial(t, p, d, eps)
            assert score == 1-law[0]
            if not eps and t > d:
                last = law[1]/(t*law[0]+law[1])
                assert last < p
                failures += 1
            scores.append(score)
            cases += 1
        delta = [b-a for a, b in zip(scores, scores[1:])]
        assert min(delta) > 0 and delta == sorted(delta, reverse=True)
    print("Exact count laws, reconstructed moments, final hazard failures", cases, moments, failures)


def pair_limit(s, p):
    # A fixed-size uniform sample from the shallow list satisfies all prefix moments.
    mu = s*p
    second = s*(s-1)*p*p
    j = int((second/mu).to_integral_value(rounding=ROUND_CEILING))
    assert j in (1, 2)
    high = (second-(j-1)*mu)/(j+1)
    low = mu-second/j
    assert min(high, low, 1-high-low) >= 0
    assert abs(j*low+(j+1)*high-mu) < D("1e-48")
    assert abs(j*(j-1)*low+j*(j+1)*high-second) < D("1e-48")
    assert high+low-DEBITS < FLOOR
    print("Pair-only full supply, mean, support, gross, net", s, round(mu, 9), (0, j, j+1),
          round(high+low, 12), round(high+low-DEBITS, 12))


def prime_rate(rate):
    return D("1.781072417990198")*79*rate/aggregate.HEIGHT


def sign_law(rate):
    return Terms(supply=ALPHA*79/32, spread=VARIANCE, rate=rate)


def compare(menu, retry, fixed):
    mean = ALPHA*grid.LIVE
    supply = int(mean.to_integral_value(rounding=ROUND_CEILING))
    assert 1-D(supply)/grid.LIVE < VARIANCE
    law = sign_law(D(1))

    @cache
    def quote(n):
        budget, extra, _ = menu.charge(n, law)
        fill = 1-(extra+order.hinge(n, mean, VARIANCE))/n
        cap = order.pool.retry_limit(n, reserved=7*grid.SLOTS)
        years = (budget+retry*cap+fixed+order.ORDER_FEE)/YEAR+aggregate.SCREEN
        return fill, years, cap

    def check(n):
        with redirect_stdout(None):
            assert aggregate.check_pressure(n) == quote(n)[2]

    for rate, baseline, expected, limit in RATES:
        p = prime_rate(rate)
        pair_limit(supply, p)
        assert 1_700_000*p < D(".73")
        fill, old_price, _ = quote(baseline)
        before = (1-(1-p)**(baseline-1))*quote(baseline-1)[0]-DEBITS
        local = (1-(1-p)**baseline)*fill-DEBITS-TAIL
        check(baseline)
        assert before < FLOOR <= local and abs(old_price-expected) < D("1e-7")
        print("Rate, local score, cost, pair-only score at quota", rate, round(local, 13),
              round(old_price, 8), round(polynomial(baseline, p, 2, 0)*fill-DEBITS, 13))

        lo, hi = baseline, baseline+10000
        while hi-lo > 1:
            mid = (lo+hi)//2
            if quote(mid)[1] <= limit:
                lo = mid
            else:
                hi = mid
        assert quote(lo)[1] <= limit < quote(hi)[1]
        check(lo)
        affordable = lo
        print("Matched bill, maximum jobs, years", limit, affordable, round(quote(lo)[1], 8))
        for degree in (4, 6, 8, 10):
            base = polynomial(affordable, p, degree, 0)
            slope = base-polynomial(affordable, p, degree, 1)
            tolerance = (base-(FLOOR+DEBITS)/quote(affordable)[0])/slope
            print("Degree, allowable ppm", degree, round(tolerance*1_000_000, 5))
            for epsilon in (D(0), D(".0001")):
                def score(n):
                    return polynomial(n, p, degree, epsilon)*quote(n)[0]-DEBITS

                # The inverse score with fixed fill proposes an adjacent pair cheaply.
                n = baseline
                for _ in range(4):
                    residual = FLOOR-score(n)
                    derivative = polynomial(n+1, p, degree, epsilon)-polynomial(n, p, degree, epsilon)
                    n += int((residual/(derivative*quote(n)[0])).to_integral_value(rounding=ROUND_CEILING))
                assert baseline <= n <= 1_700_000
                assert score(n-1) < FLOOR <= score(n)
                check(n)
                _, years, cap = quote(n)
                if degree == 8 and not epsilon:
                    assert years-old_price < 10
                print("ppm, n, prior, score, retries, years, excess", int(epsilon*1_000_000), n,
                      round(score(n-1), 13), round(score(n), 13), cap,
                      round(years, 8), round(years-old_price, 8))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with localcontext() as context:
        context.prec = 55
        local_controls()
        inversion_controls()
        _, _, _, menu, retry, fixed = units.price_inputs()
        compare(menu, retry, fixed)
