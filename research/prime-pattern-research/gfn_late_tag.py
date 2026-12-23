"""A finite-supply oracle test for candidate-dependent large prime factor restrictions."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction
from itertools import product
from math import comb, factorial, prod

from flint import arb, ctx

import gfn_clipped_pool as incidents
import gfn_inverse_price as price
from gfn_bases import DEBIT, FLOOR
from gfn_doubled_order import DEBIT as WITNESS
from gfn_size_conditioning import HEIGHTS, INVENTORY, nominal


TARGET = FLOOR+2*DEBIT+WITNESS
DEGREE = 112


def exact_retries(jobs):
    """Invert the padded binomial tail at the actual conditional incident cap."""
    p = 1-(-arb(str(incidents.ONE))).exp()
    risk = arb(str(incidents.RISK))
    retries = incidents.retry_limit(jobs)

    def tail(j):
        attempts = 318*jobs+j
        return p.beta_lower(j+1, attempts-j, regularized=True)

    assert tail(retries) < risk
    while tail(retries-1) < risk:
        retries -= 1
    assert tail(retries-1) > risk
    overload = max(incidents.overload(jobs, retries, 5))
    assert arb(str(overload))+(318*jobs+retries)*p**8 < risk
    return retries


def annual():
    """Allow one independent windowed replay and stop on a dispute."""
    carry = price.carry
    with redirect_stdout(None):
        fees = carry.prices()
        bill = price.tariff(4, fees)
    terminal = fees[-1]
    replay = carry.window_price(terminal)
    assert TARGET == D(".504091771761")
    for mixed, plain in ((D("6.450033048"), D("6.313053088")),
                         (D("7.252794350"), D("7.198244317"))):
        assert mixed >= plain
        primary = bill.overhead+((carry.MIXED-3*carry.L)*mixed+(carry.PLAIN+3*carry.L)*plain)/1000
        retry = bill.retry+D("1.05")*(carry.SPAN*mixed/1000+3*terminal)
        print("Mixed ms, primary, replay and retry seconds", mixed, *(round(z, 9)
              for z in (primary, replay, retry)))
        for jobs in range(10, 15):
            attempts = incidents.retry_limit(jobs)
            used = 10_800+replay+jobs*primary+attempts*retry
            spare = price.YEAR-used
            print("Quota, retries, bill, spare s, spare s/row", jobs, attempts, round(used, 6),
                  round(spare, 6), round(spare/INVENTORY, 9))
            exact = exact_retries(jobs)
            revised = used-(attempts-exact)*retry
            remaining = price.YEAR-revised
            print("Exact reserve, bill, spare s, spare s/row", exact, round(revised, 6),
                  round(remaining, 6), round(remaining/INVENTORY, 9))
            if remaining < 0:
                break


def dickman():
    """Return directed density values using Taylor expansions on half-unit intervals."""
    constant = (-arb.const_euler()).exp()
    initial = [arb(1)]+[arb(0)]*DEGREE
    coeffs = [initial, initial]
    remainder = arb(0, arb(2)**-DEGREE)
    for j in range(2, 16):
        row = [sum(coeffs[-1])+remainder]
        previous = coeffs[j-2]
        for n in range(1, DEGREE+1):
            row.append(-(previous[n-1]+(n-1)*row[-1])/(j*n))
        coeffs.append(row)

    def density(x):
        index = (2*x).floor().unique_fmpz()
        assert index is not None and 0 <= index < len(coeffs)
        i = int(index)
        z = 2*x-i
        value = arb(0)
        for c in reversed(coeffs[i]):
            value = value*z+c
        return constant*(value+remainder)

    assert density(arb(2)).contains(constant*(1-arb(2).log()))
    assert density(arb(7)) > 0
    return density


def tail_error():
    # Exponential Markov at 4, geometric majorant after degree 36.
    terms = [arb(4)**n/(n*factorial(n)) for n in range(1, 37)]
    upper = sum(terms)+terms[-1]/8
    error = (upper-64).exp()
    assert error < arb("1e-19")
    return error


def tag_ratio(u, bits, height, density, error):
    """Enclose the ratio of accepted composites to singleton density."""
    r = bits*u/height
    radius = 16*r
    assert 0 < r < arb(".001") and 2+radius < u < 8

    def correction(x):
        # Return bounds on G(x)-F(x), with G from the truncated process.
        f = density(x)
        low = (x*f-(radius+r)*density(x-radius-r)-radius*density(x-1)-error)/x
        high = (x*f+radius*(f+density(x-1-radius))+error)/(x-radius)
        assert 0 < low < high
        return r*low*(1-65*error/4), r*high+error

    first = correction(u-1)
    last = correction(u-r)
    central = u*density(u)
    low = (central+last[0]-first[1]-r*density(u-r))/r
    high = (central+last[1]-first[0]-r*density(u))/r
    assert 0 < low < high
    return low, high


def hit(n, k, prime, accepted):
    """Condition on the number of tagged rows, with no replacement across jobs."""
    assert 0 < prime < accepted < 1 and 0 < k <= n
    miss = 1-prime/accepted
    mass = (1-accepted)**n
    failure = miss**k
    for count in range(k):
        failure += mass*(miss**count-miss**k)
        mass *= (n-count)*accepted/((count+1)*(1-accepted))
    return 1-failure


def controls():
    """Compare tagged supply to direct ternary rows and a weighted cycle recurrence."""
    paths = 0
    for n in range(1, 7):
        for prime, accepted in ((Fraction(1, 9), Fraction(4, 9)),
                                (Fraction(1, 6), Fraction(1, 2))):
            weights = (1-accepted, accepted-prime, prime)
            observed = [0]*n
            for labels in product(range(3), repeat=n):
                sequence = [z for z in labels if z]
                if 2 in sequence:
                    rank = sequence.index(2)
                    observed[rank] += prod(weights[z] for z in labels)
                paths += 1
            for k in range(1, n+1):
                assert sum(observed[:k]) == hit(n, k, prime, accepted)
    print("Ternary controls", paths)
    count = 0
    for n in range(5, 20):
        for b in range(1, min(5, n//2)+1):
            for cutoff in range(b, n-b+1):
                # Build exp(sum x^i/i) by adjoining one allowed length at a time.
                coeff = [Fraction(1)]+[Fraction(0)]*n
                for i in range(b, cutoff+1):
                    for j in range(n, i-1, -1):
                        coeff[j] += sum(coeff[j-m*i]/(i**m*factorial(m)) for m in range(1, j//i+1))
                assert n*coeff[n] == sum(coeff[n-cutoff:n-b+1])
                count += 1
    print("Discrete marked-increment controls", count)


def study():
    density = dickman()
    error = tail_error()
    target = arb(str(TARGET))
    n = INVENTORY
    for height in HEIGHTS:
        baseline = nominal(height, 44)
        for stress in (arb(1), arb(99)/100):
            prime = stress*baseline
            occupied = 1-(1-prime)**n
            needed = (1-(1-target)**(arb(1)/n))/prime
            print("Height, density, gross ceiling, minimum recall",
                  height, stress.str(6), occupied.str(14), needed.str(14))
            for jobs in (11, 12, 13):
                def success(cutoff):
                    low, high = tag_ratio(arb(height)/cutoff, arb(44), height, density, error)
                    return (hit(n, jobs, prime, prime+baseline*high),
                            hit(n, jobs, prime, prime+baseline*low))

                lo, hi = 48_000_000, 54_000_000
                while hi-lo > 1:
                    mid = (lo+hi)//2
                    low, high = success(mid)
                    if low >= target:
                        lo = mid
                    else:
                        assert high < target
                        hi = mid
                passed, failed = success(lo)[0], success(hi)[1]
                assert passed >= target > failed
                ratio = tag_ratio(arb(height)/lo, arb(44), height, density, error)[1]
                accepted = prime+baseline*ratio
                print("k, highest cutoff, passing and next gross, expected tags, purity",
                      jobs, lo, *(x.str(14) for x in (passed, failed, n*accepted, prime/accepted)))

    # Confirm the free 13-test pilot on both supports, keeping the same original inventory.
    height = HEIGHTS[0]
    prime = nominal(height, 44)
    for bits, low, high in ((arb(44), 50_842_145, 50_842_267),
                            (83+(arb(5)/4).log()/arb(2).log(), 52_497_273, 52_497_510)):
        for cutoff, side in ((low, 1), (high, 0)):
            ratio = tag_ratio(arb(height)/cutoff, bits, height, density, error)[side]
            gross = hit(n, 13, prime, prime*(1+ratio))
            assert gross > arb(".5") if side else gross < arb(".5")
            print("Free k=13 depth, cutoff, gross", bits.str(13), cutoff, gross.str(14))

    height = HEIGHTS[-1]
    ratio = tag_ratio(arb(7), arb(44), height, density, error)[1]
    baseline = nominal(height, 44)
    prime = baseline*99/100
    tagged = prime+baseline*ratio
    recall = arb(95)/100
    print("u=7 expected tagged, purity", (n*tagged).str(14), (prime/tagged).str(14))
    for jobs in (11, 12, 13):
        lo, hi = 0, 10_000_000

        def score(ticks):
            accepted = recall*tagged+(1-tagged)*ticks/10**12
            return hit(n, jobs, prime*recall, accepted)

        while hi-lo > 1:
            mid = (lo+hi)//2
            if score(mid) >= target:
                lo = mid
            else:
                hi = mid
        assert score(lo) >= target > score(hi)
        negatives = (arb(".05").log()/(1-arb(lo)/10**12).log()).ceil().unique_fmpz()
        print("k, passing false-positive rate per trillion, zero-error negatives",
              jobs, lo, negatives)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable supply, threshold and cost checks")
    with localcontext() as context, ctx.workprec(192):
        context.prec = 60
        annual()
        controls()
        study()
