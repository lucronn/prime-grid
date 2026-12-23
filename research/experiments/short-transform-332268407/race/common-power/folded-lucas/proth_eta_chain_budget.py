"""Check short circuit restrictions and reprice a hypothetical checkpoint path."""

from decimal import Decimal, localcontext
from fractions import Fraction
from math import isqrt, lcm

from proth_eta_gates import CHECK, COST, N, TEST, YEAR, as_decimal, depths, workload


PRIMES = (2_147_483_857, 2_147_484_331, 2_147_483_713)
EXCEPTIONS = {2: set(), 3: {2}, 5: {2, 3, 4}, 6: {2, 3, 4}, 24: {2, 4, 6}}


def factors(n):
    for p in range(2, isqrt(n)+1):
        if p*p > n:
            break
        if n % p == 0:
            yield p
            while n % p == 0:
                n //= p
    if n > 1:
        yield n


def order(a, p):
    d = p-1
    for q in factors(p-1):
        while d % q == 0 and pow(a, d//q, p) == 1:
            d //= q
    assert pow(a, d, p) == 1
    assert all(pow(a, d//q, p) != 1 for q in factors(d))
    return d


def witnesses():
    for p in PRIMES:
        assert (1 << 31) < p < (1 << 48)
        assert list(factors(p)) == [p] and p % 6 == 1
    for a in EXCEPTIONS:
        orders = [order(a, p) for p in PRIMES]
        assert lcm(*orders) > 1 << 78
        print("Base, orders, lcm", a, orders, lcm(*orders))
    for a, p in zip((3, 5, 6, 24), PRIMES+(PRIMES[0],)):
        d = (p-1)//3
        assert pow(a, d, p) == 1
        for y in EXCEPTIONS[a]:
            assert pow(y, d, p) != 1


def growth():
    # Two separate additions after the height reaches 30.
    assert Fraction(31, 30)**2/2 < Fraction(55, 100)
    # The single critical addition has previous log-height > 92.
    assert Fraction(55, 100)*Fraction(92, 93) > Fraction(544, 1000)
    assert 6**1000 < 2**(44*64)

    states = {frozenset([0, 1])}
    for i in range(1, 7):
        states = {state | {value}
                  for state in states for x in state for y in state
                  for value in (x+y, abs(x-y), x*y)}
        strong = [s for s in states if max(s)**1000 > 2**(544*(1 << (i-1)))]
        if i == 6:
            assert len(strong) == 27
            for s in strong:
                for a, exceptions in EXCEPTIONS.items():
                    powers = {a**j for j in range(1, (1 << (i-1))+1)}
                    if max(s) in powers and s <= {0, 1} | exceptions | powers:
                        break
                else:
                    raise AssertionError(s)
        print("Gates, reachable sets, above threshold", i, len(states), len(strong))


def schedule():
    cutoffs = depths()
    assert cutoffs[0] == 48 and len(cutoffs) == 502
    assert Fraction(550, 1000)/(1-Fraction(501, 2**48)) < Fraction(551, 1000)
    counts = []
    for j, b in enumerate(cutoffs, 1):
        # The required log height is strictly greater than (2b-4)2^b.
        extra = ((1000*(2*b-4))//551).bit_length()
        assert 551*(1 << (extra-1)) <= 1000*(2*b-4) < 551*(1 << extra)
        counts.append(b+j+1+extra)
    assert all(x < b for x, b in zip(counts, cutoffs[1:]))
    print("First prefix lengths and last", counts[:10], counts[-1])
    prices = [as_decimal(COST)*(b-a)+Decimal("0.010") for a, b in zip([0]+counts, counts)]
    mean, cap, calls = workload(prices, cutoffs)
    assert cap == 21_947_324
    print("Mean, unoptimized cap, residual seconds", float(mean), cap, YEAR-CHECK-4*TEST-cap)

    # Price the same illustrative path with a different exponential-moment parameter.
    total = sum(prices)
    scale = Decimal("0.95")/total
    moment = Decimal(1)
    elapsed = Decimal(0)
    for before, price in zip([31]+cutoffs, prices):
        moment += Decimal(31)/before*(((elapsed+price)*scale).exp()-(elapsed*scale).exp())
        elapsed += price
    revised = int((N*moment.ln()+Decimal(50).ln())/scale)+1
    assert revised == 21_946_412 and calls > 23_118_099
    print("Adjusted cap and residual seconds", revised, YEAR-CHECK-4*TEST-revised)


if __name__ == "__main__":
    witnesses()
    growth()
    with localcontext() as context:
        context.prec = 55
        schedule()
