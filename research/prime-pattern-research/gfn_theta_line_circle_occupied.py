"""Inert-prime support, joint coverage, price checks and exact small controls."""

from decimal import Decimal as D, ROUND_CEILING, localcontext
from fractions import Fraction as F
from itertools import combinations
from math import comb, gcd, isqrt, prod

from gfn_theta_line_circle_output import RECORD, TRAFFIC, margins
from gfn_theta_line_hit_volume import LOW
from gfn_theta_line_lift_price import BITS, DAY, PANEL, TARIFF, YEAR, debit
from gfn_theta_line_linear import FLOOR, rate


DESIGNS = ((43_000_000,), (49_000_000, 160_096_403, 462_000),
           (52_000_000, 166_096_403, 5), (55_000_000,))
SLACK = F(1) + F(1, 2**128)
TAIL = F(1, 100)


def inert_square(bits):
    """Lower bound on the square of the harmonic inert mass through 2^bits."""
    smooth_cut = 100_000
    smooth_loss = F(112, smooth_cut)
    # Cancel pi/4 analytically in the convolution.
    total = (2*bits + smooth_cut)*F(".69315") + 1 + F(4, 3)
    split_square = total * F(".06243971") / 2 * F("1.000223") / (1-smooth_loss)
    return (LOW * bits)**2 / split_square


def support_limit(bits, order):
    mass = inert_square(bits//order)
    # Round down to a thousandth without floating point.
    root = F(isqrt(int(mass*10**6)), 1000)
    assert root**2 <= mass < (root+F(".001"))**2
    moment = SLACK * comb(PANEL, order) / root**order
    lo, hi = order, PANEL
    while hi-lo > 1:
        mid = (lo+hi)//2
        if moment <= TAIL * comb(mid, order):
            hi = mid
        else:
            lo = mid
    assert TAIL*comb(lo, order) < moment <= TAIL*comb(hi, order)
    return hi-1, order, moment/comb(hi, order)


def costs():
    assert RECORD*PANEL/TRAFFIC < 704
    proof = 2*TARIFF*(2*BITS-112_000_000)
    for design in DESIGNS:
        starts, _, _ = margins(*design)
        bits = (starts-128)//2
        normalizer = 800 if design[0] == 43_000_000 else 750
        assert inert_square(bits) > (normalizer*SLACK)**2
        expected = PANEL*SLACK / F(isqrt(int(inert_square(bits)*10**6)), 1000)
        best = min(support_limit(bits, t) for t in range(1, 17))
        cap, order, risk = best
        assert cap < 50_000
        years = (75*DAY + (cap+1)*proof)/YEAR
        print("Shift, expected upper, cap, order, risk, proof years",
              design[0], float(expected), cap, order, float(risk), round(years, 6))
    for rho in (D(1), D(".99")):
        p = rate(26, rho)
        floor = 1-(-PANEL*p).exp()-debit()-D(".01")
        assert floor > FLOOR
        quota = int(((1-FLOOR-debit()).ln()/(1-p).ln()).to_integral_value(rounding=ROUND_CEILING))
        direct = (75*DAY + (quota+1)*proof)/YEAR
        print("Density, net lower, direct quota, direct years", rho, floor, quota, round(direct, 6))


def primes(limit):
    return [n for n in range(2, limit+1) if all(n % d for d in range(2, isqrt(n)+1))]


def harmonic(wheel, limit):
    small = prod(primes(wheel))
    rough = [n for n in range(1, limit+1) if gcd(n, small) == 1]
    remaining = primes(limit)
    split = [n for n in rough if all(n % p for p in remaining if p % 4 == 3)]
    inert = [n for n in rough if all(n % p for p in remaining if p % 4 == 1)]
    assert all(any(n % d == 0 and n//d in split for d in inert) for n in rough)
    sums = {}
    for a in split:
        for b in split:
            sums[a*b] = sums.get(a*b, 0) + 1
    for n, count in sums.items():
        r = sum(2-d % 4 for d in range(1, n+1, 2) if n % d == 0)
        assert count <= r
    return len(rough), len(sums)


def sieve(wheel, limit, starts):
    candidates = [p for p in primes(limit) if p > wheel and p % 4 == 3]
    factor = prod(primes(wheel))//3
    first = 1 if factor % 3 == 1 else 5
    coefficients = range(1, wheel+1, 3)
    survivors = set(range(starts))
    for order, k in enumerate(coefficients, 1):
        survivors = {i for i in survivors if all((1+factor*(first+6*i)*k) % p for p in candidates)}
        denominator = sum(prod(F(order, p-order) for p in group)
                          for r in range(len(candidates)+1) for group in combinations(candidates, r)
                          if prod(group) <= limit)
        assert len(survivors)*denominator <= starts-1+limit**2
        bound = sum(F(1, prod(ds)) for ds in tuples(limit, order, candidates))
        assert bound <= denominator
        assert all(len({-pow(6*factor*h, -1, p)*(1+factor*first*h) % p
                        for h in coefficients[:order]}) == order for p in candidates)
    p = candidates[0]
    count = 2*p**3
    repeated_survivors = count*(p-1)//p
    assert all((1+factor*(first+6*i)) % p == (1+factor*(first+6*i)*(1+3*p)) % p
               for i in range(p))
    assert repeated_survivors*F(p, p-2) > count-1+p*p
    return len(coefficients), len(survivors)


def tuples(limit, order, allowed):
    if order == 0:
        yield ()
        return
    for d in range(1, limit+1):
        k = d
        for p in allowed:
            while k % p == 0:
                k //= p
        if k == 1:
            for tail in tuples(limit//d, order-1, allowed):
                yield (d, *tail)


def labels(lo, hi):
    total = occupied = pairs = hits = 0
    for n in range(lo, hi):
        if n % 24 != 17:
            continue
        count = 0
        for x in range(1, isqrt(n)+1, 2):
            y = isqrt(n-x*x)
            count += x*x+y*y == n and gcd(x, y) == 1
        prime = all(n % p for p in range(2, isqrt(n)+1))
        assert not prime or count == 1
        if count:
            assert all(n % p for p in primes(isqrt(n)) if p % 4 == 3)
        total += 1
        occupied += count > 0
        pairs += count
        hits += prime
    print("Range, slots, occupied, pairs, primes", lo, hi, total, occupied, pairs, hits)
    assert 0 < hits < occupied < pairs


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 40
        costs()
    for wheel, limit in ((5, 35), (7, 43), (11, 47), (13, 53)):
        print("Wheel, harmonic and joint checks", wheel, harmonic(wheel, limit),
              sieve(wheel, limit, 8191))
    labels(12_288, 24_576)
    labels(24_576, 49_152)
    assert gcd(3, 4) == 1 and 3**2 + 4**2 == 5**2
    assert not any(gcd(x, isqrt(17*7**2-x*x)) == 1 and
                   x*x + isqrt(17*7**2-x*x)**2 == 17*7**2
                   for x in range(1, isqrt(17*7**2)+1))
