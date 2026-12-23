"""Joint primitive support on the same eight discriminants, at every slot."""

from fractions import Fraction as F
from math import comb, factorial, gcd, isqrt, prod

from gfn_theta_line_circle_occupied import DESIGNS, SLACK, TAIL, margins
from gfn_theta_line_hit_volume import LOW, exp_interval
from gfn_theta_line_lift_price import BITS, DAY, PANEL, TARIFF, YEAR, Y
from structure import primes_through


FORMS = (4, 8, 7, 11, 19, 43, 67, 163)


def products():
    """Uniform upper bounds on allowed reciprocal products at seven and eight forms."""
    for n, bits in ((6, 19), (7, 26), (8, 33)):
        assert 8*prod(FORMS[2:n]) < 2**bits
    log_two = F(".69315")
    endpoint = 1 / (F(".69314")*55_000_000)
    assert F(61_548_097-33, 7*2**23) < F(17, 16)
    eight = (29*log_two + F(1, 16) + endpoint)/128 + F(1, Y)
    seven = (25*log_two + F(1, 16) + endpoint)/64 + F(1, Y)
    assert F(61_548_097-26, 7*2**23) < F(17, 16)
    assert exp_interval(eight)[1] < F("1.171")
    assert exp_interval(seven)[1] < F("1.313")
    print("Log-product ceilings, seven and eight", float(seven), float(eight))


def cap(bits, order, bound, simplex):
    volume = factorial(order) if simplex else order**order
    moment = SLACK * comb(PANEL, order) * volume * (bound/(LOW*bits))**order
    lo, hi = order, PANEL
    while hi-lo > 1:
        mid = (lo+hi)//2
        if moment <= TAIL*comb(mid, order):
            hi = mid
        else:
            lo = mid
    assert TAIL*comb(lo, order) < moment <= TAIL*comb(hi, order)
    return hi-1, order, moment/comb(hi, order)


def prices():
    proof = 2*F(TARIFF)*(2*BITS-112_000_000)
    remaining = YEAR-75*DAY-2*proof
    for design in DESIGNS:
        bits = (margins(*design)[0]-128)//2
        assert 55_000_000 < bits-33 and bits <= 61_548_097
        print("Common shift, harmonic bits", design[0], bits)
        for forms, bound in ((7, F("1.313")), (8, F("1.171"))):
            mean = PANEL*SLACK*bound/(LOW*bits)
            cube = min(cap(bits, j, bound, False) for j in range(1, 17))
            size, order, risk = min(cap(bits, j, bound, True) for j in range(1, 17))
            assert size < cube[0] and risk <= TAIL
            if forms == 8:
                assert mean < 6 and size <= 36 and cap(bits, 6, bound, True)[0] == size
            years = (75*DAY+(size+1)*proof)/YEAR
            print("Forms, mean upper, cube cap, simplex cap, order, risk, years, seconds/slot",
                  forms, float(mean), cube[0], size, order, float(risk), float(years), float(remaining/size))


def split(prime, disc):
    return pow(-disc, (prime-1)//2, prime) == 1


def norm_count(n, disc):
    """Count primitive lattice pairs by the discriminant formula."""
    linear = disc % 2
    limit = isqrt(4*n//disc)
    count = 0
    for y in range(-limit, limit+1):
        square = 4*n-disc*y*y
        root = isqrt(square)
        if root*root == square:
            for z in {root, -root}:
                if (z-linear*y) % 2 == 0:
                    count += gcd((z-linear*y)//2, y) == 1
    divisor = 8 if disc == 4 else 4
    assert count % divisor == 0
    return count//divisor


def labels():
    primes = primes_through(100_000)
    allowed = [p for p in primes if p % 8 == 1 and all(split(p, d) for d in FORMS)]
    assert len(allowed) >= 5
    p, q = allowed[:2]
    controls = [p, p*p, p*q]
    # All inputs are character-positive. An inert square still blocks primitivity.
    bad = [r for r in primes if 3 <= r < 100 and r not in FORMS and r not in allowed]
    controls.extend(p*r*r for r in bad)
    masks = []
    for n in controls + allowed[2:]:
        divisors = {r for r in primes if r*r <= n and n % r == 0}
        rest = n
        for r in divisors:
            while rest % r == 0:
                rest //= r
        if rest > 1:
            divisors.add(rest)
        counts = [norm_count(n, d) for d in FORMS]
        for d, count in zip(FORMS, counts):
            assert count == (2**(len(divisors)-1) if all(split(r, d) for r in divisors) else 0)
        masks.append(counts)
    assert masks[:3] == [[1]*8, [1]*8, [2]*8]
    assert not any(all(row) for row in masks[3:len(controls)])
    assert all(map(any, zip(*masks[3:len(controls)])))
    positive = [sum(c > 0 for c in col) for col in zip(*masks)]
    joint = sum(all(row) for row in masks)
    assert prod(positive) != joint*len(masks)**7
    assert sum(prod(row) for row in masks) < prod(sum(col) for col in zip(*masks))
    print("First split primes, rows, joint hits, per-form hits", p, q, len(masks), joint, positive)


def simplex():
    for size in (43, 112, 216, 625):
        bad = [p for p in primes_through(size) if p > 5 and not all(split(p, d) for d in FORMS)]
        support = {1: 1}
        for p in bad:
            for value, radical in list(support.items()):
                n = value*p
                while n <= size:
                    support[n] = radical*p
                    n *= p
        weights = {1: F(1)}
        for order in range(1, 5):
            new = {}
            for u, amount in weights.items():
                for v in support:
                    if u*v <= size:
                        new[u*v] = new.get(u*v, 0) + amount/v
            groups = {}
            for n, amount in new.items():
                key = support[n]
                groups[key] = groups.get(key, 0) + amount
            for key, mass in groups.items():
                assert mass <= prod(F(order, p-order) for p in bad if key % p == 0)
            weights = new
        print("Cut, supported products, radicals", size, len(weights), len(groups))


if __name__ == "__main__":
    products()
    prices()
    labels()
    simplex()
