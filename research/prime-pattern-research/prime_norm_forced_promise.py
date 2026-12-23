"""Small and directed checks for the forced singleton progression argument."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, permutations, product
from math import comb, factorial, gcd, isqrt, prod
from operator import xor

from prime_norm_half_rounds import L, U, WHEEL
from prime_norm_prefix_rank import crt
from prime_norm_public_sieve import prime
from prime_norm_slope_order import BITS, inert_supply
from theta_decode import Field


LOW = 2**35
BAND = 677_000_000
POOL = 4_550_000
SLOTS = 2**22
HALF = BITS-1
GUARDS = (11, 17, 23, 29)


def physical():
    h = SLOTS-1
    rho = U/L
    assert inert_supply(35, 36) > BAND
    assert 36*POOL+100 < HALF and 2*36*2000+100 < HALF
    assert 36*h+100 < BITS-32
    assert 2*35*h > HALF  # A sieve at the full product incurs a huge factor.
    small = [4*comb(h, t)*F(2**(72*t), 2**740)/rho**2 for t in range(1, 9)]
    assert sum(small[:7]) < F("9.2e-15") and small[7] > 1
    slack = 1+F(1, 2**100)
    middle = slack*F(h, BAND)**8/rho
    high = slack*F(h, POOL)**2000/rho
    harmonic = F(h, LOW-1)
    model_tail = harmonic**8/factorial(8)/(1-harmonic/9)
    variance = sum(small[:7])+2*(middle+high+model_tail)
    assert variance < F("3.25e-11") < F(1, 2**34)
    print("supply", inert_supply(35, 36), "small, eighth control, middle, high, model, total",
          *(float(v) for v in (sum(small[:7]), small[7], middle, high, model_tail, variance)))
    # Exclude slopes with >=40 divisors; use at most 2^35 band integers of size >2^35.
    many = F(1, factorial(40))+F(1, 2**200)
    assert 36*40+200 < BITS-32
    permitted = 1-F(40*h, BAND)
    assert permitted > F(".75")
    coarse = many+SLOTS*slack*F(1, 2**34)/(F(3, 4)**2*F(".7"))
    refined = many+SLOTS*slack*variance/(F(3, 4)**2*permitted)
    assert refined < coarse < F(1, 2**10)
    print("permitted, all-target upper, coarse", float(permitted), float(refined), float(coarse))
    for width in (2**21-1, SLOTS-1, SLOTS):
        others = width-1
        length = HALF-36*others
        ratio = 2*slack/(WHEEL*(length-36)*F(".69314")*rho)
        lift = ratio*F(others, LOW)/(1-F(others, LOW))
        assert lift < F(".005372")
        assert (F(1, 4)-lift)*rho > F(1, 2**34)
        exponent = length-34
        assert exponent < inert_supply(25, 33)-1
        assert exponent-others > 10_000_000
        print("slots, length log, lift, order log", width, length, float(lift), exponent-others)


def positive_count(label):
    return sum(3*isqrt((label-4*x*x)//3)**2 == label-4*x*x
               for x in range(1, isqrt((label-3)//4)+1))


def progression():
    stats = Counter()
    for target, guards in product(range(3), permutations(GUARDS, 2)):
        slots = [j for j in range(3) if j != target]
        period = prod(guards)
        seen = set()
        for b in range(period):
            delta = 23+b
            offsets = [127+480*(target*23+(j-target)*delta) for j in slots]
            x = crt([-offset*pow(480, -1, p) for p, offset in zip(guards, offsets)], guards)
            assert x not in seen
            seen.add(x)
            assert gcd(127+480*(target*23+x), period) == gcd(delta, period)
            stats["classes"] += 1
            stats["nonunit"] += gcd(delta, period) != 1
            for p, offset in zip(guards, offsets):
                base = offset+480*x
                step = 480*period
                assert base % p == 0
                lift = -(base//p)*pow(step//p, -1, p) % p
                for t in range(2, 2+p):
                    label = base+step*t
                    assert label > 0 and (label % (p*p) == 0) == (t % p == lift)
                    stats["terms"] += 1
                    stats["lift"] += t % p == lift
                    if b < 6 and (t == 2 or t % p == lift):
                        count = positive_count(label)
                        assert not count or t % p == lift
                        stats["norm checks"] += 1
                        stats["odd if unguarded"] += count % 2
        assert len(seen) == period
    assert stats["nonunit"] and stats["odd if unguarded"]
    print("CRT", dict(stats))


def centered_energies():
    # Exact Parseval through bucket counts, avoiding numerical Fourier roundoff.
    length = 4096
    anchors = [x for x in range(length, 2*length) if prime(127+480*x)]
    rho = F(len(anchors), length)
    assert all(gcd(127+480*x, prod(GUARDS)) == 1 for x in anchors)
    centered = {}
    exact = {}
    for size in range(5):
        for subset in combinations(GUARDS, size):
            key = frozenset(subset)
            modulus = prod(subset)
            units = prod(p-1 for p in subset)
            bins = Counter(x % modulus for x in anchors)
            raw = F(modulus*sum(v*v for v in bins.values()), length**2)
            centered[key] = raw-rho**2*F(modulus, units)
            exact[key] = centered[key]-sum(v for div, v in exact.items() if div < key)
            assert exact[key] >= 0
            if size:
                assert raw-rho**2 > centered[key]
    tests = 0
    for pool_size in range(1, 5):
        for pool in combinations(GUARDS, pool_size):
            for h in range(1, pool_size+1):
                measured = sum(centered[frozenset(sub)] for sub in combinations(pool, h))/comb(pool_size, h)
                predicted = sum(value*F(comb(h, len(div)), comb(pool_size, len(div)))
                                for div, value in exact.items() if div <= set(pool))
                assert measured == predicted
                tests += 1
    joint = sum(value for div, value in exact.items() if len(div) >= 2)
    assert joint > 0 and F(comb(2, 2), comb(4, 2)) != F(2, 4)**2
    print("energies", len(anchors), len(exact), "projections", tests, "higher", float(joint))


def twists():
    field = Field(4)
    roots = [field.generator(p) for p in (3, 5)]
    checks = lost = 0
    for a, b, t in product(range(3), range(5), range(30)):
        x, y = [field.power(z, t-c) for z, c in zip(roots, (a, b))]
        mask = field.mul(1 ^ x, 1 ^ y)
        assert mask == reduce(xor, (1, x, y, field.mul(x, y)))
        assert bool(mask) == (t % 3 != a and t % 5 != b)
        checks += 1
        lost += bool(1 ^ x) and not mask
    assert lost
    print("twists", checks, "unmasked by omitting a term", lost)


if __name__ == "__main__":
    physical()
    progression()
    centered_energies()
    twists()
