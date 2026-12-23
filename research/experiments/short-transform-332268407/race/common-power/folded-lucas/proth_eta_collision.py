"""Check additive collisions of odd-order roots in characteristic two."""

from collections import Counter
from fractions import Fraction
from math import gcd
from time import process_time

from flint import fmpz

from proth_eta import X
from proth_eta_band31 import COUNT, EXPONENT, LIVE, STOP


def reduced_gcd(m, h):
    odd = h//(h & -h)
    relation = (X+1)**odd*(X**odd+1)+X**odd
    n = 1+(h << m)
    return (X.pow_mod(n, relation)+1).gcd(relation)


def orbit_period(factor):
    """Return the first Frobenius iterate in the six-element orbit of X."""
    image = X
    for period in range(1, factor.degree()+1):
        image = (image*image) % factor
        if image == X or image == X+1:
            return period
        if (image*X) % factor in (1, X+1):
            return period
        if (image*(X+1)) % factor in (1, X):
            return period
    raise AssertionError("Frobenius failed to return to X")


def check_small():
    samples = hits = 0
    orbit_types = Counter()
    for m in (1, 3, 5):
        for t in range(60):
            h = 2+3*t
            n = 1+(h << m)
            odd = h//(h & -h)
            dense = (X**n+1).gcd((X+1)**n+1)
            assert dense == reduced_gcd(m, h)
            samples += 1
            if not dense.degree():
                continue
            hits += 1
            for factor, exponent in dense.factor()[1]:
                assert exponent == 1
                d = factor.degree()
                period = orbit_period(factor)
                assert 6*period <= 2*odd
                assert d % period == 0 and d//period in (1, 2, 3)
                assert gcd(n, (1 << (3*period))-1) > 1
                # Verify the Frobenius image and its explicit inverse.
                image = X.pow_mod(1 << m, factor)
                assert image.pow_mod(h, factor)*X % factor == 1
                orbit_types[d//period] += 1
    assert set(orbit_types) == {1, 2, 3}
    print("Direct gcds", samples, "collisions", hits, "orbit types", dict(orbit_types))

    # A prime where the target-size argument bounding the order does not apply.
    p = 178_481
    modulus = X**23+X**5+1
    assert fmpz(p).is_prime() and p == 1+(22_310 << 3)
    assert modulus.factor()[1] == [(modulus, 1)]
    root = (X**4+X**3+X**2+X).pow_mod(47, modulus)
    assert root.pow_mod(p, modulus) == (root+1).pow_mod(p, modulus) == 1
    print("Prime control", p, "degree", modulus.degree())


def order_bound(bits):
    last = (bits-1)//28
    return (last+1)*(bits-14*last)


def scale_model(bit_budget, split):
    # Grant all primes through 2^split. Union bound the rest under the model.
    tail = Fraction(bit_budget, split*(1 << split))
    retained = Fraction(STOP.bit_length()-1, split)*(1-tail)
    print("Shared bit bound", bit_budget, "tail", float(tail),
          "modeled gain", float(1/retained), "positions", float(LIVE*retained))
    return retained


def prize_parameters():
    assert STOP == 1 << 31 and LIVE == 5_262_516
    maximum = 3*COUNT-1
    assert maximum < 1 << 28
    assert order_bound(EXPONENT) == 1_970_572_684_356_035
    assert order_bound(EXPONENT) > 2*maximum
    special = []
    for shift in range(1, maximum.bit_length(), 2):
        assert pow(2, EXPONENT+shift, 3) == 1
        q = next(p for p in (5, 17, 257, 65_537, 274_177)
                 if pow(2, EXPONENT+shift, p) == p-1)
        assert fmpz(q).is_prime() and q < STOP
        special.append(q)
    assert len(special) == 14
    print("Order lower bound", order_bound(EXPONENT), "pure-power factors", special)

    limit = maximum//3
    assert limit == 67_108_863 and order_bound(106_180) > 3*limit
    shared = 3*limit*(limit+1)//2
    retained = scale_model(shared, 52)
    assert 1/retained < Fraction(1728, 1000) and LIVE*retained > 3_046_771
    degree = 2*maximum
    general = scale_model(degree*(degree+1)//2, 56)
    assert 1/general < Fraction(1844, 1000) and LIVE*general > 2_854_654


if __name__ == "__main__":
    start = process_time()
    check_small()
    prize_parameters()
    print("CPU seconds", round(process_time()-start, 3))
