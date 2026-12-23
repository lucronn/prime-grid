"""Independent short bases for the divisor-family gcd. Run only small gcds."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import factorial, gcd, isqrt, log2, prod

from flint import ctx, fmpz

from proth_divisor_count import M, PRIMES, divisors


TRIALS = 44
BASE_BITS = 83_310_391
SMOOTH_BITS = 36_222_000
MOMENT = 512


def budget():
    e = M+prod(PRIMES).bit_length()
    s = BASE_BITS
    r = MOMENT
    assert e == 332_192_986 and len(PRIMES) == 27 and all(p % 6 == 1 for p in PRIMES)
    assert 2*s < M and 1+5*s < 2**29
    # U = floor(X/(2^64 V)), V = ceil(q^(1/1024)).
    assert 2*r*(s-66) > e+1024
    # Raise the normalized character discrepancy from the averaged part
    # to 2r before checking the power-of-two bounds.
    assert 2*r == 1024 and r**(2*r)+2*r < 2**9217
    exponent = 2*r*(87+9217+66-2*s)+(r+1)*(e+1024)
    assert exponent < -180*(2*r)**2
    assert Fraction(4097, 4096)**TRIALS < Fraction(102, 100)
    main = Fraction(102*2**27, 100*6**TRIALS)*(1+Fraction(6, TRIALS-1))
    rare = Fraction(1, 1 << (49*TRIALS-178-1024))
    # Fifth products and fourth powers of the probability bound.
    assert TRIALS >= 40
    excess = 4*24*29+3
    assert excess == 2787
    terms = (e+4*(e-5*s), 27-4*M, 27-3*1024)
    assert all(excess+term <= -258 for term in terms)
    error = main+rare+Fraction(1, 2**256)
    assert error < Fraction(1, 2**86) and 28*error < Fraction(1, 2**81)
    print("Seed bits per base and total", s, s*TRIALS)
    print("Error log2 bounds, one and 28 calls", log2(error), log2(28*error))
    # Bound log(log X / log Y) by 0.833 and use log(2) > 1/2.
    assert 10*s < 23*SMOOTH_BITS
    assert sum(Fraction(833, 1000)**i/factorial(i) for i in range(8)) > Fraction(23, 10)
    smooth = 1-Fraction(833, 1000)-Fraction(8, SMOOTH_BITS)
    assert smooth > Fraction(16699, 100000) > Fraction(1, 6)+Fraction(1, 2**62)
    print("Smooth base bits and fraction lower bound", SMOOTH_BITS, float(smooth))


def exact_batches():
    """Count all independent base strings by propagating gcd multiplicities."""
    for m, factors in ((4, ()), (4, (7,)), (4, (13,)), (6, (13,)),
                       (6, (7, 13)), (8, (7,))):
        E = prod(factors) << m
        R = (3**(E//2)+1)//2
        length = 1 << (m-1)
        values = [gcd(R, pow(a, E, R)-1) for a in range(1, length+1)]
        frequencies = Counter(values)
        counts = {R: 1}
        for step in range(1, TRIALS+1):
            following = Counter()
            for old, weight in counts.items():
                for value, multiplicity in frequencies.items():
                    following[gcd(old, value)] += weight*multiplicity
            counts = following
            if step == 2:
                assert counts == Counter(gcd(a, b) for a, b in product(values, repeat=2))
        numbers = [1+(h << m) for h in divisors(factors)]
        target = prod(n for n in numbers if fmpz(n).is_prime())
        assert sum(counts.values()) == length**TRIALS
        assert target in counts and all(value % target == 0 for value in counts)
        assert gcd(*(values[p-1] for p in range(2, length+1) if fmpz(p).is_prime())) == target
        bad = length**TRIALS-counts[target]
        print("m, factors, target, gcd outcomes, log2 error",
              m, factors, target, len(counts), log2(bad)-TRIALS*(m-1))


def local_roots():
    for modulus, E, size in ((193, 16, 16), (1249, 208, 208), (4993, 832, 832),
                             (17**2, 16, 16), (113**2, 112, 112)):
        roots = [a for a in range(1, modulus) if pow(a, E, modulus) == 1]
        assert len(roots) == size
        if isqrt(modulus)**2 != modulus:
            assert fmpz(modulus).is_prime() and pow(3, E//2, modulus) == modulus-1
            assert (modulus-1)//size >= 6
        else:
            assert fmpz(isqrt(modulus)).is_prime() and size == isqrt(modulus)-1
        X = 32
        good = [a for a in roots if a <= X]
        products = Counter(prod(values) for values in product(good, repeat=5))
        assert sum(products.values()) == len(good)**5
        assert all(pow(a, E, modulus) == 1 for a in products)
        assert len(products) <= size*(1+X**5//modulus)
        assert len(good)**10 <= len(products)*sum(value**2 for value in products.values())
        print("Modulus, subgroup size, short roots, fifth products",
              modulus, size, len(good), len(products))


def averaging():
    """Check the moment inequalities with actual quadratic characters."""
    X, U, V = 12, 3, 4
    for q in (97, 193, 521):
        assert fmpz(q).is_prime() and X*U < q
        character = [pow(x, (q-1)//2, q) for x in range(q)]
        character = [-1 if x == q-1 else x for x in character]
        weights = Counter(a*pow(u, -1, q) % q
                          for a in range(1, X+1) for u in range(1, U+1))
        sums = [sum(character[(y+v) % q] for v in range(1, V+1)) for y in range(q)]
        weighted = sum(count*abs(sums[y]) for y, count in weights.items())
        energy = sum(count**2 for count in weights.values())
        assert energy == sum(a*b == c*d for a, c in product(range(1, X+1), repeat=2)
                             for b, d in product(range(1, U+1), repeat=2))
        for r in (2, 3):
            moment = sum(abs(value)**(2*r) for value in sums)
            assert weighted**(2*r) <= (X*U)**(2*r-2)*energy*moment
            assert moment <= r**(2*r)*V**r*q+2*r*V**(2*r)*(isqrt(q)+1)
        direct = sum(character[1:X+1])
        shifted = sum(character[(a+u*v) % q] for a in range(1, X+1)
                      for u in range(1, U+1) for v in range(1, V+1))
        assert abs(shifted) <= weighted
        assert abs(direct*U*V-shifted) <= 2*(U*V)**2


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    ctx.threads = 1
    budget()
    averaging()
    local_roots()
    exact_batches()
