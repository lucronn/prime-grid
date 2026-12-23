"""Rank of compact parity masks and lower bounds for repeated low-rank queries."""

from fractions import Fraction
from itertools import combinations, product
from math import comb, gcd, isqrt, prod
from random import Random

from flint import arb, ctx, fmpz, fmpz_mod_poly_ctx, fq_default_ctx

import gfn_single_tag as single
from structure import primes_through


D = 166_596_419
P = 2**107-1
S = single.HEIGHT//44
M = single.INVENTORY


def rank(rows):
    pivots = {}
    for x in rows:
        while x:
            j = x.bit_length()
            if j not in pivots:
                pivots[j] = x
                break
            x ^= pivots[j]
    return len(pivots)


def translation():
    field = single.binary_field(4)
    values = [single.element(field, i) for i in range(16)]
    inverse = [0]+[single.word(1/x) for x in values[1:]]
    controls = 0
    for shift, direction in product(range(16), range(1, 16)):
        f = [(direction & inverse[i ^ shift]).bit_count() % 2 for i in range(16)]
        rows = [sum(f[i ^ j] << j for j in range(16)) for i in range(16)]
        assert rank(rows) == 8
        assert all((a & b).bit_count() % 2 == 0 for a in rows for b in rows)
        controls += 1
    wheel = primes_through(200_000)[1:]
    assert len(wheel) == 17983
    # Even the product without deleting duplicate prime powers fits the chosen bound.
    bits = (prod(wheel)*56_583_591_575).bit_length()
    assert bits <= 287_880 and gcd(600_000, 2**127-1) == 1
    assert 127*600_000+1 < 83_000_000
    assert 24+83_000_000+127*600_000+300_000 < 332_192_806//2
    print("Translation ranks, wheel bit upper bound", controls, bits)


def rectangle_checks():
    """Ordered row/column pairs, including repeated indices. Each bit flags odd parity."""
    cases = []
    for a, b in product(range(1, 16), repeat=2):
        rows = [b if (a >> j) & 1 else 0 for j in range(4)]
        outcomes = 0
        for i, j, k, l in product(range(4), repeat=4):
            difference = rows[i] ^ rows[j]
            odd = ((difference >> k) ^ (difference >> l)) & 1
            outcomes = 2*outcomes+odd
        cases.append(outcomes)
    trials = 0
    for x, y in product(cases, repeat=2):
        assert 256-(x | y).bit_count() >= 256*9//16
        assert 256-(x ^ y).bit_count() >= 256*5//8
        trials += 1
    print("Pairs of rank-one masks, two queries and rank-two sum", trials)
    # Fair independent factors against every nonempty 3 by 3 support.
    for support in range(1, 512):
        rows = [(support >> (3*i)) & 7 for i in range(3)]
        odd = 0
        for a, b in product(range(8), repeat=2):
            odd += sum((b & row).bit_count() for i, row in enumerate(rows) if (a >> i) & 1) % 2
        assert odd == 32-(32 >> rank(rows))


def exponent(k, t, p):
    total = 0
    for j in range(k.bit_length()):
        if (k >> j) & 1:
            total += pow(t, j, p)
    return total


def projection_checks():
    field = single.binary_field(4)
    points = [single.element(field, i) for i in range(16)]
    checks = damaged = 0
    p = 5
    for t in range(p):
        exponents = [exponent(k, t, p) for k in range(16)]
        for z in points:
            weights = [z**e for e in exponents]
            for k in range(16):
                for mask in range(16):
                    left = k & mask
                    right = k ^ left
                    assert weights[left]*weights[right] == weights[k]
                    wrong = z**(exponents[left] % p)*z**(exponents[right] % p)
                    damaged += wrong != z**(exponents[k] % p)
                    checks += 1
            for direction in range(1, 16):
                bits = [(single.word(w) & direction).bit_count() % 2 for w in weights]
                matrix = [sum(bits[i+4*j] << i for i in range(4)) for j in range(4)]
                assert rank(matrix) <= 4
    assert damaged
    print("Product checks, broken by final reduction", checks, damaged)


def product_mask(field, rng):
    a, b = (single.mask_seed(field, rng) for _ in range(2))

    def bit(i, seed):
        x, y, direction = seed
        value = single.word(single.reciprocal(i, x, y))
        return (value & direction).bit_count() % 2

    def mask(k):
        return bit(k & 15, a) & bit(k >> 4, b)

    return mask


def exponent_mask(field, rng):
    t = rng.randrange(P)
    z = single.element(field, rng.getrandbits(193))
    direction = rng.getrandbits(193)

    def mask(k):
        value = single.word(z**exponent(k, t, P))
        return (value & direction).bit_count() % 2

    return mask


def panel(builder, field, seed, depth):
    rng = Random(seed)
    primes = [q for q in primes_through(96**2) if q > 32 and q % 8 == 1]
    correct = tags = probes = checks = 0
    for b in range(4, 97, 2):
        n = b**4+1
        if n % 17 == 0:
            continue
        prime = bool(fmpz(n).is_prime())
        eligible = [q for q in primes if q <= isqrt(n)]
        for _ in range(depth):
            probe = builder(field, rng)
            probes += 1
            checks += len(eligible)
            bit = sum(probe(q//8) for q in eligible if pow(b, 4, q) == q-1) % 2
            if bit:
                assert not prime
                break
        else:
            tags += 1
            correct += prime
    assert correct == 16
    print(builder.__name__, "true tags, total tags, probes, checks", correct, tags, probes, checks)


def prices():
    bad = Fraction((S-1)*(D-1), P)+Fraction(D*(P-1), 2**193)
    assert bad < Fraction(1, 2**56)
    original = Fraction(comb(S, 2)*D+2*S-1, 2**127)
    original_tag = ((1+original)/2)**32
    print("Exponent mask error", float(bad))
    arms = [("product", 78, 4*M+30000, ((1-original)/2)**2),
            ("exponent", 32, 2*M+20000, (1-bad)/2)]
    for name, depth, attempts, reject in arms:
        rate = arb(reject.numerator)/reject.denominator
        slack = attempts*rate-M
        assert slack > 0
        tail = (-2*slack**2/attempts).exp()
        false = M*(1-rate)**depth
        p = single.nominal(single.HEIGHT, 44)*99/100
        net = 1-(1-p)**M-tail-false-arb(str(single.LOSS))
        assert net > arb(".50") and (1-reject)**depth < original_tag
        print(name, "cap, tag loss, cap loss, stressed net", attempts+depth,
              *(v.str(15) for v in (false, tail, net)))
        for _, _, bill in single.proof_prices():
            print("Seconds/call", round((31_557_600-bill)/(attempts+depth), 9))
    n = 2**127
    duplicate = 1-Fraction((n-1)**2, n*n)
    for trials in (77, 78):
        miss = (Fraction(3, 4)**trials-duplicate)/(1-duplicate)
        assert (miss > Fraction(1, 2**32)) == (trials == 77)
        print(trials, "rectangle lower miss", float(miss))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    translation()
    rectangle_checks()
    projection_checks()
    panel(product_mask, single.binary_field(127), 20261222062, 78)
    x = fmpz_mod_poly_ctx(2).gen()
    modulus = x**193+x**15+1
    assert modulus.is_irreducible() and fmpz(P).is_prime()
    panel(exponent_mask, fq_default_ctx(modulus=modulus, var="z"), 20261222063, 32)
    with ctx.workprec(192):
        prices()
