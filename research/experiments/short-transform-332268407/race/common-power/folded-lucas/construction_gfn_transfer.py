"""Check the generalized Fermat transfer bounds and small cyclic examples."""

import json
from itertools import product
from math import isqrt
from pathlib import Path
from time import process_time

from flint import arb, ctx, fmpz


RACE = Path(__file__).resolve().parents[2]
MARKS = 78_499
QUARTET_PRODUCTS = 60_806_224
COMBINED_PRODUCTS = 22_728_700


def count_marks():
    limit = 1_000_000
    flags = bytearray([1]) * (limit+1)
    flags[:2] = bytes(2)
    for p in range(2, isqrt(limit)+1):
        if flags[p]:
            flags[p*p::p] = bytes((limit-p*p)//p+1)
    # One additional marked element for the generalized Fermat base.
    assert sum(flags)+1 == MARKS


def check_bounds():
    count_marks()
    log2_ten = arb(10).log()/arb(2).log()
    cube = 99_999_999*log2_ten/3

    def minus_bound(products):
        return 124*MARKS + 106 + log2_ten*products/2

    bound = minus_bound(QUARTET_PRODUCTS)
    assert bound < cube < minus_bound(QUARTET_PRODUCTS+1)
    assert bound < 40*(1 << 22)
    print("Quartet: upper bits, cube threshold", float(bound), float(cube))

    exponent = 1 << 19
    shift = 340
    assert (shift*exponent-1) % 7 == 0 and 43*7 < shift
    assert (shift*exponent-1)//7 == 25_465_417
    assert shift+7*42 == 634 and 634*exponent > 100_000_000*log2_ten
    assert len(range((1 << 42)+1, 1 << 43, 2)) == 1 << 41
    low = (shift*exponent-1)//7 + 42*exponent
    high = (shift*exponent-1)//7 + 43*exponent + 1
    assert (low, high) == (47_485_513, 48_009_802)
    log_a = 124*MARKS + log2_ten*(COMBINED_PRODUCTS+1)/2
    assert log_a+81 < low < log_a+81+log2_ten/2
    assert minus_bound(COMBINED_PRODUCTS) < shift*exponent
    combined = 2*124*MARKS + 106 + log2_ten*(COMBINED_PRODUCTS+1)/2 + 2 + high
    threshold = arb(634*exponent)/3
    assert combined < 105_229_218 < threshold
    print("Combined: log2(A)+81, upper bits, cube threshold",
          float(log_a+81), float(combined), float(threshold))


def archive_comparison():
    # Distinct pools: the 61-bit pricing model only applies to the quartet.
    data = json.loads((RACE/"quartets/odds/next/comparison.json").read_text())
    sample = data["candidate"]
    assert sample["L"] == 1 << 22 and sample["B"] % (1 << 40) == 0
    assert sample["digits"] >= 100_000_000 and data["tf_bits"] == 61
    attempts = data["tf_survivors_50"]
    step_ms = data["timing"]["weighted_ms"]
    assert attempts == 2_121_894 and 5.814 < step_ms < 5.815
    per_attempt = 31_557_600_000/(attempts*step_ms)
    years = (QUARTET_PRODUCTS+1)/per_attempt
    assert 2557 < per_attempt < 2558 and 23771 < years < 23772
    print("Products per attempt in one year, T4-years at the lower bound",
          round(per_attempt, 3), round(years, 3))

    keller = json.loads((RACE/"gfn-archive/audit.json").read_text())
    counts = keller["candidates"], keller["excluded"], len(keller["surviving"])
    assert counts == (41, 31, 10)
    print("Keller candidates, exclusions, remaining", *counts)


def include_inverses(coords):
    # A pair (f,t) represents f times one free variable plus t torsion steps.
    return [(0, 0)] + [(sign*f, sign*t) for f, t in coords for sign in (1, -1)]


def minus_controls():
    base, exponent, generator = 768, 4, 14
    order = base**exponent
    m = 2*exponent
    prime = order+1
    assert all(prime % j for j in range(2, isqrt(prime)+1))
    assert base == 2**8*3
    assert pow(generator, order//m, prime) == base
    assert pow(generator, order//3, prime) != 1
    assert pow(generator, order//2, prime) == prime-1

    hits = misses = symbols = 0
    for odd in (3, 9, 27):
        torsion = m*odd
        coords = include_inverses([
            (1, 0), (0, odd), (0, m), (2, 0), (5, m-odd),
            (10, 2*m-2*odd), (-7, 11), (4, 1), (6, 3),
        ])
        triples = list(product(range(len(coords)), repeat=3))
        # Every nonzero free coefficient in a comparison is at most 30.
        max_coeff = 3*max(abs(f) for f, _ in coords)
        valuation = max_coeff.bit_length()-1
        assert max_coeff == 30 and valuation == 4
        small = torsion << (3+valuation+len(triples).bit_length())
        assert order % small == 0 and small < order

        def elements(period, gen, free):
            return [pow(gen, f*free+t*(period//torsion), prime) for f, t in coords]

        def compare(values):
            return [values[i]*values[j] % prime == values[k] for i, j, k in triples]

        subgroup = pow(generator, order//small, prime)
        assert pow(subgroup, small//m, prime) == base
        for x in range(1, 33):
            original = elements(order, generator, x)
            outcomes = compare(original)
            for i in range(100):
                candidate = elements(small, subgroup, x % m+i*m)
                if compare(candidate) == outcomes:
                    break
            else:
                raise ArithmeticError("No matching lift among the first 100 choices")
            hits += sum(outcomes)
            misses += len(triples)-sum(outcomes)
            for left, right in zip(original, candidate):
                assert pow(left, order//m, prime) == pow(right, small//m, prime)
                symbols += 1
        print("Original and reduced minus orders, ratio", order, small, order//small)
    assert (hits, misses, symbols) == (6496, 651968, 1824)
    print("Minus equalities, inequalities, symbols", hits, misses, symbols)


def plus_controls():
    shift, c, exponent = 23, 5, 4
    base = (1 << shift)*c**7
    prime = base**exponent+1
    assert c**7 < (1 << shift) and (shift*exponent-1) % 7 == 0
    divisor = (1 << ((shift*exponent-1)//7))*c**exponent + 1
    order = prime+1
    small = 2*divisor
    assert fmpz(prime).is_prime() and pow(3, (prime-1)//2, prime) == prime-1
    assert order == 2*((divisor-1)**7+1) and order % small == 0 and order % 4 == 2
    print("Plus test prime and divisor J", prime, divisor)

    coords = include_inverses([
        (1, 0), (0, 1), (2, 0), (5, 1), (10, 0),
        (-7, 1), (4, 1), (6, 1), (3, 0),
    ])
    hits = misses = parities = 0
    for x in range(1, 33):
        original = [(f*x+t*(order//2)) % order for f, t in coords]
        lifted = [(f*(x % 2+2)+t*(small//2)) % small for f, t in coords]
        assert all(a % 2 == b % 2 for a, b in zip(original, lifted))
        parities += len(original)
        for i, j, k in product(range(len(original)), repeat=3):
            hit = (original[i]+original[j]-original[k]) % order == 0
            assert hit == ((lifted[i]+lifted[j]-lifted[k]) % small == 0)
            if hit:
                hits += 1
            else:
                misses += 1
    assert (hits, misses, parities) == (5408, 214080, 608)
    print("Plus equalities, inequalities, parities", hits, misses, parities)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    start = process_time()
    ctx.prec = 144
    check_bounds()
    archive_comparison()
    minus_controls()
    plus_controls()
    print("CPU seconds", round(process_time()-start, 4))
