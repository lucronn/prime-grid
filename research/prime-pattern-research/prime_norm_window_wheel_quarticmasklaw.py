"""Density, counterexample and literal-cost checks for two norm parities."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt, sqrt
from time import process_time

from flint import fmpz


def layer(index):
    # One bit for each of layers 1, 2, 3 and >=4.
    return index & -index if index else 8


def selected(mask, bit):
    return int(bool(mask & bit))


def parity_table():
    primes, products = Counter(), Counter()
    for i, j in product(range(8), repeat=2):
        if i % 2 == j % 2:
            primes[layer(i), layer(j)] += 1
    for u, v, w, z in product(range(8), repeat=4):
        if (u+v+w+z) % 2 == 0:
            first = layer((u+w) % 8) ^ layer((u-w) % 8)
            second = layer((v+z) % 8) ^ layer((v-z) % 8)
            products[first, second] += 1
    # Conditional split on one axis: the local indices both have even
    # parity, or both odd, with equal weight. Average the two cosets.
    singles = Counter()
    for i, j, coset in product(range(8), range(8), range(2)):
        singles[layer((i+j+coset) % 8) ^ layer((i-j) % 8)] += 1
    good = 0
    for left, right in product(range(16), repeat=2):
        a, b = left & 1, right & 1
        u, v = (Fraction(2*selected(m, 2)+selected(m, 4)+selected(m, 8), 4)
                for m in (left, right))
        alpha = (a+u)/2
        mass = sum(weight for (i, j), weight in primes.items() if i & left and j & right)
        assert Fraction(mass, primes.total()) == (a*b+u*v)/2
        hits = sum(weight for (i, j), weight in products.items()
                   if (i & left).bit_count() == (j & right).bit_count() == 1)
        assert Fraction(hits, 4*products.total()) == u*(1-u)*v*(1-v)/2
        single = sum(weight for i, weight in singles.items() if (i & left).bit_count() == 1)
        assert Fraction(single, 2*singles.total()) == alpha*(1-alpha)
        assert (hits == 0) == (u in (0, 1) or v in (0, 1))
        good += hits == 0
    assert primes[1, 1]*2 == primes.total()
    print("Joint prime inputs, product inputs, single split inputs, zero-error masks",
          primes.total(), products.total(), singles.total(), good)


def axis(limit, coefficient, minimum):
    out = bytearray(limit+1)
    for w in range(1, isqrt(limit//coefficient)//minimum+1):
        bit = min(w & -w, 8)
        other = coefficient*(minimum*w)**2
        for x in range(1, isqrt(limit-other)+1, 2):
            out[x*x+other] ^= bit
    return out


def c25(limit):
    bits = 1
    for scale in (1, 8, 16):
        product_bits = 0
        for j in range(1, isqrt(limit//scale)+1, 2):
            product_bits ^= bits << (scale*j*j)
        bits = product_bits & ((1 << (limit+1))-1)
    return bits.to_bytes(limit//8+1, "little")


def odd(bits):
    return bits.bit_count() % 2


def check_range(low, high, first, second, mixed):
    stats = Counter()
    for n in range(low+1, high+1, 32):
        if n == 1 or isqrt(n)**2 == n:
            continue
        factors = [(int(p), e) for p, e in fmpz(n).factor()]
        odd_powers = [(p, e) for p, e in factors if e % 2]
        p, e = odd_powers[0]
        actual = "prime" if factors == [(n, 1)] else "composite"
        full = len(odd_powers) == 1 and e % 4 == 1
        tail = full and p % 16 == 1 and pow(-2, (p-1)//4, p) == 1
        x, y = first[n], second[n]
        assert full == odd(x) == odd(y)
        assert tail == bool(odd(x & 14) and odd(y & 14))
        m = mixed[n//8] >> (n % 8) & 1
        wide = m and odd(x & 7) and odd(y & 7)
        top = m and odd(x & 6) and odd(y & 6)
        if not all(k == 1 for _, k in factors) and wide and len(odd_powers) > 1:
            stats["two odd leak"] += 1
            stats.setdefault("example", (n, factors, x, y))
        if wide or top:
            assert actual == "prime" or any(k > 1 for _, k in factors)
        if actual == "prime":
            assert wide == ((x, y) in ((1, 1), (2, 4), (4, 2)))
            assert m == (x == 1 or (x == 2) != (y == 2))
        if n == 6273:
            # One orientation is a hit, but the Gaussian layers cancel when merged.
            assert sorted(factors) == [(3, 2), (17, 1), (41, 1)]
            assert m and (x & 4) and (y & 2) and not wide and not top
        for label, success in (("all", True), ("full", full), ("first", x & y & 1),
                               ("tails", tail), ("wide", wide), ("high", top)):
            if success:
                stats[label, actual] += 1
    print("Range", low, high, "hits [prime, composite]",
          {label: [stats[label, kind] for kind in ("prime", "composite")]
           for label in ("all", "full", "first", "tails", "wide", "high")})
    print("Two odd multiplicities among wide leaks", stats["two odd leak"], stats.get("example"))
    return stats


def costs():
    for name, fraction, coverage in (("first", .5, .5), ("high", 3/8, 1/8),
                                     ("wide", 7/8, 5/8), ("tails", .5, .5)):
        cost = (1+sqrt(2))*fraction
        print("Literal probe model", name, "cost, mass, cost per unit", cost, coverage, cost/coverage)
    for a in (8, 9, 10, 11, 12):
        n = 2**(4*a)+2**(3*a)+2**(2*a)+1
        gaussian = isqrt(n)//4
        other = isqrt(n//2)//2
        ternary = sum((1+isqrt((n-16*z*z)//8))//2 for z in range(1, gaussian+1, 2))
        merged = (gaussian-gaussian//8)+(other-other//8)
        print("a, full, wide, ternary, ratio", a, gaussian, merged, ternary, (merged+ternary)/gaussian)


if __name__ == "__main__":
    start = process_time()
    parity_table()
    cap = 2**20
    x = axis(cap, 2, 2)
    y = axis(cap, 1, 4)
    mixed = c25(cap)
    print("Controls and tables CPU", process_time()-start)
    pilot = check_range(0, 2**18, x, y, mixed)
    assert pilot["wide", "prime"] == 903 and pilot["wide", "composite"] == 150
    check_range(2**18, cap, x, y, mixed)
    costs()
