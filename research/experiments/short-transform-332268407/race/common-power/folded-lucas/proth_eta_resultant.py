"""Check the local factorial obstruction and the 89-bit resultant readout."""

import argparse
from fractions import Fraction
from itertools import product
from math import factorial, gcd, isqrt, lcm, prod
from random import Random

from flint import fmpz_mod_poly_ctx, fmpz_poly

from proth_eta import COUNT, EXPONENT, LIMIT


MOD = 3**55
SHIFT = pow(2, EXPONENT, MOD)
SCALE = LIMIT//2
SIDE = LIMIT**2
FIRST = (99_664_850_455_625_728, -30_900_201_285_356_674)
SECOND = (16_634_108_092_350_464, 229_771_874_036_741_245)
BATCH = 134559249698971554168483058
EMPTY = 300704772040929106755108401


def det(a, b):
    return a[0]*b[1]-a[1]*b[0]


def check_basis():
    assert EXPONENT == 332_192_807 and 3*COUNT < LIMIT == 2**28
    for x, y in (FIRST, SECOND):
        assert x % SCALE == 0 and (x//SCALE+SHIFT*y) % MOD == 0
    area = det(FIRST, SECOND)
    length = sum(x*x for x in FIRST)
    assert area == MOD*SCALE
    assert length > 2*SIDE**2 and area**2 > 2*SIDE**2*length
    print("Squared separation margins", length/(2*SIDE**2),
          area**2/(2*SIDE**2*length))


def odd_log(residue):
    """Lift the exponent of 2 modulo 3^56, knowing that it is odd."""
    assert residue % 3 == 2
    exponent, period, modulus = 1, 2, 3
    while modulus < 3*MOD:
        modulus *= 3
        exponent, = [n for n in (exponent, exponent+period, exponent+2*period)
                     if pow(2, n, modulus) == residue % modulus]
        period *= 3
    return exponent


def decode(batch, residue):
    """Recover a planted set of at most two positions by nearest plane."""
    common = odd_log(residue)
    divisor = batch*pow(common, -1, MOD) % MOD
    u = (divisor-1)*pow(SHIFT, -1, MOD) % MOD
    centered = (SCALE*u-SIDE//2, -SIDE//2)
    j = round(Fraction(det(FIRST, centered), det(FIRST, SECOND)))
    remainder = [a-j*b for a, b in zip(centered, SECOND)]
    i = round(Fraction(sum(x*y for x, y in zip(FIRST, remainder)),
                       sum(x*x for x in FIRST)))
    x, y = [a-i*b+SIDE//2 for a, b in zip(remainder, FIRST)]
    assert 0 <= x <= SIDE and 0 <= y <= SIDE and x % SCALE == 0
    total = x//SCALE
    delta = isqrt(total**2-4*y)
    roots = ((total-delta)//2, (total+delta)//2)
    assert sum(roots) == total and prod(roots) == y
    assert all(h == 0 or (h % 3 == 2 and h//3 < COUNT) for h in roots)
    return [h//3 for h in roots if h]


def readout_checks():
    rng = Random(EXPONENT)
    cases = [[], [0], [COUNT-1], [0, COUNT-1], [COUNT-2, COUNT-1]]
    cases += [sorted(rng.sample(range(COUNT), count))
              for count in (1, 2) for _ in range(50)]
    assert 3**56 == 3*MOD and (3*MOD).bit_length() == 89
    assert pow(2, BATCH+MOD, 3*MOD) == EMPTY
    for positions in cases:
        divisor = prod(1+SHIFT*(2+3*t) for t in positions)
        common = BATCH*pow(divisor, -1, MOD) % MOD
        if common % 2 == 0:
            common += MOD
        result = pow(2, common, 3*MOD)
        assert (result == EMPTY) == (not positions)
        assert decode(BATCH, result) == positions
    print("Synthetic subsets at the actual exponent", len(cases))


def resultant(n, exponent):
    """Direct polynomial resultant after the first monomial reduction."""
    x = fmpz_poly([0, 1])
    return int((x**n-1).resultant(x**(exponent % n)+1))


def local_checks():
    # W = 8, with prime labels 41 and 17. Add 41 alone to the gcd.
    size, p, other = 8, 41, 17
    batch = p*other
    base = factorial(size-1)
    period = 3**55*9*lcm(*(3**d-1 for d in range(1, size)))
    k = other*(-pow(period*other, -1, p) % p)
    changed = base*(1+k*period)
    assert base >= 56*size and gcd(period, batch) == 1
    assert gcd(batch, base) == 1 and gcd(batch, changed) == p
    assert resultant(batch, base) == 2
    assert resultant(batch, changed) == 2**p and 2**p % 9 == 5
    rng = Random(41)
    tested = 0
    for modulus in (9, 3**56):
        ring = fmpz_mod_poly_ctx(modulus)
        x = ring.gen()
        for d in range(1, size):
            probes = [(x+3)**d, (x-2)**d, x*(x+1)**(d-1)]
            if modulus == 9 and d <= 3:
                probes.extend(ring([*coeffs, 1])
                              for coeffs in product(range(9), repeat=d))
            probes.extend(ring([rng.randrange(modulus) for _ in range(d)]+[1])
                          for _ in range(10))
            for poly in probes:
                assert x.pow_mod(base, poly) == x.pow_mod(changed, poly)
                tested += 1
    ring = fmpz_mod_poly_ctx(3)
    x = ring.gen()
    witnesses = [q for q, _ in (x**p-1).factor()[1] if q.degree() > 1]
    assert len(witnesses) == 5
    for q in witnesses:
        assert q.degree() == size
        assert x.pow_mod(base, q) != x.pow_mod(changed, q) == 1
    print("Lower-degree probes agreeing, degree-eight witnesses", tested, len(witnesses))


def small_factorials():
    # At W = 32 all proper factors of the two composite labels are below 32.
    f = factorial(31)
    composite = [65, 161]
    primes = [257, 353]
    assert 65 == 5*13 and 161 == 7*23
    assert all(n == 1+32*(2+3*t) for t, n in enumerate(composite+primes))
    assert gcd(prod(composite+primes), f) == prod(composite)
    for n in composite+primes:
        assert resultant(n, f) == (2**n if n in composite else 2)
    rng = Random(65)
    for n in range(3, 202, 2):
        exponent = rng.randrange(1, n*n)
        assert resultant(n, exponent) == 2**gcd(n, exponent)
    print("Small factorial labels and additional odd resultants", 4, 100)


def archived_product():
    from proth_eta_band34 import LIVE, mask34

    offsets = [[2+3*j for j in range(8) if byte >> j & 1] for byte in range(256)]
    batch, count = 1, 0
    for i, byte in enumerate(mask34()):
        count += byte.bit_count()
        for h in offsets[byte]:
            batch = batch*(1+SHIFT*(24*i+h)) % MOD
    assert count == LIVE == 4_798_678 and batch == BATCH
    print("Eligible count, projected product, empty reference", count, batch, EMPTY)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", action="store_true", help="rebuild the eligible product")
    args = parser.parse_args()
    check_basis()
    small_factorials()
    local_checks()
    readout_checks()
    if args.archive:
        archived_product()
