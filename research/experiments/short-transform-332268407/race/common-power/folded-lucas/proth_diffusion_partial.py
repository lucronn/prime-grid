"""Test a partial coprimality sieve on two radii and certify six surviving slices."""

from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_walk import EXPONENT, selected, walk_mask
from proth_eta_inverse import small_primes


# Each row is (p, c, a, b), where p = 2c²-a² and h = p b².
ROWS = (
    (41, 5, -3, 166),
    (89, 7, -3, 1432),
    (41, 9, -11, 701),
    (17, 11, 15, 2969),
    (41, 21, -29, 2000),
    (3593, 53, -45, 112),
)
LIMIT = 5_000_000


def primitive_triples(target):
    """Positive x odd, y even, last coordinate forced by the parity of target."""
    for z in range(1 if target % 2 == 0 else 2, isqrt(target)+1, 2):
        value = target-z*z
        for y in range(2, isqrt(value)+1, 2):
            x = isqrt(value-y*y)
            if x*x+y*y == value and gcd(x, y, z) == 1:
                yield x, y, z


def compare():
    primes = (5, 7, 11, 13, 17, 19, 23, 29, 31)
    checks = changed = full_count = reduced_count = 0
    for s in range(9, 450, 12):
        full = list(primitive_triples(s*s))
        reduced = list(primitive_triples(2*s))
        full_count += len(full)
        reduced_count += len(reduced)
        exact = sum(gcd(x, y) == 1 for x, y, z in full) % 2
        for mask in range(1 << len(primes)):
            modulus = prod(p for i, p in enumerate(primes) if mask >> i & 1 and s % p)
            kept = [(x, y, z) for x, y, z in full if gcd(gcd(x, y), modulus) == 1]
            swapped = sum(y == z or gcd(gcd(x, z), modulus) > 1 for x, y, z in kept)
            small = sum(gcd(r, modulus) == gcd(gcd(x, y), modulus) == 1
                        for x, y, r in reduced)
            bit = len(kept) % 2
            assert bit == swapped % 2 == small % 2
            changed += bit != exact
            checks += 1
            if s == 129 and mask == 7:
                assert modulus == 385 and bit == 0 and exact == 1
                good = [(x, y, r) for x, y, r in reduced
                        if gcd(r*gcd(x, y), modulus) == 1]
                assert good == [(1, 16, 1), (5, 8, 13)]
                print("Reduced triples for n=257 with primes 5, 7, 11", good)
    print("Subset checks, full and reduced triples, discrepancies vs all primes",
          checks, full_count, reduced_count, changed)


def scaled_witnesses():
    """Construct examples of the same shape with a small J and an exact count."""
    cases = 0
    for c in range(3, 24, 2):
        for a in range(-isqrt(2*c*c), isqrt(2*c*c)+1):
            p = 2*c*c-a*a
            if p % 24 != 17 or not fmpz(p).is_prime():
                continue
            for exponent in range(1, 11):
                x = 1 << exponent
                r, rem = divmod(a+p*x, c)
                w, other = divmod(1-a*x, c)
                if rem or other or abs(w) <= 1 or gcd(r, w) > 1 or r*w % p == 0:
                    continue
                s = 1+p*x*x
                z = abs(s-r*r)
                assert r*r + p*w*w == 2*s
                assert 0 < z < s-1 and gcd(s, z) == 1
                value = s*s-z*z
                assert value == p*(r*w)**2
                factors = fmpz(value).factor()
                assert prod(e+1 for q, e in factors) % 4 == 2
                assert len(factors) > 1
                cases += 1
    assert cases > 0
    print("Small explicit odd extra slices", cases)


def confirm():
    mask = walk_mask()
    k = (EXPONENT-1)//2
    assert 2*k+1 == EXPONENT
    for p, c, a, b in ROWS:
        h = p*b*b
        assert p == 2*c*c-a*a and p % 24 == 17 and fmpz(p).is_prime()
        assert c % 2 and a % 2 and gcd(a, c) == 1
        assert h % 3 == 2 and selected(mask, h//3)
        # Integrality, and neither coordinate is divisible by any prime of c.
        x = b*pow(2, k, c*c)
        assert gcd(c*c, 1-a*x) == c
        assert (a+p*x) % c == 0
        assert min(p*b, abs(a)*b) * (1 << 16) > c+abs(a)+1 and k >= 16
        print("Eligible label and multiplier", h//3, h)
    count = 0
    for q in small_primes(LIMIT):
        power = pow(2, k, q)
        for p, c, a, b in ROWS:
            if c % q:
                x = b*power
                assert (a+p*x) % q and (1-a*x) % q
        count += 1
    assert count == 348_513
    print("Prime count, limit and surviving extra slices", count, LIMIT, len(ROWS))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    compare()
    scaled_witnesses()
    confirm()
    print("CPU seconds", round(process_time()-start, 4))
