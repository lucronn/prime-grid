"""Replay the strip sieve, fixed-root obstruction and reduced controls."""
from collections import Counter
from hashlib import sha256
from math import gcd
from mmap import ACCESS_READ, mmap
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly

from grid_parallel_sqgenerate import endpoint
from grid_strip_holdout import small_primes


HEIGHT = 83_048_203
LAST = 52_397_582
ROWS = 15_601
RISE = 4_563
WIDTH = 3_359
LIMIT = 1_000_000
LOWER = 5_395_326_771_760_153_551
DIGEST = "74f942faf559472d3d9a1900e156a7892ac7a8ffdb367dcbff430144604bc3da"


def parameters():
    log3 = arb(3).log()/arb(2).log()
    beta = (log3 - 1)/2
    assert LOWER < beta*2**64 < LOWER + 1
    assert -1 < (beta*ROWS - RISE)*WIDTH < 0
    assert gcd(ROWS, RISE) == 1
    assert (LAST - 1)//ROWS + 1 == WIDTH
    print("Slope, maximum drift", beta, (beta*ROWS - RISE)*(WIDTH - 1))
    bits = 4*HEIGHT + 2*(log3 + 1)
    for power in (2, 3):
        lower = ((bits - 4)/(4*power) - 64)*2/(1 + log3)
        print("Endpoint lift and minimum width", power, lower)


def exponents(r):
    """Use the original high precision definition, independently of strip rounding."""
    alpha = arb(3).log()/arb(2).log()
    v = HEIGHT - int((alpha*r).floor().unique_fmpz())
    if (r + v) % 2 == 0:
        v += 1
    return v, gcd(2*r + 1, 2*v + 1)


def mask_value(mask, r):
    x, y = divmod(r - 1, ROWS)
    return mask[y*WIDTH + x]


def first_factor(r, v, primes):
    for p in primes:
        if (1 + 36*pow(3, 4*r, p)*pow(2, 4*v, p)) % p == 0:
            return p
    return None


def samples(mask):
    prime_list = list(small_primes(LIMIT))
    checks = {1, 4, 9, 136, ROWS, ROWS + 1, LAST - 1, LAST}
    checks.update(1 + i*(LAST - 1)//24 for i in range(25))
    categories = Counter()
    for r in sorted(checks):
        v, d = exponents(r)
        factor = first_factor(r, v, prime_list)
        status = int(d > 1) + 2*int(factor is not None)
        assert status == mask_value(mask, r)
        categories[status] += 1
        if r in (1, 4, 9, 136, LAST):
            print("r, v, exponent gcd, trial factor", r, v, d, factor)
    print("Direct checks by mask value", sorted(categories.items()))
    for i in range(16_385):
        r = 1 + i*(LAST - 1)//16_384
        _, d = exponents(r)
        assert (d > 1) == bool(mask_value(mask, r) & 1)


def sieve():
    with TemporaryDirectory() as folder:
        executable = Path(folder)/"screen"
        output = Path(folder)/"mask"
        run(["rtk", "proxy", "clang++", "-O3", "-std=c++17", "-Wall", "-Wextra",
             Path(__file__).with_suffix(".cpp"), "-o", executable], check=True)
        run(["rtk", "proxy", executable, output], check=True)
        with output.open("rb") as stream, mmap(stream.fileno(), 0, access=ACCESS_READ) as mask:
            assert len(mask) == WIDTH*ROWS and sha256(mask).hexdigest() == DIGEST
            samples(mask)


def irreducible(poly):
    _, factors = poly.factor()
    return len(factors) == 1 and factors[0][1] == 1


def reduced():
    split = prime = checked = 0
    for r in range(1, 32):
        for v in range((r + 1) % 2, 32, 2):
            u = 3**r*2**v
            n = 1 + 36*u**4
            d = gcd(2*r + 1, 2*v + 1)
            if d > 1:
                z = 3**((2*r + 1)//d)*2**((2*v + 1)//d)
                assert 1 < z*z + 1 < n and n % (z*z + 1) == 0
                split += 1
            good = bool(fmpz(n).is_prime())
            passed = (2*pow(5, (n - 1)//12, n) - endpoint(u)) % n == 0
            assert passed == good and (not good or d == 1)
            checked += 1
            prime += good
    print("Reduced labels, algebraic splits, primes", checked, split, prime)


def fields():
    z = fmpz_poly([0, 1])
    count = 0
    for r in range(1, 6):
        for v in range(6):
            m = 3**r*2**v
            for k in range(1, 10):
                degree = gcd(k, 2*r + 1, 2*v + 1)
                assert irreducible(1 + 36*m**4*z**(4*k)) == (degree == 1)
                # Factor the product of the two translates by sqrt(3)
                # to test the degree over Q(sqrt(3)).
                a, b = fmpz_poly([1]), fmpz_poly([0])
                for _ in range(k):
                    a, b = z*a + 3*b, a + z*b
                if degree == 1:
                    c = 6*m*m
                    assert irreducible((c*a - 1)**2 - 3*(c*b)**2)
                count += 1
    print("Field controls", count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 128
    started = process_time()
    parameters()
    reduced()
    fields()
    sieve()
    print("Python CPU seconds", round(process_time() - started, 4))
