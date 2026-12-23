"""Cover the two-base collision rectangle with bounded-degree convolutions."""

from fractions import Fraction
from math import gcd
from random import Random
from statistics import median
from time import process_time

from flint import fmpz_mod_ctx, fmpz_mod_poly_ctx

from principal_coset_grid import (
    bounds, clean_exponent, product_poly, progression, screen, triangular_powers,
)


def blocks(p, h, k, width, scale=1, check=False):
    """Return the grid gcd, with no full row of coefficients or evaluation points."""
    assert width >= 1 and h >= 0 and k >= 0
    modulus = 2**p - 1
    ring = fmpz_mod_poly_ctx(modulus)
    a = pow(3, 2*p*scale, modulus)
    b = pow(5, 2*p*scale, modulus)
    inverse = pow(b, -1, modulus)
    # The factors from i=0, ±j differ by the unit -B^(-j).
    x = 1
    acc = 1
    for _ in range(k):
        x = x * b % modulus
        acc = acc * (1 - x) % modulus
    acc = fmpz_mod_ctx(modulus)(acc * acc)
    if not h:
        return gcd(int(acc), modulus)

    cols = min(width, 2*k+1)
    rows = min(width, h)
    kernel = ring(triangular_powers(b, rows+cols-1, modulus))
    up = ring(progression(pow(b, cols, modulus), rows, modulus)).coeffs()
    start = a * pow(inverse, k, modulus) % modulus
    factor = pow(a, rows, modulus)
    # All full slabs use the same polynomial and chirp.
    degree = 0
    for first in range(1, h+1, rows):
        count = min(rows, h-first+1)
        if count != degree:
            degree = count
            polynomial = product_poly(ring, progression(a, degree, modulus), degree, modulus)
            weights = ring(triangular_powers(inverse, degree, modulus)).coeffs()
            base = [c * weights[i] for i, c in enumerate(polynomial.coeffs())]
        shift = ring(progression(start, degree, modulus)).coeffs()
        part = [c * shift[i] for i, c in enumerate(base)]
        for j in range(-k, k+1, cols):
            length = min(cols, k+1-j)
            # Middle coefficients equal the desired products times units B^T(s).
            product = ring(part[::-1]) * kernel
            for s in range(length):
                term = product[degree+s]
                if check:
                    expected = pow(b, s*(s-1)//2, modulus)
                    y = pow(b, j+s, modulus)
                    for i in range(first, first+degree):
                        expected = expected * (1 - pow(a, i, modulus)*y) % modulus
                    assert term == expected
                acc *= term
            if j + cols <= k:
                part = [c * up[i] for i, c in enumerate(part)]
        start = start * factor % modulus
    return gcd(int(acc), modulus)


def controls():
    rng = Random(917701)
    outcomes = [0, 0, 0]
    for p in (7, 11, 13, 17, 23, 29, 31, 37, 47, 59, 61, 67, 79, 89, 107, 113, 127, 151):
        h, k = bounds(p)
        cases = [(0, 0), (0, k), (h, 0), (h, k), (h//2, k), (h, k//2)]
        cases.extend((rng.randrange(h+1), rng.randrange(k+1)) for _ in range(4))
        for x, y in cases:
            scale = clean_exponent(p, rng.choice([1, 2, 6, 12]))
            reference = screen(p, x, y, scale, verify=True)
            for width in (1, 3, 8, 13, 64):
                actual = blocks(p, x, y, width, scale, check=True)
                assert actual == reference
                outcomes[0 if actual == 1 else 2 if actual == 2**p-1 else 1] += 1
    print("Unit, proper, full GCD comparisons", outcomes)


def timing():
    for p in (521, 1279, 2203):
        h, k = bounds(p)
        # Choose a complete rectangle unless the timing cap is reached.
        h, k = min(h, 384), min(k, 256)
        for width in (0, 16, 32, 64, 128):
            samples = []
            for _ in range(3):
                start = process_time()
                answer = blocks(p, h, k, width) if width else screen(p, h, k)
                samples.append(1000 * (process_time() - start))
                assert answer == 1
            print("p,h,k,width,ms", p, h, k, width, round(median(samples), 3))


def budget():
    p = 332_268_407
    h, k = bounds(p)
    seconds = Fraction("20.38619742728981")
    for width in (16, 32, 64, 128, 256):
        slabs = (h+width-1)//width
        tiles = slabs * ((2*k+width)//width)
        outputs = slabs * (2*k+1)
        # Charge only selected middle coefficients and just one external write.
        cost = Fraction(outputs*p, 8*320*10**9)
        print("width, tiles, selected coefficients, days, budget ratio",
              width, tiles, outputs, float(cost/86400), float(cost/seconds))
        # Two inputs and the full product, excluding other temporaries.
        slots = (width+1) + 2*width + 3*width
        print("dense slot count, GB for this subset", slots, slots*p/(8*10**9))


if __name__ == "__main__":
    controls()
    timing()
    budget()
