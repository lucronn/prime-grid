"""Combine the CM octic and a square root of two into one fixed polynomial."""

from math import comb, isqrt
from time import process_time

from flint import ctx, fmpz, fmpz_mod_poly_ctx, fmpz_poly


def compress(scale):
    x = fmpz_poly([0, 1])
    p = x**8-396*x**4-4
    a, b = fmpz_poly([]), fmpz_poly([])
    for j in (8, 4, 0):
        for k in range(j+1):
            term = p[j]*comb(j, k)*2**(k//2)*scale**k*x**(j-k)
            if k % 2:
                b += term
            else:
                a += term
    return a, b, a*a-2*b*b


def ring_controls(a, b, f):
    # Include unsieved n, repeated prime powers and mixed-sign choices.
    cases = roots = 0
    for n in [59, 59**2, 61, 317, 3713, 1+58*64*49, 1+58*64*121]:
        assert all(fmpz(-58).jacobi(p) == 1 for p, _ in fmpz(n).factor())
        octics = [x for x in range(n) if (x**8-396*x**4-4) % n == 0]
        twos = [x for x in range(n) if (x*x-2) % n == 0]
        packed = {(t-2*z) % n for z in twos for t in octics}
        assert len(packed) == len(octics)*len(twos)
        ring = fmpz_mod_poly_ctx(n)
        poly = ring(f)
        assert packed == {x for x in range(n) if poly(x) == 0}
        for x in packed:
            z = -int(a(x))*pow(int(b(x)), -1, n) % n
            assert z in twos and (x+2*z) % n in octics
        roots += len(packed)
        cases += 1
    print("Tiny rings and actual roots", cases, roots)


def split_checks(f):
    limit = 1 << 16
    represented = set()
    for y in range(8, isqrt(limit//58)+1, 8):
        for x in range(1, isqrt(limit-58*y*y)+1, 2):
            p = x*x+58*y*y
            if fmpz(p).is_prime():
                represented.add(p)
    tested = passes = 0
    for p in range(3, limit, 2):
        if not fmpz(p).is_prime() or fmpz(-58).jacobi(p) != 1:
            continue
        ring = fmpz_mod_poly_ctx(p)
        x = ring.gen()
        reduced = ring(f)
        d = (x.pow_mod(p, reduced)-x).gcd(reduced).degree()
        assert d == 16*int(p in represented)
        tested += 1
        passes += d > 0
    print("Split primes, represented, all roots", tested, len(represented), passes)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    for scale in (1, 2):
        a, b, f = compress(scale)
        factors = a.resultant(b).factor()
        exceptional = [int(p) for p, _ in factors if p > 2 and fmpz(-58).jacobi(p) == 1]
        print("Scale, exceptional split primes", scale, exceptional)
        assert exceptional == ([61, 317] if scale == 1 else [])
    print("Even, odd, compressed", a, b, f)
    print("Absolute resultant factors", factors)
    ring_controls(a, b, f)
    split_checks(f)
    print("Internal CPU", process_time()-start)
