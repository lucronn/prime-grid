"""A block norm product for the full heat-support decision, with joint controls."""

from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz, fmpz_mod_poly_ctx

from proth_diffusion_fareydepth import coefficient
from proth_diffusion_fareypool import FIRST, SIZE, U
from proth_diffusion_fareywhole import points
from proth_eta_strassen import interval
from proth_shared import root_product


def grid(modulus, cutoff):
    """Use a single x²+58y² rectangle. Work in blocks to bound the tree width."""
    x_max = isqrt(2*cutoff)
    y_max = isqrt(cutoff//29)
    if not y_max:
        return 1
    roots = [-58*y*y for y in range(1, y_max+1)]
    polynomial = root_product(fmpz_mod_poly_ctx(modulus), roots)
    result = 1
    for first in range(1, x_max+1, y_max):
        xs = range(first, min(first+y_max, x_max+1))
        values = polynomial.multipoint_evaluate([x*x for x in xs])
        for term in values:
            result = result*int(term) % modulus
    return result


def literal(modulus, cutoff):
    product = 1
    for x in range(1, isqrt(2*cutoff)+1):
        for y in range(1, isqrt(cutoff//29)+1):
            product = product*(x*x+58*y*y) % modulus
    return product


def odd_grid(modulus, cutoff):
    """Alternative support using only odd second coordinates, via p or 2p."""
    result = 1
    for g in (1, 29):
        w = 58//g
        for b in range(1, isqrt(2*cutoff//g)+1):
            if b % 4 == 2:
                continue
            bound = cutoff if b % 2 else 2*cutoff
            if g*b*b > bound:
                continue
            for c in range(1, isqrt(bound//w)+1, 2):
                result = result*(g*b*b+w*c*c) % modulus
    return result


def controls():
    total = primes = saturated = shared = 0
    for u in range(5, 10):
        for lo in range(0, 32, 8):
            ss = [1+6*i for i in range(lo, lo+8)]
            ns = [1+58*(s << u)**2 for s in ss]
            cutoff = isqrt(max(ns))
            assert min(ns) > 4*cutoff
            modulus = prod(ns)
            z = grid(modulus, cutoff)
            assert z == literal(modulus, cutoff)
            alt = odd_grid(modulus, cutoff)
            shared += 1
            for s, n in zip(ss, ns):
                d = gcd(z, n)
                prime = bool(fmpz(n).is_prime())
                assert (d == 1) == prime == (gcd(alt, n) == 1)
                assert (len(list(points(s << u))) == 1) == prime
                total += 1
                primes += prime
                saturated += d == n
    print("Shared products, inputs, primes and full gcds", shared, total, primes, saturated)


def timings():
    for u in (13, 16, 19, 22, 25, 28):
        n = 1+58*(1 << (2*u))
        cutoff = isqrt(n)
        prime = bool(fmpz(n).is_prime())
        start = process_time()
        result = grid(n, cutoff)
        composite = gcd(result, n) > 1
        block_time = process_time()-start
        assert composite != prime
        start = process_time()
        factorial, _ = interval(0, cutoff, n)
        via_interval = gcd(factorial, n) > 1
        interval_time = process_time()-start
        assert via_interval == composite
        start = process_time()
        assert (pow(3, (n-1)//2, n) == n-1) == prime
        proof_time = process_time()-start
        direct = None
        if u <= 22:
            start = process_time()
            count = coefficient(u, 1, u-1)
            direct = process_time()-start
            assert bool(count) == composite
        print(u, isqrt(2*cutoff), isqrt(cutoff//29), int(prime),
              block_time, interval_time, proof_time, direct, flush=True)


def target():
    # S = s*2^U, 7S < sqrt(n) < 8S. Bound the full grid without building n.
    last = FIRST+6*(SIZE-1)
    # For every individual input, B >= 7S. For the shared grid B < 8S_last.
    for s in (FIRST, last):
        low = (7*s).bit_length()-1+U
        high = (8*s-1).bit_length()+U
        print("s, lower and upper exponents for B", s, low, high)
    assert 7*FIRST >= 2**14
    assert 8*last < 2**32
    assert U+14-5 == 2*83_048_206
    assert U+32+1 == 2*83_048_218
    assert 4*8*last < (58*FIRST**2 << 16) and U >= 16


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    controls()
    print("Control CPU", process_time()-start)
    timings()
    target()
    print("Total internal CPU", process_time()-start)
