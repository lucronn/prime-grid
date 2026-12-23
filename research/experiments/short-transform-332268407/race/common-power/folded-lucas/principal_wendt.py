"""Shared signed Wendt determinant for N=1+2hD, D a power of two."""
from math import prod
from time import process_time

from flint import fmpz, fmpz_mod_poly_ctx, fmpz_poly

from principal_binomial import proth


X = fmpz_poly([0, 1])


def sections(d):
    """Return one integer per possible order of the quotient y/x, omitting order 2."""
    factors = {1: (fmpz(1) << d) + 1}
    trace_poly = X
    power = (X+2)**(d//2)
    b = 4
    while b <= d:
        sign = -1 if b == d else 1
        factors[b] = trace_poly.resultant(1 + sign*power)
        trace_poly = trace_poly**2 - 2
        b *= 2
    return factors


def squared_roots(poly, ring, x):
    """Graeffe step on a monic polynomial, over the integers or the batch modulus."""
    coeffs = poly.coeffs()
    even = ring(coeffs[::2])
    odd = ring(coeffs[1::2])
    result = even**2 - x * odd**2
    return -result if poly.degree() % 2 else result


def graeffe_sections(t, cutoff, modulus=None):
    d = 1 << t
    ring = fmpz_poly if modulus is None else fmpz_mod_poly_ctx(modulus)
    x = ring([0, 1])
    base = fmpz(2)
    first = (base**d + 1) if modulus is None else (pow(base, d, modulus)+1) % modulus
    factors = {1: first}
    trace_poly = x-2
    b = 4
    while b <= cutoff:
        poly = trace_poly
        for _ in range(t-1):
            poly = squared_roots(poly, ring, x)
        at = 1 if b == d else -1
        factors[b] = fmpz(int(at**poly.degree()*poly(at)))
        trace_poly = trace_poly**2-2
        b *= 2
    return factors


def combine(factors):
    total = factors[1]
    for b, value in factors.items():
        if b != 1:
            total *= value**2
    return total


def pair_orders(p, d):
    """Enumerate the D roots via a generator of their 2-power subgroup."""
    for a in range(2, p):
        generator = pow(a, (p-1)//(2*d), p)
        if pow(generator, d, p) == p-1:
            break
    else:
        raise AssertionError("Missing generator")
    roots = {}
    x = generator
    for j in range(1, 2*d, 2):
        roots[x] = j
        x = x*generator**2 % p
    assert len(roots) == d
    orders = []
    for x, j in roots.items():
        opposite = (1-x) % p
        if opposite in roots:
            delta = (roots[opposite]-j) % (2*d)
            orders.append(2*d//(delta & -delta) if delta else 1)
    return orders


def guaranteed(p, h, b):
    # A single coset of the B/2 primitive B-th roots.
    return ((p-2)*b)**2 > p*(4*h*(p-1))**2


def compare(d):
    candidates = range(1, d//2-1)
    start = process_time()
    parts = graeffe_sections(d.bit_length()-1, d)
    total = combine(parts)
    hits = {h for h in candidates if total.gcd(2*d*h+1) > 1}
    shared_ms = (process_time()-start)*1000
    assert parts == sections(d)
    if d <= 256:
        assert total == (X**d+1).resultant((1-X)**d+1)
    assert parts[4] == (1 << (d//2)) + 1

    start = process_time()
    for _ in range(16):
        direct = {h for h in candidates if proth(2*d*h+1)}
    direct_ms = (process_time()-start)*1000/16
    primes = {h for h in candidates if fmpz(2*d*h+1).is_prime()}
    assert direct == primes and hits <= primes

    tiny = 0
    forced = 0
    for h in sorted(primes):
        p = 2*d*h+1
        active = {b for b, part in parts.items() if part % p == 0}
        assert active == set(pair_orders(p, d))
        assert bool(active) == (h in hits)
        tiny += bool(active & {1, 4, 8})
        guaranteed_orders = {b for b in parts if b >= 4 and guaranteed(p, h, b)}
        assert guaranteed_orders <= active
        forced += bool(guaranteed_orders)
        if (p-2)**2 > p*(4*h*h)**2:
            assert h in hits
    print(d, len(candidates), len(primes), len(hits), tiny, forced, total.bit_length(),
          f"{shared_ms:.4f}", f"{direct_ms:.4f}")
    return len(candidates), len(primes), len(hits), tiny, forced


def small_orders(p, d, cutoff):
    """Separate check at primes by evaluating only roots of the small orders."""
    generator = next(pow(a, (p-1)//cutoff, p) for a in range(2, p)
                     if pow(a, (p-1)//2, p) == p-1)
    z = 1
    active = set()
    for j in range(cutoff):
        if pow(1+z, d, p) == p-1:
            active.add(cutoff//(j & -j) if j else 1)
        z = z*generator % p
    return active


def modular_batches():
    cutoff = 64
    counts = {b: 0 for b in [1, 4, 8, 16, 32, 64]}
    direct_time = shared_time = 0
    tests = primes = 0
    for t in range(12, 65):
        d = 1 << t
        candidates = [1 + 2*d*h for h in range(1, 64, 2)]
        start = process_time()
        parts = graeffe_sections(t, cutoff, fmpz(prod(candidates)))
        results = [{b for b, value in parts.items() if value % p == 0} for p in candidates]
        shared_time += process_time()-start
        start = process_time()
        labels = [proth(n) for n in candidates]
        direct_time += process_time()-start
        for p, prime, active in zip(candidates, labels, results):
            tests += 1
            assert bool(fmpz(p).is_prime()) == prime
            if prime:
                primes += 1
                assert active == small_orders(p, d, cutoff)
            else:
                assert not active
            for b in counts:
                if active and min(active) <= b:
                    counts[b] += 1
    print("modular batches, tested, primes, cumulative hits", tests, primes, counts)
    print("modular shared ms, direct ms", round(1000*shared_time, 3), round(1000*direct_time, 3))


def prize_bound():
    # Uniform upper bound on p is 2^(M+30). Replacing (p-1)/(p-2) by < 1+2^-20
    # leaves over 40 percent headroom after taking the square root.
    m = 332_192_807
    log_b = 166_096_451
    assert log_b < m-1
    margin_bits = 2*log_b - (4+2*30 + m+30)
    assert margin_bits == 1
    assert (2**20+1)**2 < (2**margin_bits)*2**40
    return log_b-2


if __name__ == "__main__":
    print("D tested primes full_hits orders_1_4_8 forced bits shared_ms direct_ms")
    rows = [compare(1 << s) for s in range(3, 10)]
    print("totals", tuple(map(sum, zip(*rows))))
    modular_batches()
    print("base-two log of sufficient section degree", prize_bound())
