"""Pairing test on the corrected two-square parity grid."""

from math import gcd, isqrt, prod
from itertools import product

import numpy as np
from flint import ctx, fmpz

from grid_strip_holdout import small_primes


def full_bounds():
    bits = 328_800_000
    m = 186_140_406
    draws = 140_000_000
    xbits = 139_700_000
    denbits = 16_000
    wheel = fmpz.primorial_ui(2_000_000)//6
    prime_count = len(list(small_primes(2_000_000)))-2
    assert wheel.bit_length() == 2_883_351 and prime_count == 148_931
    lower = m+wheel.bit_length()-1
    assert lower == 189_023_756
    assert lower+1+xbits <= bits
    assert 2*bits-lower < 4*xbits
    assert bits-m > denbits
    # Sum of reciprocals through 2^xbits is <= 1+xbits*log(2).
    assert 100+70*xbits < 100*(1 << 27)
    per_shift = bits-lower-draws+prime_count+6+256*27+2*denbits
    assert per_shift == -35907
    assert m//2+1 < 1 << 27
    print("Normalizations, endpoint height exponents, union exponent",
          m//2+1, bits, bits-m, per_shift+27)


def divisor_count(n):
    return prod(e+1 for _, e in fmpz(n).factor())


def small_rows():
    # Direct enumeration and the independent counts of short divisors.
    x = 64
    tau = [0]+[divisor_count(i) for i in range(1, x+1)]
    shifts = [5+42*z for z in range(8, 16)]
    total = hits = root_checks = 0
    for t in range(4):
        delta = 5 << (6-2*t)
        width = 128*delta
        assert delta*x <= width and width**2//delta < x**4
        for h in range(1, 9):
            direct = via_roots = 0
            for w in range(h+1, width):
                quotient, remainder = divmod(w*w-h*h, delta)
                if remainder:
                    continue
                total += 1
                count = sum(quotient % c == 0 for c in shifts)
                assert count <= divisor_count(quotient)
                hits += count
                short = [tau[d] for d in range(1, x+1) if quotient % d == 0]
                assert divisor_count(quotient) <= 8*max(short)**7
                direct += sum(item**7 for item in short)
            for d in range(1, x+1):
                modulus = delta*d
                values = np.arange(modulus, dtype=np.int64)
                roots = values[(values*values-h*h) % modulus == 0].tolist()
                root_checks += 1
                assert len(roots) <= 4*2*tau[d]*h
                multiplicity = sum((width-1-r)//modulus - (h-r)//modulus
                                   for r in roots)
                via_roots += multiplicity*tau[d]**7
            assert direct == via_roots
    print("Divisible rows, compatible draws with multiplicity, root checks",
          total, hits, root_checks)


def square_power(g, k):
    for _ in range(k.bit_length()-2):
        x = isqrt(g)
        if x*x != g:
            return False
        g = x
    return True


def formula(parts, k):
    # Odd powers of the one possible prime p contribute in steps of k.
    odd = [e for p, e in parts if e%2]
    if len(odd) != 1 or any(e%k for p, e in parts if not e%2):
        return 0
    return (1+odd[0]//k) % 2


def image(x, y, b):
    return (31*x+16*y+608*b, 16*x+7*y+304*b, 2*x+y+39*b)


def small_pairs():
    gram = np.diag([1, 1, -304])
    matrix = np.array([image(*v) for v in np.eye(3, dtype=int)]).T
    assert np.array_equal(matrix.T @ gram @ matrix, gram)
    reverse = np.diag([1, 1, -1])
    assert np.array_equal(reverse @ matrix @ reverse @ matrix, np.eye(3, dtype=int))
    assert image(-121, 16, 7) == (761, 304, 47)
    assert all(fmpz(1+304*b*b).is_prime() for b in (7, 47))
    end = 4096
    layers = {k: set() for k in (2, 4, 8)}
    flags = {k: set() for k in layers}
    primes = set()
    for b in range(1, end, 2):
        if b%3 == 0:
            continue
        n = 1+304*b*b
        if fmpz(n).is_prime():
            primes.add(b)
        parts = fmpz(n).factor()
        # Use a floating square root only for the guess, followed by exact checks.
        ys = np.arange(4, isqrt(n)+1, 4, dtype=np.int64)
        rem = n-ys*ys
        xs = np.rint(np.sqrt(rem)).astype(np.int64)
        valid = xs*xs == rem
        pairs = list(zip(xs[valid].tolist(), ys[valid].tolist()))
        for k in layers:
            tagged = [(x, y, b) for x, y in pairs if square_power(gcd(x, y), k)]
            layers[k].update(tagged)
            assert len(tagged)%2 == formula(parts, k)
            if len(tagged)%2:
                flags[k].add(b)
    print("Labels, primes", len([b for b in range(1, end) if gcd(b, 6) == 1]),
          len(primes))
    for k, vertices in layers.items():
        assert primes <= flags[k]
        edges = set()
        for a in vertices:
            x, y, b = a
            for sx, sy in product((1, -1), repeat=2):
                other = tuple(map(abs, image(sx*x, sy*y, b)))
                if other in vertices and other[2] != b:
                    edges.add(tuple(sorted((a, other))))
        used = set()
        for a, other in sorted(edges):
            if a not in used and other not in used:
                used.update((a, other))
        assert used and len(used)%2 == 0
        assert len(vertices-used)%2 == len(flags[k])%2
        print("Layer, vertices, marked labels, edges, removed vertices",
              k, len(vertices), len(flags[k]), len(edges), len(used))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    full_bounds()
    small_rows()
    small_pairs()
