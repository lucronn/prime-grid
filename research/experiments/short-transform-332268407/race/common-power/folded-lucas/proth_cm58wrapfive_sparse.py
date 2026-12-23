"""Try sparse fractions for the low bits of the phase-zero solution."""

from collections import Counter
from itertools import product
from math import comb
from time import process_time

from flint import ctx, fmpz, nmod_poly

from proth_cm58wrapfive import M, anchor


def position_test(m, k):
    p = 1+(k << m)
    assert k > 1 and p % 24 == 17 and fmpz(p).is_prime()
    u = pow(3, k, p)
    value = anchor(m, 1 << m, 3) % 8
    assert value % 2
    y = bytearray(p)
    x = 1
    for _ in range(1 << m):
        assert not y[x]
        y[x] = value
        x = x*u % p
        value = value*5 % 8
    assert x == 1 and value == y[1]
    assert all(y[u*i % p] == 5*v % 8 for i, v in enumerate(y))

    # With a unit binomial denominator modulo Phi_p, shift its first term to 0.
    # The two possible representatives of the numerator differ by Phi_p.
    mask = sum((v & 1) << j for j, v in enumerate(y))
    assert mask.bit_count() == 1 << m
    whole = (1 << p)-1
    best = p
    for shift in range(1, p):
        rotated = ((mask << shift) & whole) | (mask >> (p-shift))
        size = (mask ^ rotated).bit_count()
        best = min(best, size, p-size)
    assert 4*best >= (1 << m)+1
    print("p, k, direct weight, best numerator over binomials, lower", p, k,
          min(mask.bit_count(), p-mask.bit_count()), best, (1 << m)//4+1)


def check_transform():
    """Verify the binomial reduction by cross multiplication modulo X^p-1."""
    x = nmod_poly([0, 1], 8)
    ring = x**41-1
    checks = 0
    sizes = Counter()
    for a, b in product(range(8), repeat=2):
        if not (a % 2 or b % 2):
            continue
        f = a+b*x
        g = a+b*x**2
        assert (f**8-g**4) % ring == 0
        for exponent in (1, 2, 3, 4, 7, 16, 37, 173):
            j = (exponent+1) % 4-1
            num, den = (f**(2*j), g**j) if j >= 0 else (g, f**2)
            assert (f**(2*exponent)*den-g**exponent*num) % ring == 0
            for h in (num, den):
                entries = [int(v) for v in h.coeffs() if v]
                counts = tuple(sum(v % q != 0 for v in entries) for q in (2, 4, 8))
                assert all(t <= cap for t, cap in zip(counts, (2, 3, 5)))
                sizes[counts] += 1
            checks += 1
    print("Transform checks, component maxima", checks, tuple(map(max, zip(*sizes))))


def limits():
    # With 2r polynomial factors the active coefficient-pair count is bounded
    # by 2^(2r) times the sum of normalized valuation weights up to degree 2.
    def enough(r):
        factor = 4+12*r+comb(2*r, 2)
        remaining = M-2*r
        return factor.bit_length() > remaining and factor > 1 << remaining

    # Need 2*2^(2r)*(factor/4) >= 2^(M-1)+1, hence factor > 2^(M-2r).
    low, high = 0, M//2
    while high-low > 1:
        mid = (low+high)//2
        if enough(mid):
            high = mid
        else:
            low = mid
    assert 4+12*low+comb(2*low, 2) < 1 << (M-2*low)
    assert 4+12*high+comb(2*high, 2) > 1 << (M-2*high)
    assert high == 166_096_376
    print("Min larger sparse side exceeds 2^, min powered binomials", (M-1)//2, high)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    for exponent, multiplier in ((3, 5), (5, 29), (7, 5), (9, 23), (11, 29)):
        position_test(exponent, multiplier)
    check_transform()
    limits()
    print("CPU", process_time()-start)
