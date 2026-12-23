"""Pair the highly divisible y terms of the 8T triangle by reflection."""

from math import isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_scalar import multiply, power
from proth_diffusion_trunc import root_units, section


ODDS = (1, 3, 5, 7)
TARGET = 83_048_202


def mask(rows):
    """Encode the coefficients at q^c for c=1,3,5,7 in bit positions c."""
    series = 0
    for d, *indices in rows:
        unit = 1
        for exponent, (order, value) in zip(indices, root_units(1, 8), strict=True):
            d += exponent*order
            unit = multiply(unit, power(value, exponent, 8), 8)
        assert d >= 0
        series ^= unit << d
    return series & 0xaa


def divisor_orbit():
    """The even section in t commutes with substituting t=Delta(q)."""
    rows = frozenset({(0, 1, 0, 0, 0, 1)})
    visited = {}
    while rows not in visited:
        visited[rows] = len(visited)
        rows = section(rows)
    assert (visited[rows], len(visited)) == (7, 9)
    masks = [mask(state) for state in visited]
    assert masks[2::2] == [0x8a, 0x22, 0xa0, 0xa2]
    print("Section masks", bytes(masks).hex(' '))
    return masks[2::2]


def divisor_direct(s):
    """Check the fixed-point contribution using integer divisors."""
    out = 0
    for c in ODDS:
        bound = c << (2*s+2)
        for d in range(1, isqrt(bound-1)+1):
            n = bound-d*d
            for k in range(1, isqrt(n)+1):
                if n % k:
                    continue
                if k % 32 in (1, 31):
                    out ^= 1 << c
                if k*k != n and (n//k) % 32 in (1, 31):
                    out ^= 1 << c
    return out


def boundary(s, ratio, verbose=False):
    """b=0 contributions for Q=2^s, ratio=P/Q^2."""
    out = 0
    for c in ODDS:
        for t in range(1, isqrt(16*c-1)//ratio+1):
            scale = 16*c-(ratio*t)**2
            modulus = 32*t
            residue = scale*pow(2, 2*s-2, modulus) % modulus
            roots = [v for v in range(1, modulus+1)
                     if (residue-v*v) % modulus in (t, modulus-t)]
            if not roots:
                continue
            bound = fmpz(scale) << (2*s-2)
            top = bound.isqrt()
            assert 0 <= bound-top*top <= 2*top
            tail = int(top % (2*modulus))
            del bound, top
            bit = sum((tail+modulus-v)//modulus for v in roots) % 2
            out ^= bit << c
            if verbose:
                print("c, t, scale, roots, tail, bit", c, t, scale, roots, tail, bit)
    return out


def direct(p):
    """Enumerate signed z from both edges, testing x^2+y^2 literally."""
    P = 1 << p
    unit = 1 << (p-p//2)
    masks = [0] * (p//2+1)
    hits = [0] * len(masks)
    for c in ODDS:
        total = 4*P*P*c
        for pb in range(P, total//2+1, P):
            for first in (1, 31):
                for k in range(first, pb, 32):
                    rhs = total-k*(2*pb-k)
                    if rhs <= unit*unit:
                        break
                    for y in range(unit, isqrt(rhs-1)+1, unit):
                        x2 = rhs-y*y
                        x = isqrt(x2)
                        if x*x == x2 and x % 8 in (1, 7):
                            valuation = (y & -y).bit_length()-1
                            for s in range(max(0, p-valuation), len(masks)):
                                masks[s] ^= 1 << c
                                hits[s] += 1
    print("p, direct hit counts, masks", p, hits, bytes(masks).hex(' '))
    return masks


def triangle(p, s, fixed, verbose=False):
    assert p >= 8 and 0 <= 2*s <= p
    divisor = fixed[min(s-int(p == 2*s), 3)]
    edge = 0
    if p-2*s < 4:
        edge = boundary(s, 1 << (p-2*s), verbose)
    if verbose:
        print("p, s, fixed, b=0, triangle", p, s, hex(divisor), hex(edge), hex(divisor ^ edge))
    return divisor ^ edge


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    fixed = divisor_orbit()
    for s in range(8):
        assert divisor_direct(s) == fixed[min(s, 3)]
    for p in (8, 9, 10):
        assert direct(p) == [triangle(p, s, fixed) for s in range(p//2+1)]
    actual = triangle(TARGET, TARGET//2, fixed, True)
    assert actual == 0x02
    print("Parity", actual.bit_count() % 2)
    print("CPU seconds", round(process_time()-start, 4))
