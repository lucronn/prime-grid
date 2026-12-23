"""Modular parameter and tower norm at the first inverse-coefficient query."""

from math import isqrt

from flint import arb, ctx, nmod_poly

from grid_run_inverse import inverse_ratio, theta
from grid_run_locator import BLOCK, OFFSETS, response
from grid_run_theta import odd_pairs
from proth_eta import EXPONENT, pentagonal


K = 3*BLOCK-1-3*OFFSETS[0]


def representations(size):
    """Return P(q)/q^17 in z=q^24 by a direct lattice count."""
    maximum = 24*(size-1)+17
    bits = bytearray(size)
    for x in range(1, isqrt(maximum)+1, 2):
        if x % 3:
            for u in range(1, isqrt(maximum-x*x)//4+1):
                if u % 3:
                    bits[(x*x+16*u*u-17)//24] ^= 1
    return bits


def verify_product(bits, total, degree):
    """Compare every leading term of a literal truncated characteristic product."""
    size = len(bits)
    reciprocal = total.inverse_series_trunc(size)
    coefficients = [nmod_poly([1], 2)]
    orders = []
    for residue in range(1, 8*degree, 8):
        raw = [bit if (24*i+17) % (8*degree) == residue else 0
               for i, bit in enumerate(bits)]
        orders.append(raw.index(1) if 1 in raw else size)
        factor = nmod_poly(raw, 2).mul_low(reciprocal, size)
        coefficients.append(nmod_poly([], 2))
        for j in range(len(coefficients)-1, 0, -1):
            coefficients[j] += coefficients[j-1].mul_low(factor, size)
    assert coefficients[1] == 1
    expected = 0
    for order, value in zip(sorted(orders), coefficients[1:], strict=True):
        expected = min(size, expected+order)
        assert next((i for i, bit in enumerate(value) if bit), size) == expected


def normalized(size):
    """Compare ordinary series reversion, the eta parametrization and theta sections."""
    w = theta(size-1)
    x = (w+w**2+w**3).truncate(size)
    euler = nmod_poly(pentagonal(1, size), 2)
    delta = nmod_poly([int(i % 2 and isqrt(i)**2 == i) for i in range(size)], 2)
    assert x.mul_low((1+x)**3, size) == delta
    ratio = inverse_ratio(24*size)
    coefficients = nmod_poly([int(ratio[24*i]) for i in range(size)], 2)
    power = nmod_poly([1], 2)
    values = [nmod_poly([], 2) for _ in range(4)]
    for j in range(size):
        if coefficients[j]:
            for r in range(4):
                if j % (4**r) == 2*(4**r-1)//3:
                    values[r] += power
        power = power.mul_low(x, size)
    assert values[0].mul_low(1+x, size) == euler
    bits = representations(size)
    assert all(bit == odd_pairs(24*i+17) for i, bit in enumerate(bits))
    total = nmod_poly(list(bits), 2)
    for r in range(4):
        degree = 4**r
        part = nmod_poly([bit if (24*i+16) % (8*degree) == 0 else 0
                          for i, bit in enumerate(bits)], 2)
        left = part.mul_low(values[0], size)
        right = total.mul_low((1+x).pow_trunc(degree-1, size), size)
        assert left == right.mul_low(values[r], size)
        verify_product(bits, total, degree)
    print("Normalized coefficients, depths", size, len(values))


def norm_checks():
    # Keep the actual high multiplier while reducing the depth of the tower.
    weights = response(BLOCK, 1, OFFSETS[0])[0]
    support = [3*i+2 for i, bit in enumerate(weights) if bit]
    assert K == 191897 and len(support) == 21313
    bits = representations(1 << 20)
    for r in (1, 4, 6, 7, 8):
        degree = 4**r
        scale = 8*degree
        cutoff = (scale*K-16)//24
        seen = set()
        order = 0
        for i, bit in enumerate(bits):
            residue = (24*i+17) % scale
            if bit and residue not in seen:
                if order+i > cutoff:
                    break
                seen.add(residue)
                order += i
                if len(seen) == degree:
                    break
        else:
            raise AssertionError("Increase the lattice cutoff")
        answer = sum(odd_pairs(1+scale*h) for h in support) % 2
        print("Depth, norm degree, surviving degree, first bit", r, degree, len(seen), answer)


def full_bounds():
    """Check the endpoint inequalities in units of U and Y, using only small numbers."""
    ctx.prec = 96
    u = 166_096_397
    y = u+30
    assert EXPONENT == 332_192_807 and u+y == EXPONENT+17
    assert (1 << 17) < K < (1 << 18)-1
    log2 = arb(2).log()
    low = (y-100)*log2
    high = (y+2)*log2
    assert 9*high < 2**30
    assert high/2**40 + (1/arb(8)+1/(160*low))/(1-40*log2/low) < 1/arb(7)
    assert arb.pi()**2/9 < 11/arb(10)
    assert 2**30*(11/(70*low)+1/arb(2)**50) < 2
    print("Full norm degree 2^, surviving degree between 2^ and 2^",
          EXPONENT-3, u, u+2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Verification requires assertions")
    ctx.threads = 1
    normalized(256)
    norm_checks()
    full_bounds()
