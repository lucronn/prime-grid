"""Unfold a triangular sum at five slopes and isolate the strict divisor cutoff."""

from math import isqrt
from time import process_time

from flint import ctx

from proth_diffusion_borrowtheta import HEIGHTS, raw, requests
from proth_diffusion_bridge import L
from proth_diffusion_multtheta import corrected, evaluate
from proth_diffusion_scalar import down, multiply, square
from proth_diffusion_trunc import section, series


def triangle(r, a, multiple, size):
    """Count both signs of j directly. Allow negative degrees in the theta factor."""
    slope = 16//r
    padding = a*a//(4*slope)
    width = size+padding
    kernel = 0
    for b in range(multiple, (width-1)//(r*a)+1, multiple):
        for sign in (1, -1):
            j = b-int(sign < 0)
            while j >= int(sign < 0):
                cost = r*(16*(b*b-j*j)+sign*a*j)
                if cost >= width:
                    break
                kernel ^= 1 << cost
                j -= 1
    theta = 0
    bound = isqrt(width)+a+1
    for ell in range(-bound, bound+1):
        degree = slope*ell*ell+a*ell+padding
        if degree < width:
            theta ^= 1 << degree
    product = multiply(theta, kernel, width)
    assert product % (1 << padding) == 0
    return product >> padding


def unfolded(r, a, multiple, size):
    """Sum positive m and both allowed divisor residues, including every signed shift."""
    slope = 16//r
    step = r*multiple
    total = 0
    for m in range(1, (size-1)//a+1):
        column = 0
        for first in (a, 32-a):
            for index in range(m*first, size, 32*m):
                column ^= 1 << index
        radius = isqrt((size-1-m*a)//slope)
        # The shift b=0 is exactly the G_slope correction.
        for b in range(-((radius-m)//step), (m+radius)//step+1):
            if b:
                total ^= column << (slope*(m-step*b)**2)
    return total % (1 << size)


def controls(size):
    count = 0
    for r in (1, 2, 4, 8, 16):
        for a in range(1, 16, 2):
            for multiple in (1, 2, 3, 5, 8):
                actual = triangle(r, a, multiple, size)
                assert actual == unfolded(r, a, multiple, size)
                if r == 16:
                    assert not actual
                count += size
    print("Unfolded coefficients", count)


def odd_masks(initial, expected, first, period):
    """Follow the exact symbolic recurrence until the first literal repetition."""
    rows = [initial]
    while (following := section(rows[-1])) not in rows:
        rows.append(following)
    assert rows.index(following) == first and len(rows) == first+period
    masks = [evaluate(state) & 0xaa for state in rows]
    assert masks[first+(L+1-first) % period] == expected
    print("Tail starts, period, odd masks", first, period, bytes(masks).hex(" "))
    return masks


def check_algebraic():
    odd = odd_masks({(4, 1, 1, 1, 6, 0)}, 0, 10, 1)
    extra = odd_masks({(0, 1, 0, 0, 0, 4), (5, 1, 0, 0, 2, 0)}, 0xa2, 10, 2)
    size = 7*2**11+1
    full = triangle(4, 1, 1, size)
    even = triangle(4, 1, 2, size)
    h, g16 = series(1, size)
    g4 = corrected(4, size)
    assert down(down(g4)) == g16 % (1 << ((size+3)//4))
    delta = sum(1 << (j*j) for j in range(1, isqrt(size-1)+1, 2))
    s = sum(1 << (j*j) for j in range(1, isqrt(size-1)+1))
    correction = (square(square(h)) ^ multiply(square(square(delta)), h ^ square(h), size))
    assert (full ^ g4 ^ correction) % (1 << size) == 0
    for masks, row in ((odd, full ^ even), (extra, full ^ g4)):
        source = multiply(s, row, size)
        for k, expected in enumerate(masks):
            actual = sum(((source >> (c << k)) & 1) << c for c in HEIGHTS)
            assert actual == expected
    print("Direct algebraic heights", len(HEIGHTS)*(len(odd)+len(extra)))
    return extra


def divisor_mask(k):
    """Directly test integer divisors in the four-height sum for small k."""
    mask = 0
    for c in HEIGHTS:
        target = c << k
        for i in range(1, isqrt(target-1)+1):
            rest = target-i*i
            for m in range(1, isqrt((rest-1)//4)+1):
                v, rem = divmod(rest, m)
                if not rem and (v-4*m) % 32 in (1, 31):
                    mask ^= 1 << c
    return mask


def direct_checks(corrections):
    results = []
    for k in range(4, 14):
        n_scale = 1 << (k-4)
        total = 0
        for degree in requests(n_scale, 1, 1):
            total ^= raw(degree)
        masks = corrections[k if k < 10 else 10+k%2]
        value = divisor_mask(k)
        assert (masks ^ value).bit_count() % 2 == total
        results.append(value)
    print("Direct strict-divisor masks at exponents 4 to 13", bytes(results).hex(" "))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    controls(1024)
    direct_checks(check_algebraic())
    print("CPU seconds", round(process_time()-start, 4))
