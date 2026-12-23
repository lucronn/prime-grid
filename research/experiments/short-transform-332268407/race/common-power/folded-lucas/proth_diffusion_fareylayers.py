"""Cut the positive-product triangle at (u,W) and sum the high valuation layers."""

from math import isqrt
from time import process_time

from proth_diffusion_fareycross import HEIGHTS, direct, products, triangle

L = 83_048_203
LAST = 55_365_469


def ends(p, g, W):
    if g % 16 == 0:
        return 0
    count = 0
    for a, b, c, d in triangle(p, W):
        if a % 4 == c % 4:
            count += (a+g*c) % 32 in (1, 31)
            count += (a-g*c) % 32 in (1, 31)
    return count


def mixed(p, g, W):
    if 2*g % W == 0:
        return 0
    count = 0
    total = p*W*W
    for b in range(1, isqrt(total-1)+1, 2):
        for c in range(b+2, (total-1)//b+1, 2):
            if (b+c) % (2*g) != g:
                continue
            for a, D in products(total-b*c):
                if a % 32 in (1, 31) and (b+c) % W in (g*D % W, -g*D % W):
                    count += 1
    return count


def symmetric(p, g, W):
    """The exact b+c=gD correction. The selected entry is a=(pW²-bc)/D."""
    total = p*W*W
    count = 0
    for b in range(1, isqrt(total-1)+1, 2):
        numerator = total+b*b
        first = (2*b)//g+1
        for D in range(first | 1, (numerator-1)//(g*b)+1, 2):
            A, remainder = divmod(numerator, D)
            if remainder == 0 and (A-g*b) % 32 in (1, 31):
                count += 1
    return count


def controls():
    cases = [0, 0, 0]
    for Y in (64, 128, 256):
        for p in HEIGHTS:
            _, layers = direct(p, Y)
            for r in range(2, Y.bit_length()-2):
                g = 1 << r
                W = Y//g
                parts = ends(p, g, W), mixed(p, g, W), symmetric(p, g, W)
                assert (layers[r]-sum(parts)) % 2 == 0, (p, Y, r, parts, layers[r])
                category = 0 if 2*g < W else 1 if 2*g == W else 2
                cases[category] += 1
    print("Checks with W above, equal to, below 2g", cases)


def upper_limit(l, r, p):
    """Integer bound for the product bD in the region where the quadratic term drops out."""
    shift = 2*l-3*r
    assert r >= 5 and l-r >= 3 and 2*r+1 >= l
    assert r >= 2*max(shift, 0)+8
    return p << shift if shift >= 0 else p >> -shift


def by_denominator(l, r, p):
    limit = upper_limit(l, r, p)
    count = 0
    # For each odd b mod 16, D has exactly two possible residues modulo 32.
    for residue in range(1, 8, 2):
        for first in (residue**2 % 32, -residue**2 % 32):
            for D in range(first, limit//residue+1, 32):
                required = -p*pow(2, 2*(l-r), D) % D
                for root in (residue, 16-residue):
                    for b in range(root, limit//D+1, 16):
                        count += b*b % D == required
    return count


def by_numerator(l, r, p):
    """Scan the inverse order with a separate modular squaring."""
    limit = upper_limit(l, r, p)
    count = 0
    for b in range(1, limit+1, 2):
        square = b*b
        for first in (square % 32, -square % 32):
            for D in range(first, limit//b+1, 32):
                height = pow(2, l-r, D)
                count += (square+p*height*height) % D == 0
    return count


def target():
    assert 2*L-3*LAST == -1 and L-2 > LAST
    assert 14 < 1 << (3*(LAST+1)-2*L)
    total = 0
    for r in range(LAST, LAST-7, -1):
        counts = [by_denominator(L, r, p) for p in HEIGHTS]
        assert counts == [by_numerator(L, r, p) for p in HEIGHTS]
        print("r, power, counts, XOR", r, 2*L-3*r, counts, sum(counts) % 2)
        total ^= sum(counts) % 2
    assert total == 1
    print("High layers including the four fixed residues", total)


if __name__ == "__main__":
    start = process_time()
    controls()
    for p in HEIGHTS:
        for l, r in ((19, 13), (20, 14), (24, 16), (26, 17), (31, 20), (43, 27)):
            assert symmetric(p, 1 << r, 1 << (l-r)) == by_denominator(l, r, p)
    target()
    print("CPU seconds", round(process_time()-start, 4))
