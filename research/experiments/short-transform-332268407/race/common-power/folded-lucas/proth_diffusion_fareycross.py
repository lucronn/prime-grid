"""A quadratic crossing formula and a direct divisor implementation of the triangle."""

from collections import Counter
from functools import cache
from math import isqrt
from time import process_time

from proth_diffusion_fareyfixed import HEIGHTS, counts


def label(x):
    assert x % 2
    return 1 << (min(x % 32, -x % 32)//2)


def products(total):
    """Ordered odd factor pairs of an odd number."""
    for a in range(1, isqrt(total)+1, 2):
        b, rem = divmod(total, a)
        if rem == 0:
            yield a, b
            if a < b:
                yield b, a


def triangle(p, Y):
    """Ordered odd a,b,c,d with ab+cd=pY² and Y dividing c+d."""
    N = p*Y*Y
    for small in range(1, isqrt(N-1)+1, 2):
        first = small+(-2*small) % Y
        for large in range(first, (N-1)//small+1, Y):
            for a, b in products(N-small*large):
                yield a, b, small, large
                yield a, b, large, small


@cache
def rows(p):
    return [(a, b, c, d) for a in range(1, 4*p, 2)
            for b in range(1, 4*p//a+1, 2)
            for c, d in products(4*p-a*b)]


def edges(k, Y):
    """Columns (a,2i),(b,2j) of determinant two, walking back toward (1,0)."""
    a, i = k, Y//2
    while i:
        if i < 0:
            a, i = -a, -i
        j = pow(a, -1, i)
        b = (a*j-1)//i
        if b % 2 == 0:
            j -= i
            b -= a
        assert a*j-b*i == 1 and b % 2 and abs(j) < i
        yield a, i, b, j
        a, i = b, j


@cache
def self_mask(p, i, j):
    mask = 0
    for A, B, C, D in rows(p):
        mask ^= label(A*j*j+B*i*i+(D-C)*i*j)
    return mask


def bilinear(p, left, right):
    """All projective crossings of two different edges and the symmetric subset."""
    a, i, b, j = left
    u, s, v, t = right
    # Relative change of basis from the first edge to the second.
    e, f, g, h = j*u-b*s, j*v-b*t, a*s-i*u, a*t-i*v
    full = symmetric = 0
    for A, B, C, D in rows(p):
        base = A*j*t+B*i*s
        shift = D*i*t-C*j*s
        for sign in (-1, 1):
            mark = label(base+sign*shift)
            full ^= mark
            if B*g-A*f+sign*(C*e+D*h) == 0:
                symmetric ^= mark
    return full, symmetric


def split(p, k, Y):
    """Return ordinary edge terms and the necessary transpose correction."""
    previous = []
    main = correction = 0
    for edge in edges(k, Y):
        _, i, _, j = edge
        main ^= self_mask(p, i % 32, j % 32)
        for other in previous:
            full, symmetric = bilinear(p, edge, other)
            main ^= full
            correction ^= symmetric
        previous.append(edge)
    return main, correction


def orbit_exponent(k, Y):
    if k % 4 == 3:
        k = -k
    delta = (k-1) % Y
    return (delta & -delta).bit_length()-1 if delta else Y.bit_length()-1


def direct(p, Y):
    """Independent counts per slope and weighted totals per inversion layer."""
    masks = Counter()
    layers = Counter()
    fixed = 0
    for a, b, c, d in triangle(p, Y):
        k = c*pow(a, -1, Y) % Y
        masks[k] ^= label(a)
        if c % 32 != 1 or a > b or (a == b and a % 4 != 3):
            continue
        r = orbit_exponent(k, Y)
        if 2 << r >= Y:
            fixed += 1
        else:
            layers[r] += 1
    assert fixed == sum(counts(p, Y//2))
    return masks, layers


def triangle_points(p, Y):
    """Direct positive two-square count over the original triangle at spacing Y/64."""
    points = Counter()
    total = p*Y*Y
    for x in range(1, isqrt(total-1)+1, 2):
        for y in range(4, isqrt(total-1-x*x)+1, 4):
            points[x*x+y*y] += 1
    result = 0
    for multiple in range(1, p*Y+1):
        n = multiple*(Y//64)
        for j in range(1-n, n+1):
            remainder = total+1-1024*(n*n-j*j)-64*j
            result += points[remainder]
    return result


def check(Y):
    checked = orbits = changed = 0
    for p in HEIGHTS:
        masks, layers = direct(p, Y)
        divisor_count = sum(layers.values())+sum(counts(p, Y//2))
        assert (divisor_count-triangle_points(p, Y)) % 2 == 0
        for k in range(1, Y, 2):
            main, correction = split(p, k, Y)
            assert masks[k] == main ^ correction
            changed += bool(correction & label(pow(k, -1, 32)))
            checked += 1
        for r in range(2, Y.bit_length()-2):
            g = 1 << r
            hits = 0
            for k in range(1+g, Y, 4*g):
                hits += bool(masks[k] & label(pow(k, -1, 32)))
                orbits += 1
            assert (hits-layers[r]) % 2 == 0
    print("Y, masks, orbits, correction changes", Y, checked, orbits, changed)


def witness():
    k, Y = 125, 512
    main = correction = 0
    for p in HEIGHTS:
        a, b = split(p, k, Y)
        main ^= a
        correction ^= b
    select = label(pow(k, -1, 32))
    assert (main, correction, select) == (0xdb, 0x20, 0x20)
    print("Y=512 k=125", hex(main), hex(correction), hex(select))


if __name__ == "__main__":
    started = process_time()
    assert [len(rows(p)) for p in HEIGHTS] == [4, 24, 48, 80]
    for Y in (64, 128):
        check(Y)
    witness()
    print("CPU seconds", round(process_time()-started, 4))
