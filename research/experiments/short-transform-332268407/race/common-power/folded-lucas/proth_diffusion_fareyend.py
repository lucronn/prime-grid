"""Remove both remaining endpoint sums. Only symmetric corrections survive."""

from functools import cache
from math import isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_fareycross import HEIGHTS, label, triangle
from proth_diffusion_fareylayers import ends, symmetric
from proth_diffusion_walk import divisors


def endpoint_mask(g, u):
    return label(pow(1+g*u, -1, 32)) ^ label(pow(1-g*u, -1, 32))


def rescale(mask, unit):
    return sum(label(i*unit) for i in range(1, 16, 2) if label(i) & mask)


def marks():
    # Folding endpoint weights by u -> u^-1, as masks for u times the first entry.
    wanted = {(4, 4): 0x81, (4, 8): 0x66, (8, 4): 0x66}
    checks = 0
    for source in (4, 8, None):
        for g in (4, 8, 16, 32):
            mark = wanted.get((source, g), 0)
            new = 0x66 if mark == 0x81 else 0
            for t in range(1, 32, 4):
                u = 1+g*t
                inv = pow(u, -1, 32)
                left = right = 0x66
                if source:
                    left = endpoint_mask(source, u)
                    right = endpoint_mask(source, inv)
                assert rescale(left, u) ^ rescale(right, inv) == mark
                a, b = pow(1+g*t, -1, 32), pow(1-g*t, -1, 32)
                assert rescale(mark, a) ^ rescale(mark, b) == new
                checks += 1
    print("Mask transitions", checks)


def diagonal_mask(p):
    return label(1) if p == 1 else label(1) ^ label(p)


def diagonals():
    for W in (64, 128, 256):
        for p in HEIGHTS:
            masks = [0, 0]
            for a, b, c, d in triangle(p, W):
                if a == b and c % 4 == a % 4:
                    k = c*pow(a, -1, W) % W
                    assert k in (1, 1+W//2)
                    masks[k//(W//2)] ^= label(a)
            assert masks == [diagonal_mask(p), 0]
    print("Fixed masks", 24)


def factors(n):
    return [(int(q), int(e)) for q, e in fmpz(n).factor()]


@cache
def correction(p, g, W):
    """All eight absolute labels of the symmetric term by divisors of the positive sum."""
    total = p*W*W
    mask = 0
    for b in range(1, isqrt(total-1)+1, 2):
        n = total+b*b
        for D in divisors(factors(n)):
            if 2*b < g*D and g*b*D < n:
                mask ^= label(n//D-g*b)
    return mask


def select(mask, wanted):
    return (mask & wanted).bit_count() % 2


def endpoints(p, Y):
    fixed = diagonal_mask(p)
    tail = select(fixed, 0x66)
    e4 = select(fixed, endpoint_mask(4, 1)) ^ tail
    e4 ^= select(correction(p, 4, Y//16), 0x81)
    e4 ^= select(correction(p, 8, Y//32), 0x66)
    e8 = select(fixed, endpoint_mask(8, 1)) ^ select(correction(p, 4, Y//32), 0x66)
    return e4, e8


def original(p, Y):
    """Parity via the ordinary two-square formula at each positive translated argument."""
    total = p*Y*Y
    answer = 0
    arguments = 0
    for c in range(1, isqrt(total-1)+1, 2):
        if c % 32 not in (1, 31):
            continue
        for d in range(c+(-2*c) % Y, (total-1)//c+1, Y):
            n = total-c*d
            representations = 1
            for prime, power in factors(n):
                if prime % 4 == 3 and power % 2:
                    representations = 0
                    break
                if prime % 4 == 1:
                    representations *= power+1
            answer ^= (representations//2) % 2
            arguments += 1
    return answer, arguments


def full(l):
    Y = 1 << l
    assert Y >= 8192
    count = 0
    bits = []
    for p in HEIGHTS:
        e4, e8 = endpoints(p, Y)
        # Fixed original orbits have parity one for each p. The only odd mixed term is p=1, g=8.
        value = 1 ^ int(p == 1) ^ e4 ^ e8
        for r in range(2, l-1):
            value ^= correction(p, 1 << r, Y >> r) & 1
        expected, arguments = original(p, Y)
        assert value == expected
        bits.append(value)
        count += arguments
    print("L, four triangle bits, two-square arguments", l, bits, count)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    marks()
    diagonals()
    for l in (9, 10, 11):
        Y = 1 << l
        for p in HEIGHTS:
            e4, e8 = endpoints(p, Y)
            assert e4 == ends(p, 4, Y//4) % 2 and e8 == ends(p, 8, Y//8) % 2
            for g in (4, 8):
                W = Y//g
                assert correction(p, g, W) & 1 == symmetric(p, g, W) % 2
    print("Endpoint and direct inequality comparisons", 24, 24)
    for l in (13, 14):
        full(l)
    print("CPU seconds", round(process_time()-start, 4))
