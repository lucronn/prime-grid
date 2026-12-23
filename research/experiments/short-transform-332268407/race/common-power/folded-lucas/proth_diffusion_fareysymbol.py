"""A modular symbol for the square-height change between paired slopes."""

from functools import cache
from math import gcd, isqrt
from time import process_time

from flint import ctx

from proth_diffusion_fareyshort import bit, orientation, rescale


S = (0, -1, 1, 0)
T = (1, 1, 0, 1)
EVEN = {4, 6, 8, 12, 18, 22, 24, 26}
ODD = {v+1 for v in EVEN}


def multiply(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h


def inverse(matrix):
    a, b, c, d = matrix
    assert a*d-b*c == 1
    return d, -b, -c, a


def representatives(level):
    for t in range(level):
        yield 1, 0, t, 1
    for t in range(0, level, 2):
        yield 0, -1, 1, t


def step(matrix, letter, level):
    raw = multiply(matrix, letter)
    _, _, c, d = raw
    if d % 2:
        new = 1, 0, c*pow(d, -1, level) % level, 1
    else:
        new = 0, -1, 1, d*pow(c, -1, level) % level
    generator = multiply(raw, inverse(new))
    assert not generator[2] % level
    return new, generator


@cache
def direct(a, t):
    """Enumerate sign changes of determinant minus one without a Farey path."""
    e = 16*t
    value = 0
    for first in range(1, e*e, 2):
        lo = -((first*a+e-1)//e)
        hi = (e-1-first*a)//e
        for cross in range(lo, hi+1):
            if (cross*cross-1) % first == 0:
                value ^= bit(first)
    return value


def phi(a, t):
    return orientation(1, abs(a), 16*abs(t))


def chi(a):
    return a % 8 in (3, 5)


def carry(a):
    return a % 16 in (5, 7, 9, 11)


def charge(matrix, letter):
    _, _, c, d = matrix
    if d == 1:
        return c in ODD or (letter == T and c in EVEN)
    return letter == T and d in EVEN


def check_generators():
    for a in range(1, 32, 2):
        assert rescale(0x3c, a*a) == 0x3c ^ (0xff*chi(a))
        for b in range(1, 32, 2):
            assert chi(a*b) == (chi(a) ^ chi(b))
            assert carry(a*b) == (carry(a) ^ carry(b) ^ (chi(a) and chi(b)))
    generators = {step(r, g, 16)[1] for r in representatives(16) for g in (S, T)}
    for a, b, c, d in generators:
        t = c//16
        first = direct(abs(a), abs(t))
        other = direct(abs(a), abs(b))
        assert phi(a, t) == first == other == phi(a, b)
        assert first ^ (0x3c*chi(a)) in (0, 0xff)
    print("Level 16 distinct generators", len(generators))

    entries = 0
    for r in representatives(32):
        for g in (S, T):
            _, (a, b, c, d) = step(r, g, 32)
            assert phi(a, c//32) ^ phi(a, c//16) == 0xff*charge(r, g)
            entries += 1
        current = r
        value = 0
        for _ in range(32):
            value ^= charge(current, T)
            current, _ = step(current, T, 32)
        assert current == r and value == 0
    print("Level 32 letter entries", entries)


@cache
def advance(matrix, count):
    value = 0
    for _ in range(count):
        value ^= charge(matrix, T)
        matrix, _ = step(matrix, T, 32)
    value ^= charge(matrix, S)
    return step(matrix, S, 32)[0], value


def symbol(w, t):
    """One traversal of the first column (w, 32t) by nearest-integer Euclid."""
    a, c = w, 32*(t % w)
    matrix = (1, 0, 0, 1)
    value = 0
    while c:
        quotient = (2*a+c)//(2*c)
        matrix, tick = advance(matrix, quotient % 32)
        value ^= tick
        a, c = c, quotient*c-a
    assert abs(a) == 1 and matrix == (1, 0, 0, 1)
    return value


def check_units():
    checks = 0
    for w in range(3, 96, 2):
        for t in range(1, w):
            if gcd(w, t) != 1:
                continue
            assert phi(w, t) == phi(w, pow(16*t, -1, w))
            assert 0xff*symbol(w, t) == phi(w, t) ^ phi(w, 2*t)
            assert symbol(w, t) == symbol(w, pow(32*t, -1, w))
            checks += 1
    print("Unit checks", checks)


def paired(h):
    """Compare each orientation pair with rounding and Fricke cancellation."""
    radius = isqrt((1 << (2*h+2))//7)
    total = residual = unpaired = parity = 0
    for j in range(1, h//2+1, 2):
        for w in range(1, (isqrt(radius) >> (j+1))+1, 2):
            upper = isqrt(radius-(w*w << (2*j+2)))
            width = 4*w if j == 1 else w
            endpoint = ((2*upper+width)//(2*width))*width
            original = 0
            classes = set()
            for u in range(1, max(upper, endpoint)+1, 2):
                if gcd(u, w) != 1 or (j == 1 and u % 8 not in (1, 7)):
                    continue
                t = pow(2, h-j-4, w)*pow(u, -1, w) % w
                if u <= upper:
                    lower = rescale(phi(w, 2*t), u*u+(w*w << (2*j)))
                    higher = rescale(phi(w, t), u*u+(w*w << (2*j+2)))
                    assert ((lower ^ higher) & 1) == symbol(w, t)
                    original ^= (lower ^ higher) & 1
                    total += 1
                if u > min(upper, endpoint):
                    classes.symmetric_difference_update([min(t, w-t)])
                    residual += 1
            reduced = 0
            for t in classes:
                partner = pow(32*t, -1, w)
                if min(partner, w-partner) not in classes:
                    reduced ^= symbol(w, t)
                    unpaired += 1
            assert original == reduced
            parity ^= original
    print("h, pairs, rounded, unpaired, parity", h, total, residual, unpaired, parity)


def target():
    h, j, w, bits = 83_048_201, 3, 7, 41_524_096
    assert 2*bits+7 < h-1
    scale = pow(2, h-j-4, w)
    residues = [(1+d*pow(2, bits, w)) % w for d in (4, 5)]
    assert residues == [2, 4]
    arguments = [scale*pow(u, -1, w) % w for u in residues]
    assert arguments == [1, 4]
    assert [symbol(w, t) for t in arguments] == [1, 0]
    print("Target common bits, residues, arguments", bits, residues, arguments)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    check_generators()
    check_units()
    for height in (7, 10, 13, 16):
        paired(height)
    target()
    print("CPU seconds", round(process_time()-start, 4))
