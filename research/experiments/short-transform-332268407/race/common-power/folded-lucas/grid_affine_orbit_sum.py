"""Permutation traces, translated root masks and sparse probe bounds."""
from itertools import product
from math import gcd, lcm
from random import Random
from time import process_time

from flint import ctx, fmpz, nmod_poly


FIELD = 127
N = 332_192_810


def roots(n):
    return [int(pow(x, 128, n) == n-1) for x in range(n)]


def shift_rank(mask):
    modulus = nmod_poly([-1]+[0]*(len(mask)-1)+[1], FIELD)
    return len(mask)-int(nmod_poly(mask, FIELD).gcd(modulus).degree())


def constraints(values, n):
    return [(x*x-y) % n for x, y in zip(values, values[1:]+[-1], strict=True)]


def quadratic(u, v, n):
    return v, [(x+c) % n for x, c in zip(u, constraints(v, n), strict=True)]


def inverse(u, v, n):
    return [(x-c) % n for x, c in zip(v, constraints(u, n), strict=True)], u


def traces():
    """Enumerate two-dimensional maps, and the forced values of the seven squares."""
    checked = 0
    for n in (3, 5, 17, 257, 769):
        seen = bytearray(n*n)
        offset = [(pow(y, 128, n)+1) % n for y in range(n)]
        fixed = []
        for x, y in product(range(n), repeat=2):
            a, b = y, (x+offset[y]) % n
            assert not seen[a*n+b]
            seen[a*n+b] = 1
            if (x, y) == (a, b):
                fixed.append(x)
        assert len(fixed) == sum(roots(n))
        checked += len(seen)
    rng = Random(217)
    total = 0
    for n in (257, 769, 3329, 33281, 257**2, 257*769):
        mask = roots(n)
        for x, bit in enumerate(mask):
            u = [x]
            for _ in range(6):
                u.append(u[-1]**2 % n)
            assert (quadratic(u, u, n) == (u, u)) == bit
        for _ in range(256):
            u, v = [[rng.randrange(n) for _ in range(7)] for _ in range(2)]
            assert inverse(*quadratic(u, v, n), n) == (u, v)
        total += len(mask)
        print("Trace label, fixed points, mod 127, prime", n, sum(mask),
              sum(mask) % FIELD, bool(fmpz(n).is_prime()))
    print("Planar points and forced quadratic inputs", checked, total)


def ranks():
    """One affine progression, then a direct combined periodic signal."""
    rng = Random(256)
    labels = [3329+9984*i for i in range(8)]
    assert all(n % 256 == 1 and n % 12 == 5 for n in labels)
    total = 0
    for n in labels:
        mask = roots(n)
        if not fmpz(n).is_prime():
            assert not any(mask)
            continue
        assert sum(mask) == 128
        cubic = [mask[(pow(x+3, 3, n)+1) % n] for x in range(n)]
        shuffled = mask.copy()
        rng.shuffle(shuffled)
        assert sum(cubic) == sum(shuffled) == 128
        measured = [shift_rank(row) for row in (mask, cubic, shuffled)]
        assert measured == [n, n, n]
        print("Prime and three ranks", n, measured)
        total += n-1
    print("Nonconstant rank on affine progression", total)
    left, right = 257, 769
    a, b = roots(left), roots(right)
    size = lcm(left, right)
    assert gcd(size, FIELD) == 1
    for _ in range(2):
        signal = [(left*a[t % left]+right*b[t % right]) % FIELD for t in range(size)]
        average = sum(signal)*pow(size, -1, FIELD) % FIELD
        rank = shift_rank(signal)
        assert average == 2 and rank == shift_rank(a)+shift_rank(b)-1
        print("Period, average and rank", size, average, rank)
        rng.shuffle(a)
        rng.shuffle(b)


def box_multiplier(p, support, representatives):
    """Find two dilations sharing a box and measure the compressed degree."""
    assert 0 < len(representatives) <= 5
    side = 1
    while (side+1)**len(representatives) < p:
        side += 1
    boxes = {}
    for t in range(p):
        key = tuple((t*x % p)*side//p for x in representatives)
        if key in boxes:
            scale = t-boxes[key]
            origin = support[0] if len(representatives) == len(support)-1 else 0
            positions = [(scale*(x-origin)+p//2) % p-p//2 for x in support]
            degree = max(positions)-min(positions)
            assert degree*side < 2*p
            return degree
        boxes[key] = t
    raise AssertionError("The pigeonhole count failed")


def reduced_boxes():
    """Stress the degree bound where at least two boxes fit per coordinate."""
    rng = Random(42)
    checks = 0
    maximum = 0
    for p in range(41, 2001, 8):
        if not fmpz(p).is_prime():
            continue
        roots8 = [x for x in range(p) if pow(x, 4, p) == p-1]
        assert len(roots8) == 4
        for mode in range(8):
            if mode == 0:
                support = roots8
                reps = [x for x in support if 2*x < p]
            else:
                support = rng.sample(range(p), 4)
                reps = [(x-support[0]) % p for x in support[1:]]
            degree = box_multiplier(p, support, reps)
            mask = [0]*p
            for x in support:
                mask[x] = 1
            missing = p-shift_rank(mask)
            maximum = max(maximum, missing)
            assert missing <= degree
            checks += 1
    print("Reduced box trials and largest rank deficit", checks, maximum)


def bounds():
    for dimensions in (64, 127):
        bits = N//dimensions
        assert bits*dimensions <= N
        print("Dimension, box side exponent, sparse cancellation exponent",
              dimensions, bits, bits-1)
    distinct = 11_200_000
    assert (256*distinct)**10 > 3**10*2**297
    assert 297*distinct > 10*(N+2)
    assert N-7*distinct-26 == 253_792_784
    assert N-7 == 332_192_803
    print("Uniform one-shift hit probability exponent", 26+7*distinct-N)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions for the replay")
    ctx.threads = 1
    started = process_time()
    traces()
    ranks()
    reduced_boxes()
    bounds()
    print("Single-thread CPU seconds", round(process_time()-started, 3))
