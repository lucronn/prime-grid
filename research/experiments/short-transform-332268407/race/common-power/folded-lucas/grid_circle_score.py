"""One shared integer coefficient per Proth decision, with an exact sparse extraction."""
from collections import Counter
from hashlib import sha256
from math import isqrt
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, nmod_poly

from grid_circle_overlay import LENGTH
from grid_circle_sections import thresholds
from grid_octic_circle import CHECKS, Work, progression
from grid_straight_transfer import ELIGIBLE, remaining_mask
from proth_eta import COUNT, EXPONENT

# x^2 + d*y^2, required divisor of y, coefficient weight.
FORMS = ((1, 4, 2), (2, 2, 3), (-2, 2, 2))
LIMIT = 30


def cutoffs(top):
    """Inclusive ends in n, for orbits contributing at least 1, 2, ... points."""
    for c in thresholds():
        if c == 1:
            continue
        end = top//(c-1)
        if end < 17:
            return
        yield end


def decision(score, n, ends):
    k = sum(n <= end for end in ends)
    assert 1 <= k <= 11
    return score in (5+2*k, 7+2*k)


def multiply(top):
    """Ordinary shifted Laurent product. Small inputs only."""
    shift = top//8
    modulus = 2_147_483_647
    assert 7*isqrt(2*top) < modulus
    first = nmod_poly([], modulus)
    second = nmod_poly([], modulus)
    for a in range((isqrt(2*top)+1)//2):
        first[a*(a+1)//2] = 1
    for d, step, weight in FORMS:
        for j in range(1, isqrt(top//(abs(d)*step**2))+1):
            position = shift+(d*(step*j)**2)//8
            second[position] += weight
    return first*second, shift


def offsets(bits, d, step):
    """Represent both signs of y by a single residue s <= B/2."""
    base = 1 << bits
    half = base//2
    for w in range(0, half, step//2):
        z = d*w*w
        inverse = pow(1+z, -1, base)
        s = 2*w*inverse % base
        if s > half:
            continue
        r = (1-z)*inverse % base
        numerator = 1-r*r-d*s*s
        assert r % 4 == 1 and s % step == 0 and numerator % (2*base) == 0
        inverse = pow(r, -1, half)
        yield r, s, -d*s*inverse % half, numerator//(2*base)*inverse % half


def coefficients(m, size, bits):
    """Accumulate all three norm counts directly in one array."""
    assert bits >= 3 and 2*bits <= m
    top = 1+((3*size-1) << m)
    base = 1 << bits
    half = base//2
    scores = [0]*size
    work = Work()
    for d, step, weight in FORMS:
        x_max = isqrt(2*top if d < 0 else top)
        y_max = isqrt(top//abs(d))
        for r, s, slope, intercept in offsets(bits, d, step):
            work.rows += 1
            left, right = -((x_max+r)//base), (x_max-r)//base
            first = -((y_max+s)//base)
            if s in (0, half):
                first = int(s == 0)
            last = (y_max-s)//base
            for a, j in progression(half, slope, intercept, left, right, first, last, work):
                work.points += 1
                x, y = r+base*a, s+base*j
                t, residue = divmod(x*x+d*y*y-1-(2 << m), 3 << m)
                if residue == 0 and 0 <= t < size:
                    scores[t] += weight
    assert work.rows == 5*base//8+3
    return scores, work


def count_by_ideals(n, top):
    """Independent integer formula with direct enumeration of the real coordinate."""
    factors = fmpz(n).factor()
    def count(classes):
        ways = 1
        for p, exponent in factors:
            if int(p) % 8 in classes:
                ways *= exponent+1
            elif exponent % 2:
                return 0
        return ways//2

    gaussian = count((1, 5))
    second = count((1, 3))
    real_orbits = count((1, 7))
    real = 0
    for y in range(2, isqrt(top//2)+1, 2):
        square = n+2*y*y
        real += isqrt(square)**2 == square
    k = sum(n <= end for end in cutoffs(top))
    assert k*real_orbits <= real <= (k+1)*real_orbits
    return 2*gaussian+3*second+2*real


def small():
    seen = 0
    for top in (17, 137, 16_001, 97_793):
        product, shift = multiply(top)
        ends = tuple(cutoffs(top))
        for n in range(17, top+1, 24):
            score = int(product[shift+n//8])
            assert score == count_by_ideals(n, top)
            assert decision(min(score, LIMIT), n, ends) == bool(fmpz(n).is_prime())
            seen += 1
    print("Dense coefficients with independent counts", seen)


def compare(m, size, bits, digest=None):
    top = 1+((3*size-1) << m)
    ends = tuple(cutoffs(top))
    start = process_time()
    scores, work = coefficients(m, size, bits)
    flags = bytearray(decision(min(score, LIMIT), 1+((2+3*t) << m), ends)
                      for t, score in enumerate(scores))
    elapsed = process_time()-start
    start = process_time()
    direct = bytearray()
    for t in range(size):
        n = 1+((2+3*t) << m)
        direct.append(pow(3, n//2, n) == n-1)
    seconds = process_time()-start
    assert flags == direct
    if digest:
        assert sha256(flags).hexdigest() == digest
    print("m, size, b, primes, max score, rows, points, CPU seconds score / Proth",
          m, size, bits, sum(flags), max(scores), work.rows, work.points,
          round(elapsed, 6), round(seconds, 6))
    return scores


def check_cuts():
    for m, size in ((9, 64), (13, 128)):
        product, shift = multiply(1+((3*size-1) << m))
        expected = [int(product[shift+((2+3*t) << (m-3))]) for t in range(size)]
        for b in range(3, m//2+1):
            assert coefficients(m, size, b)[0] == expected
    print("Every admissible cut passed on both short products")


def alias():
    top = 1+((3*40_000-1) << 29)
    n = 1+((2+3*2136) << 29)
    assert n == 7**6 * 29_250_929 and fmpz(29_250_929).is_prime()
    ends = tuple(cutoffs(top))
    score = count_by_ideals(n, top)
    assert score == 41 and sum(n <= end for end in ends) == 2
    assert decision(score % 32, n, ends)
    assert not decision(min(score, LIMIT), n, ends)
    print("Modulo 32 false positive", n, score, score % 32)


def full():
    packed = remaining_mask()
    flags = np.unpackbits(np.frombuffer(packed, np.uint8), bitorder="little")
    assert len(flags) == COUNT and flags.sum() == ELIGIBLE
    high = 3*COUNT-1
    previous = COUNT
    counts = {}
    for k, c in enumerate(thresholds()):
        if k <= 1:
            continue
        # (c-1)*n_t <= N.  The constant 1 tightens the multiplier bound by one.
        bound = (high-1)//(c-1)
        count = (bound+1)//3
        counts[k-1] = int(flags[count:previous].sum())
        previous = count
        if not count:
            break
    assert sum(counts.values()) == flags.sum()
    maximum = max(k for k, count in counts.items() if count)
    assert max(counts) == 11 and maximum == 9
    print("k histogram and maximum prime score among eligible labels", counts, 7+2*maximum)
    # Reduction modulo a random prime in (2^127,2^128) chosen after fixing the group.
    omega = (EXPONENT+28)//34
    assert omega == 9_770_377
    assert 1-arb("1.25506")*64/127 > arb(2).log()/2
    numerator = 2*ELIGIBLE*(omega+4)*2*128
    assert numerator*2**80 < 127*(1 << 128)
    print("Modular alias union bound", numerator/(127*2**128))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    small()
    check_cuts()
    alias()
    grid = compare(15, LENGTH, 7, "cc134a454164b73a25ea2327e2c6db28d1bd6765c61ef859ed0865617d8f3bda")
    print("Grid scores", sorted(Counter(grid).items()))
    for exponent, length, _, _, digest in CHECKS:
        b = min(exponent//2, (exponent+(3*length-1).bit_length()+2)//3)
        compare(exponent, length, b, digest)
    full()
