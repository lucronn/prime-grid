"""One triangular-by-square Laurent product for a grouped primitive circle test."""
from collections import defaultdict
from math import isqrt
from time import process_time

from flint import ctx, fmpz, nmod_poly

from grid_octic_circle import proth
from proth_eta import COUNT, EXPONENT


def thresholds():
    """c_j=cosh^2(j log(1+sqrt(2)))."""
    previous, current = 1, 3
    while True:
        yield (previous+1)//2
        previous, current = current, 6*current-previous


def band(n, top):
    for j, c in enumerate(thresholds()):
        if c*n > 9*top:
            return j-1


def left(top):
    for a in range((isqrt(9*top)+1)//2):
        yield a*(a+1)


def right(top):
    for j in range(1, isqrt(9*top//8)+1):
        square = j*j
        if 16*square < top:
            yield 4*square
        if 8*square < top:
            yield 2*square
        yield 1-2*square


def accept(k, imaginary, real):
    assert 2 <= k <= 12
    return imaginary == 2 and k <= real <= k+1


def dense(top):
    """Use a prime larger than every integer coefficient on the small examples."""
    modulus = 2147483647
    assert isqrt(9*top) < modulus
    a = nmod_poly([], modulus)
    b = nmod_poly([], modulus)
    shift = 2*isqrt(9*top//8)**2
    for i in left(top):
        a[i] = 1
    for j in right(top):
        b[j+shift] = 1
    return a*b, shift


def dense_check():
    top = 1+(191 << 9)
    poly, shift = dense(top)
    primes = 0
    for n in range(17, top+1, 24):
        k = band(n, top)
        i = shift+(n-1)//4
        imaginary, real = int(poly[i]), int(poly[i+1])
        orbits = 0
        for y in range(2, isqrt((n-1)//2)+1, 2):
            square = n+2*y*y
            if isqrt(square)**2 == square:
                orbits += 1
        assert k*orbits <= real <= (k+1)*orbits
        decision = accept(k, min(imaginary, 14), min(real, 14))
        assert decision == bool(fmpz(n).is_prime())
        primes += decision
    print("Dense top, checks, primes", top, (top-17)//24+1, primes)
    return poly, shift


def section(m, size):
    """Extract both channels by joining Laurent exponents in one residue class."""
    top = 1+((3*size-1) << m)
    start, stride = 1 << (m-1), 3 << (m-2)
    grouped = defaultdict(list)
    for j in right(top):
        # Move the real channel down one to share the same requested residue.
        grouped[(j & ~1) % stride].append(j)
    channels = (bytearray(size), bytearray(size))
    terms = matches = 0
    for i in left(top):
        terms += 1
        for j in grouped.get((start-i) % stride, ()):
            matches += 1
            t = (i+j-start)//stride
            if 0 <= t < size:
                row = channels[j & 1]
                if row[t] < 14:
                    row[t] += 1
    return channels, terms, matches


def compare(m, size, reference=None):
    top = 1+((3*size-1) << m)
    start = process_time()
    channels, terms, matches = section(m, size)
    result = bytearray()
    for t in range(size):
        n = 1+((2+3*t) << m)
        result.append(accept(band(n, top), channels[0][t], channels[1][t]))
        if reference is not None:
            poly, shift = reference
            index = shift+(n-1)//4
            assert all(channels[i][t] == min(int(poly[index+i]), 14) for i in (0, 1))
    duration = process_time()-start
    start = process_time()
    direct = bytearray()
    for t in range(size):
        n = 1+((2+3*t) << m)
        direct.append(pow(3, n//2, n) == n-1)
    power_time = process_time()-start
    assert result == direct
    start = process_time()
    primitive, _, _, _ = proth(m, size, m//2)
    circle_time = process_time()-start
    assert result == primitive
    print("m, labels, primes, left terms, residue matches, section / sweep / Proth seconds",
          m, size, sum(result), terms, matches, round(duration, 5),
          round(circle_time, 5), round(power_time, 5))


def residue_collision():
    """A first-order failure if saturating counts are replaced by residues."""
    m, size, t = 25, 1 << 21, 82
    top = 1+((3*size-1) << m)
    n = 1+((2+3*t) << m)
    assert n == 49*169826513 and fmpz(n//49).is_prime()
    # Compute both imaginary counts by squares, and enumerate each real orbit
    # from a reduced representative using the fundamental norm-one unit.
    imaginary = real = orbits = 0
    for y in range(2, isqrt(n)+1, 2):
        if y % 4 == 0:
            rest = n-y*y
            imaginary += isqrt(rest)**2 == rest
        if 2*y*y >= n:
            continue
        rest = n-2*y*y
        imaginary += isqrt(rest)**2 == rest
        x = isqrt(n+2*y*y)
        if x*x != n+2*y*y:
            continue
        orbits += 1
        for signed in (y, -y):
            a, b = x, signed
            while a*a <= 9*top:
                real += b > 0
                a, b = 3*a+4*b, 2*a+3*b
    k = band(n, top)
    assert (k, imaginary, real, orbits) == (7, 2, 24, 3)
    assert accept(k, imaginary % 16, real % 16)
    assert not accept(k, min(14, imaginary), min(14, real))
    print("Mod-16 collision n, k, imaginary, real, orbits", n, k, imaginary, real, orbits)


def full_window():
    """Across all input labels the band endpoints use only small integers."""
    assert EXPONENT == 332_192_807 and COUNT == 1 << 26
    high = 3*COUNT-1
    previous = COUNT
    histogram = {}
    for j, c in enumerate(thresholds()):
        assert c.bit_length() < EXPONENT
        bound = (9*high-int(c > 9))//c
        count = min(COUNT, (bound+1)//3)
        if count != previous:
            histogram[j-1] = previous-count
        if not count:
            break
        previous = count
    assert set(histogram) == set(range(2, 13))
    assert sum(histogram.values()) == COUNT
    # The top label is greater than 2^(m+27).
    assert high > 1 << 27 and (EXPONENT+27)//2 == 166_096_417
    print("Full k histogram", histogram)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    compare(9, 64, dense_check())
    compare(15, 5461)
    compare(19, 128)
    compare(25, 1024)
    residue_collision()
    full_window()
    print("CPU seconds", round(process_time()-start, 3))
