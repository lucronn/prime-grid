"""Sum whole lines of a thin annulus for a prime-grid window or an exact final check."""
from math import isqrt
from time import process_time

from flint import ctx, fmpz

from grid_circle_cube import Q, RESIDUE, POWER, verify_finalist
from grid_circle_windows import LENGTH, disk, residues


def normal(num, den, h):
    """Last continued-fraction convergent of denominator at most h."""
    x, y = abs(num), den
    p, q, v, d = 0, 1, 1, 0
    while y:
        step, residue = divmod(x, y)
        if step*d+q > h:
            break
        p, q, v, d = v, d, step*v+p, step*d+q
        x, y = y, residue
    if num < 0:
        v = -v
    assert d <= h and h*abs(d*num-v*den) <= den
    return v, d


def intervals(a, b, t, u, d, v, last, low, high):
    """Ranges of k with u-v*k > t+d*k and low <= a*(u-v*k)^2 + b*(t+d*k)^2 <= high."""
    first = 0
    if d+v > 0:
        last = min(last, (u-t-1)//(d+v))
    elif d+v < 0:
        first = max(first, -((u-t-1)//(-d-v)))
    elif u <= t:
        return
    if first > last:
        return

    # Complete the square: A*norm = (A*k+B)^2 + A*C-B^2.
    A = a*v*v+b*d*d
    B = b*t*d-a*u*v
    C = a*u*u+b*t*t
    if A < 0:
        A, B, C, low, high = -A, -B, -C, -high, -low
    assert A > 0
    upper = A*(high-C)+B*B
    if upper < 0:
        return
    radius = isqrt(upper)
    first = max(first, -((radius+B)//A))
    last = min(last, (radius-B)//A)
    if first > last:
        return
    lower = A*(low-C)+B*B
    if lower <= 0:
        yield first, last
        return
    inner = isqrt(lower-1)
    left = (-inner-1-B)//A
    right = (inner-B)//A+1
    if first <= left:
        yield first, min(left, last)
    if right <= last:
        yield max(first, right), last


def matched(a, b, t, u, d, v, first, last, modulus):
    """Each complete period has the same number of admissible points."""
    size = last-first+1
    if modulus == 1:
        return size
    cycles, tail = divmod(size, modulus)
    result = 0
    for i in range(min(size, modulus)):
        k = first+i
        if (a*(u-v*k)**2+b*(t+d*k)**2-RESIDUE) % modulus == 0:
            result += cycles+(i < tail)
    return result


def arc(low, high, a, b, modulus):
    """Scan t < u for a*u^2 + b*t^2 in the window. Negative b uses the first Pell interval."""
    assert (a, b) in ((1, 1), (1, 2), (2, 1), (1, -2)) and 17 <= low <= high
    assert b > 0 or low == high
    radius = isqrt(high)
    h = max(1, int(fmpz(high).root(6))//4)
    if high != low:
        h = min(h, radius//(2*(high-low)))
        if not h:
            raise ValueError("Use cumulative disks for a thick window")
    end = isqrt(high//(a+b if b > 0 else 2))
    total = 0
    for start in range(1, end+1, h):
        last = min(end-start, h-1)
        ordinate = high-b*start*start
        floor_y = isqrt(ordinate//a)
        v, d = normal(b*start, a*floor_y, h)
        center = isqrt((d*d*ordinate)//a)
        inverse = pow(v, -1, d)
        for line in range(center-2, center+4):
            i = line*inverse % d
            if i > last:
                continue
            t, u = start+i, (line-v*i)//d
            for left, right in intervals(a, b, t, u, d, v, (last-i)//d, low, high):
                total += matched(a, b, t, u, d, v, left, right, modulus)
    return total


def check_final(n):
    assert n % 24 == 17
    gaussian = arc(n, n, 1, 1, 1)
    second = arc(n, n, 1, 2, 1)+arc(n, n, 2, 1, 1)
    real = arc(n, n, 1, -2, 1)
    return gaussian, second, real


def direct(low, high, modulus):
    total = 0
    for t in range(1, isqrt(high//2)+1):
        first = max(t+1, 1+isqrt(max(0, low-1-t*t)))
        for u in range(first, isqrt(high-t*t)+1):
            total += (u*u+t*t-RESIDUE) % modulus == 0
    return total


def test():
    t0 = process_time()
    for j in range(1024):
        n = RESIDUE+24*j
        counts = check_final(n)
        assert counts == verify_finalist(n)
        assert (counts == (1, 1, 1)) == bool(fmpz(n).is_prime())
    for exponent in (19, 24, 29, 34):
        for j in range(3):
            n = RESIDUE+24*((1 << exponent)//24+j)
            assert check_final(n) == verify_finalist(n)
    print("Independent checks of all three counts", 1036, process_time()-t0)

    table = residues()
    for bits, width, modulus in ((19, 8, 24), (28, 16, 24), (34, 32, 24),
                                  (36, 64, 24), (39, 2, Q), (41, 3, Q)):
        start = (1 << bits)//modulus
        low = RESIDUE+modulus*start
        high = low+modulus*(width-1)
        t0 = process_time()
        actual = arc(low, high, 1, 1, modulus)
        cpu = process_time()-t0
        assert actual == direct(low, high, modulus)
        if modulus == Q:
            assert actual % 2 == disk(start-1, table) ^ disk(start+width-1, table)
        print("Bits, positions, modulus, points, arc CPU", bits, width, modulus, actual, cpu)
    # For the entire prize range use powers of two as exact size bounds.
    assert Q > 2**13 and POWER+13 == 332_192_810
    assert Q*LENGTH < 1 << 35
    m = (POWER+13)//3
    assert m > 36
    print("Minimum base-two exponent for explicit arc blocks", m+1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    test()
