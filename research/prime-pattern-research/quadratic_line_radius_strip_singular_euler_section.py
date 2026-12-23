"""Finite signed dissections, normal-basis ranks and cropped Riesel windows."""

from collections import Counter
from math import gcd, isqrt

from primitive import multiply
from quadratic_line_radius_strip_primitive_hecke import euler_product
from quadratic_line_radius_strip_projection_bound import rank


def triangle_shifts(length, dilation):
    n = 0
    while dilation*n*(n+1)//2 < length:
        yield dilation*n*(n+1)//2
        n += 1


def split(series, count, length):
    assert length % count == 0
    mask = ((1 << length)-1)//((1 << count)-1)
    return [series & (mask << i) for i in range(count)]


def rotation(k):
    Q = 1 << k
    count = Q//8
    length = 1024
    mask = (1 << length)-1
    j = 7*pow(3, -1, Q) % Q
    pieces = [1]+[0]*(count-1)
    # Rotate each signed class by u -> 5u before taking the product.
    for i in range(k):
        if not j & (1 << i):
            continue
        new = [0]*count
        for shift in triangle_shifts(length, 1 << i):
            action = 25*shift+3*(1 << i)
            for r, series in enumerate(pieces):
                new[(r+action) % count] ^= (series << shift) & mask
        pieces = new
    ell, rem = divmod(3*j-7, Q)
    assert rem == 0 and ell in (1, 2)
    unit = euler_product(length-1, (Q*ell,))
    euler = euler_product(length-1, (1, 2, 4))
    direct = split(euler, count, length)
    seen = set()
    r = errors = 0
    while r not in seen:
        seen.add(r)
        target = (25*r+7) % count
        assert pieces[target] == multiply(direct[r], unit) & mask
        errors += (pieces[target] ^ direct[r]).bit_count()
        r = target
    assert len(seen) == count and r == 0
    print("k, orbit, dropped-unit errors", k, len(seen), errors)


def basis(k):
    Q = 1 << k
    count = Q//8
    degree = Q**2//5
    length = Q**3//256
    mask = (1 << length)-1
    euler = euler_product(length-1, (1, 2, 4))
    sources = split(euler, count, length)
    step = sum(1 << (1+s) for s in triangle_shifts(length-1, 8))
    # Every residue of the base power modulo eight has a common unit.
    # Test the largest such group. The others use subsets of its columns.
    columns = []
    for series in sources:
        for _ in range(degree//8+1):
            columns.append(series)
            series = multiply(series, step) & mask
    assert rank(columns) == len(columns)
    print("k, compressed rank, total rank", k, len(columns), count*(degree+1))


def witnesses(k):
    Q = 1 << k
    start = 3 << (3*k+14)
    lower = isqrt((start-1)//7)+1
    for c in range(7, Q, 8):
        root = next(w for w in range(1, Q, 2) if 7*w*w % Q == c)
        first = lower+(root-lower) % Q
        w = first+Q*((1-first)*pow(Q, -1, 21) % 21)
        n = 7*w*w
        assert start <= n < 5*start//4 and n % Q == c
        assert gcd(w, 21) == 1 and n % 24 == 7
    return Q//8


def windows(a):
    Q = 1 << a
    lower = 3 << (3*a-5)
    ceiling = 2*lower-1
    max_u, max_v = isqrt(ceiling//4), isqrt(ceiling//3)
    cap = 16*((max_u+Q//4-1)//(Q//4))*((max_v+Q-1)//Q)
    hits = Counter()
    for u in range(1, max_u+1, 2):
        if u % 3 == 0:
            continue
        first = 4*u*u
        for v in range(1, isqrt((ceiling-first)//3)+1, 2):
            label = first+3*v*v
            if label >= lower and label % Q == Q-1:
                hits[label, first % Q] += 1
    euler = euler_product(ceiling//24, (1, 2, 4))
    labels = odd = tested = 0
    for w in (2, 3):
        K = 3*a-5-w
        step = 3 << K
        residue = Q*(2*pow(Q, -1, 3) % 3)-1
        for i in range(1 << w):
            occupied = Counter()
            for low in range(residue, step, 3*Q):
                n = lower+i*step+low
                assert n % 24 == 7 and n % Q == Q-1
                total = 0
                for s in range(4, Q, 32):
                    value = hits[n, s]
                    occupied[s] += value
                    total += value
                assert total % 2 == (euler >> ((n-7)//24)) & 1
                labels += 1
                odd += total % 2
            assert max(occupied.values()) <= cap
            tested += len(occupied)
    print("a, labels, marks, sector caps checked", a, labels, odd, tested)


def prices():
    a, total = 110_730_937, 332_192_806
    assert 3*a == total+5
    assert 1/24+1/5 < 1/4
    radius = 166_096_416
    pair_bits = (radius-1-(a-2)+3)+(radius-a+3)
    menu_bits = total-32-a-pair_bits-36
    assert pair_bits == 110_730_965 and menu_bits == 110_730_836
    assert total-32-radius-3 > a+5
    print("pair exponent, menu exclusion exponent", pair_bits, menu_bits)


if __name__ == "__main__":
    prices()
    for k in range(4, 10):
        rotation(k)
    for k in (4, 5, 6):
        basis(k)
    for a in (5, 6, 7, 8):
        windows(a)
    print("interval witnesses", sum(witnesses(k) for k in range(4, 10)))
