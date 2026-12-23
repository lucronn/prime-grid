"""Check the off-diagonal dilation identity and the affine-lift obstruction."""

from array import array
from collections import Counter
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryshear import grids
from structure import primes_through


LIMIT = (5 << 7)**2


def positive_counts():
    counts = array("H", [0])*LIMIT
    for u in range(1, isqrt((LIMIT-1)//4)+1):
        if u % 3 == 0:
            continue
        base = 4*u*u
        for v in range(1, isqrt((LIMIT-1-base)//3)+1, 2):
            n = base+3*v*v
            assert n % 24 == (7 if u % 2 else 19)
            counts[n] += 1
    return counts


def dilations(counts):
    main = array("H", [0])*LIMIT
    alternate = array("H", [0])*LIMIT
    extra = array("H", [0])*LIMIT
    stats = Counter()
    for r in range(1, isqrt((LIMIT-1)//7)+1, 2):
        if r % 3 == 0:
            continue
        for s in range(2, isqrt(((LIMIT-1)//7-r*r)//3)+1, 2):
            a = r*r+3*s*s
            assert a % 24 in (1, 13)
            short = a % 24 == 1
            stats["main vectors" if short else "alternate vectors"] += 1
            if gcd(r, s) == 1:
                table = main if short else alternate
            elif short:
                table = extra
            else:
                continue
            for b in range(7 if short else 19, (LIMIT-1)//a+1, 24):
                table[a*b] += counts[b]
    print("Dilation enumerator", dict(stats))
    return main, alternate, extra


def physical_table():
    physical = bytearray(LIMIT)
    for y in range(2, isqrt(LIMIT-1)+1, 2):
        for x in range(1-y, y, 2):
            n = 2*y*y-x*x
            if n < LIMIT and n % 24 == 7:
                physical[n] = 1
    return physical


def test_norms(counts, main, alternate, extra):
    physical = physical_table()
    stats = Counter()
    for n in range(7, LIMIT, 24):
        c = counts[n]
        assert c*(c-1)//2 == main[n]+alternate[n]
        stats["exact"] += 1
        if not physical[n]:
            stats["unrestricted parity failures"] += alternate[n] % 2
            continue
        assert alternate[n] % 2 == 0
        assert (c+2*main[n]-c*c) % 4 == 0
        stats["physical"] += 1
        stats["nonzero alternate"] += alternate[n] > 0
        stats["without primitive restriction"] += extra[n] % 2
    assert stats["unrestricted parity failures"] and stats["without primitive restriction"]
    assert alternate[247] == 1 and alternate[1183] == 2 and extra[12775] % 2
    usual_square = sum(counts[j]*counts[206-j] for j in range(7, 206, 24))
    assert usual_square % 4 == 3 and counts[103] == 1
    print("Integer and parity tests", dict(stats), "ordinary square", usual_square)


def test_grids(counts, main):
    stats = Counter()
    for wheel, k, d, s in ((5, 6, 3, 2), (7, 6, 3, 2), (5, 7, 4, 3)):
        size, q = wheel << k, 1 << s
        for x0, y0 in grids(size, q, d, wheel):
            square = lift = linear = 0
            for y in (y0, y0+3*size//8):
                for i in range(-q, q):
                    x = x0+i*(size//q)
                    n = 2*y*y-x*x
                    if abs(x) >= y or not size*size//8 <= n < size*size:
                        continue
                    if x % 3 == 0:
                        stats["holes"] += 1
                        continue
                    stats["selected"] += 1
                    square += counts[n]**2
                    lift += counts[n]+2*main[n]
                    linear += counts[n]
            assert (square-lift) % 4 == 0
            stats["grids"] += 1
            stats["without correction"] += (square-linear) % 4 != 0
    assert stats["without correction"]
    print("Grid tests", dict(stats))


def test_affine():
    size = 5 << 9
    primes = primes_through(size)
    q = 241
    assert q in primes and q % 240 == 1
    labels = []
    for j in range(3):
        power = q**j
        low = (size*size//8+power-1)//power
        start = low+(103-low) % 240
        if j == 2:
            start = 103
        p = next(a for a in range(start, (size*size-1)//power+1, 240)
                 if a != q and all(a % r for r in primes if r*r <= a))
        n = p*power
        assert size*size//8 <= n < size*size and n % 240 == 103
        count = centered = 0
        for y in range(size//4, size, 2):
            square = 2*y*y-n
            if not 0 < square < y*y:
                continue
            x = isqrt(square)
            if x*x == square:
                centered += 1
        for u in range(1, isqrt((n-1)//4)+1, 2):
            square, rem = divmod(n-4*u*u, 3)
            if not rem and isqrt(square)**2 == square:
                count += 1
        assert centered == count == j+1
        labels.append((p, n, centered, count*count % 4))
    target = [item[-1] for item in labels]
    assert (target[2]-2*target[1]+target[0]) % 4 == 2
    assert all([(offset+slope*j) % 4 for j in range(3)] != target
               for offset in range(4) for slope in range(4))
    print("Prime, norm, occurrences, target", labels)


if __name__ == "__main__":
    counts = positive_counts()
    main, alternate, extra = dilations(counts)
    test_norms(counts, main, alternate, extra)
    test_grids(counts, main)
    test_affine()
