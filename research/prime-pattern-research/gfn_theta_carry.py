"""Check complete rotations, dyadic carry matrices and repeated high cells."""

from collections import Counter, defaultdict
from itertools import combinations
from math import gcd, log, sqrt

import numpy as np


def solutions(bits):
    """All a divisible by four and all odd b on a²+b²=1 modulo M."""
    modulus = 1 << bits
    unit = np.arange(1, modulus//2, 4, dtype=np.int64)
    roots = np.zeros(modulus//8, dtype=np.int64)
    roots[(unit*unit % modulus)//8] = unit
    assert np.all(roots)
    a = np.arange(0, modulus, 4, dtype=np.int64)
    b = roots[((1-a*a) % modulus)//8]
    return np.tile(a, 4), np.concatenate((b, modulus//2-b, modulus//2+b, modulus-b))


def fourier():
    frequencies = rectangles = 0
    for bits in range(6, 13):
        m = 1 << bits
        x, y = solutions(bits)
        mask = x % 16 == 8
        x, y = x[mask], y[mask]
        assert len(x) == m//4 and np.all((x*x+y*y) % m == 1)
        for k in range(1, bits+1):
            period = 1 << k
            c = k//2+1
            for u in range(min(period, 9)):
                for v in range(min(period, 9)):
                    if not (u | v) & 1:
                        continue
                    phases = (u*x+v*y) % period
                    counts = np.bincount(phases, minlength=period)
                    half = period//2
                    signed = counts[:half]-counts[half:]
                    if k >= 6:
                        keep = (u*y-v*x) % (1 << (k-c)) == 0
                        surviving = np.bincount(phases[keep], minlength=period)
                        assert np.array_equal(signed, surviving[:half]-surviving[half:])
                    assert sum(abs(signed)) <= 32*m/sqrt(period)
                    frequencies += 1
        for step in (1, 3, 5, 15):
            inverse = pow(step, -1, m)
            first = ((x-5)*inverse) % m
            second = ((y-7)*inverse) % m
            for length in (m//3, m//2, m):
                hits = np.count_nonzero((first < length) & (second < length))
                expected = length**2/(4*m)
                assert abs(hits-expected) < 320*sqrt(m)*(1+log(m))**2
                if length == m:
                    assert hits == expected
                rectangles += 1
    print("Exact frequency checks, rectangles", frequencies, rectangles)


def chord(x, wheel, first, second):
    m = (x & -x)**2
    q = m*wheel
    a, b = first
    p, t = second
    assert x < 2*min(a, b, p, t) and max(a, b, p, t) <= x
    assert (a*a//q, b*b//q) == (p*p//q, t*t//q)
    jump = p*p+t*t-a*a-b*b
    assert jump in (-q, 0, q) and (a*a+b*b-x*x-1) % q == 0
    u, v = p-a, t-b
    g = gcd(u, v)
    assert u and v and g % 2 == 0
    r, s = u//g, v//g
    norm = r*r+s*s
    cx, cy = (a+p)//2, (b+t)//2
    along, across = r*cx+s*cy, r*cy-s*cx
    assert 2*g*along == jump
    assert (across*across+along*along-norm*(1-(u*u+v*v)//4)) % (m//2) == 0
    width = (q+x-1)//x
    assert max(abs(u), abs(v)) < width
    if width**2 < m//2:
        assert along*along % (m//2) == 0 and norm % 2
        assert across and (across & -across) <= width
        assert (across*across-norm*(1-(u*u+v*v)//4)) % (m//2) == 0
    return jump != 0


def rank(cells, clip, generator):
    """Eliminate over F4 in the basis (1,z), z²=z+1."""
    mul = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
    powers = [1]
    for _ in range(clip):
        powers.append(mul[powers[-1]][generator])
    rows = defaultdict(dict)
    for (i, j), pairs in cells.items():
        value = 0
        for a, _ in pairs:
            value ^= powers[min((a & -a).bit_length()-1, clip)]
        if value:
            rows[i][j] = value
    basis = {}
    for row in rows.values():
        while row:
            pivot = min(row)
            v = row[pivot]
            if pivot not in basis:
                inverse = mul[v].index(1)
                basis[pivot] = {k: mul[inverse][z] for k, z in row.items()}
                break
            for k, z in basis[pivot].items():
                new = row.get(k, 0) ^ mul[v][z]
                if new:
                    row[k] = new
                else:
                    row.pop(k, None)
    return len(basis)


def panels():
    counts = Counter()
    for h in range(5, 10):
        m = 4**h
        a, b = solutions(2*h)
        mask = (a > 0) & (a < m//2) & (b < m//2)
        a, b = a[mask], b[mask]
        for odd in range(2**(h-4)+1, 2**(h-1), 2):
            x = odd << h
            box = (abs(5*a-3*x)*16 <= 5*x) & (abs(5*b-4*x)*16 <= 5*x)
            left, right = a[box], b[box]
            for wheel in (1, 3):
                q = m*wheel
                good = (left*left+right*right-1-x*x) % q == 0
                cells = defaultdict(list)
                for p, t in zip(left[good].tolist(), right[good].tolist(), strict=True):
                    cells[p*p//q, t*t//q].append((p, t))
                width = (q+x-1)//x
                singles = 0
                for pairs in cells.values():
                    for first, second in combinations(pairs, 2):
                        counts["jumps"] += chord(x, wheel, first, second)
                        counts["collisions"] += 1
                    p, t = pairs[0]
                    singles += (len(pairs) == 1 and p % 16 == 8 and
                                (p-x) % wheel == 0 and (t-1) % wheel == 0)
                    counts["pairs"] += len(pairs)
                for generator in (1, 2, 3):
                    dimension = rank(cells, 1+(x.bit_length()*2+3)//6, generator)
                    assert singles <= 128*width*width*dimension
                    counts["rank tests"] += 1
                    counts["max rank"] = max(counts["max rank"], dimension)
                counts["good singleton"] += singles
    print("Finite boxes", dict(counts))
    assert counts["good singleton"] and counts["max rank"] > 1
    assert not chord(448, 3, (424, 287), (428, 281))
    assert chord(3712, 11, (3008, 2047), (3016, 2079))


def physical():
    bits = 2*48*(1 << 21)
    wheel = 1600
    lower = 166_096_403
    upper = 166_596_420
    width = bits+wheel-lower
    assert 2*width+1 < bits and upper < bits-1
    discrepancy = bits//2+9+2*bits.bit_length()
    # Fewer than 4D² chords, three possible jumps, four root classes and
    # at most 5W locations in a class. Remove both ends of each collision.
    repeated = 2*width+wheel+9
    for cut in (10_000_000, 15_000_000):
        assert width+cut < lower-1
        main = 2*(lower-cut-wheel)-bits-2
        assert max(repeated, discrepancy) < main-2
        rank_bits = main-2-7-2*width
        assert rank_bits > 59_000_000-2*cut
        print("Cut, width, main, discrepancy, repeated, rank exponents",
              cut, width, main, discrepancy, repeated, rank_bits)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    physical()
    fourier()
    panels()
