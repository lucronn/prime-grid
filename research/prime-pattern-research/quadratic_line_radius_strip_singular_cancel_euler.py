"""Twisted Euler factors, sampled pentagonal recurrences and theta supports."""

from collections import Counter
from itertools import product
from math import isqrt

from primitive import divide
from quadratic_line_radius_strip_primitive_hecke import euler_product
from quadratic_line_radius_strip_singular_hecke import divisor_mark
from quadratic_line_radius_strip_singular_homogeneous_iid import floor
from quadratic_line_radius_strip_singular_homogeneous_margin import (
    EPS, FALSE, HIGH, LOW, down, trial,
)
from theta_decode import Field, powers


def production():
    width = 2**22
    isolated = (LOW-(width-1)*(HIGH**2+EPS))*(1-width*HIGH)
    debit = 2*width*FALSE
    first = isolated-debit
    last = 2*isolated-debit
    half = width*isolated-debit
    short = floor(2, width)-2*150_000*HIGH
    assert first > 4/10**9 and last > 29/10**9 and short > 1/2
    print("fixed singleton, terminal, half, short", *(down(x) for x in (first, last, half, short)))
    assert 2*166_096_399+1 < 332_192_807-5
    assert 1+24+27+23+4+83_048_900-166_098_000//2 == -21


def polynomial_checks(field, alpha):
    values = powers(field, field.inverse(alpha), 17)
    counts = Counter()
    for M in (1, 2, 3, 4, 6, 8, 16, 32):
        odd = M//(M & -M)
        for subset in range(64):
            bits = 1
            for i in range(6):
                if subset >> i & 1:
                    bits ^= bits << (17*odd*(i+1))
            rem = [0]*M
            work = bits
            while work:
                low = work & -work
                h, r = divmod(low.bit_length()-1, M)
                rem[r] ^= values[h % 17]
                work ^= low
            binary = divide(bits, (1 << (17*M))+1)[1]
            assert (not any(rem)) == (binary == 0)
            counts["divisions"] += 1
            counts["absorbed"] += binary == 0
    bits = 1
    for shift in (17,)*2+(34,)*7:
        bits ^= bits << shift
    assert bits == 1+(1 << (16*17))
    print("Euler factors", dict(counts))


def pentagonal(end):
    k = 1
    while k*(3*k-1)//2 <= end:
        for sign in (-1, 1):
            index = k*(3*k+sign)//2
            if index <= end:
                yield index
        k += 1


def miniature(heights, field, alpha):
    stats = Counter()
    tags = powers(field, alpha, 17)
    for height in heights:
        D = 2**height
        m = 15*D
        C = 8*m+D*(2*pow(D, -1, 15) % 15)-1
        limit = (C+63*m-7)//24
        bits = euler_product(limit, (1, 2, 4)).to_bytes(limit//8+1, "little")

        def bit(i):
            return (bits[i//8] >> (i % 8)) & 1

        for s in range(17, 21):
            M = s*m//24
            assert M % 16 == 0
            rows = []
            for u in range(4):
                markers = []
                primes = []
                sums = []
                for i in range(4):
                    label = C+m*u+24*M*i
                    end = (label-7)//24
                    assert end % 2 and bit(end) == divisor_mark(label)
                    markers.append(bit(end))
                    primes.append(trial(label))
                    # Bits in a mask are coefficients of the first four powers of alpha.
                    total = on_grid = 0
                    for shift in pentagonal(end):
                        translated = sum(bit(end-shift-r*M) << r
                                         for r in range((end-shift)//M+1))
                        total ^= translated
                        if shift % (m//24) == 0:
                            on_grid ^= translated
                    assert total == sum(value << r for r, value in enumerate(reversed(markers)))
                    stats["off-grid errors"] += total != on_grid
                    stats["recurrences"] += 1
                    sums.append(total)
                rows.append((markers, primes, sums))

            for left, right in product(rows, repeat=2):
                stats["draws"] += 1
                if sum(left[0])+sum(right[0]) == sum(left[1])+sum(right[1]) == 1:
                    stats["singletons"] += 1
                    stats["terminal"] += left[1][-1] or right[1][-1]
                for offset in range(4, 14):
                    word = 0
                    for i in range(4):
                        source = left[0][i] ^ (tags[offset] if right[0][i] else 0)
                        assert bool(source) == bool(left[0][i] or right[0][i])
                        word = field.mul(word, alpha) ^ source
                        expected = 0
                        for arm, base in ((left, 0), (right, offset)):
                            for r in range(i+1):
                                if arm[2][i] >> r & 1:
                                    expected ^= tags[base+r]
                        assert expected == word
                        stats["prefixes"] += 1
    assert stats["off-grid errors"] and stats["terminal"]
    print("heights", heights, dict(stats))


def quadratics():
    J = 1024
    tested = largest = 0
    for e, P in product((0, 1, 3, 4), (1, 5, 35, 385)):
        step = 2**e*P
        for a, b, c in product((1, 2, 3, P, 2*step), (0, 1, 3, step), (0, 2)):
            bound = 4+2*b//a+isqrt(2*step*J//a)
            hits = set()
            for t in range(-bound, bound+1):
                value = a*t*(t-1)//2+b*t+c
                if 0 <= value < step*J and value % step == 0:
                    hits.add(value//step)
            assert len(hits) <= 16*isqrt(J)
            if (a, b, c) == (2*step, step, 0):
                assert len(hits) == 32
            largest = max(largest, len(hits))
            tested += 1
    print("quadratics, largest number of hits", tested, largest)


if __name__ == "__main__":
    production()
    field = Field(8)
    alpha = field.generator(17)
    polynomial_checks(field, alpha)
    miniature((7, 9), field, alpha)
    miniature((11, 13), field, alpha)
    quadratics()
