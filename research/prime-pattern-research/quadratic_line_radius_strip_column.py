"""Count an interval of high Gaussian addresses without iterating over its labels."""

from collections import Counter
from itertools import accumulate
from math import gcd, isqrt
from time import process_time

from quadratic_line_radius_midpoint import direction
from quadratic_line_radius_strip_norms import streamed
from quadratic_section import solve_h


def square_classes(value, modulus):
    """Disjoint progressions of all roots modulo a power of two."""
    value %= modulus
    if not value:
        yield 0, 1 << (modulus.bit_length()//2)
        return
    power = value & -value
    scale = isqrt(power)
    if scale*scale != power:
        return
    unit, reduced = value//power, modulus//power
    if (unit-1) % min(8, reduced):
        return
    if reduced <= 4:
        yield scale, 2*scale
        return
    t = solve_h(0, 2, (unit-1)//8, reduced//8)
    root = (1+4*t)*scale
    length = scale*(reduced//2)
    yield root % length, length
    yield -root % length, length


def columns(X, R, low, h, stats):
    """Yield line invariant, initial square, dot residue and period."""
    N = (X-1)**2-X*(1+8*low)
    C = (N-1)//128
    step = 8*X*R
    assert step % (128*h*h) == 0
    for d in range(h):
        stats["seeds"] += 1
        x = 25+64*d
        t = solve_h(0, 2, C-5-25*d-32*d*d, h)
        z = 1+4*t
        offset = (N-x*x-16*z*z)//(128*h)
        inverse = pow(x, -1, h)
        slope = -z*inverse % h
        p, q = direction(h, slope)
        # Complete the primitive lattice direction, even when gcd(p,q)>1.
        t1 = pow((p-slope*q)//h, -1, abs(q))
        d1 = (p*t1-h)//q
        assert p*t1-q*d1 == h and (d1-slope*t1) % h == 0
        x += 64*h*(offset*inverse % h)
        F = 16*p*p+q*q
        base = 16*p*z-q*x
        spacing = 64*h*h
        radius = isqrt(F*N)
        first = -((radius+base)//spacing)
        last = (radius-base)//spacing
        for row in range(first, last+1):
            stats["lines"] += 1
            E = base+spacing*row
            G = 4*p*(x+64*h*d1*row)+q*(4*z+16*h*t1*row)
            stride = 16*h*F
            target = F*N-E*E
            modulus = step*(F & -F)
            for index, (r, m) in enumerate(square_classes(target, modulus)):
                common = gcd(stride, m)
                if (r-G) % common:
                    continue
                period = m//common
                start = ((r-G)//common)*pow(stride//common, -1, period) % period
                stats["progressions"] += 1
                yield target, F*step, G+start*stride, stride*period, row == first, index == 0


def above(target, delta, residue, period, j):
    bound = target-delta*j
    if bound < 0:
        return 0
    radius = isqrt(bound)
    return (radius-residue)//period + (radius+residue)//period + 1


def interval(X, R, low, h, left, right, stats):
    total = 0
    for target, delta, r, period, _, _ in columns(X, R, low, h, stats):
        total += above(target, delta, r, period, left)-above(target, delta, r, period, right)
    return total


def direct(X, R):
    """Independent positive square residues for the entire Gaussian window."""
    squares = {i*i % (8*X): i*i for i in range(1, X, 2)}
    counts = [0]*(R*R)
    for z in range(1, X//4, 2):
        y = 16*z*z
        other = squares.get((1+5*X-y) % (8*X))
        if other is not None and y+other < X*X:
            T = ((X-1)**2-X-y-other)//(8*X)
            counts[T] += 1
    return counts


def audit(X, R, low, h, expected, stats):
    prefixes = [0]*(R+1)
    one_line = one_sign = 0
    for target, delta, r, period, first, positive in columns(X, R, low, h, stats):
        whole = above(target, delta, r, period, 0)
        if not whole:
            continue
        one_line += whole*first
        one_sign += whole*positive
        for j in range(R+1):
            prefixes[j] += whole-above(target, delta, r, period, j)
    assert prefixes == list(accumulate(expected[low::R], initial=0))
    stats["prefixes"] += R+1
    stats["one line errors"] += (one_line-prefixes[-1]) % 2
    stats["one sign errors"] += (one_sign-prefixes[-1]) % 2


def controls():
    for bits in range(1, 11):
        modulus = 2**bits
        for value in range(modulus):
            actual = [x for r, s in square_classes(value, modulus)
                      for x in range(r, modulus, s)]
            assert sorted(actual) == [x for x in range(modulus) if x*x % modulus == value]


if __name__ == "__main__":
    controls()
    totals = Counter()
    for a in (13, 17, 19):
        X, R, h = 2**a, 2**((a-3)//2), 2**((2*a-3)//3)
        assert 17*X*X < 1024*h**3
        started = process_time()
        expected = direct(X, R)
        table_ms = 1000*(process_time()-started)
        for low in (range(R) if a == 13 else (0, R//2, R-1)):
            for width in (h, h//4):
                audit(X, R, low, width, expected, totals)
        stats = Counter()
        for length in (1, R):
            started = process_time()
            answer = interval(X, R, 0, h, 0, length, stats)
            assert answer == sum(expected[:length*R:R])
            print("Height, length, points, CPU ms", a, length, answer,
                  round(1000*(process_time()-started), 3))
        assert stats["lines"] <= stats["seeds"]
        started = process_time()
        measured = sum(1 for pair in streamed(X) for j in pair if j < R*R and j % R == R-1)
        assert measured == sum(expected[::R])
        print("Table and orbit ms", round(table_ms, 3),
              round(1000*(process_time()-started), 3), dict(stats))
    print("Checks", dict(totals))
    assert totals["one line errors"] and totals["one sign errors"]
