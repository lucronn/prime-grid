"""Check stationary phases and deterministic discrepancy in the signed norm graph."""

from collections import Counter
from itertools import product
from math import gcd, prod

import numpy as np

from prime_norm_half_jump import first, second
from prime_norm_half_quotient import ord2


def graph(m, target):
    q = 2**m
    inverse = [None]*q
    for y in range(q):
        inverse[second(y) % q] = y
    assert None not in inverse
    return [inverse[(target-first(r)) % q] for r in range(q)]


def phase(m, target, a, b):
    """Lift V=9 mod 16, recover the two stationary coordinates and their phase."""
    assert a % 2 and (a-b) % 4 == 0
    q = 2**m
    w = 12*a*a+b*b
    goal = (93+96*target)*b*b*pow(w, -1, 32*q) % (32*q)
    v = 9
    for j in range(4, m+4):
        if (v*v-goal) % (1 << (j+2)):
            v += 1 << j
    assert (v*v-goal) % (32*q) == 0
    c = v*pow(b, -1, 16*q) % (16*q)
    x = (a*c-1)//4 % q
    y = (v-9)//16*pow(3, -1, q) % q
    value = (c*w-12*a-9*b)//16*pow(3, -1, q) % q
    assert (first(x)+second(y)-target) % q == 0
    assert (a*(48*y+9)-b*(4*x+1)) % q == 0
    assert (a*x+b*y) % q == value
    return value, c


def stationary(m, target, a, b):
    """Sparse cyclotomic representation with the final two or four phases combined."""
    if (a-b) % 4:
        return {}
    value, _ = phase(m, target, a, b)
    q = 2**m
    g = (m+1)//2
    if m % 2:
        return {value: 2**g, (value+3*b*(q//4)) % q: 2**g}
    return {(value+3*b*(q//8)) % q: 2**(g+1)}


def exact():
    stats = Counter()
    for m, target in product(range(5, 14), (0, 3, 30, -17)):
        q = 2**m
        ys = graph(m, target)
        for a, b in ((1, 1), (-1, 3), (17, -7), (-3, -3), (5, 3), (0, 1), (1, 0)):
            direct = Counter((a*r+b*y) % q for r, y in enumerate(ys))
            predicted = stationary(m, target, a, b)
            for index, count in predicted.items():
                direct[index] -= count
            assert all(direct[i] == direct[i+q//2] for i in range(q//2))
            if predicted:
                center = phase(m, target, a, b)[0]
                without_phase = 2**((m+1)//2)*(2 if m % 2 else 4)
                assert predicted.get(center, 0)-predicted.get((center+q//2) % q, 0) != without_phase
                stats["wrong final sum"] += 1
            stats["cyclotomic"] += 1
    print("exact", dict(stats))


def transforms():
    stats = Counter()
    for m, target in product(range(5, 9), (0, 3, -17)):
        q = 2**m
        ys = graph(m, target)
        table = np.zeros((q, q))
        table[np.arange(q), ys] = 1
        transform = np.fft.ifft2(table)*(q*q)
        roots = np.exp(2j*np.pi*np.arange(q)/q)
        for a in range(q):
            for b in range(q):
                if (a | b) % 2 == 0:
                    continue
                predicted = sum(roots[j]*value for j, value in stationary(m, target, a, b).items())
                assert abs(transform[a, b]-predicted) < 1e-9
                stats["primitive frequencies"] += 1
        for x, y, width, height, u, v in ((-7, 5, q//2, q//4, 1, 1), (0, -3, q//8, q//8, 3, 5),
                                            (q-1, q-3, q//4, q//2, -5, 3), (3, 1, 3, 9, 7, -1)):
            left = (x+u*np.arange(width)) % q
            right = (y+v*np.arange(height)) % q
            fx = np.fft.fft(np.bincount(left, minlength=q))/q
            fy = np.fft.fft(np.bincount(right, minlength=q))/q
            total = np.einsum('i,ij,j->', fx, transform, fy)
            brute = sum((first(i)+second(j)-target) % q == 0 for i in left for j in right)
            assert abs(total-brute) < 1e-9
            stats["inversions"] += 1
    print("transform", dict(stats))


def taylor(m, target, a, b, step, shift):
    base, c = phase(m, target, a, b)
    w = 12*a*a+b*b
    numerators = [(a*c-1, 4), (c*b*b, 8*w), (-3*a*c*b*b, 2*w*w),
                  (-3*c*b*b*(b*b-48*a*a), 8*w**3), (27*a*c*b*b*(b*b-16*a*a), 2*w**4)]
    result = [base]
    for j, (num, den) in enumerate(numerators, 1):
        even = den & -den
        assert (num*step**j) % even == 0
        value = num*step**j//even*pow(den//even, -1, 2**m)
        result.append((value+(shift*step if j == 1 else 0)) % (2**m))
    return result


def difference(values, jump, q):
    return [(b-a) % q for a, b in zip(values, values[jump:])]


def expansions():
    stats = Counter()
    for m, target, (a, b), unit in product((48, 64, 96, 128), (0, 3, -17),
                                           ((1, 1), (3, -1), (-3, 5)), (1, -3, 5)):
        q = 2**m
        shift = -29+target
        l = (3*m+15)//16
        step = unit*2**l
        coeff = taylor(m, target, a, b, step, shift)
        assert ord2(coeff[5]) == 5*l-1
        values = []
        for j in range(-6, 17):
            actual = (phase(m, target, a+j*step, b)[0]+shift*j*step) % q
            assert actual == sum(c*j**i for i, c in enumerate(coeff)) % q
            stats["quartic errors"] += actual != sum(c*j**i for i, c in enumerate(coeff[:5])) % q
            stats["cubic errors"] += actual != sum(c*j**i for i, c in enumerate(coeff[:4])) % q
            stats["values"] += 1
            values.append(actual)
        for jumps in ((1, 1, 1, 1), (1, 2, 3, 4), (2, 2, 2, 2)):
            row = values
            for h in jumps:
                row = difference(row, h, q)
            slope = 120*coeff[5]*prod(jumps) % q
            assert set(difference(row, 1, q)) == {slope}
            assert q//gcd(q, slope) == 2**max(0, m-5*l-2-ord2(prod(jumps)))
            stats["linear remainders"] += 1
        if m % 6 == 0:
            short = unit*2**(m//6)
            early = sum(taylor(m, target, a, b, short, 0)) % q
            stats["short precision errors"] += early != phase(m, target, a+short, b)[0]
    assert stats["short precision errors"] and stats["quartic errors"] and stats["cubic errors"]
    print("expansion", dict(stats))


def geometric():
    stats = Counter()
    for p in range(1, 5):
        size = 2**p
        for odd in (1, 3):
            direct = Counter(odd*prod(h) % size for h in product(range(size), repeat=4))
            alternate = Counter()
            for triple in product(range(size), repeat=3):
                d = gcd(prod(triple), size)
                for u in range(0, size, d):
                    alternate[u] += d
            assert alternate == direct
            upper = sum(count*(size if not u else size//(2*min(u, size-u))+1)
                        for u, count in direct.items())
            assert upper <= 2*size**4*(1+p)**3
            stats["products"] += size**4
    print("geometric", dict(stats))


def rows():
    stats = Counter()
    for p in range(3, 7):
        t = 2**p
        for exponent in (2*p, 2*p+2):
            q = 2**exponent
            width, height = 4*t, 2*t
            hist = Counter((first(i)+second(j)) % q for i in range(-width//2, width//2)
                           for j in range(-height//2, height//2))
            for step in (0, t, 2*t, 5*t, q):
                by_anchor = [sum(hist[(a+i*step) % q] for i in range(4)) for a in range(q)]
                assert sum(by_anchor) == width*height*4
                for b in range(t):
                    assert sum(by_anchor[b::t]) == width*height*4//t
                if exponent == 2*p+2:
                    stats["early errors"] += sum(count != sum(hist[a+i*(q//4)] for i in range(4))
                                                 for a, count in hist.items() if a < q//4)
                stats["anchors"] += q
    assert stats["early errors"]
    print("rows", dict(stats))


def physical():
    k = 166_096_420
    for p in (110_730_947, 110_730_954, 110_730_955, 111_000_000, 111_019_983):
        assert 3*p >= 2*k and 2*p < 2**28 and k < 2*p
        log_mean = 2*k-5-2*p
        error_128 = 127*p+128*100
        assert error_128 < 128*(log_mean-128)
        if p <= 110_730_955:
            assert error_128 < 128*(log_mean-864_950)
        print("p, log mean, relative error power below", p, log_mean, -(log_mean*128-error_128)//128+1)
    assert 2**16*(2**28)**3 < 2**128
    assert 3*128*111_019_984-128*(2*k-105)-111_019_984 > -128*128
    assert 8*320*10**9*365*86400 < 2**67


if __name__ == "__main__":
    exact()
    transforms()
    expansions()
    geometric()
    rows()
    physical()
