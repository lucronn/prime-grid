"""A single circle sum over conditionally iid equal-width arms."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, combinations_with_replacement, product
from math import comb
from operator import xor

from quadratic_line_radius_code import artin_schreier_basis
from quadratic_line_radius_strip_primitive_hecke import euler_product
from quadratic_line_radius_strip_riesel import half_ladder, trace_ladder
from quadratic_line_radius_strip_singular_hecke import divisor_mark
from quadratic_line_radius_strip_singular_homogeneous_margin import (
    A, EPS, FALSE, HIGH, LOW, SQUARE, START, STRIDE, U, down, trial,
)
from quadratic_line_radius_strip_singular_one_word import Circle48, decode
from quadratic_line_radius_strip_singular_riesel_window import gap
from theta_decode import Field


KAPPA = F("0.292893218813452")
WIDTHS = (3_730_190, 2**22, 4_560_000)


def floor(r, n):
    low, high = n*LOW, n*HIGH
    assert 2 <= r and 0 < n < 2**23 and r*n <= 2**24+1 and high < 1
    cap = comb(n, 2)*(HIGH**2+EPS)
    tangent = min(cap, KAPPA*low)
    assert 2*tangent < high and 2*(1-KAPPA)**2 >= 1
    if r == 2:
        net = 2*low-low**2-2*cap+4*tangent*cap-2*tangent**2
    else:
        empty = 1-high
        cross = low**2+(4*tangent-2*high)*cap-2*tangent**2
        net = r*empty**(r-1)*(low-cap)+comb(r, 2)*empty**(r-2)*cross
    return net-r*n*FALSE


def price(r, n):
    prefix, tail = U-A-1, A-2
    free = 290*86400-F(r*n, 1000)-2*(2*prefix+tail)*SQUARE
    lower = free-F(8*prefix+3*tail, 1000)
    return int(lower), int(free), (r*START+STRIDE+7)//8


def schedules():
    for n, goal in zip(WIDTHS, (".53", ".54", ".54")):
        basic = 2*n*LOW-2*comb(n, 2)*(HIGH**2+EPS)-(n*HIGH)**2-2*n*FALSE
        print("Arms, width, basic, new, price", 2, n, down(basic), down(floor(2, n)), price(2, n))
        assert floor(2, n) > F(goal)
    for r in (2, 3, 4, 8, 16, 32):
        lo, hi = 1, 7_500_000//r
        assert floor(r, lo) < F(1, 2) < floor(r, hi)
        while hi-lo > 1:
            mid = (lo+hi)//2
            if floor(r, mid) > F(1, 2):
                hi = mid
            else:
                lo = mid
        assert floor(r, lo) <= F(1, 2) < floor(r, hi)
        print("Arms, width, visits, before, after, price",
              r, hi, r*hi, down(floor(r, lo)), down(floor(r, hi)), price(r, hi))
        if r > 2:
            n = 10_500_000//r
            print("Larger", r, n, down(floor(r, n)), price(r, n))


def moments():
    checked = failed = 0
    size = 12
    for cuts in combinations_with_replacement(range(size+1), 5):
        blocks = (0, *cuts, size)
        freq = [b-a for a, b in zip(blocks, blocks[1:])]
        total = sum(i*v for i, v in enumerate(freq))
        if total > size:
            continue
        x = F(total, size)
        debit = F(freq[2]+sum(i*freq[i] for i in range(3, 6)), size)
        cap = F(sum(comb(i, 2)*v for i, v in enumerate(freq)), size)
        assert debit <= cap
        tangent = min(cap, KAPPA*x)
        base = 2*freq[0]*(freq[1]+freq[2])+freq[1]**2
        if F(base, size**2) < 2*x-x*x-2*debit+4*x*debit/3-2*x*x/9:
            failed += 1
        cross = x*x+(4*tangent-2*x)*debit-2*tangent**2
        coeffs = [1, 0, 0]
        for r in range(1, 9):
            coeffs = [sum(coeffs[j]*freq[i-j] for j in range(i+1)) for i in range(3)]
            if r in (2, 3, 4, 8):
                bound = r*(1-x)**(r-1)*(x-debit)+comb(r, 2)*(1-x)**(r-2)*cross
                assert F(sum(coeffs[1:]), size**r) >= bound
                checked += 1
    print("Moment comparisons, failures at tangent x/3", checked, failed)
    assert failed


def endpoints():
    f = Circle48()
    alpha = f.generator(2**24+1)
    basis = artin_schreier_basis(f)
    indices = set()
    for n in WIDTHS:
        indices.update((0, n-1, n, 2*n-1))
    indices.update((31*328_125, 32*328_125-1))
    tags = [f.power(alpha, i) for i in sorted(indices)]
    checked = 0
    for k in range(3):
        for selected in combinations(tags, k):
            assert decode(f, basis, reduce(xor, selected, 0)) == set(selected)
            checked += 1
    print("Production endpoint supports", checked)


def word(series, endpoints, period, f, alpha, n):
    top = max(endpoints)
    coefficients = [f.power(alpha, j*n) for j in range(len(endpoints))]
    result = 0
    for h in range(top % period, top+1, period):
        result = f.mul(result, alpha)
        for end, coeff in zip(endpoints, coefficients):
            i = h-top+end
            if i >= 0 and (series >> i) & 1:
                result ^= coeff
    return result


def miniature(heights):
    f = Field(8)
    alpha = f.generator(17)
    basis = artin_schreier_basis(f)
    stats = Counter()
    for a in heights:
        D = 2**a
        m = 15*D
        C = 8*m+D*(2*pow(D, -1, 15) % 15)-1
        series = euler_product((C+83*m-7)//24, (1, 2, 4))
        seen = {}
        for s in range(17, 21):
            stride = s*m
            for r, n in ((2, 5), (3, 3)):
                for starts in product(range(4), repeat=r):
                    indices, tags = [], []
                    for j, u in enumerate(starts):
                        first = C+m*u
                        indices.append((first+(n-1)*stride-7)//24)
                        for i in range(n):
                            label = first+i*stride
                            if label not in seen:
                                assert label % 24 == 7 and label % 5 == 1 and label < D**3//4
                                prime = trial(label)
                                k = (label+1)//D
                                assert (not trace_ladder(a, k, label) and gap(a, k)) == prime
                                assert (not half_ladder(a, k, label) and gap(a, k)) == prime
                                seen[label] = divisor_mark(label)
                                assert not prime or seen[label]
                                stats["primes"] += prime
                                stats["extras"] += seen[label] and not prime
                            if seen[label]:
                                tags.append(f.power(alpha, j*n+n-1-i))
                            stats["visits"] += 1
                    answer = word(series, indices, stride//24, f, alpha, n)
                    assert answer == reduce(xor, tags, 0)
                    if len(tags) <= 2:
                        assert decode(f, basis, answer) == set(tags)
                        stats["decoded"] += 1
                    stats["repeats"] += len(set(starts)) < r
                    stats["draws"] += 1
        stats["distinct"] += len(seen)
    print("Heights", heights, dict(stats))


if __name__ == "__main__":
    schedules()
    moments()
    endpoints()
    miniature((7, 9))
    miniature((11, 13))
