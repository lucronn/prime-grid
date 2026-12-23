"""Wrapped dyadic products, exact carry certificates and critical-size digit boxes."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd
from random import Random

from bank_parameter import BANK
from binomial_bounds import UPPER
from character import jacobi
from cubic_lift import pool
from cubic_short import draw_bank
from dyadic import N_BITS
from eta import BOUND, SUPPLY
from root_real import compatible, parameters
from root_real_price import BIAS
from signed_root import factors


def last_count(bound):
    """Largest cell count whose minimum gap certifies the supplied inequality."""
    low, high = 1, N_BITS
    while low+1 < high:
        cells = (low+high)//2
        if N_BITS//cells >= bound(cells).bit_length():
            low = cells
        else:
            high = cells
    assert N_BITS//low >= bound(low).bit_length()
    assert N_BITS//high < bound(high).bit_length()
    return low


def thresholds():
    fresh = 1 << 192
    for bits in (64, 128, 256, 512, 1024, 4096):
        size = 1 << bits
        empty = last_count(lambda m: 2*BOUND*m*(1+fresh)*size**2+1)
        border = last_count(lambda m: 2*BOUND*m*(4*fresh**2+fresh)*size**2+1)
        real = last_count(lambda m: 4*BOUND**2*m**2*size**2+1)
        collision = (N_BITS+28+2*bits-1)//(2*bits)
        assert empty < real < collision and N_BITS//collision >= bits
        print("bits, no carries, border, real sign, guaranteed box", bits, empty,
              border, real, collision)
    chance = (Fraction(1, 2)+BIAS)**32
    print("any prime, first moment, finite draw risk", float(SUPPLY*chance),
          float(SUPPLY*UPPER*chance), 2**-65)


def terms(n, cells, alphabet):
    shifts = [i*n//cells for i in range(cells)]
    for digits in product(alphabet, repeat=cells):
        yield sum(v << a for v, a in zip(digits, shifts)), digits


def carry_vector(n, k, d, a, b):
    """Cross-check cell convolution against the rational reduction z^m = 1/C."""
    cells = len(a)
    shifts = [i*n//cells for i in range(cells+1)]
    candidate = (k << n)-1
    coefficients = [0]*cells
    polynomial = [0]*cells
    for i, j in product(range(cells), repeat=2):
        wrap, slot = divmod(i+j, cells)
        offset = shifts[slot]+wrap*n-shifts[i]-shifts[j]
        assert offset in (0, 1)
        scalar = a[i]*a[j]-d*b[i]*b[j]
        coefficients[slot] += (2 >> offset)*(1 if wrap else k)*scalar
        polynomial[slot] += (scalar << (shifts[i]+shifts[j]))*(1 if wrap else candidate+1)
    folded = sum(value << p for value, p in zip(coefficients, shifts))
    q, rem = divmod(folded, candidate)
    assert rem == 0
    carries = [q]
    for j, value in enumerate(coefficients):
        h, rem = divmod(carries[-1]+value, 1 << (shifts[j+1]-shifts[j]))
        assert rem == 0
        carries.append(h)
        diff = (h << shifts[j+1])-(carries[j] << shifts[j])
        assert 2*k*polynomial[j] == (candidate+1)*diff
    assert carries.pop() == k*q
    maximum = max(map(abs, carries))
    assert ((1 << (n//cells))-1)*maximum <= max(map(abs, coefficients))
    for i, value in enumerate(carries):
        if value % 2:
            if cells % 2 == 0:
                assert i % 2 == 0
            elif i % 2:
                assert shifts[i] % 2 == 0
            else:
                assert i != 0 and k % 2 and shifts[i] % 2
    return carries


def check(n, k, d, a, b, counts):
    """Fresh d and C free of proper powers. The proof uses no primality label."""
    cells = len(a)
    ell = abs(d)
    c = k << n
    assert gcd(ell, c*(c-1)) == 1
    h = carry_vector(n, k, d, a, b)
    active = [j for j, value in enumerate(h) if value]
    assert active
    size = max(map(abs, a+b))
    assert (1 << (n//cells))-1 <= 2*k*cells*(1+ell)*size**2
    counts["fractions"] += 1
    if cells % 2 == 0 and all(i % 2 for i in active):
        q, odd = parameters(k)
        assert compatible(d, q*(c-1), odd)
        counts["odd support"] += 1
    if cells % 2 == 0 and all(i % 2 == 0 for i in active):
        assert d > 0
        counts["even support"] += 1
    if len(active) > 1:
        return
    i = active[0]
    counts["single"] += 1
    counts["single negative"] += d < 0
    if d < 0:
        assert h[i] > 0
    for degree in range(3, cells+1, 2):
        if cells % degree or degree % ell == 0:
            continue
        for beta in range(1, ell):
            if pow(beta, degree, ell) == c % ell:
                assert jacobi((c-1)*(beta-1), ell) == 1
                counts["odd relative tests"] += 1
    if cells % 2:
        return
    counts["single even grid"] += 1
    if d < 0 or (1 << (n//cells))-1 > 4*k*k*cells*cells*size**2:
        assert i % 2 and d*h[i] < 0
        counts["forced odd"] += 1
    for degree in range(1, cells+1):
        if cells % (2*degree) or degree % ell == 0:
            continue
        for beta in range(1, ell):
            if pow(beta, degree, ell) == c % ell:
                assert jacobi((1-beta)*(-beta)**i, ell) == 1
                counts["relative tests"] += 1


def collision(n, k, cells, bits, root):
    """A constructive control that already has the orientation as input."""
    candidate = (k << n)-1
    choices = list(terms(n, cells, range(1 << bits)))
    assert len(choices)**2 > candidate
    assert len(set(value for value, _ in choices)) == len(choices)
    assert max(value for value, _ in choices) < candidate
    seen = {}
    for (top, a), (bottom, b) in product(choices, repeat=2):
        label = (top-root*bottom) % candidate
        if label in seen:
            x, y = seen[label]
            assert y != b
            return tuple(i-j for i, j in zip(a, x)), tuple(i-j for i, j in zip(b, y))
        seen[label] = a, b
    raise AssertionError("The digit box must collide")


def small():
    counts = Counter()
    for candidate, (n, k) in pool().items():
        if factors(candidate) != [(candidate, 1)]:
            continue
        if gcd(*(e for _, e in factors(candidate+1))) > 1:
            counts["proper powers skipped"] += 1
            continue
        for cells in range(1, 6):
            choices = list(terms(n, cells, (-1, 0, 1)))
            lookup = {v % candidate: a for v, a in choices}
            bits = (candidate.bit_length()+2*cells-1)//(2*cells)
            for ell in BANK:
                if k % ell == 0:
                    counts["shared factors skipped"] += 1
                    continue
                d = ell*jacobi(ell, candidate)
                r = pow(ell, (candidate+1)//4, candidate)
                assert r*r % candidate == d % candidate
                for root in (r, candidate-r):
                    counts["signs"] += 1
                    pair = next(((lookup[root*v % candidate], b) for v, b in choices
                                 if v % candidate and root*v % candidate in lookup), None)
                    if cells <= 3:
                        direct = any(y % candidate and (x-root*y) % candidate == 0
                                     for x, _ in choices for y, _ in choices)
                        assert direct == bool(pair)
                        counts["Cartesian"] += 1
                    if pair:
                        check(n, k, d, *pair, counts)
                        counts["ternary hits"] += 1
                    if bits <= n//cells:
                        a, b = collision(n, k, cells, bits, root)
                        check(n, k, d, a, b, counts)
                        counts["boxes"] += 1
    print("TF64 digit witnesses", dict(counts))


def extra():
    counts = Counter()
    examples = {}
    for n, k in product((5, 7, 9, 11, 13), range(1, 17, 3)):
        c = k << n
        if gcd(*(e for _, e in factors(c))) > 1:
            continue
        for cells in (2, 4):
            choices = list(terms(n, cells, (-1, 0, 1)))
            for ell in BANK:
                if gcd(ell, c*(c-1)) > 1:
                    continue
                d = ell*jacobi(ell, c-1)
                top = {}
                for x, a in choices:
                    top.setdefault(x*x % (c-1), []).append(a)
                for y, b in choices:
                    if gcd(y, c-1) != 1:
                        continue
                    for a in top.get(d*y*y % (c-1), []):
                        check(n, k, d, a, b, counts)
                        h = carry_vector(n, k, d, a, b)
                        if sum(v != 0 for v in h) == 1:
                            examples.setdefault((d < 0, h[0] != 0), (n, k, d, a, b, h))
    print("extra grid", dict(counts), "single examples", examples)
    planted = 0
    for n, k in product((67, 127, 521), (7, 19)):
        for cells in (2, 4, 6, 8):
            for j in range(cells//2):
                b = [0]*cells
                b[j] = 1
                a = [0]*cells
                shift = (j+cells//2)*n//cells-j*n//cells
                # (2k) * 2^(n-1) = C. Use k*2^((n+1)/2) as sqrt(2k).
                a[j+cells//2] = k << ((n+1)//2-shift)
                assert not any(carry_vector(n, k, 2*k, a, b))
                planted += 1
    print("zero-carry planted controls", planted)


def diagnostic():
    counts = Counter()
    bank = draw_bank(32, Random(20261216), counts)
    assert len(bank) == len(set(bank)) == 32 and min(bank) > 2**65
    steps = [(ell, pow(2, N_BITS, ell)) for ell in bank]
    degrees = (3, 5, 7, 11)
    invertible, rejected = Counter(), Counter()
    rows = []
    for k in range(1, 47, 3):
        q, odd = parameters(k)
        kept = 0
        for ell, step in steps:
            c = k*step % ell
            d = ell*jacobi(1-c, ell)
            assert d
            if jacobi(c*(c-1), ell) == 1:
                counts["norm sign"] += 1
                if compatible(d, q*(c-1), odd):
                    counts["all near signs"] += 1
                    kept += 1
            else:
                assert not compatible(d, q*(c-1), odd)
            failures = 0
            for degree in degrees:
                if (ell-1) % degree == 0:
                    continue
                invertible[degree] += 1
                beta = pow(c, pow(degree, -1, ell-1), ell)
                assert pow(beta, degree, ell) == c
                if jacobi((c-1)*(beta-1), ell) == -1:
                    rejected[degree] += 1
                    failures += 1
            counts["all four fail"] += failures == len(degrees)
            counts["some fail"] += failures > 0
            counts["short tests"] += 1
        rows.append(kept)
    print("seed 20261216, no target labels", dict(counts), "near by row", rows)
    print("odd degrees, invertible and rejected", dict(invertible), dict(rejected))


if __name__ == "__main__":
    thresholds()
    small()
    extra()
    diagnostic()
