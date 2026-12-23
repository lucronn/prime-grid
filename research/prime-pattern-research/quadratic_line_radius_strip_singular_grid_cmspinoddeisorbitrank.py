"""Finite rank checks for all-ones sections of two unary products."""

from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, prod


def square_pairs(limit, a, b):
    """Parity of positive odd pairs au²+bv²=N, packed at (N-7)/8."""
    result = bytearray((limit+1)//8)
    for u in range(1, isqrt(limit//a)+1, 2):
        shift = a*u*u
        for v in range(1, isqrt((limit-shift)//b)+1, 2):
            result[(shift+b*v*v-7)//8] ^= 1
    return result


def binary_rank(rows):
    pivots = {}
    for row in rows:
        while row:
            leading = row.bit_length()-1
            if leading not in pivots:
                pivots[leading] = row
                break
            row ^= pivots[leading]
    return len(pivots)


def small_sections():
    limit = (255 << 13)-1
    first = square_pairs(limit, 1, 6)
    second = square_pairs(limit, 4, 3)
    for start in (1, 129):
        stats = Counter()
        rows = []
        for k in range(11):
            row = 0
            for m in range(start, start+128, 2):
                n = (m << (k+3))-1
                exponent = (n-7)//8
                left, right = first[exponent], second[exponent]
                stats["positions"] += 1
                if not n % 3:
                    stats["removed"] += 1
                    stats["raw differences"] += left ^ right
                expected = 0
                if n % 3 == 1:
                    expected = sum(n % i == 0 for i in range(1, isqrt(n)+1, 2)) % 2
                assert (left if n % 3 else 0) == expected
                assert (right if n % 3 else 0) == expected
                row = (row << 1) | expected
                stats["marked"] += expected
            rows.append(row)
        rank = binary_rank(rows)
        print("odd m from", start, "rank", rank, dict(stats))
        assert rank == len(rows) and stats["raw differences"]


def ceil_div(n, d):
    return (n+d-1)//d


def production_bounds():
    d = 111_490_646
    k_max = d-3
    groups = [(1 << b, 2**(1 << b)+1) for b in range(1, 11)]
    g = (2**68+1)//17**2
    assert g*17**2 == 2**68+1 and g % 17 and 137**9 > 2**60 > g
    groups.extend([(10, 41), (68, g)])
    h = 3*prod(w*w for _, w in groups)
    assert h.bit_length() <= 4300

    checks = failures = 0
    for step, w in groups:
        assert w % 8 in (1, 5) and isqrt(w)**2 != w
        quotient, remainder = divmod(2**step+1, w)
        assert not remainder and gcd(quotient, w) == 1
        trials = (1, 3, 5, 7, 11, 13, 17, 19, 31, 41, 93, 257, 641, 65537, 274177)
        for t in trials:
            if step*t > d:
                continue
            residue = (-pow(2, step*t, w*w)-1) % (w*w)
            assert residue % w == 0
            common = gcd(residue//w, w)
            assert common == gcd(t, w)
            checks += 1
            failures += common > 1
    assert failures
    print("H bits", h.bit_length(), "quotient checks", checks, "shared factors", failures)

    bounds = [(1, 5*41), (8, 17*137), (1, 257), (1, 65537)]
    bounds.extend(((2**b+1)//(b+2), 2**(b+2)+1) for b in range(5, 11))
    counts = [c*ceil_div(d, 2**(b+1)*w) for b, (c, w) in enumerate(bounds, 1)]
    counts.append(d//2048)
    print("exception uppers", counts, "sum", sum(counts))
    assert sum(counts) < 370_000

    supply = Fraction(2**30*1000, 694*30) - Fraction(125506*2**29, 100*693*29)
    exclusions = d//29 + 4300//29 + 2*370_000
    margin_twice = k_max+221_490_646 - 2*(k_max+4+44_404_300)
    assert supply > 17_000_000 > exclusions
    assert margin_twice > 2*10_595_690
    print("prime lower floor", int(supply), "exclusions upper", exclusions,
          "minimum log2 margin", Fraction(margin_twice, 2))


if __name__ == "__main__":
    small_sections()
    production_bounds()
