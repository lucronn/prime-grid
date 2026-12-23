"""Gap constraints and radical specialization for modular roots on Hk-1."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import gcd, isqrt, lcm

from dyadic import B, N_BITS
from overlap_check import factor
from structure import primes_through


def constraints(entries, gap):
    """Select adjacent rows and check cancellation separately in every cluster."""
    entries.sort()
    previous = None
    rows = []
    partial = 0
    for exponent, coefficient, row in entries:
        if previous is not None:
            power, earlier = previous
            if exponent-power >= gap:
                assert partial == 0
            else:
                rows.append([Fraction(x-y) for x, y in zip(row, earlier)])
        partial += coefficient << exponent
        previous = exponent, row
    assert partial == 0
    return rows


def slopes(rows, size):
    """Prescribe the last slope as one over the rationals, then clear denominators."""
    basis = {}
    for original in rows:
        work = original.copy()
        for i in range(size-1):
            if not work[i]:
                continue
            if i not in basis:
                basis[i] = [v/work[i] for v in work]
                break
            work = [x-work[i]*y for x, y in zip(work, basis[i])]
        else:
            if work[-1]:
                return None
    result = [Fraction(0)]*(size-1)+[Fraction(1)]
    for i in sorted(basis, reverse=True):
        result[i] = -sum(x*y for x, y in zip(result, basis[i]))
    scale = lcm(*(x.denominator for x in result))
    integral = [int(x*scale) for x in result]
    assert all(sum(x*y for x, y in zip(row, integral)) == 0 for row in rows)
    return integral


def lift(n, k, radicand, terms):
    """Terms are (shift, numerator coefficient, denominator coefficient)."""
    size = len(terms)
    base = terms[0][0]
    assert 0 <= base <= terms[-1][0] < n
    coeffs = []
    entries = []
    for i, j in combinations_with_replacement(range(size), 2):
        a, u, v = terms[i]
        b, w, z = terms[j]
        coefficient = (u*w-radicand*v*z)*(1 if i == j else 2)
        if not coefficient:
            continue
        exponent = a+b-2*base
        wraps, residue = divmod(exponent, n)
        row = tuple((i == m)+(j == m) for m in range(1, size))+(-wraps,)
        entries.append((residue, coefficient*k**(1-wraps), row))
        coeffs.append((i, j, coefficient << exponent))
    target = k << n
    folded = sum(c << e for e, c, _ in entries)
    quotient, remainder = divmod(folded, target-1)
    assert remainder == 0
    zero = (0,)*size
    if quotient:
        entries.extend([(0, quotient, zero), (n, -quotient*k, zero[:-1]+(1,))])
    gap = sum(abs(c) for e, c, _ in entries if e < n).bit_length()
    rows = constraints(entries, gap)
    solution = slopes(rows, size)
    limit = size*2**(size-1)*(gap-1)
    if solution is None:
        assert n <= limit
        return False

    # Reduce the unfurled product in Q[beta] with beta^r=1/(Hk).
    shifts = [0]+solution[:-1]
    r = solution[-1]
    for (a, _, _), (b, _, _) in combinations_with_replacement(terms, 2):
        exponent = a+b-2*base
        wraps, residue = divmod(exponent, n)
        assert (k**(1-wraps) << residue)*target**wraps == k << exponent
    coefficients = Counter()
    for i, j, value in coeffs:
        power, degree = divmod(shifts[i]+shifts[j], r)
        coefficients[degree] += value*Fraction(target)**(-power)
    assert not any(coefficients.values())
    assert radicand == 2 and r % 2 == 0 and isqrt(k)**2 == k
    root = isqrt(k) << ((n+1)//2)
    numerator = sum(u << a for a, u, _ in terms)
    denominator = sum(v << a for a, _, v in terms)
    assert any((numerator-sign*root*denominator) % (target-1) == 0 for sign in (-1, 1))
    return True


def controls():
    primes = primes_through(64)
    totals = Counter()
    for n in range(9, 18, 2):
        eligible = [k for k in range(1, 65)
                    if gcd(*(e for _, e in factor(k << n, primes))) == 1]
        for shift in range(1, n):
            for u, v, w, z in product(range(-2, 3), repeat=4):
                a, b = u+(w << shift), v+(z << shift)
                if b <= 0 or not (u or v) or not (w or z):
                    continue
                for d in (2, -3, -5, -7, -11):
                    norm = a*a-d*b*b
                    for k in eligible:
                        modulus = (k << n)-1
                        if not b % modulus:
                            continue
                        totals["compared"] += 1
                        if norm % modulus:
                            continue
                        terms = [(0, u, v), (shift, w, z)]
                        ok = lift(n, k, d, terms)
                        totals["nonunit"] += gcd(b, modulus) != 1
                        totals["positive slope" if ok else "forced zero"] += 1
                        totals["negative radicand"] += d < 0
    print("small controls", dict(totals))


def negative_controls():
    counts = Counter()
    primes = primes_through(isqrt(64 << 17))
    for n in range(9, 18, 2):
        for k in range(1, 65):
            modulus = (k << n)-1
            if gcd(*(e for _, e in factor(modulus+1, primes))) > 1:
                continue
            if factor(modulus, primes) != [(modulus, 1)]:
                continue
            for d in (-3, -5, -7, -11):
                if pow(d, (modulus-1)//2, modulus) != 1:
                    continue
                root = pow(d, (modulus+1)//4, modulus)
                for a in (root, modulus-root):
                    assert a*a % modulus == d % modulus
                    high, low = divmod(a, 1 << (n//2))
                    assert not lift(n, k, d, [(0, low, 1), (n//2, high, 0)])
                    counts[d] += 1
    print("constructed negative controls", dict(counts))


def positive_controls():
    count = 0
    for n in (67, 127, 521, 4099):
        for s in (1, 3, 5, 7):
            mid = (n+1)//2
            direct = [(0, 0, 1), (mid, s, 0)]
            shifted = [(a+7, u, v) for a, u, v in direct]
            for terms in (direct, shifted, sorted(direct+shifted)):
                assert lift(n, s*s, 2, terms)
                count += 1
    print("constructed positive controls", count)


def target_bounds():
    terms = 17
    for d in (2, 89, 225, 226):
        gap = ((B+1)*(1+d)*terms**2*2**256).bit_length()
        bound = terms*2**(terms-1)*(gap-1)
        assert (bound < N_BITS) == (d <= 225)
        print("absolute radicand, low gap, limit", d, gap, bound)
    for degree in (1, 2, 4, 8, 16, 64, 1237, 1238):
        mass = (B+1)*90*2**256*B**(2*degree-2)
        gap = mass.bit_length()
        count = max(j for j in range(18)
                    if (j+1)*(2*degree)**j*(gap-1) < N_BITS)
        print("degree, gap, independent shifts", degree, gap, count)


if __name__ == "__main__":
    target_bounds()
    positive_controls()
    controls()
    negative_controls()
