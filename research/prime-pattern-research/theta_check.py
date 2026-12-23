"""Independent field, Hasse selector, and square-projection checks."""

from collections import Counter
from itertools import combinations
from math import comb, isqrt, prod

from overlap_check import factor
from probe import M
from smooth import row_rank
from structure import primes_through
from theta_block import CASES, clipped, square_lists
from theta_decode import MODULI


def shift_power(n, low, exponent):
    """Power of the basis element using carry reduction at each binary shift."""
    width = 1 << n

    def times_x(x):
        x <<= 1
        if x & width:
            x ^= width+low
        return x

    value = 1
    for bit in bin(exponent)[2:]:
        square = 0
        for i in range(value.bit_length()-1, -1, -1):
            square = times_x(times_x(square)) ^ (value >> i & 1)
        value = times_x(square) if bit == "1" else square
    return value


def field_check():
    for n, low in MODULI.items():
        assert shift_power(n, low, 2**n) == 2
        for p in primes_through(n):
            if n % p:
                continue
            a, b = (1 << n)+low, shift_power(n, low, 2**(n//p)) ^ 2
            while b:
                if a.bit_length() < b.bit_length():
                    a, b = b, a
                a ^= b << (a.bit_length()-b.bit_length())
                if not a:
                    a, b = b, 0
            assert a == 1
        if n in (23, 24):
            order = 2**n-1
            for p, _ in factor(order, primes_through(isqrt(order))):
                assert shift_power(n, low, order//p) != 1
    print("independent field checks", len(MODULI))


def hasse_check():
    totals = Counter()
    b = 8
    for m in (9, 10, 11):
        d = 2**m
        length = 15*(d//(4*b*15))
        step = 2*d*length
        for u in range(length):
            c = 1+d*(d//2+1+2*u)
            if c % 3 == 0 or c % 5 == 0:
                continue
            offset = 2*b*step-c
            assert 0 <= offset and offset+2*d*d < 6*b*step
            expected = 0
            for j in range(b):
                n = c+j*step
                roots = 0
                for v in range(4, isqrt(n)+1, 4):
                    roots += isqrt(n-v*v)**2 == n-v*v
                expected |= (roots % 2) << j
            observed = 0
            for j, multiplicity in clipped(d, c, step).items():
                q = j+2*b
                assert 0 <= q < 6*b
                coefficient = (comb(q, 2*b)+comb(q, 3*b)) % 2
                assert coefficient == (0 <= j < b)
                observed ^= ((multiplicity % 2)*coefficient) << q
                totals["nonempty bins"] += 1
            assert observed == expected << (2*b)
            totals["blocks"] += 1
            for i in range(1, 5):
                assert 0 <= i*b*step-offset <= 2*d*d-2
    for b in (2, 4, 8, 16):
        for k in range(3*b+1):
            assert sum(comb(j*b, k) for j in range(1, 5)) % 2 == (k == 3*b)
            totals["four monomials"] += 1
    print("Hasse checks", dict(totals))


def rank_budget():
    """Check slack using integers only, without constructing any target list."""
    r = M//2
    assert 2*M < 2**29 and M % 4 == 0
    divisor_bits = 29*2**16 + (2*M)//16
    assert 3**5 < 2**8
    for b, _, _ in CASES:
        assert 2*b*2**25 < (2**26-2)*(2**25-1)
    lost_bits = (8*r+4)//5+27+divisor_bits
    assert lost_bits < M-10_000_000
    print("divisor, nonisolated item bit ceilings, rank log2 lower bounds",
          divisor_bits, lost_bits, r//2-9, r//2-31)


def check_differences(xs, d):
    frequencies = Counter(y*y-x*x for x, y in combinations(xs, 2))
    primes = primes_through(d)
    for delta, count in frequencies.items():
        assert count <= prod(e+1 for _, e in factor(delta, primes))
    return max(frequencies.values())


def projections(m, xs, odd, fold, frequency, counts):
    d = 1 << m
    h = d*d//8+2*d if fold else d*d
    offset = 1+d*(d//2+1)
    reflected = fold and not odd
    terms = [((offset-x*x) if reflected else x*x) % h for x in xs]
    wraps = 1+(d*d-1)//h+int(reflected)
    eligible = [x > d//2 and (odd or x % 8 == 4) for x in xs]
    for slots in combinations(range(2*m), 3):
        mask = sum(1 << i for i in slots)
        row_number = {i: j for j, i in enumerate(sorted({e & mask for e in terms}))}
        columns = {}
        upper_rows = Counter()
        for e, keep in zip(terms, eligible):
            row = row_number[e & mask]
            col = e & ~mask
            weight, bits = columns.get(col, (0, 0))
            columns[col] = weight+1, bits ^ (1 << row)
            if keep:
                upper_rows[row] += 1
        oriented = sum(k*(k-1) for k, _ in columns.values())
        isolated = [bits for k, bits in columns.values() if k == 1]
        matching = len(set(isolated))
        rank = row_rank(bits for _, bits in columns.values())
        low = sum(i < m for i in slots)
        high = len(slots)-low
        limit = min((4 if odd else 16)*(d >> low), wraps*(d >> high))
        assert max(upper_rows.values()) <= limit
        assert len(terms)-len(isolated) <= oriented <= 3**3*(2*wraps-1)*frequency
        assert matching*limit >= sum(eligible)-oriented
        assert matching <= rank <= min(len(row_number), len(columns))
        counts["splits"] += 1
        counts["isolated"] += len(isolated)
        counts["induced rows"] += matching
        counts["rank sum"] += rank


def rank_check():
    totals = {False: Counter(), True: Counter()}
    for m in (5, 6, 7, 9):
        d = 1 << m
        for xs, odd in zip(square_lists(d), (True, False)):
            frequency = check_differences(xs, d)
            for fold in totals:
                projections(m, xs, odd, fold, frequency, totals[fold])
    for fold, counts in totals.items():
        print("folded", fold, dict(counts))


if __name__ == "__main__":
    field_check()
    hasse_check()
    rank_budget()
    rank_check()
