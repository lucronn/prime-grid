"""Check cancellation across all visible odd joining states and their marks."""

from collections import Counter
from functools import reduce
from itertools import combinations
from math import isqrt
from operator import xor
import sys

from gfn_theta_hecke import signed_residue, terms
from gfn_theta_join import odd_squares
from gfn_theta_power_scalar import rank
from gfn_theta_scalar import block, packed
from gfn_theta_walk import fourth_power, multiply, power, valuation


HALF_SHIFT = 100_663_296
MIN_BITS = 332_000_000


def visible_states(a, limit):
    """Child costs charged in units of 2A, with original precision A*limit."""
    cutoff = limit//2
    mask = (1 << (cutoff+1))-1
    tails = [1]
    visible = {}
    for c in range(1, limit+1):
        costs = 0
        for choice in range(c//2+1):
            if choice & c == choice:
                costs ^= tails[c//2-choice]
        tails.append((fourth_power(costs) << c) & mask)
        if c % 2 and costs and (a-1)*c+2*a*valuation(costs) <= a*limit:
            visible[c] = costs
    return visible


def conjugate(a, mark, limit, visible):
    mask = (1 << (limit+1))-1
    odd = packed(block(a, a-mark, limit))
    step = odd_squares(2*a, limit)
    powers = [power(step, i, mask) for i in range(limit//(2*a)+1)]
    result = 0
    for c, costs in visible.items():
        child = reduce(xor, (powers[i] for i in terms(costs) if i < len(powers)), 0)
        if child:
            result ^= multiply(power(odd, c, mask), child, mask)
    return result


def small_traces():
    counts = Counter()
    for r in range(2, 7):
        a = 1 << r
        m = a//2
        limit = 8*a
        mask = (1 << (limit+1))-1
        visible = visible_states(a, limit)
        delta = odd_squares(1, limit)
        columns = []
        trace = 0
        for i in range(m):
            c = signed_residue(pow(3, i, 2*a), 2*a)
            value = conjugate(a, c, limit, visible)
            expected = sum(1 << n for k in range(-5, 6, 2)
                           if (n := a*k*k+c*k) <= limit)
            assert value == expected
            trace ^= value
            columns.append(multiply(value, delta, mask))
            counts["series coefficients"] += limit+1
        assert trace & ((1 << (6*a+1))-1) == sum(1 << n for n in range(1, 2*a, 2))
        counts["beyond 2A misses"] += sum(1-(trace >> n & 1) for n in range(2*a+1, 6*a, 2))
        for n in range(2, 6*a+1, 2):
            bits = [col >> n & 1 for col in columns]
            result = sum(bits) % 2
            target = sum(x*x > n-2*a for x in range(1, isqrt(n-1)+1, 2)) % 2
            assert result == target
            assert (rank([bits[i:]+bits[:i] for i in range(m)]) == m) == bool(result)
            counts["full rank" if result else "reduced rank"] += 1
            counts["first mark misses"] += result ^ bits[0]
            if n < 2*a and valuation(n) >= 4 and isqrt(n)**2 == n:
                assert not result
                counts["square zeros"] += 1
    assert counts["first mark misses"] and counts["beyond 2A misses"]
    print("Small traces", dict(counts))


def residue(a, b):
    """243 times the cubic expansion modulo 4*243, once all exponents exceed one."""
    def dyadic(u):
        return 4*pow(2, (u-2) % 162, 243)

    return (81*dyadic(a-b-1)-9*dyadic(a-3*b-3)+dyadic(a-5*b-4)) % 972


def root_certificate():
    assert pow(2, 162, 243) == 1
    totals = []
    for a in range(162):
        values = [residue(a, b) for b in range(162)]
        assert all(value % 4 == 0 for value in values)
        totals.append(sum(243 < value < 729 for value in values))
    assert 0 < min(totals) <= max(totals) < 162
    checks = 0
    for a in range(4096, 4096+162):
        for parity in (0, 1):
            b = next(i for i in range(a//7+11, a//7+173)
                     if (243 < residue(a, i) < 729) == parity)
            assert a-5*b-4 >= 2 and b >= 12
            odd = (9 << (2*b))+1
            assert odd % (1 << 24) == 1
            root = isqrt(odd << (2*a))
            assert ((root+1)//2) % 2 == parity
            square = ((3 << b)+1)**2
            assert ((isqrt(square << (2*a))+1)//2) % 2 == 0
            checks += 1
    assert 10**1000 > 1 << 3321 and 99_999*3321 > MIN_BITS
    first, last = 54_000_000, 55_532_139
    low, high = HALF_SHIFT-last, HALF_SHIFT-first
    max_b = high//7+172
    upper = 2*high+2*max_b+4
    assert low-5*max_b-4 >= 2 and low//7+11 >= 12
    assert upper <= 2*first-2
    assert upper+2*(2*last-2)+2 <= MIN_BITS
    print("Residue ones range", min(totals), max(totals), "scaled pairs", checks)
    print("Physical bins", last-first+1, "n strictly below power of two", upper)


def near_powers():
    from gmpy2 import isqrt as gmp_sqrt, mpz

    tests = 0
    for d in range(1, 22, 2):
        odd = mpz(d)**(1 << 22)
        j = (2*HALF_SHIFT+2+odd.bit_length()-1)//4
        r, s = 2*j-2, 2*(HALF_SHIFT-j)
        if 3*r+5 > MIN_BITS:
            continue
        assert 32_966_563 <= j <= 55_532_139
        base = mpz(1) << r
        n = odd << s
        if not 2*base < n < 6*base:
            continue
        assert not (s % 2) and s >= 4
        root = gmp_sqrt(n-2*base)
        answer = int((root+1)//2 % 2)
        print("Ordinary power D, j, r, s, floor root mod four, trace",
              d, j, r, s, int(root % 4), answer)
        tests += 1
        if answer or tests == 2:
            break
    assert tests


def cyclic_rank(word, size):
    mask = (1 << size)-1
    pivots = {}
    for _ in range(size):
        row = word
        while row and row.bit_length() in pivots:
            row ^= pivots[row.bit_length()]
        if row:
            pivots[row.bit_length()] = row
        word = ((word << 1) & mask) | (word >> (size-1))
    return len(pivots)


def mark_vector(a, n):
    bits = 0
    c = 1
    for i in range(a//2):
        mark = signed_residue(c, 2*a)
        for k in (-3, -1, 1, 3):
            residual = n-a*k*k-mark*k
            if residual > 0 and residual % 2 and isqrt(residual)**2 == residual:
                bits ^= 1 << i
        c = (3*c) % (2*a)
    return bits


def ordinary_ranks():
    counts = Counter()
    for r in range(4, 13):
        size = 1 << (r-1)
        scale = 2*size
        for a in range(2, min(r-2, 6)+1):
            for power_k in (2, 4, 8):
                vectors = {}
                for d in range(1, 12, 2):
                    n = d**power_k << (2*a)
                    if n >= 6*scale:
                        break
                    bits = mark_vector(scale, n)
                    if n < 2*scale:
                        assert cyclic_rank(bits, size) == size-(1 << a)+2
                        counts["exact low ranks"] += 1
                    if 16*n < 1 << (2*min(r, 2*a)):
                        assert (bits & 1) == (n == scale)
                        counts["first marks"] += 1
                        counts["first mark ones"] += n == scale
                        vectors[n] = bits
                for length in range(1, len(vectors)+1):
                    for group in combinations(vectors, length):
                        u = isqrt(16*max(group)).bit_length()
                        bits = reduce(xor, (vectors[n] for n in group))
                        assert cyclic_rank(bits, size) > size-(1 << (u-2))
                        counts["subset ranks"] += 1
                        counts["mixed ranks"] += length > 1
    assert counts["first mark ones"] and counts["mixed ranks"]
    for j in (50_331_648, 52_766_366):
        r, s = 2*j-2, 2*(HALF_SHIFT-j)
        assert r//2+4 <= min(r, s) and 3*r+5 <= MIN_BITS
    first, last = 54_000_000, 55_532_139
    assert 11**32 < 1 << 111
    upper = 2*(HALF_SHIFT-first)+(111 << 17)
    assert upper <= 2*first-2 and upper+2*(2*last-2)+2 <= MIN_BITS
    assert (2*last-2)//2+4 <= min(2*first-2, 2*(HALF_SHIFT-last))
    print("Ordinary ranks", dict(counts), "small D index exponent bound", upper)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    if "--ranks-only" not in sys.argv:
        small_traces()
        root_certificate()
        near_powers()
    ordinary_ranks()
