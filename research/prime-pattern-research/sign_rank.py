"""Rank, rotations and sampling of the quadratic signs in sign_rank.md."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import gcd, isqrt

import numpy as np

from character import jacobi
from probe import DAYS, HI, LO, M, YEAR
from quadratic_check import ramanujan
from smooth import row_rank
from structure import primes_through


PAIRS = ((3, 5), (5, 3), (3, -1), (7, 2))
ramanujan_cached = cache(ramanujan)


def joint(phase, n, a, b):
    """Four binary signs. Works for integers and arrays of integer numerators."""
    sign_one = (2*phase//n) % 2
    sign_a = (2*a*phase//n) % 2
    sign_b = (2*b*phase//n) % 2
    sign_ab = (2*a*b*phase//n) % 2
    return (1-sign_a)*sign_ab ^ (1-sign_one)*sign_b


def matrix_rank(bits, width):
    packed = np.packbits(bits.reshape(-1, width), axis=1, bitorder="little")
    return row_rank(int.from_bytes(row, "little") for row in packed)


def small_grids():
    counts = Counter()
    for m in range(5, 9):
        size = 1 << m
        half = size//2
        squares = np.arange(half*half, dtype=np.int64)**2
        ranks = []
        for sign, k in product((1, -1), range(half+1, size, 2)):
            n = size*k+sign
            phase = squares % n
            individual = (2*phase)//n
            ranks.append(matrix_rank(individual, half))
            for a, b in PAIRS:
                ranks.append(matrix_rank(joint(phase, n, a, b), half))
                counts["nonunit pairs"] += gcd(n, a*b) != 1
            if sign == 1:
                continue
            # The repeated endpoint maps to itself before reducing modulo n.
            x = np.arange(n+1, dtype=np.int64)
            at = (x % k)*size + x//k
            assert np.array_equal(at % n, (size*x) % n)
            counts["transposed"] += len(x)
            signs = []
            for _ in range(6):
                residue = x*x % n
                signs.append((2*residue)//n)
                counts["zero squares"] += int(np.count_nonzero(residue == 0))
                assert not np.any(2*residue == n)
                x = (size*x) % n
            for i, j in combinations(range(6), 2):
                hits = np.bincount(2*signs[i]+signs[j], minlength=4)
                divisor = gcd(size**(2*(j-i))-1, n)
                counts["time pairs"] += 1
                counts["incomplete"] += int(not hits.all())
                counts["proper gcd"] += 1 < divisor < n
                counts["full gcd"] += divisor == n
                if divisor == n:
                    assert hits[1] == hits[2] == 0
        print("m, dimension, matrix count, min/mean/max rank",
              m, half, len(ranks), min(ranks), sum(ranks)/len(ranks), max(ranks))
    print("grid checks", dict(counts))


def cuts():
    counts = Counter()
    for width in range(1, 8):
        for mask in range(1 << (2*width)):
            selected = mask.bit_count()
            if not 2*width <= 3*selected <= 4*width:
                continue
            low = [mask >> j & 1 for j in range(width)]
            high = [mask >> (width+j) & 1 for j in range(width)]
            sizes = Counter(j-i for i, x in enumerate(low)
                            for j, y in enumerate(high) if x != y)
            t = max(sizes.values())
            assert 4*width**2 <= 9*sum(sizes.values())
            assert sum(sizes.values()) <= 2*width*t-t*t
            assert 4*t >= width
            counts["balanced cuts"] += 1
    print(dict(counts))


def dimensions(m, cell_bits, folded):
    residual = (m-3*folded-3*cell_bits-12)//5
    width = residual+folded
    gap = width+residual+cell_bits+2
    level = width+cell_bits
    assert residual >= 1
    assert gap-residual+1 == level+3
    assert max(gap+width, gap+residual-1+level) + level <= m-11
    return residual, gap, level


def jump(a, b):
    grid = 2*abs(a*b)
    for j in range(grid):
        if joint(2*j-1, 2*grid, a, b) == 0 and joint(2*j+1, 2*grid, a, b) == 1:
            return Q(j, grid)
    raise AssertionError("The kernel is constant on the open cells")


def embedded():
    counts = Counter()
    for (a, b), sign, folded in product(PAIRS, (1, -1), (0, 1, 3, 6)):
        cell_bits = (16*abs(a*b)-1).bit_length()
        m = 5*4 + 3*folded + 3*cell_bits + 12
        width, gap, level = dimensions(m, cell_bits, folded)
        n = ((2**(m-1)+99) << m) + sign
        for shift in (gap-width+1, gap-1, gap, gap+width-1):
            start = max(0, gap-shift)
            pairs = width-abs(shift-gap)
            align = 1 << max(gap+width+folded, shift+level)
            slope = Q(2**shift-1, 2**(level+shift))
            center = n*slope/2
            target = jump(a, b) + Q((-1 if folded else 1), 2**(level+1))
            phase = (target+n*slope**2/4) % 1
            # Rounding each positive part down separately costs <2 positions.
            base = ((int(center) + isqrt(int(n*(1+phase))))//align)*align
            rows = []
            for left in range(1 << pairs):
                row = 0
                for right in range(1 << pairs):
                    offset = (left+(right << shift)) << (folded+start)
                    parity = 0
                    for j in range(1 << folded):
                        x = base+offset+j
                        assert 0 <= x < 2**(2*m-2)
                        actual = joint(x*x % n, n, a, b)
                        assert actual == (left > right or (left == right and (j > 0 or not folded)))
                        parity ^= actual
                        counts["phase bits"] += 1
                    assert parity == (left == right if folded else left >= right)
                    row |= parity << right
                rows.append(row)
            assert row_rank(rows) == 1 << pairs
            counts["embedded ranks"] += 1
    print(dict(counts))


def kernel_checks():
    # The coefficient at zero of a normalized kernel power is the collision
    # probability for two independent sums of uniform digits.
    counts = Counter()
    for width, power in product(range(2, 12), (2, 3, 7)):
        digits = [1]
        for _ in range(power):
            next_row = [0]*(len(digits)+width-1)
            for i, value in enumerate(digits):
                for j in range(width):
                    next_row[i+j] += value
            digits = next_row
        coeffs = Counter()
        for i, u in enumerate(digits):
            for j, v in enumerate(digits):
                coeffs[i-j] += u*v
        assert sum(coeffs.values()) == width**(2*power)
        assert width*power*coeffs[0] > sum(coeffs.values())
        assert max(coeffs) < width*power
        counts["kernel powers"] += 1
    # Test every quadratic frequency by autocorrelation, both raw and units.
    for n in range(3, 128, 2):
        for units in (False, True):
            values = [x*x % n for x in range(n) if not units or gcd(x, n) == 1]
            correlations = Counter((v-w) % n for v in values for w in values)
            for c in range(1, n):
                # Sum over primitive frequencies of this order by Ramanujan.
                order = n//gcd(c, n)
                coeff = sum(mass*ramanujan_cached(order, r) for r, mass in correlations.items())
                total = len(values)**2*ramanujan_cached(order, 0)
                if units:
                    assert order*coeff**4 <= 3*total**4
                else:
                    assert order*coeff == total
                counts["quadratic mean squares"] += 1
    print(dict(counts))


def prime_signatures():
    anchors = (2, 3, 5, 7, 11)
    pairs = [(a, b) for i, a in enumerate(anchors) for b in anchors[i:]]
    rows = []
    lifts = 0
    for ell in primes_through(1200):
        if ell <= max(anchors):
            continue
        x = np.arange(1, (ell+1)//2, dtype=np.int64)
        phase = x*x % ell
        assert np.array_equal(joint(phase, ell, 3, -1), (6*phase//ell % 2) ^ (2*phase//ell))
        if ell % 4 == 3:
            if ell < 100:
                y = np.arange(1, (ell*ell+1)//2, dtype=np.int64)
                units = y[y % ell != 0]
                lifted = units*units % (ell*ell)
                for a, b in pairs:
                    amount = int(joint(phase, ell, a, b).sum())
                    after = int(joint(lifted, ell*ell, a, b).sum())
                    assert (amount-after) % 2 == 0
                    before = int(np.sum(2*a*phase//ell))
                    later = int(np.sum(2*a*lifted//(ell*ell)))
                    assert (before-later) % 2 == 1
                    lifts += 1
            continue
        row = 0
        for j, (a, b) in enumerate(pairs):
            assert int(np.sum(2*a*phase//ell)) % 2 == (ell//4) % 2
            observed = int(joint(phase, ell, a, b).sum()) % 2
            assert observed == (jacobi(a, ell) == jacobi(b, ell) == -1)
            row |= observed << j
        rows.append(row)
    rank = row_rank(rows)
    print("reference prime rows, pair columns, rank, lifts", len(rows), len(pairs), rank, lifts)
    assert rank == len(pairs)


def targets():
    for grid_bits in (25, 259, 951):
        for folded in (0, 1_000_000, 55_000_000):
            bits, _, _ = dimensions(M, grid_bits+3, folded)
            lower = (bits+3)//4
            assert lower > 128
            print("grid, summed bits, width exponent lower", grid_bits, folded, lower)
    assert 8*20_762_049 + 10 < M
    assert (2*M*2**40 + M + 20) < 2**70
    size = 2**17
    assert 31*size + 4 < 4_100_000
    assert (40+32)*size - 15*(3*size//4)+70 < 8_200_000-128
    assert size*2**31 <= 2**48
    # Bound the Euler product for prime divisors of a fixed frequency.
    assert (2**70+1)*8**4 < (2_200_000*LO)**4
    assert 1+2_200_000+Q(30_000_000-(M-2), 4) < -30_000_000
    assert (M+1)//8 > 20_762_000
    assert 5*9**2 > 20**2 and 5**3*11**8 > 20**8
    for size, degree, length, loss in ((600_000, 23, 26, 2), (330_000, 24, 50, 450)):
        assert 3*2**(40-degree) < size
        envelope = 0 if size == 600_000 else 10
        exponent = (degree+envelope+length)*size + loss - 29_999_928
        assert exponent < -128
        assert size*(envelope+length) + loss + 3 < 20_762_000
        assert 2*512*HI + 5 < 2**10
        assert 20 + 513 - M + size*(envelope+length) < -loss-3
        print("joint cells", size, "raw log2 exception bound", exponent)
    raw_cap = 4*(1+Q(1, 2**36))/((M-2-64)*LO)
    screened_cap = raw_cap/Q(57, 1000)
    assert (YEAR-DAYS)//DAYS == 12
    print("twelve-draw probability cap", float(12*screened_cap + Q(1, 2**128)))


if __name__ == "__main__":
    targets()
    cuts()
    small_grids()
    embedded()
    kernel_checks()
    prime_signatures()
