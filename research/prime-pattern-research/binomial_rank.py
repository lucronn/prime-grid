"""Binary cut minors and exact rational prefix complexity over a prime divisor."""

from collections import Counter
from fractions import Fraction as Q
from math import comb

from binomial_bounds import D
from binomial_probe import exact
from eta import SUPPLY


def rank(rows, p):
    pivots = {}
    for row in rows:
        for i in range(len(row)):
            v = row[i]
            if not v:
                continue
            if i not in pivots:
                scale = pow(v, -1, p)
                pivots[i] = [x*scale % p for x in row]
                break
            row = [(x-v*y) % p for x, y in zip(row, pivots[i])]
    return len(pivots)


def prefix_possible(coefficients, d, p):
    """Force Q(0)=1 and test if QF has vanishing terms above d."""
    rows = [coefficients[j-d:j][::-1] for j in range(d+1, len(coefficients))]
    augmented = [row+[coefficients[d+1+i]] for i, row in enumerate(rows)]
    return rank(rows, p) == rank(augmented, p)


def rational_checks():
    counts = Counter()
    for p in (3, 5, 7, 11):
        for length in (p, p*p):
            if length > 50:
                continue
            for b in range(length):
                coeffs = [exact(2*length+b+1, j) % p for j in range(length)]
                optimum = min(b, length-b)
                assert prefix_possible(coeffs, optimum, p)
                assert not optimum or not prefix_possible(coeffs, optimum-1, p)
                counts["optima"] += 1
    print("sharp rational degrees", dict(counts))


def algebraic_checks():
    """Compare substitution of X^i Y^j with collisions in cyclic exponents."""
    counts = Counter()
    for p, length in ((3, 9), (3, 27), (5, 25), (7, 49)):
        for b in range(length):
            for dx, dy in ((1, 2), (3, 2), (4, 4)):
                rows, residues = [], set()
                for j in range(dy+1):
                    coeffs = [(-1)**k*comb(j*b, k) % p for k in range(length)]
                    for i in range(dx+1):
                        rows.append([0]*i+coeffs[:length-i])
                        residues.add((i+b*j) % length)
                assert rank(rows, p) == len(residues)
                counts["independent" if len(rows) == len(residues) else "dependent"] += 1
    print("polynomial rectangles", dict(counts))


def higher_starts(p, m, q, width, w, u, stats):
    block = m*w
    assert q > u*w and q % p and width <= block and u <= width
    for t in range(1, 13):
        top = t*m*q-1
        high, low = divmod(top % (block*u), block)
        if low > block-width:
            stats["skipped gap"] += 1
            continue
        starts = [j for j in range(u) if comb(high, j) % p]
        digit_count = 1
        value = high
        while value:
            digit_count *= 1+value % p
            value //= p
        assert len(starts) == digit_count
        rows = []
        for j in starts:
            offset = j*block % width
            start = j*block-offset
            row = [exact(top+1, start+c) % p for c in range(width)]
            assert row[offset] and not any(row[:offset])
            rows.append(row)
        assert rank(rows, p) == len(starts)
        stats["triangular"] += 1
        stats["starts"] += len(starts)


def differences(p, m, q, width, stats):
    assert p > width and q >= width and q % p != 0
    for t in range(1, 13):
        top = t*m*q-1
        length = min(width-1, t*q % p)
        rows = []
        for j in range(1, length+1):
            offset = j*m % width
            start = j*m-offset
            row = [exact(top+1, start+c) % p for c in range(width)]
            diff = [(v-u) % p for u, v in zip(row, row[1:])]
            assert offset and diff[offset-1] == (-1)**j*comb(t*q, j) % p
            assert sum(v != 0 for v in diff) == 1
            rows.append(diff)
        assert rank(rows, p) == length
        stats["difference"] += 1
        stats["jumps"] += length


def cuts():
    stats = Counter()
    for p, m, q, width, w, u in ((3, 3, 31, 4, 9, 3), (3, 9, 31, 8, 9, 3),
                                 (3, 3, 83, 16, 9, 9), (5, 5, 127, 8, 25, 5),
                                 (7, 7, 53, 8, 7, 7)):
        higher_starts(p, m, q, width, w, u, stats)
    for p in (11, 13, 17, 29, 47):
        differences(p, p, 19, 8, stats)
    differences(11, 121, 19, 8, stats)
    print("binary minors", dict(stats))


def target():
    # Exponents only. There is no need to materialize the row length.
    assert D == 166096418
    width, gap, top, wanted = 8192, 10240, 32768, 2048
    assert gap+2*width <= top
    assert 30**4 < 2**28 and 31**4 < 2*30**4
    high_fail = Q(1, 1 << (width-wanted))+Q(1, 1 << (top-wanted))
    low_fail = 2*(Q(1, 1 << (gap-width))+Q(1, 1 << (3*width//8-wanted)))
    binary = SUPPLY*max(low_fail, high_fail)
    multiplier = 1 << top
    smallest_period = 1 << (top//2)
    rational = 4*SUPPLY*(Q(1 << 30720, multiplier)+Q(1, smallest_period))
    degree = 1 << 15000
    max_digits = top//28
    algebraic = SUPPLY*(Q(4*degree**2, multiplier)
                        + Q(2*degree*(1+max_digits), smallest_period))
    assert binary < Q(1, 1 << 1000)
    assert rational < Q(1, 1 << 2022)
    assert algebraic < Q(1, 1 << 1349)
    print("binary, rational and polynomial union bounds below 2^(-1000,-2022,-1349)")


if __name__ == "__main__":
    rational_checks()
    algebraic_checks()
    cuts()
    target()
