"""A fixed-stride rectangle with every crossed input passing the common gcd."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import factorial, gcd, isqrt, prod

from flint import fmpz

from quadratic_line_radius_strip_singular_cube_cross import crt
from quadratic_line_radius_strip_singular_cube_grid import HIGH, EPS, FALSE, rates
from quadratic_line_radius_strip_singular_hecke import divisor_mark
from structure import primes_through


SMALL_PRIMES = tuple(primes_through(256))


@lru_cache(maxsize=4096)
def toy_mark(label):
    """At a prime of valuation one, the remaining divisor count must be odd."""
    for p in SMALL_PRIMES:
        if label % p == 0:
            rest = label//p
            if rest % p:
                return int(isqrt(rest)**2 == rest)
    return divisor_mark(label)


def production():
    n, Y = 8192, 2**25
    _, low = rates(24)
    singleton = low-(n-1)*(HIGH**2+EPS)-n*FALSE
    loss = 2*(1-singleton/HIGH)
    correction = F(1, 2*(25*F(".693"))**2)
    ratio = F(512, 25)*(1+correction)/(1-correction)
    mean = F("3.1")
    assert ratio < sum(mean**j/factorial(j) for j in range(10))
    tail = mean**13/factorial(13)+F(1, 2**200)
    assert loss+tail < F(".005")
    print("First-only lower, stride debits, stride floor",
          float(singleton), float(loss), float(tail), int((1-loss-tail)*10**12)/10**12)
    for primes, blocks, degree in ((3_190_000, 389, False), (2_250_000, 274, True)):
        assert blocks*n+12 <= primes < (blocks+1)*n+12
        assert primes < 2**22 and 332_192_854//25 > blocks
        assert blocks < 512
        ratio = F(blocks, Y)
        conflicts = 2*n*blocks*ratio**3/(6*(1-ratio))
        large = F(2**(blocks+29+1), 2**512)
        assert large < F(1, 2**90)
        kept = HIGH/2*(1-F(1, 2**90))-conflicts-large
        assert kept > F(1, 2**24)
        exponent = blocks-10-24-24-int(degree)
        raw_cap = (primes-12)//(2*n)
        print("Degree, blocks, square blocks, conflicts, kept, exponent",
              degree, blocks, raw_cap, float(conflicts), float(kept), exponent)
        assert exponent > 210


def syndrome():
    cases = 0
    for s in range(1, 9):
        codes = []
        for v in range(1 << s):
            tag = 0
            for bit in range(s):
                if v >> bit & 1:
                    tag ^= bit
            if not tag and v.bit_count() % 2 == 0:
                codes.append(v)
        assert len(codes)*2**(1+(s-1).bit_length()) >= 2**s
        for a, b in combinations(codes, 2):
            assert (a ^ b).bit_count() >= 4
            cases += 1
    print("Distinct codeword pairs", cases)


def color_control():
    p = 7
    valid = 0
    for low in range(p):
        for high in range(p):
            if low == high:
                continue
            hits = sum((mask >> low & 1) and not (mask >> high & 1) for mask in range(1 << p))
            assert hits == 2**(p-2)
            valid += 1
    print("Color pairs", valid)


def minor(d, stride, R, a, stats):
    D, K = 2**d, 2**25
    m = 3*D
    X = 2**52*m
    C = X+D*(2*pow(D, -1, 3) % 3)-1
    S = m*stride
    primes = (5, 7, 11, 13, 17, 19)
    M = prod(primes)
    assert C+m*K*K < S and (a+R+1)*S < D**3//4

    def labels(row, col):
        start = C+m*(row+K*col)+a*S
        return start, start+R*S

    def accepted(row, col):
        return gcd(labels(row, col)[0], S) == 1

    def compatible(row, col):
        for old_row, old_col in chosen:
            for x, y in ((row, old_col), (old_row, col)):
                if not accepted(x, y):
                    stats["bad gcd"] += 1
                    return False
                if any(map(toy_mark, labels(x, y))):
                    stats["bad mark"] += 1
                    return False
        return True

    def candidates(flag):
        lows, highs = [], []
        for j, p in enumerate(primes):
            which = j % 2
            start = C+(a+which*R)*S
            # Make both orientations avoid forcing a divisor on the desired first slot.
            difference = next(t for t in range(1, p) if all(
                (sign*t-which*R*stride) % p for sign in (-1, 1)))
            x, y = (0, difference) if flag >> (j//2) & 1 else (difference, 0)
            lows.append(x)
            highs.append(-(start+y*m)*pow(K*m, -1, p) % p)
        for row, col in product(range(crt(lows, primes), K, M), range(crt(highs, primes), K, M)):
            first, second = labels(row, col)
            if fmpz(first).is_prime() and not toy_mark(second):
                assert accepted(row, col)
                yield row, col

    chosen = []
    for flag in range(8):
        match = next(((r, c) for r, c in candidates(flag) if compatible(r, c)), None)
        assert match is not None, (d, stride, R, a, flag)
        chosen.append(match)

    cut = K*D//8
    for i, (row, _) in enumerate(chosen):
        for j, (_, col) in enumerate(chosen):
            seq = labels(row, col)
            assert accepted(row, col)
            for k, p in enumerate(primes):
                if (i ^ j) >> (k//2) & 1:
                    assert seq[k % 2] % p == 0
                    stats["forced"] += 1
            assert [toy_mark(x) for x in seq] == [int(i == j), 0]
            assert [int(fmpz(x).is_prime()) for x in seq] == [int(i == j), 0]
            stats["cells"] += 1
    for t in range(2):
        top = (C+(a+t*R)*S-7)//24
        groups = [[i for i, (r, _) in enumerate(chosen) if (top % cut+r*(D//8))//cut == carry]
                  for carry in (0, 1)]
        keep = max(groups, key=len)
        assert len(keep) >= 4
        def degree(i, j):
            return (labels(chosen[i][0], chosen[j][1])[t]-7)//24
        for i, j in product(keep, repeat=2):
            assert degree(i, j) == degree(i, i) % cut+cut*(degree(j, j)//cut)
        stats["retained"] += len(keep)
    stats["minors"] += 1


if __name__ == "__main__":
    production()
    syndrome()
    color_control()
    for heights in ((35, 37), (39, 41)):
        counts = Counter()
        for d, stride, (R, a) in product(heights, (23**12, 23**11*29), ((1, 0), (2, 1))):
            minor(d, stride, R, a, counts)
        print("Heights", heights, dict(counts))
        assert counts["bad gcd"]
