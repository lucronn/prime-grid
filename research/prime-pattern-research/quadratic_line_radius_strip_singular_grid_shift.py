"""Short-stride discovery bounds, finite differences and accepted coefficient cuts."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import ceil, factorial, gcd

from flint import fmpz

from quadratic_line_radius_strip_kernel import binary_rank
from quadratic_line_radius_strip_primitive_hecke import euler_product
from quadratic_line_radius_strip_riesel import half_ladder, trace_ladder
from quadratic_line_radius_strip_singular_cube_cross import crt
from quadratic_line_radius_strip_singular_cube_grid import WIDTHS, descend, divide_once, upper_root
from quadratic_line_radius_strip_singular_hecke import divisor_mark
from quadratic_line_radius_strip_singular_homogeneous_margin import (
    A, EPS, GRID, HIGH, L, LOG_HI, LOG_LO, SQUARE, TAIL, V_HI, V_LO, Y, down,
)
from quadratic_line_radius_strip_singular_riesel_window import gap
from quadratic_line_radius_strip_ternary_line import log_interval, median


K, STAGES = 20, 8
BRIEF = 166_097_023
M_MIN, M_MAX = A+1+48_284_613, A+2+48_574_161
W_MIN, W_MAX = L-M_MAX, L-M_MIN
WIDTH = WIDTHS[0]


def probability(low, extra, enlarge):
    empty, deviation, value = F(1), F(0), F(0)
    for n in WIDTHS[:STAGES]:
        mu = n*HIGH
        pair = HIGH**2*enlarge
        odd = n*low-n*(n-1)*(pair+EPS)
        var = mu/2**K+n*n*(pair*(1+F(1, Y))+HIGH**2-2*HIGH*low+EPS)
        sigma = upper_root(var)
        sd = min(F(1, 2), (1-empty)/2+deviation)
        value = (1-mu)*value+odd-sigma*sd
        empty *= 1-mu
        deviation += sigma
    return value-sum(WIDTHS[:STAGES])*extra


def prices(top, visits, low):
    p, z = top-A-1, A-2
    trials = [median(HIGH), median(low)]
    print("Median trials", trials)
    for linear in (F(0), F(1, 1000)):
        first = (2*p+z)*SQUARE+(4*p+2*z)*linear
        proof = 2*(2*p+z)*SQUARE+(8*p+3*z)*linear
        left = 290*86400-proof-F(visits, 1000)
        years = [(first*(t-1)+proof+75*86400+F(t, 1000))/(365*86400) for t in trials]
        print("Days, seconds total and per query, direct T4 years", float(proof/86400),
              int(left), int(left/23), *(float(x) for x in years))


def production():
    assert M_MAX+BRIEF+22+10_000 < L
    assert (L+1)*LOG_HI < 100_000_000*(3*LOG_LO+log_interval(9)[0])
    assert W_MIN > BRIEF and 2**(K+22) < Y**2
    assert M_MAX+K+22+300 < L
    print("Width interval", W_MIN, W_MAX)
    for top, width, earlier in ((L+22, W_MIN, 16), (L+1, BRIEF, 0)):
        stride = width-K-3
        assert (top+1)//2+30+K+22+300 < stride
        assert top*LOG_HI < 2**28 and top <= 3*A-2
        low = F(int(GRID/(V_HI*top*LOG_HI)), GRID)-EPS
        extra = F(ceil(GRID*62*TAIL/((width-120)*LOG_LO)), GRID)+F(1, 2**60)+2*EPS
        assert extra < F("2.57e-15")
        predecessor = 1/(V_LO*(L-120)*LOG_LO)+F(1, Y)+5*EPS
        debit = earlier*STAGES*predecessor
        base = probability(low, extra, 1)
        assert base-debit > F(".5119")
        loose = probability(low, extra, 1+F(2**(K+22)-1, 2**(K+3)))
        assert loose < 0
        visits = 22*WIDTH+1+earlier*23
        print("Height, unadjusted, debit, floor, enlarged", top, down(base),
              float(debit), down(base-debit), float(loose))
        print("Visits, bytes", visits, (width+stride+K*STAGES+7)//8)
        prices(top, visits, low)
    print("Maximum random bytes", (2*W_MAX-K-3+K*STAGES+7)//8)
    assert L-M_MAX-BRIEF-1 > 10_000

    # Small factors of the stride. Color only these primes.
    corr = F(1, 2*(25*F(".693"))**2)
    assert F(1_000_000, 25)*(1+corr)/(1-corr) < sum(F(11**j, factorial(j)) for j in range(25))
    assert BRIEF-K-3 > 64*1_000_000+200
    failure = F(11**64, factorial(64))+F(1, 2**200)
    assert failure < F(1, 10**21)
    bits = 2**19
    assert bits+65 < 1_125_000
    assert (bits+1)*54+200 < 58_761_300
    assert 2*54*(bits+1)+200 < BRIEF-1
    assert BRIEF-1-54-(L+23)//2-30 > 300
    assert bits+29+90 < 1_000_000
    assert HIGH > F(1, 2**23) and low > F("1.01")/2**23
    print("Stride failure, input rank exponent, degree exponent", float(failure),
          bits-23-126-2, bits-23-126-3)


def weighted_pairs():
    checked = truncated = 0
    for m, U, B in ((120, 64, 2), (24, 11, 5)):
        C = 48*m+31
        for i, j in combinations(range(16), 2):
            def first(x):
                return int(fmpz(C+m*(x+i*B)).is_prime())
            def second(x, b):
                return int(fmpz(C+m*(x+j*B+(j-i)*b)).is_prime())
            direct = [(u+i*b, b) for b in range(B) for u in range(U) if first(u+i*b)]
            weight = count = 0
            for x in range(U+i*(B-1)):
                if first(x):
                    allowed = [b for b in range(B) if 0 <= x-i*b < U]
                    if allowed:
                        assert allowed[-1]-allowed[0]+1 == len(allowed)
                    truncated += len(allowed) < B
                    weight += len(allowed)
                    count += sum(second(x, b) for b in allowed)
            assert weight == len(direct)
            assert count == sum(second(x, b) for x, b in direct)
            checked += 1
    print("Pair checks and truncated first-prime rows", checked, truncated)


@lru_cache(maxsize=4096)
def mark(label):
    return divisor_mark(label) if label > 0 else 0


def miniature(heights):
    stats = Counter()
    for d in heights:
        D = 2**d
        m = 15*D
        C0 = D*(2*pow(D, -1, 15) % 15)-1
        degree = ((384+64+16*3)*m+C0-7)//24
        E = euler_product(degree, (1, 2, 4))
        for s in (2, 3):
            step = 4*s*m
            M = step//24
            series = divide_once(E, M, degree).to_bytes((degree+8)//8, "little")

            def bit(address):
                return (series[address//8] >> (address % 8)) & 1 if address >= 0 else 0

            for shift, u, a in product((48, 384), range(64), range(4)):
                origin = shift*m+C0+m*(u+a*s)
                seq = [origin+j*step for j in range(5)]
                assert seq[-1] < D**3//4 and origin % 24 == 7
                marks = [mark(label) for label in seq]
                history = sum(mark(h) for h in range(origin-step, 0, -step)) % 2
                stats["rows"] += 1
                stats["odd history"] += history
                for label, flag in zip(seq, marks):
                    prime = int(fmpz(label).is_prime())
                    assert prime <= flag
                    k = (label+1)//D
                    assert (not half_ladder(d, k, label) and gap(d, k)) == bool(prime)
                    assert (not trace_ladder(d, k, label) and gap(d, k)) == bool(prime)
                    stats["primes"] += prime
                    stats["extras"] += flag-prime
                base = (origin-7)//24
                for n in range(1, 5):
                    end = base+(n-1)*M
                    actual = bit(end)
                    expected = sum(marks[:n]) % 2
                    assert actual == history ^ expected
                    assert actual ^ bit(end-n*M) == expected
                    stats["prefixes"] += 1
                    if u+4*s < 64:
                        assert actual ^ bit(end+M) == marks[n]
                        shifted = bit(end+M) ^ bit(end-(n-1)*M)
                        assert shifted ^ expected == marks[0] ^ marks[n]
                        assert gcd(origin, step) == gcd(origin+step, step)
                        stats["translated"] += 1
                        stats["omitted outgoing"] += marks[0]
                for n in (1, 2, 4):
                    def prefix(t):
                        return bit(base+(t-1)*M) ^ bit(base-M)
                    if prefix(n):
                        assert marks[descend(n, prefix)]
                        stats["finite picks"] += 1
    assert stats["odd history"] and stats["omitted outgoing"]
    print("Toy heights", heights, dict(stats))


def shifted_minors():
    from quadratic_line_radius_strip_singular_cube_accepted import toy_mark

    size = 2**22
    J = size**2
    primes = (5, 7, 11)
    moduli = [p*p for p in primes]
    period = 385**2
    counts = Counter()
    for d, ratio, n in product((29, 31), (8, 13), (2, 4)):
        D = 2**d
        m = 3*D
        X = 3*m*J//4
        C = X+D*(2*pow(D, -1, 3) % 3)-1
        R, a = 4, 1
        s = ratio*J//256
        S, step = m*s, R*s
        assert gcd(s, period) == 1 and J//8 <= step < J//4
        base = C+a*S
        assert base+m*J+n*R*S < D**3//4
        cut = size*D//8
        chosen = []

        def label(row, col):
            return base+m*(row+size*col)

        def find(flag):
            lows, highs = [], []
            for j, (p, q, eta) in enumerate(zip(primes, moduli, (2, 3, 2))):
                assert pow(eta, (p-1)//2, p) == p-1
                if j == 0:
                    low, other, origin = 0, 0, base
                else:
                    low = (flag >> (j-1)) & 1
                    other, origin = 1-low, base+n*R*S
                lows.append(low)
                highs.append((p*eta-origin-m*other)*pow(m*size, -1, q) % q)
            for row, col in product(range(crt(lows, moduli), size, period),
                                    range(crt(highs, moduli), size//2, period)):
                if not fmpz(label(row, col)+n*R*S).is_prime():
                    continue
                if all(gcd(label(row, c), S) == gcd(label(r, col), S) == 1 for r, c in chosen):
                    return row, col
            raise AssertionError((d, ratio, n, flag))

        for flag in range(4):
            chosen.append(find(flag))
        packets = {}
        for i, (row, _) in enumerate(chosen):
            for j, (_, col) in enumerate(chosen):
                first = label(row, col)
                last = first+n*R*S
                assert gcd(first, S) == gcd(first+R*S, S) == 1
                assert first % 25 == 10 and not toy_mark(first)
                assert toy_mark(last) == fmpz(last).is_prime() == (i == j)
                assert all(last % q == p*eta for k, (p, q, eta) in
                           enumerate(((7, 49, 3), (11, 121, 2))) if (i ^ j) >> k & 1)
                answers = []
                for end in (last-R*S, last):
                    raw = sum(toy_mark(x) for x in range(end, 0, -R*S)) % 2
                    finite = sum(toy_mark(end-h*R*S) for h in range(n)) % 2
                    answers.append((raw, finite, (end-7)//24))
                for kind in (0, 1):
                    assert answers[0][kind] ^ answers[1][kind] == (i == j)
                packets[i, j] = answers
                counts["accepted"] += 1
        for kind in (0, 1):
            def rank(which, subset):
                return binary_rank([sum(packets[i, j][which][kind] << k for k, j in enumerate(subset))
                                    for i in subset])
            assert rank(0, range(4))+rank(1, range(4)) >= 4
            classes = {}
            for i in range(4):
                tag = tuple(entry[2]//cut for entry in packets[i, 0])
                classes.setdefault(tag, []).append(i)
            assert len(classes) <= 3
            keep = max(classes.values(), key=len)
            for i, j, which in product(keep, keep, (0, 1)):
                address = packets[i, j][which][2]
                assert address == packets[i, i][which][2] % cut+cut*(packets[j, j][which][2]//cut)
                counts["degree checks"] += 1
            assert rank(0, keep)+rank(1, keep) >= len(keep)
            counts["minors"] += 1
            counts["retained"] += len(keep)
    print("Accepted shifts", dict(counts))


if __name__ == "__main__":
    production()
    weighted_pairs()
    miniature((9, 10))
    miniature((11, 12))
    shifted_minors()
