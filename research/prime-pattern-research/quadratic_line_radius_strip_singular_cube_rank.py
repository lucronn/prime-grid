"""Rank-two geometric cube, exact wheel selection and binary Euler deletions."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, compress, product
from math import comb, isqrt
from operator import xor

from quadratic_line_radius_strip_primitive_hecke import euler_product
from quadratic_line_radius_strip_riesel import half_ladder, trace_ladder
from quadratic_line_radius_strip_singular_riesel_window import gap
from quadratic_line_radius_strip_ternary_line import SQUARE, log_interval, median, pairs, trial
from theta_decode import Field, powers


N, ORDER = 2**23, 2**24+1
L, U, A = 332_192_807, 332_192_831, 158_000_001
START, STRIDE = 166_098_000, 166_097_000
GRID, EPS = 2**72, F(1, 2**120)
LOG_LO, LOG_HI = log_interval(3)


def wheel():
    limit = 5_100_000
    bits = bytearray([1])*(limit//2)
    bits[0] = 0
    for p in range(3, isqrt(limit)+1, 2):
        if bits[p//2]:
            start = p*p//2
            bits[start::p] = bytes((len(bits)-start+p-1)//p)
    low = high = GRID//2
    target = GRID*N//(U*LOG_HI)
    cap = 0
    dyadic_interval = None
    for count, p in enumerate(compress(range(1, limit, 2), bits), 1):
        previous = high
        if p > 2**22 and dyadic_interval is None:
            dyadic_interval = (F(low, GRID), F(high, GRID))
        low = low*(p-1)//p
        high -= high//p
        if p >= 5:
            cap += p.bit_length()
        if high <= target:
            assert previous > target and p > 2**22
            print("Y, primes from five, bit cap, V numerators, previous and target",
                  p, count-1, cap, low, high, previous, target)
            return p, cap, dyadic_interval, (F(low, GRID), F(high, GRID))
    raise AssertionError("Wheel cutoff outside the declared interval")


def down(value):
    return int(value*10**15)/10**15


def floors(y, interval):
    lo, hi = interval
    low = 1/(hi*U*LOG_HI)
    high = 1/(lo*L*LOG_LO)
    mean_error = max(abs(1-N*low), abs(1-N*high))
    diagonal = N*low**2/2
    raw = F(1, 2)+diagonal-mean_error**2/2
    tail = F(4, 22*y)
    false = high*L/(L-120)*(tail+F(1, y*y-1))+F(1, 2**60)+2*EPS
    debit = N*false+N*N*EPS
    gap_loss = (N*high)**2*(1+F(1, y))*tail/4 if y < N else F(0)
    worst = comb(N, 2)*high**2/y if y < N else F(0)
    print("Cutoff, mean range, diagonal, mean cost, false/rounding debit, gap cap",
          y, float(N*low), float(N*high), float(diagonal),
          float(mean_error**2/2), float(debit), float(gap_loss))
    print("Floors, averaged and worst gap", down(raw-debit-gap_loss), down(raw-debit-worst))
    return raw-debit-gap_loss, raw-debit-worst


def budget():
    y, bits, small, chosen = wheel()
    assert 2**22 < y < N and ORDER == 97*257*673
    assert all(trial(p) and p < y for p in (97, 257, 673))
    mod_cap = A+2+bits
    assert mod_cap+23+START+300+2 < L
    assert mod_cap+STRIDE+48+23+300+2 < L
    assert STRIDE+23+25+300 < START
    assert (U+1)//2+30+300 < STRIDE
    assert (U+1)//2+30+60+300 < START
    assert L*LOG_LO > 99_999_999*(3*LOG_HI+log_interval(9)[1])
    assert U*LOG_HI < 2**28 and 3*A-2 >= U
    print("Modulus cap, fixed quaternary sections, common random bytes",
          mod_cap, (A-3)//2, (START+STRIDE)//8)
    assert floors(2**22, small)[0] < F(1, 2)
    net, worst = floors(y, chosen)
    assert net > F(".500000005") and worst < F(1, 2)
    old = (F(".03240017066179"), F(".03240017180909"))
    assert floors(2**25, old)[0] < F(1, 2)
    prefix, tail = U-A-1, A-2
    squares = 2*prefix+tail
    linear = 8*prefix+3*tail
    trials = (median(1/(chosen[0]*L*LOG_LO)+EPS),
              median(1/(chosen[1]*U*LOG_HI)-EPS))
    print("Uniform position, direct median counts", trials)
    print("Squares each and total linear operations", squares, linear)
    for price in (F(0), F(1, 1000)):
        proof = 2*squares*SQUARE+price*linear
        first = squares*SQUARE+(4*prefix+2*tail)*price
        for count in sorted(set(trials)):
            years = ((count-1)*first+proof+75*86400+F(count, 1000))/(365*86400)
            print("Direct median count, modeled T4-years", count, float(years))
        for probes, visits in ((1, N), (45, 17*N), (45, 22*N+1)):
            total = 290*86400-proof-F(visits, 1000)
            print("Proof days, probes, visits, free total, equal seconds each",
                  float(proof/86400), probes, visits, int(total), int(total/probes))


def recover(t, query):
    for pivot in reversed(range(t)):
        if query((pivot,)):
            result = 1 << pivot
            for j in range(t):
                if j != pivot and query((pivot, j)):
                    result |= 1 << j
            return result
    return 0


def suffix_recover(t, query):
    for pivot in reversed(range(t)):
        if not query(0, pivot):
            continue
        address = 0
        for bit in reversed(range(pivot+1, t)):
            threshold = address+(1 << bit)
            if query(threshold, pivot):
                address = threshold
        address += 1 << pivot
        for bit in reversed(range(pivot)):
            threshold = address+(1 << bit)
            if query(threshold, None):
                address = threshold
        return address
    return 0


def decoding_checks():
    checks = worst = 0
    for t in range(1, 7):
        max_visits = 0
        for k in (1, 2):
            for support in combinations(range(2**t), k):
                calls = []

                def query(indices):
                    mask = sum(1 << i for i in indices)
                    calls.append(mask)
                    return sum((x & mask) == mask for x in support) % 2

                assert recover(t, query) in support
                assert len(calls) <= 2*t-1
                worst = max(worst, len(calls))
                lengths = []

                def suffix(start, pivot):
                    if pivot is None:
                        lengths.append(2**t-start)
                        return sum(x >= start for x in support) % 2
                    assert start % (2 << pivot) == 0
                    lengths.append((2**t-start)//2)
                    return sum((x >> pivot) & 1 for x in support if x >= start) % 2

                assert suffix_recover(t, suffix) == max(support)
                assert len(lengths) <= 2*t-1
                max_visits = max(max_visits, sum(lengths))
                checks += 1
        assert max_visits == (t-1)*2**t+1
    print("Singleton/pair checks, greatest query count", checks, worst)


def deleted_coefficient(degree, removed):
    if degree < 0:
        return 0
    bits = 1
    mask = (1 << (degree+1))-1
    for i in range(1, degree+1):
        for _ in range(7-removed.count(i)):
            bits = (bits ^ (bits << i)) & mask
    return (bits >> degree) & 1


def literal():
    checks = wrong = repeated = 0
    suffixes = merged = 0
    for t, step in product((3, 4, 5), (1, 2, 3, 6, 9)):
        n = 2**t
        for first in sorted({0, step//2, step-1}):
            top = first+(n-1)*step
            series = euler_product(top, (1, 2, 4))
            for k in (1, 2):
                for indices in combinations(range(t), k):
                    pattern = sum(1 << i for i in indices)
                    expected = sum((series >> (top-j*step)) & 1 for j in range(n)
                                   if j & pattern == pattern) % 2
                    degree = top-pattern*step
                    removed = [step << i for i in indices]
                    assert deleted_coefficient(degree, [step, *removed]) == expected
                    wrong += deleted_coefficient(degree, removed) != expected
                    repeated += 0 in indices
                    checks += 1
            for start in range(n):
                degree = top-start*step
                expected = sum((series >> (top-j*step)) & 1 for j in range(start, n)) % 2
                assert deleted_coefficient(degree, [step]) == expected
                suffixes += 1
                for pivot in range(t):
                    if start % (2 << pivot):
                        break
                    target = degree-(step << pivot)
                    expected = sum((series >> (top-j*step)) & 1 for j in range(start, n)
                                   if (j >> pivot) & 1) % 2
                    assert deleted_coefficient(target, [step, step << pivot]) == expected
                    suffixes += 1
                    if pivot == 0:
                        assert deleted_coefficient(target, [2*step]) == expected
                        merged += 1
    print("Literal masks, double deletion at M, wrong without common deletion",
          checks, repeated, wrong)
    print("Literal suffixes, double deletions merged", suffixes, merged)
    assert wrong and repeated


def miniature(heights):
    f = Field(8)
    alpha = f.generator(17)
    tags = powers(f, alpha, 17)
    stats = Counter()
    for a, t in product(heights, (3, 4)):
        D, n = 2**a, 2**t
        m, R = 15*D, 17
        C = 8*m+D*(2*pow(D, -1, 15) % 15)-1
        h = (C-7)//m
        start = -h % n
        for u, b in product(range(2), (1, 2)):
            s = 1+n*R*b
            first = C+m*(start+n*u)
            assert first < m*s
            polynomial = {0: 1}
            for i in range(t):
                step = s << i
                polynomial.update({j+step: f.mul(value, tags[1 << i])
                                   for j, value in polynomial.items()})
            flags = []
            word = geometric = 0
            for i in range(n):
                N_i = first+i*m*s
                assert N_i < D**3//4 and N_i % 5 == 1 and N_i % 24 == 7
                address = (N_i-7)//m
                high = (h+start)//n+u+i*R*b
                assert divmod(address, n) == (high, i)
                stats["shifted carries"] += (address+1)//n != high
                flag = pairs(N_i) % 2
                prime = trial(N_i)
                k = (N_i+1)//D
                assert (not half_ladder(a, k, N_i) and gap(a, k)) == prime
                assert (not trace_ladder(a, k, N_i) and gap(a, k)) == prime
                assert not prime or flag
                assert polynomial[(n-1-i)*s] == tags[n-1-i]
                geometric = f.mul(geometric, alpha) ^ flag
                if flag:
                    word ^= tags[n-1-i]
                    flags.append(n-1-i)
                stats["positions"] += 1
                stats["primes"] += prime
                stats["extras"] += flag and not prime
            assert word == geometric == reduce(xor, (tags[j] for j in flags), 0)
            if 1 <= len(flags) <= 2:
                def query(indices):
                    mask = sum(1 << i for i in indices)
                    return sum((j & mask) == mask for j in flags) % 2

                assert recover(t, query) in flags
                stats["decoded"] += 1
            stats["rows"] += 1
    assert stats["shifted carries"] == stats["rows"]
    print("Heights and miniature checks", heights, dict(stats))


if __name__ == "__main__":
    budget()
    decoding_checks()
    literal()
    miniature((11, 12))
    miniature((13, 14))
