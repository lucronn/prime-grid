"""Character lift, adaptive full-width bit queries and shifted-wheel controls."""

from cmath import exp, pi
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, prod
from time import process_time_ns


POSITIONS = 9_834_280
HIGH = 221_461_835
LOW = 110_730_966
ROOT = 166_096_404


def fft(vector, roots):
    if len(vector) == 1:
        return vector
    even = fft(vector[::2], roots[::2])
    odd = fft(vector[1::2], roots[::2])
    shifted = [a*b for a, b in zip(roots, odd)]
    return [x+y for x, y in zip(even, shifted)]+[x-y for x, y in zip(even, shifted)]


def lift():
    checks = Counter()
    for t in range(1, 9):
        size = 1 << t
        roots = [exp(-2j*pi*k/size) for k in range(size)]
        for h in range(2, 9):
            step = 9 << h
            generator = 1+step
            length = 1 << max(t-h, 0)
            orbit = [0]
            while len(orbit) < size:
                orbit.append((generator*orbit[-1]+17) % size)
            assert sorted(orbit) == list(range(size))
            for freq in range(size):
                values = [roots[-((freq*x) % size)] for x in orbit]
                transform = fft(values, roots)
                support = [k for k, v in enumerate(transform) if abs(v) > 1e-7]
                allowed = (freq*orbit[length % size]) % size
                assert all(k*length % size == allowed for k in support)
                assert len(support) <= length
                assert sum(map(abs, transform)) <= size*length**.5+1e-6
                if freq in (1, size//2):
                    inverse = fft(transform, [r.conjugate() for r in roots])
                    assert max(abs(v/size-w) for v, w in zip(inverse, values)) < 1e-8
                    checks["inverse"] += 1
                if freq == 1 and t > h:
                    assert len(support) > 1
                    checks["failed linearization"] += 1
                checks["spectra"] += 1
    print("character tests", dict(checks))


def best_cost(length, marks):
    points = (0, *marks, length)
    return min(a+2*(length-b) for a, b in zip(points, points[1:]))


def gaps():
    total = 0
    for span in range(1, 15):
        for count in range(span):
            highest = max(best_cost(span, marks)
                          for marks in combinations(range(1, span), count))
            total += comb(span-1, count)
            assert highest <= span-F(span, 2**(count+1)-1)
    print("gap lists", total)


def shifted_wheels():
    primes = (5, 7, 11, 13)
    modulus = prod(primes)
    raw = [x for x in range(modulus) if all(x % p for p in primes)]
    wrong = 0
    for a, b in product(range(9), repeat=2):
        offsets = (0, a, b)
        good = sum(all((x+c) % p for c in offsets for p in primes) for x in raw)
        densities = []
        for prime in (False, True):
            rates = [F(len({c % p for c in offsets})-prime, p-prime) for p in primes]
            expected = F(good, len(raw) if prime else modulus)
            assert prod(1-x for x in rates) == expected
            sums = [sum(prod(g) for g in combinations(rates, j)) for j in range(5)]
            low = 1-sums[1]+sums[2]-sums[3]
            assert low <= expected <= low+sums[4] and expected <= low+sums[3]
            densities.append(expected)
        wrong += densities[0] != densities[1]
    assert wrong == 81
    print("shifted masks and wrong densities", wrong)


def plane_cells(shifts, t):
    # For each fixed translation, find threshold crossings of the lifted word.
    period = 1 << t
    half = period//2
    cuts = {0, period}
    for shift in shifts:
        initial = (1+9*shift) % period
        for j in range(1, 21):
            cut = (j*half-initial+8)//9
            if 0 < cut < period:
                cuts.add(cut)
    edges = sorted(cuts)
    assert len(edges)-1 <= 18*len(shifts)+1
    for a, b in zip(edges, edges[1:]):
        yield a, b, tuple(((1+9*(a+w)) % period)//half for w in shifts)


def chosen(bits, other):
    return min(range(len(bits)), key=lambda i: (bits[i]+other[i], i))


def adaptive():
    checks = Counter()
    for span in (53, 99):
        for shifts in ((0, 1, 1, 15), (0, 7, 19, 33)):
            cuts = sorted({0, span, *(span-j for j in shifts)})
            for lo, hi in zip(cuts, cuts[1:]):
                fixed = tuple((lo+j) % span-lo for j in shifts)
                cells = {}
                for t in range(1, 9):
                    row = {}
                    for a, b, vector in plane_cells(fixed, t):
                        for residue in range(a, b):
                            row[residue] = vector
                    cells[t] = row
                for x in range(lo, hi):
                    labels = [17+(9 << 4)*((x+j) % span) for j in shifts]
                    for t in range(1, 9):
                        direct = tuple((v >> (4+t-1)) & 1 for v in labels)
                        via = cells[t][x % (1 << t)]
                        assert direct == via
                        u = 1+sum((i+1)*v for i, v in enumerate(via)) % 8
                        other = tuple((v >> (4+u-1)) & 1 for v in labels)
                        second = cells[u][x % (1 << u)]
                        assert other == second and chosen(via, second) == chosen(direct, other)
                        checks["comparisons"] += 1
                        checks["earlier"] += u < t
                        scores = [a+b for a, b in zip(direct, other)]
                        checks["ties"] += scores.count(min(scores)) > 1
    assert checks["earlier"] and checks["ties"]
    print("adaptive labels", dict(checks))


def raw_counts():
    cases = 0
    for t, d, n, start in product(range(1, 7), (1, 5, 7, 35), (0, 1, 23, 92), (0, 7, 19)):
        period = 1 << t
        mask = [int((9*x+1) % period < period//2) for x in range(period)]
        actual = sum(mask[x % period] for x in range(start, start+n) if x % d == 0)
        mean = F(n*sum(mask), period*d)
        assert abs(actual-mean) <= period
        cases += 1
    print("CRT intervals", cases)


def margins():
    assert 18*POSITIONS+1 < 2**28 and 2+HIGH*F(7, 10) < 2**28
    assert POSITIONS**2*(10**6+1) < 2**67
    # The measured wheel has fewer than 2^21 primes.
    assert 2_063_689 < 2**21
    terms = sum(comb(2**21, i)*20**i for i in range(257))
    assert terms < 2**4800
    assert 47**256*2**250 < factorial(256)
    assert 11**20 < 2**70
    for planes in (1, 11, 12, 13):
        saving = F(HIGH-LOW, 2*(2**(planes+1)-1))
        worst = F(HIGH-LOW, 2)-saving
        # Both physical wrap and polynomial run factors are charged.
        common = 24+28*planes+33+67+4800+70+24
        prime = HIGH-1-ROOT-80-worst-common-28*planes
        raw = 2*saving-1-common
        print("planes, saving, prime/raw margins", planes, float(saving), float(prime), float(raw))
        assert (prime > 100) == (planes <= 12)
    assert HIGH-1-ROOT-80-F(HIGH-LOW, 2) < 0
    print("twelve planes bits, packed bytes, byte gathers", 12*POSITIONS,
          (12*POSITIONS+7)//8, 12*POSITIONS)


def extraction():
    # One synthetic byte per input. The candidate generator is not timed.
    data = bytes(range(256))*48
    checksum = 0
    start = process_time_ns()
    for shift in range(12):
        checksum += sum((x >> (shift % 8)) & 1 for x in data)
    elapsed = process_time_ns()-start
    assert checksum == 6*len(data)
    print("toy byte reads, cpu ns", 12*len(data), elapsed)


if __name__ == "__main__":
    lift()
    adaptive()
    raw_counts()
    shifted_wheels()
    gaps()
    margins()
    extraction()
