"""Finite sieve and simulation certificates for nonlinear joint choices."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil, comb, gcd

import numpy as np
from flint import arb, ctx

from quadratic_line_cubes import INDEX_BITS


BITS = 12_999_872
OLD_BITS = 5_399_976
DEPTH = 23
ERROR = Q(1, 2000)


def sieve():
    width = min(22*1_895_195, INDEX_BITS-22*1_895_195)
    b, w = 6_500_000, 17_550_000
    assert BITS == 2*b-128
    # Use the banded additive large sieve after the first width/2 bits.
    assert 3+2*w-width+Q(6*w, b)+26 < -b
    assert 2*w < 2**26
    assert width % 2 == 0 and b < width//2
    # The logarithmic delay lower bound only needs the equality solution through 2.69.
    assert w*arb(2).log() > arb("2.69")*(b*arb(2).log()+2001)
    u = Q(269, 100)
    a = (u-1)/(u+1)
    logarithm = 2*sum(a**j/j for j in range(1, 10, 2))
    z = u-2
    delay = 1+logarithm+z**2/4-z**3/6+z**4/32
    assert delay > Q("2.0603")
    assert (1+Q(1, 2**59))/delay < Q(".48537")
    # Independent check using only one- and two-prime contributions above 2^b.
    s = b*arb(2).log()
    delta = arb(2)**-24
    assert (1/s+2/s**2)/40+arb(2)**-100 < delta
    assert 2*166_096_417*2**100 < 2**256 and b >= 256
    parts = 64
    step = (w-2*b)//parts
    start = b
    double = arb(0)
    for j in range(1, parts+1):
        end = b+j*step
        weight = (arb(end)/start).log()-delta
        partner = (arb(w-end)/b).log()-delta
        if w-end > b:
            assert weight > 0 and partner > 0
            double += weight*partner
        start = end
    lower = 1+(arb(w)/b).log()-delta+(double-arb(2)**-100)/2
    assert lower > arb("2.0603")
    print("Delay and two-prime lower bounds, cap",
          float(delay), lower.str(12), ((1+arb(2)**-59)/lower).str(12))


def short_frames():
    # Complete reduced fractions at denominators 3, 5, 7 and 15.
    frequencies = [Q(i, q) for q in (3, 5, 7, 15) for i in range(1, q) if gcd(i, q) == 1]
    failure = checked = 0
    for step in (1, 2, 8, 16, 3, 5, 7):
        points = sorted(step*x % 1 for x in frequencies)
        gap = min(y-x for x, y in zip(points, points[1:]+[points[0]+1]))
        for width in (64, 256, 512):
            phase = np.outer(np.arange(width), [float(t) for t in points])
            frame = np.exp(2j*np.pi*phase)
            norm = np.linalg.eigvalsh(frame.conj().T @ frame)[-1]/width
            if gcd(step, 105) == 1:
                assert gap >= Q(1, 15**2) and norm <= 1+15**2/width+1e-10
                checked += 1
            else:
                assert gap == 0
                failure += norm > 1+15**2/width+1e-10
    assert failure
    print("Short separated frames and nonunit failures", checked, failure)


def kernel_parameters(inverse_margin):
    # Use pi < 22/7 and a rational lower bound for sinc on |u| <= 1/m.
    def safe(m, k):
        scale = Q(m, inverse_margin)
        return scale*(Q(24*22, 23*7)/scale)**(2*k) <= ERROR*(2*k-1)

    choices = []
    for k in range(1, 25):
        lo, hi = 1, 2
        while not safe(hi, k):
            lo, hi = hi, 2*hi
        while hi-lo > 1:
            mid = (lo+hi)//2
            if safe(mid, k):
                hi = mid
            else:
                lo = mid
        assert not safe(lo, k) and safe(hi, k)
        choices.append((k*(hi-1), hi, k))
    return min(choices)


def chebyshev_step(m, k):
    # Coefficients of |1+z+...+z^(m-1)|^(2k), divided by the constant term.
    row = np.ones(1)
    for _ in range(2*k):
        row = np.convolve(row, np.ones(m)/m)
    degree = k*(m-1)
    kernel = row[degree:]/row[degree]
    coefficients = np.zeros(degree+1)
    coefficients[0] = .5
    for j in range(1, degree+1, 2):
        coefficients[j] = 2*(-1)**(j//2)*kernel[j]/(np.pi*j)
    return coefficients


def polynomial_controls():
    stats = Counter()
    theta = (np.arange(8192)+.5)*(2*np.pi/8192)
    x = np.cos(theta)
    for m, k in ((2, 1), (3, 2), (5, 3), (8, 4), (12, 5)):
        phase = np.arange(len(x))*2*np.pi/len(x)
        kernel = abs(sum(np.exp(1j*j*phase) for j in range(m))/m)**(2*k)
        kernel = kernel/kernel.sum()
        literal = np.fft.ifft(np.fft.fft(kernel)*np.fft.fft(x > 0)).real
        coeff = chebyshev_step(m, k)
        values = np.polynomial.chebyshev.chebval(x, coeff)
        assert abs(literal-values).max() < 5e-6
        assert values.min() >= -1e-12 and values.max() <= 1+1e-12
        assert abs(values-values[::-1]).max() < 1e-10
        assert abs(values+np.roll(values, len(values)//2)-1).max() < 1e-10
        stats["points"] += len(x)
        outside = np.polynomial.chebyshev.chebval(3., coeff)
        stats["outside range"] += not 0 <= outside <= 1
    rng = np.random.default_rng(20261218)
    for r, m, k in product((1, 2, 3), (2, 3, 5), (1, 2)):
        score = rng.integers(-3, 4, (24, r)) @ rng.integers(-3, 4, (r, 24))/(9*r)
        approx = np.polynomial.chebyshev.chebval(score, chebyshev_step(m, k))
        assert np.linalg.matrix_rank(approx, tol=1e-9) <= comb(r+k*(m-1), r)
        stats["rank checks"] += 1
    for gap in (10, 100):
        degree, m, k = kernel_parameters(gap)
        tests = np.linspace(1/gap, 1, 1025)
        values = np.polynomial.chebyshev.chebval(tests, chebyshev_step(m, k))
        assert 1-values.min() < float(ERROR)
        stats["margin checks"] += len(tests)
    assert stats["outside range"]
    print("Kernel controls", dict(stats))


def growth_dimension(words, width):
    for d in range(width, -1, -1):
        for subset in combinations(range(width), d):
            mask = sum(1 << bit for bit in subset)
            if len({w & mask for w in words}) == 1 << d:
                return d


def edge_controls():
    count = tight = weighted = 0
    for mask in range(1, 256):
        words = [i for i in range(8) if mask >> i & 1]
        d = growth_dimension(words, 3)
        edges = [(x, y) for x, y in combinations(words, 2) if (x ^ y).bit_count() == 1]
        assert len(edges) <= d*len(words)
        assert len(words) <= sum(comb(3, j) for j in range(d+1))
        count += 1
        tight += len(words) == sum(comb(3, j) for j in range(d+1))
        for repeated in range(8):
            weights = {w: 1+(w & repeated).bit_count() for w in words}
            mass = sum(min(weights[x], weights[y]) for x, y in edges)
            assert mass <= d*sum(weights.values())
            weighted += 1
    print("Growth, tight instances, weighted edges", count, tight, weighted)


def cover(rows, cols, table, tolerance):
    """Group rows by a maximal separated family for these columns."""
    groups = {}
    for x in rows:
        for y in groups:
            if sum(table[x, j] != table[y, j] for j in cols) <= tolerance*len(cols):
                groups[y].append(x)
                break
        else:
            groups[x] = [x]
    return groups


def adaptive_controls():
    rng = np.random.default_rng(20261218)
    stats = Counter()
    fraction = Q(1, 4)
    cells = np.arange(4)
    for key in range(16):
        flag = (key >> cells) & 1
        for _ in range(16):
            data = rng.integers(-1, 2, (3, 12, 3))
            columns = rng.integers(-1, 2, (3, 3, 8))
            scores = data @ columns
            tables = scores >= 0
            stats["ties"] += np.count_nonzero(scores == 0)
            for score in scores:
                rows = np.unique(score >= 0, axis=0)
                assert len(rows) <= sum(comb(8, i) for i in range(4))
            direct = 2*tables[0]+np.where(tables[0], tables[2], tables[1])
            predicted = np.empty_like(direct)
            visits = np.zeros_like(direct)
            for left, group in cover(range(12), range(8), tables[0], fraction).items():
                for response in (0, 1):
                    cut = [j for j in range(8) if tables[0, left, j] == response]
                    if not cut:
                        continue
                    second = tables[1+response]
                    for rep, part in cover(group, cut, second, fraction).items():
                        for x, j in product(part, cut):
                            predicted[x, j] = 2*response+second[rep, j]
                            visits[x, j] += 1
                    for rep, part in cover(group, range(8), second, fraction).items():
                        for x in part:
                            wrong = sum(second[x, j] != second[rep, j] for j in cut)
                            stats["invalid fixed cover"] += wrong > fraction*len(cut)
            assert np.all(visits == 1)
            mistakes = np.count_nonzero(predicted != direct)
            assert mistakes <= 2*fraction*direct.size
            shifted = (np.arange(12)[:, None] ^ np.arange(8)[None, :]) % 4
            difference = np.sum(flag[direct ^ shifted])-np.sum(flag[predicted ^ shifted])
            assert abs(difference) <= mistakes
            stats["paths"] += direct.size
            stats["mistakes"] += mistakes
    assert stats["invalid fixed cover"] and stats["ties"]
    print("Adaptive simulations", dict(stats))


def packing(d, error=ERROR):
    return ((arb(d)+1).log()+1+d*(1+(arb(2*error.denominator)/error.numerator).log()))/arb(2).log()


def shared(d, tests, budget, error):
    # If 2^budget+1 rows were separated, this sample would distinguish them.
    n = ceil((2*(budget+1)*Q(694, 1000)+1)/error)
    assert tests*n >= d
    return d*(1+(arb(tests*n)/d).log())/arb(2).log()


def largest(maximum, fits):
    lo, hi = 1, maximum+1
    assert fits(lo) and not fits(hi)
    while lo+1 < hi:
        mid = (lo+hi)//2
        if fits(mid):
            lo = mid
        else:
            hi = mid
    return lo


def prices():
    for budget in (OLD_BITS, BITS):
        one = budget//DEPTH-1
        maximum = largest(one, lambda d: packing(d) < one)
        print("Budget, bits per packing, threshold rank", budget, one, maximum)
        for tests in (2**DEPTH-1, comb(2**DEPTH, 2)):
            remaining = budget-DEPTH
            dim = largest(remaining, lambda d: shared(d, tests, remaining, Q(".0115")) < remaining)
            print("Shared tests, bits and dimensions", tests, remaining, dim)
        for inverse_margin in (10, 100, 1000, 10_000):
            degree, m, k = kernel_parameters(inverse_margin)
            count = int((2*inverse_margin**2*arb(2000).log()).ceil().unique_fmpz()) | 1
            def limit(deg):
                def fits(power):
                    r = arb(2)**power
                    width = r*(deg/r).log1p()+deg*(r/deg).log1p()
                    return width/arb(2).log() < one
                return largest(4096, fits)
            print("Inverse margin, kernel m k, degree, majority degree, covered log ranks",
                  inverse_margin, m, k, degree, count, limit(degree), limit(count))


if __name__ == "__main__":
    ctx.threads = 1
    with ctx.workprec(160):
        sieve()
        prices()
    short_frames()
    polynomial_controls()
    edge_controls()
    adaptive_controls()

