"""Dyadic matches, windowed second moments and projected arithmetic progressions."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import comb, log, prod

import numpy as np

from prime_norm_half_jump import first, positive, second
from prime_norm_half_quotient import ord2
from prime_norm_half_uniform import graph, phase, stationary


def f(u):
    return u*(3*u-1)//2


def g(t):
    return 8*t*t+3*t


def anchor(base, h, y, period):
    return (93+96*base)//3*(y+2**(h+3)*y*y) % period


def frequency(m, base, h, a, b):
    scale = 2**(m-h)
    w = 12*a*a+b*b
    c = phase(m, base, a, b)[1]
    return c*w*pow(3, -1, scale) % scale


def phase_checks():
    stats = Counter()
    modes = [(1, 1), (5, 1), (-3, 5), (-1, 3), (11, -1), (13, 9), (15, 15)]
    for m, h, base in product(range(6, 10), (2, 3), (3, -1)):
        size = 2**m
        period = size >> h
        words = [anchor(base, h, y, period) for y in range(period)]
        assert len(set(words)) == period
        for y, word in enumerate(words):
            target = base+2**h*word
            pairs = graph(m, target)
            for a, b in modes:
                freq = frequency(m, base, h, a, b)
                shift = (freq*y << h) % size
                expected = stationary(m, base, a, b)
                counts = Counter((a*x+b*t-shift) % size for x, t in enumerate(pairs))
                counts.subtract(expected)
                assert all(counts[j] == counts[j+size//2] for j in range(size//2))
                assert (9*freq**2-(93+96*base)*(12*a*a+b*b)) % period == 0
                stats["cyclotomic"] += 1
                # A putative linear rule in the raw anchor word, fitted at 0 and 1.
                stats["raw word errors"] += (freq*(y-word*pow(words[1], -1, period))) % period != 0
    assert stats["raw word errors"]
    print("phase", dict(stats))


def weighted_panel(depth, h, base, power, start_v, start_t):
    size = 2**depth
    period = size >> h
    length = 2**power
    weights = np.convolve(np.ones(length), np.ones(length))/length**2
    v = start_v+np.arange(len(weights))
    t = start_t+np.arange(len(weights))
    actual = np.zeros(size)
    for x, wx in zip(v, weights):
        for y, wy in zip(t, weights):
            actual[(first(-3*x)+second(y)) % size] += size*wx*wy
    words = [anchor(base, h, j, period) for j in range(period)]
    samples = actual[(base+2**h*np.array(words)) % size]
    assert abs(np.mean(samples)-1) < 1e-11
    grouped = np.zeros(period, dtype=complex)
    diagonal = 0
    stats = Counter()
    for m in range(power+1, depth+1):
        q = 2**m
        roots = np.exp(2j*np.pi*np.arange(q)/q)
        bins = defaultdict(Counter)
        for a in range(1, q, 2):
            va = weights @ roots[(3*a*v) % q]
            left = (-3*a+q//2) % q-q//2
            for b in range(a % 4, q, 4):
                vb = weights @ roots[(-b*t) % q]
                right = (b+q//2) % q-q//2
                freq = frequency(m, base, h, a, b)
                amplitude = sum(val*roots[j] for j, val in stationary(m, base, a, b).items())/q
                term = amplitude*va*vb
                grouped[freq << (depth-m)] += term
                diagonal += abs(term)**2
                distance = max(abs(left), abs(right))
                shell = max(0, (distance-1).bit_length()-(m-power))
                assert abs(va*vb) <= 2**(-2*shell)+1e-12
                form = 4*left**2+3*right**2
                bins[shell, freq][form] += 1
                stats["modes"] += 1
        for (shell, freq), counts in bins.items():
            bound = 7*2**(2*(m-power+shell))
            assert len({value % (q >> h) for value in counts}) == 1
            assert len(counts) <= 1+bound/(q >> h)
            stats["equal frequency pairs"] += sum(counts.values())**2
            stats["unequal forms"] += len(counts) > 1
    assert np.max(np.abs(samples-1-period*np.fft.ifft(grouped))) < 1e-10
    exact = np.mean((samples-1)**2)
    assert abs(np.vdot(grouped, grouped)-exact) < 1e-10
    stats["variance checks"] += 1
    stats["ungrouped errors"] += int(abs(diagonal-exact) > 1e-8)
    return stats


def windows():
    stats = Counter()
    for depth, h, power in ((6, 2, 4), (7, 3, 4), (8, 2, 5)):
        for base, v, t in ((3, 0, 0), (-1, -7, 9)):
            stats.update(weighted_panel(depth, h, base, power, v, t))
    assert stats["ungrouped errors"] and stats["unequal forms"]
    print("windows", dict(stats))


def projections():
    k, h, depth = 9, 4, 11
    size = 2**depth
    period = size >> h
    us = range(-2**(k-3), 2**(k-3))
    ts = range(-2**(k-4), 2**(k-4))
    left = [0]*period
    right = [0]*period
    pairs = Counter()
    clip = (2**(2*k)-31)//96
    for u, t in product(us, ts):
        value = f(u)+g(t)
        if value <= clip:
            pairs[value] += 1
        if value % 2**h != 1:
            continue
        word = (value-1)//2**h*pow(5, -1, period) % period
        assert not (left[word] >> (u-us.start)) & 1
        assert not (right[word] >> (t-ts.start)) & 1
        left[word] |= 1 << (u-us.start)
        right[word] |= 1 << (t-ts.start)
    norms = positive(96*clip+31)
    assert all(pairs[j] == norms[96*j+31] for j in range(clip+1))
    print("clipped positive counts", clip+1)
    for masks, width, other in ((left, len(us), len(ts)), (right, len(ts), len(us))):
        totals = Counter()
        for delta in (0, 1, 7):
            counts = [[(x & (y >> delta)).bit_count() for y in masks] for x in masks]
            expected = (width-delta)*other**2*period**2//size**2
            assert sum(map(sum, counts)) == expected
            for i, j in combinations(range(4), 2):
                hits = sum(counts[(a+b*i) % period][(a+b*j) % period]
                           for a, b in product(range(period), repeat=2))
                assert hits == expected
                totals[delta] += hits
        fixed = sum(x.bit_count() for x in masks)*period*6
        assert fixed > totals[0]
        assert totals[0] == (12288 if masks is left else 24576)
        print("overlaps", width, dict(totals), "frozen", fixed)


def coefficient_cost(order, a, c):
    leaves = order//2 if a < c else 0
    return (order-leaves-1)*c+leaves*a+order.bit_count()-1


def coefficients():
    stats = Counter()
    for a, c in ((1, 3), (3, 1)):
        for order in range(1, 2049):
            cost = coefficient_cost(order, a, c)
            for leaves in range(1+order//2):
                n = order-leaves
                term = (n-1)*c+leaves*a+(n-leaves).bit_count()+leaves.bit_count()-1
                assert term >= cost
                assert (term == cost) == (leaves == (order//2 if a < c else 0))
                if order <= 32:
                    multiplier = comb(2*n-2, n-1)//n*comb(n, leaves)
                    assert ord2(multiplier) == term-(n-1)*c-leaves*a
                stats["terms"] += 1
            stats["missing digit sum errors"] += order.bit_count() != 1
        for slope, unit in ((1, 1), (-7, 5), (3, -9)):
            series = [0, slope]
            for j in range(2, 65):
                value = sum(series[i]*series[j-i] for i in range(1, j))
                series.append((2**a if j == 2 else 0)+unit*2**c*value)
                assert ord2(series[j]) == coefficient_cost(j, a, c)
                stats["recurrence"] += 1
    print("coefficients", dict(stats))


def lift(goal, quadratic, linear, bits):
    y = 0
    for i in range(bits):
        if (quadratic*y*y+linear*y-goal) >> i & 1:
            y += 2**i
    assert (quadratic*y*y+linear*y-goal) % 2**bits == 0
    return y


def divided_checks():
    stats = Counter()
    branches = [(6, -1, 8, 3), (6, 5, 8, 3), (24, 9, 2, 1)]
    for (a, b, c, d), order, target in product(branches, (2, 3, 4, 8, 16), (1, 17, -3)):
        cost = coefficient_cost(order, ord2(a), ord2(c))
        shift = cost+1
        expected = order*shift+cost
        for nodes in (range(order+1), [j*j+2*j for j in range(order+1)]):
            den = [prod(i-j for j in nodes if j != i) for i in nodes]
            vandermonde = prod(j-i for i, j in combinations(nodes, 2))
            bits = expected+max(map(ord2, den))+1
            values = []
            for index in nodes:
                x = -11+index*3*2**shift
                values.append(lift(target-a*x*x-b*x, c, d, bits))
            total = sum(Fraction(y, q) for y, q in zip(values, den))
            assert ord2(total.numerator)-ord2(total.denominator) == expected
            numerator = sum(y*(vandermonde//q) for y, q in zip(values, den))
            assert numerator == total*vandermonde
            assert ord2(numerator) == expected+ord2(vandermonde)
            stats["divided"] += 1
            short = sum((y % 2**(bits-1))*(vandermonde//q) for y, q in zip(values, den))
            stats["one bit short errors"] += not short or ord2(short) != ord2(numerator)
    assert stats["one bit short errors"]
    print("determinants", dict(stats))


def affine_counterexamples():
    stats = Counter()
    for depth, x, t in product((8, 12, 16, 20), (-3, 0, 5), (-1, 2)):
        half = depth//2
        scale = 2**half
        width = 2**(half//2)
        seen = {}
        for i, j in product(range(width+1), repeat=2):
            tag = ((12*x-1)*i+(16*t+3)*j) % scale
            if tag in seen:
                a, b = seen[tag]
                dx, dt = scale*(i-a), scale*(j-b)
                break
            seen[tag] = i, j
        else:
            raise AssertionError("no collision in affine panel")
        assert dx and dt and max(abs(dx), abs(dt)) <= scale*width
        target = f(2*x)+g(t)
        for n in range(65):
            assert (f(2*(x+n*dx))+g(t+n*dt)-target) % 2**depth == 0
            stats["high step points"] += 1
    print("counterexamples", dict(stats))


def high_pairs():
    stats = Counter()
    for k, h, depth in ((6, 2, 9), (7, 4, 11), (8, 6, 13)):
        size = 2**k
        modulus = 2**depth
        for parity in (0, 1):
            x, t = np.ogrid[:size, :size]
            base = (f(2*x+parity)+g(t)) % modulus
            same_low = base % 2**h == 1
            for w in range(depth-k-2, k):
                precision = depth-w-2
                count = 2**(2*k-h-precision)
                for p, q in product((-3, -1, 1, 3), repeat=2):
                    dx, dt = p*2**w, q*2**w
                    moved = (f(2*(x+dx)+parity)+g(t+dt)) % modulus
                    both = same_low & (moved == base)
                    actual = np.count_nonzero(both)
                    assert actual in (0, count)
                    stats["full boxes"] += 1
                    if not actual:
                        continue
                    stats["L vs h", (precision > h)-(precision < h)] += 1
                    clipped = both & (x+dx >= 0) & (x+dx < size) & (t+dt >= 0) & (t+dt < size)
                    totals = np.bincount(base[clipped] >> h, minlength=2**(depth-h))
                    assert sum(totals) <= count
                    stats["fixed word deviations"] += int(max(totals) > np.mean(totals))
                    stats["independent errors"] += int(actual*2**(depth-w) != np.count_nonzero(same_low))
                    stats["mean panels"] += 1
    assert all(stats["L vs h", j] for j in (-1, 0, 1))
    assert stats["fixed word deviations"] and stats["independent errors"]
    print("paired", dict(stats))


def progression_intervals():
    k = 166096420
    depth = 250000000
    width = 35
    colors = 4*(2**22-1)
    start = 117000
    endpoint = start-1
    for order in range(2048, 1, -1):
        assert order*colors+1 < 2**width
        height = k+order.bit_length()+width*comb(order, 2)
        forward = coefficient_cost(order, 1, 3)
        reverse = coefficient_cost(order, 3, 1)
        least = max(height//order+1, forward+1, reverse+1)
        last = (depth-max(forward, reverse)-1)//order-width
        assert least <= endpoint+1 and least <= last
        endpoint = max(endpoint, last)
    assert endpoint >= depth//2-40
    # Only the upper endpoint for order two must move to larger depths.
    assert (depth-2)//2-width >= depth//2-40
    for depth in (250000000, 265000000):
        high = depth//2-40
        assert depth-high-2 <= k
        mass = 2*k-depth-17
        high_pair_failure = 4*k-2*depth-high+3+24-(mass-1)
        assert high_pair_failure+24 < -22567000
        print("AP depth", depth, "high pair failure", high_pair_failure,
              "covers above exponent", mass-1-(start+width+2))


def margins():
    k = 166096420
    h = 111817598
    for depth, location, carry in ((265000000, 0, 0), (250000000, 2000000, 6000000)):
        end = depth+carry
        assert end <= 110944625+k+368
        assert end*(k+1) < 2**56
        assert 1+log(7)+2*end*log(2) < 2**29
        bits = end-2*k+2*location
        failure = 244+1+2+23+carry+2*location+max(bits, 2*bits+h)
        mass = 2*k-17-end-2*location
        gap = 31700000 if depth == 265000000 else 1700000
        separation = 3*k+39-2*depth+gap+1
        assert failure < -1685000 and separation <= -10700
        print("depth", depth, "matches", mass, "failure", failure, "separation", separation)
    order, shift, width = 1024, 181000, 35
    assert order*2**24+1 < 2**width
    leading = order*shift+coefficient_cost(order, 1, 3)
    assert shift > coefficient_cost(order, 1, 3)
    assert leading+order*width < 186000000
    height = k+order.bit_length()+width*comb(order, 2)
    assert order*shift > height
    print("determinant", leading, height, "AP length exponent", shift+width+2)


if __name__ == "__main__":
    phase_checks()
    windows()
    projections()
    coefficients()
    divided_checks()
    affine_counterexamples()
    high_pairs()
    progression_intervals()
    margins()
