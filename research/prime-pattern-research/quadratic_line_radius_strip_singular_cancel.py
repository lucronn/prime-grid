"""Adaptive offset cancellation and four separated residue classes."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, product
from math import comb, gcd, prod
from operator import xor

from quadratic_line_radius_code import artin_schreier_basis
from quadratic_line_radius_strip_riesel import half_ladder, trace_ladder
from quadratic_line_radius_strip_singular_hecke import divisor_mark
from quadratic_line_radius_strip_singular_homogeneous_iid import price
from quadratic_line_radius_strip_singular_homogeneous_margin import (
    EPS, HIGH, LOG_LO, LOW, START, STRIDE, TAIL, U, down, trial,
)
from quadratic_line_radius_strip_singular_one_word import decode
from quadratic_line_radius_strip_singular_riesel_window import gap
from theta_decode import Field, powers


ORDER, N = 2**24+1, 2**22
PRIMES = (97, 257, 673)
# Each entry is six times the additional success above the individual pair charges.
REMAINDER = ((0, 0, 4), (0, 3, 5), (4, 5, 6))


def probability():
    assert prod(PRIMES) == ORDER
    unit = prod(F(p, p+1) for p in PRIMES)
    fixed = unit/ORDER
    adaptive = (ORDER-2*N+1)*fixed
    approximation = sum(F(1, p**80) for p in PRIMES)+F(1, 2**600)
    assert approximation < F(1, 2**500)
    assert STRIDE-40*ORDER.bit_length()-3 > 600
    assert 166_107_700-START == 9700
    print("Fixed, adaptive, eligibility of an unrestricted offset", float(fixed), float(adaptive), float(unit))
    # Local primitive ratio probabilities in the normalized residue model.
    for p in PRIMES:
        assert (p-1)*p*p+p*(p-1) == p*(p*p-1)
        assert F(p-1, p*p-1) == F(1, p+1)


def pure_types(colors):
    minima = {}
    bigger_fails = 0
    for states in product(range(3), repeat=colors):
        score = sum(states)
        residue = sum(REMAINDER[i][j] for i, j in combinations(states, 2))
        mean = F(residue, 6*comb(colors, 2))
        minima[score] = min(mean, minima.get(score, mean))
        if colors == 4:
            assert mean >= max(0, F(score-1, 12), F(11*score-16, 72))
            bigger_fails += mean < F(12*score-18, 72)
        else:
            assert mean >= max(0, F(score-1, 3))
    print("Colors, 72 times minima, failures of steeper line",
          colors, [72*minima[j] for j in sorted(minima)], bigger_fails)
    if colors == 4:
        assert bigger_fails
    return minima


def color_floor(n, extra, colors):
    loss = ORDER.bit_length()+extra
    start_bits, stride_bits = START-loss, STRIDE-loss
    assert stride_bits+23+300 < start_bits
    assert stride_bits > (U+1)//2+30+300
    assert 166_085_108+loss+start_bits+5+300 < 332_192_807
    assert colors*n <= ORDER and ORDER < 2**25
    false = 62*TAIL/((start_bits-120)*LOG_LO)+F(1, 2**60)+2*EPS
    lo, hi = n*LOW, n*HIGH
    cap = comb(n, 2)*(HIGH**2+EPS)
    if colors == 4:
        score = 8*cap/hi
        bonus = max(0, (score-1)/12, (11*score-16)/72)
        assert lo**2*88/(72*hi) < 2
    else:
        score = 4*cap/hi
        bonus = max(0, (score-1)/3)
        assert lo**2*4/(3*hi) < 2
    selection_error = F(1, 2**128) if colors == 4 else 0
    value = 2*lo-hi**2-2*cap+lo**2*bonus-2*n*false-selection_error
    return value, false, 2*start_bits+stride_bits


def schedules():
    for colors in (2, 4):
        pure_types(colors)
        for n in (3_090_206, 3_730_190, N):
            for extra in (0, 228):
                floor, false, bits = color_floor(n, extra, colors)
                print("Colors, width, extra bits, net, false, random bits",
                      colors, n, extra, down(floor), float(false), bits)
                if colors == 4 and n == N:
                    assert floor > F(".53")
    print("Dyadic price", price(2, N)[:2])
    # Exact shift-dependent means on pure laws, including unlike labels.
    checks = 0
    for i, j, x, y in product(range(3), range(3), (F(1, 3), F(3, 5)), (F(2, 7), F(4, 7))):
        first = {0: 1-x/(i+1), i+1: x/(i+1)}
        second = {0: 1-y/(j+1), j+1: y/(j+1)}
        good = sum(p*q for k, p in first.items() for l, q in second.items() if 1 <= k+l <= 2)
        assert good == x+y-x*y-i*x/2-j*y/2+x*y*REMAINDER[i][j]/6
        checks += 1
    # Identical starts duplicate every hit, admitting only the singleton case.
    p0, p1, p2 = F(3, 5), F(3, 10), F(1, 10)
    assert p1+2*p2 == F(1, 2) and p2 < F(1, 8)
    assert p1 < F(1, 2) < 2*p0*(p1+p2)+p1**2
    print("Unequal-mean checks", checks)


FIELD = Field(8)
TAGS = powers(FIELD, FIELD.generator(17), 17)
LOG = {v: i for i, v in enumerate(powers(FIELD, FIELD.generator(), 255))}
EXP = list(LOG)*2


def mul(x, y):
    if not x or not y:
        return 0
    return EXP[LOG[x]+LOG[y]]


def quotient(x, y):
    return EXP[LOG[x]-LOG[y]+255]


def polynomial_gcd(first, second):
    """Euclidean division on sparse polynomials over the actual miniature field."""
    first, second = first.copy(), second.copy()
    while second:
        lead = max(second)
        while first and max(first) >= lead:
            top = max(first)
            ratio = quotient(first[top], second[lead])
            for i, coefficient in second.items():
                pos = top-lead+i
                first[pos] = first.get(pos, 0) ^ mul(ratio, coefficient)
                if first[pos] == 0:
                    del first[pos]
        first, second = second, first
    return {k: quotient(v, first[0]) for k, v in first.items()}


def multiply_factor(series, g, gamma):
    result = series.copy()
    for i, value in series.items():
        result[i+g] = result.get(i+g, 0) ^ mul(value, gamma)
    return {k: v for k, v in result.items() if v}


def span(samples, length):
    """Berlekamp–Massey with sparse samples and sparse lag polynomials."""
    now, previous = {0: 1}, {0: 1}
    size, shift, last = 0, 1, 1
    for i in range(length):
        discrepancy = 0
        for k, value in samples.items():
            if k <= i:
                discrepancy ^= mul(now.get(i-k, 0), value)
        if discrepancy:
            saved = now.copy()
            scale = quotient(discrepancy, last)
            for k, value in previous.items():
                now[k+shift] = now.get(k+shift, 0) ^ mul(scale, value)
                if not now[k+shift]:
                    del now[k+shift]
            if 2*size <= i:
                size = i+1-size
                previous, last, shift = saved, discrepancy, 0
        shift += 1
    return size


def algebra(strides):
    result = Counter()
    for scale in (1, 2, 3):
        for s in strides:
            for d, c in product(range(s), range(4, 14)):
                step, diff = scale*s, scale*d
                top = {0: 1, diff: TAGS[c]} if d else {0: 1 ^ TAGS[c]}
                bottom = {0: 1, step: TAGS[1]}
                actual = polynomial_gcd(top, bottom)
                g = gcd(step, diff)
                k, period = diff//g, step//g
                cancel = d and (period*c-k) % 17 == 0
                if cancel:
                    gamma = TAGS[pow(period, -1, 17)]
                    assert actual == {0: 1, g: gamma}
                    for degree, source in ((k, top), (period, bottom)):
                        series = {g*i: FIELD.power(gamma, i) for i in range(degree)}
                        assert multiply_factor(series, g, gamma) == source
                    result["cancel"] += 1
                    result["inseparable"] += g % 2 == 0
                else:
                    assert actual == {0: 1}
                data = dict(top)
                data.update({i+step: mul(TAGS[1], v) for i, v in top.items()})
                assert span(data, 2*step) == step-max(actual)
                result["checks"] += 1
    print("Strides", strides, dict(result))


def twisted(series, endpoints, step):
    low, high = sorted(endpoints)
    g = gcd(high-low, step)
    out = []
    for j in range(high+1):
        value = 0
        for h in range(0, min(high-low, j+1), g):
            value ^= series[j-h]
        for h in range(g, min(step, j+1), g):
            value ^= out[j-h]
        out.append(value)
    return out[high]


def color_controls(heights):
    stats = Counter()
    basis = artin_schreier_basis(FIELD)
    for a in heights:
        D, n = 2**a, 4
        m = 15*D
        C = 8*m+D*(2*pow(D, -1, 15) % 15)-1
        origin = C-8*m
        series = [TAGS[-j % 17]*divisor_mark(origin+j*m) for j in range(8+30+3*69)]
        verified = set()
        for s in (52, 69):
            for pair in combinations((0, 4, 8, 12), 2):
                for h0, h1 in product((0, 1), repeat=2):
                    starts = (pair[0]+17*h0, pair[1]+17*h1)
                    tags, ends = [], []
                    for u in starts:
                        ends.append(8+u+(n-1)*s)
                        for i in range(n):
                            label = C+m*(u+i*s)
                            if label not in verified:
                                assert label % 24 == 7 and label % 5 == 1 and label < D**3//4
                                prime = trial(label)
                                k = (label+1)//D
                                assert (not trace_ladder(a, k, label) and gap(a, k)) == prime
                                assert (not half_ladder(a, k, label) and gap(a, k)) == prime
                                stats["distinct"] += 1
                                stats["primes"] += prime
                                stats["false"] += divisor_mark(label) and not prime
                                verified.add(label)
                            if divisor_mark(label):
                                tags.append(TAGS[(n-1-i-u) % 17])
                    actual = mul(twisted(series, ends, s), TAGS[(8+(n-1)*s) % 17])
                    assert actual == reduce(xor, tags, 0)
                    if len(tags) <= 2:
                        assert decode(FIELD, basis, actual) == set(tags)
                        stats["recoverable"] += 1
                    stats["draws"] += 1
                    stats["visits"] += 2*n
    print("Heights", heights, dict(stats))


if __name__ == "__main__":
    probability()
    schedules()
    algebra(range(2, 14))
    algebra(range(14, 22))
    color_controls((9, 11))
    color_controls((13, 15))
