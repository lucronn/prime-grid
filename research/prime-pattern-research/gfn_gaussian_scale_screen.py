"""Run and audit both split projections, then bound supply on the chosen scale grid."""

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import gcd
from random import Random
from struct import pack

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import mpz, powmod_base_list

from gfn_gaussian_norm import M, gaussian_power, root
from gfn_gaussian_pivots import JOBS
from gfn_gaussian_scale import (RATES, SIZE, coordinates, cost, gaussian_seed, power_plan,
                                rational_words, scale_candidates, target_angles, widths)
from structure import progression_primes

H = 9
AXIS_SHA = "b606b9866f5be056cb0787913889253b3a85057194113b0e9b0db25e95d08628"
CHECKPOINT = "da7baa9b0507f830783c88dec2ac73f8986383ca3646bb9cd84ff6cbdad5c1c1"
TRACE = "4939ba7f5d495b9fcf43f7ba44a59092a74b25207002674dbd3b058ee1b50bf5"
MAX_WIDTH = 332911991
GATES = 8681


def grid():
    angles = target_angles()
    scales = scale_candidates(angles, H)[113]
    points = coordinates(angles)
    digest = sha256(b"".join(pack("<I", d) for d in scales))
    digest.update(b"".join(pack("<II", x, y) for x, y in points))
    assert digest.hexdigest() == AXIS_SHA
    assert widths(angles, scales, H) == [332193016, MAX_WIDTH]
    left = power_plan(rational_words(scales))
    right = power_plan([word for _, word in angles])
    assert 23*(left[0]+right[0]-1)+192+left[1]+right[1] == GATES
    print("Plans, seeds, nodes, bytes per full graph", left[:2], right[:2],
          12*sum(left[:2]), 12*sum(right[:2]))
    return scales, points, left, right


def evaluate(plan, q, seed_value):
    count, nodes, program, names = plan
    table = [seed_value(names[x]) for x in program[:count]]
    for i in range(count, count+2*nodes, 2):
        table.append(table[program[i]]*table[program[i+1]] % q)
    return [table[i] for i in program[count+2*nodes:]]


def split_hits(scales, points, left, right):
    marks = np.zeros((SIZE, SIZE), dtype="<u2")
    primes = progression_primes(4*M, 1 << 36)
    assert len(primes) == 313
    incidences = checks = 0
    for index, q in enumerate(primes, 1):
        j = root(q)
        target = -j*pow(2, -H*M//2, q) % q

        def rational(p):
            return target if p == 3 else pow(p, -M, q)

        def gaussian(p):
            a, b = gaussian_seed(p)
            return pow(a+b*j, M, q)

        left_keys = evaluate(left, q, rational)
        right_keys = evaluate(right, q, gaussian)
        field = mpz(q)
        powers = powmod_base_list(scales, M, field)
        assert all(int(v)*x % q == target for v, x in zip(powers, left_keys, strict=True))
        assert right_keys == powmod_base_list([a+b*j for a, b in points], M, field)
        checks += len(right_keys)+len(left_keys)
        columns = defaultdict(list)
        for col, value in enumerate(right_keys):
            columns[value].append(col)
            columns[q-value].append(col ^ 1)
        for row, value in enumerate(left_keys):
            for col in columns.get(value, ()):
                incidences += 1
                if not marks[row, col]:
                    marks[row, col] = index
        if index == len(primes) or primes[index] >= 2**32 > q:
            survivors = int(np.count_nonzero(marks == 0))
            digest = sha256(marks).hexdigest()
            print("Split positions, incidences, survivors, SHA", index, incidences, survivors, digest)
            if q < 2**32:
                assert (index, incidences, survivors, digest) == (24, 883464, 4936349, CHECKPOINT)
            else:
                assert (index, incidences, survivors, digest) == (313, 1495964, 4438595, TRACE)
    print("Direct scalar controls", checks)
    return primes, marks


def direct(scale, point, q):
    x, y = point
    a, b = gaussian_power(x, y, M, q)
    f = pow(scale, M, q)*pow(2, H*M//2, q) % q
    return ((f*a)**2+(f*b+1)**2) % q == 0


def verify(primes, marks, scales, points):
    sample = Random(20261221629).sample(range(SIZE**2), 512)
    hits = 0
    for index in sample:
        row, col = divmod(index, SIZE)
        first = next((j for j, q in enumerate(primes, 1)
                      if direct(scales[row], points[col], q)), 0)
        assert first == marks[row, col]
        hits += first > 0
    print("First-position controls, hits", len(sample), hits)

    groups = defaultdict(list)
    for col, (x, y) in enumerate(points):
        groups[x*x+y*y].append(col)
    inert = matches = hits = 0
    squares = [d*d for d in scales]
    for k in range(1, (1 << 36)//(2*M)+1):
        q = 2*M*k-1
        if not fmpz(q).is_prime():
            continue
        inert += 1
        norms = {(-1)**k*pow(g << H, -1, q) % q: g for g in groups}
        assert len(norms) == len(groups)
        for row, square in enumerate(squares):
            g = norms.get(square % q)
            if g is not None:
                matches += 1
                hits += sum(direct(scales[row], points[col], q) for col in groups[g])
    print("Inert positions, norm matches, signed hits", inert, matches, hits)
    assert (inert, matches, hits) == (669, 0, 0)


def pair_controls():
    checks = 0
    for u in (8, 12):
        words = [(1, 0), (1, 1), (1, -1)]
        for parity in (0, 1):
            for a, b in product(words, repeat=2):
                if a == b:
                    continue
                det = abs(a[0]*b[1]-a[1]*b[0])
                counts = Counter()
                for x, y in product(range(u), repeat=2):
                    f = a[0]*x+a[1]*y+min(a[1], 0)*parity
                    g = b[0]*x+b[1]*y+min(b[1], 0)*parity
                    counts[f % u, g % u] += 1
                assert max(counts.values()) == gcd(u, det)
                checks += 1
        for exponent in range(1, 35):
            for target in range(u):
                ways = sum(2*exponent*t % u == target for t in range(u//2))
                assert ways*2 <= 2*exponent
                checks += 1
    print("Cyclic angle and scale checks", checks)


def probabilities():
    # Existing harmonic draw in gfn_gaussian_dependence.harmonic().
    hits = 18140
    trials = 1 << 19
    x = arb(hits)/trials
    p = arb("1.73")/48
    score = trials*(x*(x/p).log()+(1-x)*((1-x)/(1-p)).log())
    assert x < p and score > 14
    s2 = arb(".000001578348")
    z = arb(1)/16384
    low = (-arb("1.73")/2-2*s2/(1-2*z)).exp()
    high = (-arb(".8")+68*s2).exp()
    assert high < arb(".45")
    multiplier = 1/(1-2*z)**2
    assert ((4*67+4*68*z)*s2*multiplier).exp() < arb("1.001")
    print("Upper harmonic log risk, survival range", float(-score), float(low), float(high))
    return low, arb(".45"), s2, multiplier


def supply(live, points):
    n = sum(live)
    pair = [x+y for x, y in zip(live[::2], live[1::2], strict=True)]
    norms = Counter()
    for col, (a, b) in enumerate(points):
        norms[a*a+b*b] += live[col]
    parallel = sum(x*(x-1) for x in pair)
    same_norm = sum(x*(x-1) for x in norms.values())
    excess = 67*parallel+(same_norm-parallel)
    print("Rows, parallel pairs, same norm, mean excess", n, parallel, same_norm,
          excess/(n*(n-1)))
    low, high, s2, multiplier = probabilities()
    mean = low*n
    off = high**2*arb("1.001")*s2*multiplier*(4*excess+arb(272)*n*(n-1)/16384)
    variance = arb(n)/4+off
    print("Lower mean, variance, std", float(mean), float(variance), float(variance.sqrt()))
    for need in (JOBS, 1586320, 1654046, 1670831):
        assert mean > need
        risk = variance/(variance+(mean-need)**2)+arb(".00000255")+(-arb(14)).exp()
        print("Quota, shortfall upper", need, float(risk))
        if need == JOBS:
            assert risk < arb(".000036")
            nominal = risk
        if need == 1586320:
            assert risk < arb(".000040")
    return nominal


def reprice(risk):
    # Equal independent probabilities on the J delivered jobs, conditional on delivery.
    score = arb(".500088250031")
    benchmark = arb.const_euler().exp()*(83+(arb(5)/4).log()/arb(2).log())/MAX_WIDTH
    needed = 1-(1-score-risk)**(arb(1)/JOBS)
    print("Benchmark, needed, ratio, score with supply only", float(benchmark), float(needed),
          float(needed/benchmark), float(1-(1-benchmark)**JOBS-risk))
    prices = cost(H, MAX_WIDTH, GATES)
    for terms, row in zip(RATES, prices, strict=True):
        base, _, mixed, _ = map(Fraction, terms)
        total = Fraction(row[1])
        premium = (base-total)*31557600000/(JOBS*(MAX_WIDTH+128-H*M//2)*mixed)
        more = int((base-total)*JOBS/Fraction(row[2]))
        floor = 1-(1-score-risk)**(arb(1)/(JOBS+more))
        print("Mixed headroom %, optimistic extra jobs, density floor vs benchmark",
              float(100*premium), more, float(floor/benchmark))


def main():
    pair_controls()
    scales, points, left, right = grid()
    primes, marks = split_hits(scales, points, left, right)
    verify(primes, marks, scales, points)
    live = [int(x) for x in (marks == 0).sum(axis=0)]
    reprice(supply(live, points))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable screening checks")
    with ctx.workprec(160):
        main()
