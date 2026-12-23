"""Affine-span Walsh buckets, finite projections, and six-/four-wise scan costs."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from random import Random

import numpy as np
from flint import arb, ctx

from quadratic_line_bch import BAND, W, binomial, chance, linear, tag
from quadratic_line_walsh import cubes, gray, quadratic, scalar_phase, trace_mask
from selector_checks import walsh
from smooth import row_rank
from theta_decode import Field


def tags(degree, k, n):
    field = Field(degree)
    span = []
    for first, d in cubes(0, n):
        points = [0, *(1 << i for i in range(d)),
                  *((1 << i) | (1 << j) for i, j in combinations(range(d), 2))]
        span.extend(tag(field, gray(first+i), k) >> 1 for i in points)
    assert 0 in span
    return row_rank(span)


def direction_pairs(field, k):
    """Group proportional coefficient vectors by their first nonzero component."""
    q = 1 << field.degree
    lines = Counter()
    for point in product(range(q), repeat=k//2):
        if not any(point):
            continue
        u = point[0]
        direction = [u, field.mul(u, u), point[1]]
        if k == 6:
            direction.extend((field.mul(direction[1], direction[1]), point[2]))
        first = next(x for x in direction if x)
        normal = tuple(field.mul(x, field.inverse(first)) for x in direction)
        lines[normal] += 1
    assert all(count == 1 or key[0] == 0 for key, count in lines.items())
    bad = sum(count*(count-1) for count in lines.values())
    assert bad == (q**(k//2-1)-1)*(q-2)
    return bad


def all_polar():
    field = Field(3)
    trace = trace_mask(field)
    for k in (4, 6):
        variables = np.array([tag(field, i, k) >> 1 for i in range(8)])
        spectrum = walsh(np.bincount(variables, minlength=2**(3*(k//2))))
        assert np.dot(spectrum, spectrum) == 8*len(spectrum)
        assert sum(spectrum**4) == (3*8**2-2*8)*len(spectrum)
        histogram = Counter()
        for a, b in product(range(8 if k == 6 else 1), range(8)):
            def evaluate(u):
                return field.mul(a, field.power(u, 5)) ^ field.mul(b, field.power(u, 3))
            polar = scalar_phase(quadratic(evaluate, 0, 3), trace)[2]
            histogram[3-row_rank(polar)] += 1
        print("Three-bit order, dependent pairs, polar radicals, support",
              k, direction_pairs(field, k), dict(histogram), np.count_nonzero(spectrum))


def transformed(array):
    result = array.copy()
    stride = 1
    while stride < array.shape[1]:
        view = result.reshape((-1, 2*stride))
        left, right = view[:, :stride].copy(), view[:, stride:].copy()
        view[:, :stride], view[:, stride:] = left+right, left-right
        stride *= 2
    return result


def affine_control():
    field = Field(2)
    for v in range(4):
        value = 1
        for j in range(10):
            assert field.power(v, j) == value
            value = field.mul(value, v)
    flags = np.array([1, 0, 0, 1, 1, 0, 0, 0])
    checks = 0
    for columns in product(range(8), repeat=3):
        image = np.array([linear(columns, j) for j in range(8)])
        for offset in range(8):
            restricted = flags[image ^ offset]
            spectrum = walsh(restricted)
            assert spectrum[0] == restricted.sum()
            assert all(restricted[np.arange(8) ^ t].sum() == spectrum[0] for t in range(8))
            checks += 1
    # A four-wise local tag set, with a single marked local word.
    addresses = {tag(Field(3), v, 4) >> 1 for v in range(8)}
    parity = np.array([int(t in addresses) for t in range(64)])
    support = np.count_nonzero(walsh(parity))
    assert support > 2 and parity[0]
    for t, bit in enumerate(parity):
        # Pick one nonconstant character whose bit agrees at this translation.
        mask = next(m for m in range(1, 64) if 1-(m & t).bit_count() % 2 == bit)
        assert 1-(mask & t).bit_count() % 2 == bit
    print("Full affine controls, translation-dependent support", checks, support)


def complete_law(degree, k, rng):
    """Fourth-power identity averaged on every seed, with directions counted separately."""
    field = Field(degree)
    q = 1 << degree
    coordinates = list(product(range(q), repeat=k//2))
    size = len(coordinates)
    inputs = np.array(list(product(range(q), repeat=k)), dtype=np.int64)
    table = np.array([[field.mul(i, j) for j in range(q)] for i in range(q)])
    values = np.zeros((len(inputs), size), dtype=np.int64)
    for j, point in enumerate(coordinates):
        u, v = point[:2]
        u2 = int(table[u, u])
        out = inputs[:, 0] ^ table[inputs[:, 1], u] ^ table[inputs[:, 2], u2] ^ table[inputs[:, 3], v]
        if k == 6:
            out ^= table[inputs[:, 4], table[u2, u2]] ^ table[inputs[:, 5], point[2]]
        values[:, j] = out
    bad = direction_pairs(field, k)
    assert 0 < bad < size
    stats = Counter()
    for selected in (set(range(q)), {0}, set(range(q//2)), set(rng.sample(range(q), q//2))):
        f = np.array([int(i in selected) for i in range(q)])
        coefficients = walsh(f)
        for heavy in (0, 1, 2):
            tail = coefficients.copy()
            tail[np.argsort(-np.abs(tail))[:heavy]] = 0
            residual = walsh(tail)/q
            big = np.sum((tail/q)**4)
            energy = np.mean(residual**2)
            restricted = residual[values]
            actual = np.mean(np.sum((transformed(restricted)/size)**4, axis=1))
            # Translation invariance lets one vertex be zero. Sum products over the seed law.
            row = np.arange(size)
            correlation = restricted[:, :1]*restricted
            total = 0.0
            for shift in range(size):
                pair = restricted[:, shift:shift+1]*restricted[:, row ^ shift]
                total += np.mean(correlation*pair)
            assert abs(total/size-actual) < 1e-10
            repeated = 3*(size-1)
            ordinary = size*size-1-repeated-bad
            upper = (ordinary*big+(repeated+bad)*energy**2+np.mean(residual**4))/size**2
            assert actual <= upper+1e-10
            invalid = ((ordinary+bad)*big+repeated*energy**2+np.mean(residual**4))/size**2
            stats["skipped dependencies"] += abs(invalid-actual) > 1e-10
            stats["moment comparisons"] += 1
            stats["restricted spectra"] += len(inputs)
    print("Field degree, independence, complete controls", degree, k, dict(stats))


def polar_target(rng):
    field = Field(21)
    mask = trace_mask(field)
    for k in (4, 6):
        hist = Counter()
        for _ in range(24):
            a = rng.randrange(2**21) if k == 6 else 0
            b = rng.randrange(1, 2**21)
            def evaluate(u):
                return field.mul(a, field.power(u, 5)) ^ field.mul(b, field.power(u, 3))
            radical = 21-row_rank(scalar_phase(quadratic(evaluate, 0, 21), mask)[2])
            assert radical in ((1,) if k == 4 else (1, 3))
            hist[radical] += 1
        print("Field degree 21, order, sample radicals", k, dict(hist))


def peak(k, length):
    """Nonlinear bound for the shorter of the prefix and full minus suffix formulas."""
    maximum = 2**(11 if k == 4 else 12)
    head = sum(min(maximum, 1 << d) for _, d in cubes(0, length))
    tail = sum(min(maximum, 1 << d) for _, d in cubes(length, 2**21))
    return min(head, maximum+tail)


def target():
    q = 2**21
    slots = [q, q, q//2, q//2]
    print("Four full blocks, schedule, pair-only, four- and six-wise floors",
          sum(slots), *(float(chance(slots, k)) for k in (2, 4, 6)))
    eps = arb(".000056")
    pmin, pmax = arb("1.10")/W, arb("1.300387")/W
    for k in (4, 6):
        nlocal = q**(k//2)
        head = min(64*nlocal, 2**67)
        bad = (nlocal//q-1)*(q-2)
        repeated = arb(3*(nlocal-1)+bad)/nlocal
        ratio = arb(head)/nlocal
        small = 1/(nlocal*pmin)
        assert 2*small+4*(ratio*eps*small).sqrt()+ratio*eps < arb(".004")
        assert repeated*(2-eps)-1/ratio > 7
        assert repeated+small-6*pmin < 4
        for n in (1_951_424, q):
            rank = tags(21, k, n)
            assert nlocal == 1 << rank
            high = n*pmax
            low = (1-binomial(n, BAND[0]/W, k))/2
            odd = arb(low.numerator)/low.denominator
            allowance = arb(".0003306")
            needed = odd-allowance
            distance = arb(".5")-high
            required = [needed*distance**2, needed*(2*distance+needed)]
            outputs = []
            maximum = peak(k, n)
            for minimum in required:
                # Solve the variance cap for the least possible number of terms.
                amplitude = (minimum/high-arb(q)/nlocal).sqrt()-eps.sqrt()
                assert amplitude > 0
                modes = nlocal*(amplitude**2*n/maximum**2)**2/4
                outputs.append(int(modes.floor().unique_fmpz()))
            print("Order, slots, tag rank, peak, odd floor, required modes above",
                  k, n, rank, maximum, odd.str(11), outputs)
    for degree in (21, 22):
        for k in (4, 6):
            n = 1_951_424
            r = tags(degree, k, n)
            columns = (1 << r)
            seconds = Q(columns, 8*320*10**9)
            indices = Q(columns*83_388_608, 8*320*10**9*86400)
            print("Field, order, rank, one bit seconds, one index days",
                  degree, k, r, float(seconds), float(indices))


if __name__ == "__main__":
    ctx.threads = 1
    generator = Random(20261218)
    affine_control()
    all_polar()
    complete_law(3, 4, generator)
    complete_law(2, 6, generator)
    polar_target(generator)
    with ctx.workprec(100):
        target()
