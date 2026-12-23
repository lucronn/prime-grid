"""Quadratic Walsh sums on polynomial scans, exact acquisition and finite controls."""

from collections import Counter
from itertools import combinations
from math import ceil
from random import Random
from time import process_time

import numpy as np
from flint import fmpz

from quadratic_line_bch import poly, tag
from quadratic_line_cartier import ideal_points
from quadratic_line_fourth import even_lines
from quadratic_line_start_sections import label
from quadratic_line_stride import sample
from quadratic_theta_block import theta
from selector_checks import walsh
from smooth import row_rank
from theta_decode import Field


def gray(j):
    return j ^ ((j & 255) >> 1)


def cubes(start, stop):
    """Partition a rank interval into aligned Boolean cubes."""
    while start < stop:
        size = 1 << ((stop-start).bit_length()-1)
        if start:
            size = min(size, start & -start)
        yield start, size.bit_length()-1
        start += size


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask ^= bit


def quadratic(f, start, dimension):
    """All vector coefficients from the constant, singleton and pair evaluations."""
    constant = f(start)
    single = [f(start ^ (1 << i)) ^ constant for i in range(dimension)]
    pairs = [(i, j, f(start ^ (1 << i) ^ (1 << j)) ^ constant ^ single[i] ^ single[j])
             for i, j in combinations(range(dimension), 2)]
    return constant, single, pairs


def scalar_phase(coeffs, mask):
    constant, single, pairs = coeffs
    linear = sum(((y & mask).bit_count() % 2) << i for i, y in enumerate(single))
    polar = [0]*len(single)
    for i, j, y in pairs:
        if (y & mask).bit_count() % 2:
            polar[i] |= 1 << j
            polar[j] |= 1 << i
    return (constant & mask).bit_count() % 2, linear, polar


def phase_sum(constant, linear, polar, sign=True):
    """Remove linked variables i,j, adding the product of the two residual affine forms."""
    active = (1 << len(polar))-1
    scale = 1
    for i in range(len(polar)):
        if not (active >> i & 1) or not polar[i]:
            continue
        j = next(bits(polar[i]))
        active ^= (1 << i) | (1 << j)
        a, b = polar[i] & active, polar[j] & active
        c, d = linear >> i & 1, linear >> j & 1
        if sign:
            constant ^= c & d
        linear ^= (a & b) ^ (a*d) ^ (b*c)
        for v in bits(a | b):
            polar[v] &= active
            if a >> v & 1:
                polar[v] ^= b
            if b >> v & 1:
                polar[v] ^= a
        scale *= 2
    if linear & active:
        return 0
    return (-1)**constant * scale * (1 << active.bit_count())


def trace_mask(field):
    mask = 0
    for i in range(field.degree):
        power, result = 1 << i, 0
        for _ in range(field.degree):
            result ^= power
            power = field.mul(power, power)
        assert result in (0, 1)
        mask |= result << i
    return mask


def trace_checks(rng):
    stats = Counter()
    for degree in (4, 8, 12, 22):
        field = Field(degree)
        mask = trace_mask(field)
        size = 1 << degree
        pairs = [(a, b) for a in range(16) for b in range(16)] if degree == 4 else [
            (1, 0), (0, 1), (0, 0), *((rng.randrange(size), rng.randrange(size)) for _ in range(12))]
        for a, b in pairs:
            coeffs = [rng.randrange(size), rng.randrange(size), 0, b, 0, a]
            def evaluate(x):
                return poly(field, coeffs, gray(x))

            phase = scalar_phase(quadratic(evaluate, 0, degree), mask)
            radical = degree-row_rank(phase[2])
            images = []
            for i in range(degree):
                x = 1 << i
                images.append(field.mul(field.power(a, 4), field.power(x, 16)) ^
                              field.mul(field.power(b, 4), field.power(x, 8)) ^
                              field.mul(field.power(b, 2), field.power(x, 2)) ^ field.mul(a, x))
            assert radical == degree-row_rank(images)
            maximum = 1 << ((degree+radical)//2)
            if a or b:
                assert radical <= 4
                stats["radical four"] += radical == 4
            if a == 1 and b == 0 and degree % 4 == 0:
                assert radical == 4
            full = phase_sum(phase[0], phase[1], phase[2].copy())
            assert abs(full) in (0, maximum)
            assert full == sum(phase_sum(*scalar_phase(quadratic(evaluate, start, degree-1), mask))
                               for start in (0, size//2))
            stats["full phases"] += 1
            for d in {min(7, degree), min(3, degree)}:
                start = rng.randrange(1 << (degree-d)) << d
                restricted = scalar_phase(quadratic(evaluate, start, d), mask)
                expected = sum((-1)**((mask & evaluate(j)).bit_count())
                               for j in range(start, start+(1 << d)))
                value = phase_sum(*restricted)
                assert value == expected and abs(value) <= maximum
                stats["direct subcubes"] += 1
    print("Trace and radical controls", dict(stats))


def inventory():
    for a, z, first, period in even_lines():
        yield [a*a-2*(z*(first+18*i))**2 for i in range(period)]
    for k, period in ((9, 64), (12, 256)):
        yield [label(2*4**k-1, i) for i in range(period)]


def wrapped(values, spectrum, stats):
    period = len(values)
    for offset, stride in ((0, 1), (period-1, 3), (period//2, 5)):
        for length in sorted({1, max(1, period//2), period}):
            indices = sample(period, offset, stride, length)
            weights = walsh(np.bincount(indices, minlength=period))
            assert spectrum @ weights == period*sum(values[j] for j in indices)
            stats["wrapped"] += 1


def queries(rng):
    stats = Counter()
    for norms in inventory():
        period = len(norms)
        start = process_time()
        flags = []
        for n in norms:
            points = ideal_points(n)
            if period <= 32:
                assert points == set(theta(n))
            flag = sum(y % 2 for _, y in points) % 2
            if fmpz(n).is_prime():
                stats["primes"] += 1
            flags.append(flag)
        stats["flags"] += sum(flags)
        stats["norms"] += period
        spectrum = walsh(np.array(flags, dtype=np.int64))
        stats["acquisition CPU"] += process_time()-start
        wrapped(flags, spectrum, stats)
        start = process_time()
        for degree in (4, 8):
            field = Field(degree)
            coefficients = [[rng.randrange(1 << degree) for _ in range(6)]
                            for _ in range(max(1, ceil((period.bit_length()-1)/degree)))]
            def draw(j):
                return sum(poly(field, row, gray(j)) << (i*degree)
                           for i, row in enumerate(coefficients)) % period

            size = 1 << degree
            addresses = [draw(j) for j in range(size)]
            masks = {}
            if degree == 4:
                intervals = list(combinations(range(size+1), 2))
            else:
                intervals = [(0, 256), (3, 143), (16, 240), (33, 64), (255, 256)]
            for left, right in intervals:
                weights = np.zeros(period, dtype=np.int64)
                for first, d in cubes(left, right):
                    if (first, d) not in masks:
                        coeffs = quadratic(draw, first, d)
                        row = []
                        for mask in range(period):
                            c, linear, polar = scalar_phase(coeffs, mask)
                            value = phase_sum(c, linear, polar.copy())
                            stats["wrong sign"] += value != phase_sum(c, linear, polar.copy(), False)
                            stats["linear only"] += value != phase_sum(c, linear, [0]*d)
                            stats["zero weights"] += value == 0
                            stats["weights"] += 1
                            row.append(value)
                        masks[first, d] = np.array(row, dtype=np.int64)
                        stats["cubes built"] += 1
                    weights += masks[first, d]
                expected = addresses[left:right]
                direct = walsh(np.bincount(expected, minlength=period))
                assert np.array_equal(weights, direct)
                total = sum(flags[i] for i in expected)
                numerator = int(weights @ spectrum)
                assert numerator == period*total
                stats["lost division"] += numerator % 2 != total % 2
                stats["terms"] += period
                stats["active terms"] += np.count_nonzero(weights*spectrum)
                stats["field intervals"] += 1
                stats["repeated slots"] += len(expected)-len(set(expected))
        stats["query CPU"] += process_time()-start
    assert all(stats[name] for name in ("wrong sign", "linear only", "lost division"))
    print("Actual flag and interval checks", dict(stats))


def field_stats(rng):
    field = Field(22)
    coeffs = [rng.randrange(1 << 22) for _ in range(6)]
    def evaluate(x):
        return poly(field, coeffs, gray(x))

    for length in (1_873_837, 1_951_424, 2_097_152):
        blocks = list(cubes(0, length))
        degrees = [d for _, d in blocks]
        # Complete aligned blocks above 256 ignore the ordering of the low byte.
        span = []
        for first, d in blocks:
            for point in [0, *(1 << i for i in range(d)),
                          *((1 << i) | (1 << j) for i, j in combinations(range(d), 2))]:
                span.append(tag(field, gray(first+point), 6) >> 1)
        start = process_time()
        phases = [quadratic(evaluate, first, d) for first, d in blocks]
        setup = process_time()-start
        start = process_time()
        totals = []
        for _ in range(64):
            mask = rng.randrange(1, 1 << 22)
            value = sum(phase_sum(*scalar_phase(c, mask)) for c in phases)
            totals.append(value)
        print("Actual prefix, dimensions, tag rank, setup CPU, 64 queries CPU, peak sample",
              length, degrees, row_rank(span), setup, process_time()-start, max(map(abs, totals)))


if __name__ == "__main__":
    generator = Random(20261218)
    start_time = process_time()
    trace_checks(generator)
    queries(generator)
    field_stats(generator)
    print("CPU beyond imports", process_time()-start_time)
