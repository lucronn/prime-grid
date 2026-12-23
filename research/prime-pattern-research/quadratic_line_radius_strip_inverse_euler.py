"""Check dyadic sections and cancelled inverse lookups on square-step windows."""

from collections import Counter
from math import isqrt
from time import process_time

from quadratic_line_radius_euler_sources import (
    indices, mult, pentagonal_power, triangular,
)
from quadratic_line_radius_strip_octant import population
from quadratic_line_radius_strip_ternary_line import positive


def inverse(limit):
    result = 1
    for bit in range(limit.bit_length()):
        result = mult(result, triangular(limit, 1 << bit), limit)
    assert mult(result, triangular(limit), limit) == 1
    return result


def partition_check(bits, size):
    # Ordinary partition parity by the unbounded-parts recurrence.
    values = [1]+[0]*((size-1)//4)
    for part in range(1, len(values)):
        for index in range(part, len(values)):
            values[index] ^= values[index-part]
    divided = sum(v << (4*i) for i, v in enumerate(values))
    euler = pentagonal_power(1, size-1)
    assert mult(euler, divided, size-1) == bits & ((1 << size)-1)


def geometric(bits, step, width, limit):
    assert width > 0 and width & (width-1) == 0
    mask = (1 << (limit+1))-1
    while width > 1:
        bits ^= (bits << step) & mask
        step *= 2
        width //= 2
    return bits


def witnesses():
    examples = {8: (3*5,), 16: (3*11*19*5, 3*11*19*13)}
    for modulus, words in examples.items():
        last = max(words)
        form = 1
        for bit in range(modulus.bit_length()-1):
            squares = sum(1 << (j*j << bit) for j in range(1, isqrt(last >> bit)+1, 2))
            form = mult(form, squares, last)
        assert {n % modulus for n in words} == set(range(7, modulus, 8))
        assert all((form >> n) & 1 for n in words)


def rank(bits, step, length):
    basis = {}
    mask = (1 << step)-1
    for start in range(0, length, step):
        column = (bits >> start) & mask
        while column:
            pivot = column.bit_length()
            if pivot not in basis:
                basis[pivot] = column
                break
            column ^= basis[pivot]
        if len(basis) == step:
            break
    return len(basis)


def windows(height, wheel, bits, marker, offsets, stats):
    _, W, labels = population(height, wheel)
    step = W*W//3
    assert labels.step == 24*step and labels.start % 24 == 13
    observed = []
    for n in labels:
        parity = positive(n, 4) & 1
        assert (marker >> ((n-13)//24)) & 1 == parity
        observed.append(parity)
    stats["labels"] += len(labels)
    for width in (1, 2, 4, 8, 16, 32):
        if width > len(labels):
            break
        combined = geometric(bits, step, width, (labels[-1]-13)//24)
        last = len(labels)-width
        for start in sorted({0, last//2, last}):
            end = start+width-1
            s = (labels[end]-13)//24
            wanted = [s-j for j in offsets if j <= s]
            hits = sum((combined >> n) & 1 for n in wanted)
            arguments = Counter(n-step*i for n in wanted for i in range(width) if n >= step*i)
            retained = [n for n, count in arguments.items() if count % 2]
            expected = sum(observed[start:end+1]) % 2
            assert hits % 2 == expected == sum((bits >> n) & 1 for n in retained) % 2
            stats["windows"] += 1
            stats["odd"] += expected
            stats["masked reads"] += len(wanted)
            stats["masked ones"] += hits
            stats["raw"] += arguments.total()
            stats["cancelled"] += arguments.total()-len(retained)
            stats["collision windows"] += len(retained) < arguments.total()
            stats["retained"] += len(retained)


if __name__ == "__main__":
    limit = (3**14-14)//24
    start = process_time()
    series = inverse(limit)
    setup = process_time()-start
    partition_check(series, 4096)
    witnesses()
    points = pentagonal_power(16, limit)
    marker = pentagonal_power(13, limit)
    assert mult(points, series, limit) == marker
    offsets = list(indices(points))
    for label, bits in (("inverse", series), ("geometric", geometric(series, 243, 16, limit))):
        ranks = [rank(bits, 1 << h, 1 << 17) for h in range(1, 9)]
        print(label, "ranks", ranks)
    print("Inverse bits, ones, setup CPU ms", limit+1, series.bit_count(), round(setup*1000, 3))
    for a, products in ((3, (1,)), (5, (1, 7, 35))):
        totals = Counter()
        for P in products:
            windows(a, P, series, marker, offsets, totals)
        print("Height", a, dict(totals))
