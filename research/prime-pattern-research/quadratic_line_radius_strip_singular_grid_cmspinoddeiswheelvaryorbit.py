"""Dual Hecke orbit and the forced inverse Euler functional."""

from collections import Counter
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalpull import indices, multiply, trunc
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryhecke import (
    bit, combine, divisors, euler, prime_image, q_power, seven_table, square_shift,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryrough import ordinary


def basis(residue, degree, limit):
    columns = []
    step = sum(1 << (i*i) for i in range(1, isqrt(limit)+1, 2))
    power = q_power(residue, limit)
    for _ in range(degree+1):
        columns.append(power)
        power = multiply(power, step, limit)
    return columns


def recover(word, columns):
    result = 0
    while word:
        i = (word & -word).bit_length()-1
        result ^= 1 << i
        word ^= columns[i]
    return result


def compress(word):
    value = 0
    for i in indices(word):
        assert i % 4 == 0
        value ^= 1 << (i//4)
    return value


def forced_block(j):
    d = j*j
    result = 1 << d
    while d > 1:
        result ^= 1 << ((j*j+2*(d//4))//3)
        d //= 4
    return result


def weights(j):
    # Partition parity from the pentagonal recurrence.
    cutoff = (j*j+2)//3
    distances = list(indices(euler(cutoff) ^ 1))
    partition = [1]
    for n in range(1, cutoff+1):
        partition.append(sum(partition[n-k] for k in distances if k <= n) % 2)
    mask = wrong = 0
    for i in range(cutoff+1):
        wrong |= partition[i] << (cutoff-i)
        entry = sum(partition[i-16*k]*partition[k] for k in range(i//16+1)) % 2
        mask |= entry << (cutoff-i)
    return mask, wrong


def direct(j, word, columns, stats):
    degree = j*j
    count = degree+1 if j <= 16 else 24
    maximum = 7+24*(count-1)
    source = square_shift(j, maximum*(1+24*degree)//24)
    forced = forced_block(j)
    cutoff = (degree+2)//3
    for n in range(7, maximum+1, 24):
        truth = ordinary(n)
        row = 0
        for i in range(degree+1):
            scale = 1+24*i
            for d in divisors(gcd(scale, n)):
                row ^= bit(source, scale*n//(d*d)) << i
                stats["corrections"] += d > 1
        assert (row & word).bit_count() % 2 == truth
        assert (recover(row, columns) ^ (truth*forced)) >> cutoff == 0
        stats["indices"] += 1
        stats["zeros"] += not truth


def reduce_low(value, pivots):
    while value:
        i = (value & -value).bit_length()-1
        if i not in pivots:
            break
        value ^= pivots[i]
    return value


def orbit(j):
    degree = j*j
    cap = (degree+2)//3
    coeffs, wrong = weights(j)
    rows = seven_table(4*degree+1)
    phi = compress(rows[4*degree+1])
    forced = forced_block(j)
    assert (phi ^ forced) >> cap == 0

    series = {r: basis(r, degree, 13*degree+7) for r in (1, 13)}
    short = {r: [trunc(row, degree) for row in values] for r, values in series.items()}
    def thirteen(active, residue):
        other = 14-residue
        work = combine(active, series[residue])
        output = prime_image(work, 13, other, other+24*degree)
        return recover(output, short[other])

    def seven_twice(active):
        expanded = sum(1 << (4*i) for i in indices(active))
        return compress(combine(combine(expanded, rows), rows))

    stats = Counter()
    pivots = {}
    head = phi
    while head:
        poly = head
        while poly:
            coeff = combine(poly, short[1])
            expected = int(head == phi and poly == phi)
            assert (poly ^ (expected*forced)) >> cap == 0
            assert (coeff & coeffs).bit_count() % 2 == expected
            stats["wrong kernel"] += (coeff & wrong).bit_count() % 2 != expected
            stats["words"] += 1
            if not expected:
                value = reduce_low(coeff, pivots)
                if value:
                    pivots[(value & -value).bit_length()-1] = value
            poly = seven_twice(poly)
        head = thirteen(thirteen(head, 1), 13)

    maximal = reduce_low(combine(phi, short[1]), pivots)
    assert maximal
    first = 1+24*((maximal & -maximal).bit_length()-1)
    minimum = 1+24*((degree+6)//7)
    assert minimum <= first <= 8*degree+17
    if j < 32:
        assert first == {1: 25, 2: 49, 4: 73, 8: 265, 16: 889}[j]
    direct(j, coeffs, short[1], stats)
    print("J", j, "rank", len(pivots)+1, "minimum/first", minimum, first,
          "step gap", (first-minimum)//24, "weight", coeffs.bit_count(), dict(stats))


if __name__ == "__main__":
    for j in (1, 2, 4, 8, 16, 32):
        orbit(j)
