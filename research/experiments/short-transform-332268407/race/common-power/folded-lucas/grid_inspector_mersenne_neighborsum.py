"""Add the full Mersenne neighboring-address score by two odd summatory counts."""

import resource
from collections import defaultdict
from math import isqrt
from random import Random
from time import process_time

from flint import fmpz

from grid_inspector_mersenne_dyadic import depth, fold_bins
from grid_inspector_mersenne_foldsum import ll
from grid_inspector_mersenne_neighbors import explicit, random_weights, weight_sum
from grid_inspector_mersenne_subset import square_row


def packed(value):
    """Field addition becomes integer XOR in the common polynomial basis."""
    return sum(int(coefficient) << i for i, coefficient in enumerate(value.to_list()))


def score_table(weights, degree):
    """Score of one formal grid for each odd length modulo K."""
    length = 1 << len(weights)
    width = length * 8
    values = [packed(weight_sum(u, weights, degree)) for u in range(length)]
    address = [0] * width
    for r in range(1, width, 2):
        address[r] = values[-1]
        if r % 8 == 7:
            u = r >> 3
            address[r] ^= values[u] ^ values[(u + 1) % length]
    table = [0] * width
    for d in range(1, width, 2):
        step = pow(-d, -1, width)
        for i in range(d):
            table[d] ^= address[i * step % width]
    return table


def prefixes(table, start, stride):
    """One row per odd multiplier, two complete periods for the upper limit."""
    width = len(table)
    partial = {}
    for a in range(1, width, 2):
        row = [0] * (2 * width)
        value = 0
        for i in range(start, 2 * width, stride):
            value ^= table[a * i % width]
            for j in range(i, min(i + stride, 2 * width)):
                row[j] = value
        assert not value
        partial[a] = row
    return partial


def odd_squarefree(limit):
    allowed = bytearray([1]) * (limit + 1)
    for a in range(3, isqrt(limit) + 1, 2):
        square = a * a
        for n in range(square, limit + 1, 2 * square):
            allowed[n] = 0
    return [a for a in range(1, limit + 1, 2) if allowed[a]]


def small_i(x, cutoff, width, by_three, valid):
    """For each i through cutoff sum the j,k hyperbola by the smaller coordinate."""
    answer = 0
    for i in valid:
        if i > cutoff:
            break
        limit = x // i
        pivot = isqrt(limit)
        row = by_three[i % width]
        for j in range(3, pivot + 1, 4):
            if ((limit // j + 1) // 2) & 1:
                answer ^= row[j % (2 * width)] ^ row[(j - 1) % (2 * width)]
        base = row[pivot % (2 * width)]
        for k in range(1, pivot + 1, 2):
            answer ^= row[(limit // k) % (2 * width)] ^ base
    return answer


def slab(low, queries, scale, table, odd, valid):
    """XOR the squarefree prefixes of lengths in [low, 2*low)."""
    width = len(table)
    split = low // scale
    # The large square terms are sparse. Repeated events cancel in pairs.
    events = set()
    direct = []
    for t in valid:
        square = t * t
        if square >= 2 * low:
            break
        if t <= split:
            direct.append(square)
        else:
            for i in range(square, 2 * low, 2 * square):
                if i in events:
                    events.remove(i)
                else:
                    events.add(i)
    pending = iter(sorted(events))
    event = next(pending, 2 * low)
    accumulated = [0] * width
    result = 0
    for upper, a in sorted(queries):
        while event <= upper:
            for b in range(1, width, 2):
                accumulated[b] ^= table[b * event % width]
            event = next(pending, 2 * low)
        result ^= accumulated[a]
        for square in direct:
            if square > upper:
                break
            result ^= odd[a * square % width][(upper // square) % (2 * width)]
    return result


def summatory(x, cutoff, table, odd, by_three, valid, *, small=small_i):
    width = len(table)
    answer = small(x, cutoff, width, by_three, valid)
    # The remaining i exceed cutoff. Group all upper endpoints by dyadic scale.
    groups = defaultdict(list)
    lower = [0] * width
    for a in range(1, width, 2):
        for i in valid:
            if i > cutoff:
                break
            lower[a] ^= table[a * i % width]
    bound = x // (cutoff + 1)
    count = 0
    for j in range(3, bound + 1, 4):
        a = j % width
        for k in range(1, bound // j + 1, 2):
            upper = x // (j * k)
            low = 1 << (upper.bit_length() - 1)
            groups[low].append((upper, a))
            answer ^= lower[a]
            count += 1
    scale = max(1, isqrt(x // width))
    for low, queries in groups.items():
        answer ^= slab(low, queries, scale, table, odd, valid)
    return answer, count


def evaluate(m, table):
    cutoff = int(fmpz(m - 1).root(3)) + 1
    valid = odd_squarefree(max(cutoff, isqrt(m)))
    odd = prefixes(table, 1, 2)
    by_three = prefixes(table, 3, 4)
    top, q1 = summatory(m, cutoff, table, odd, by_three, valid)
    bottom, q2 = summatory(m - 1, cutoff, table, odd, by_three, valid)
    return top ^ bottom, q1 + q2


def check_prefixes():
    rng = Random(9850)
    tests = 0
    for h in range(3, 8):
        width = 1 << h
        table = [rng.getrandbits(51) for _ in range(width)]
        odd = prefixes(table, 1, 2)
        by_three = prefixes(table, 3, 4)
        limit = 4100
        valid = odd_squarefree(isqrt(limit))
        # Literal triple counts check both prefixes independently of the final decision.
        deltas = [0] * (limit + 1)
        for i in range(1, limit + 1, 2):
            if any(i % (b * b) == 0 for b in range(3, isqrt(i) + 1, 2)):
                continue
            for j in range(3, limit // i + 1, 4):
                for index in range(i * j, limit + 1, 2 * i * j):
                    deltas[index] ^= table[i * j % width]
        expected = 0
        for x in range(1, limit + 1):
            expected ^= deltas[x]
            if x <= 96 or x % 31 == 0 or x >= 4095:
                cutoff = int(fmpz(x - 1).root(3)) + 1
                actual, _ = summatory(x, cutoff, table, odd, by_three, valid)
                assert actual == expected, (x, width, actual, expected)
                tests += 1
    print("Literal prefix checks", tests)


def run():
    rng = Random(32911)
    for p in range(9, 24, 2):
        m = (1 << p) - 1
        prime = bool(fmpz(m).is_prime())
        assert prime == bool(ll(p))
        h = depth(p)
        weights = random_weights(h - 3, rng)
        degree = min(len(weights), (1 + p // 2).bit_length() - 1)
        start = process_time()
        table = score_table(weights, degree)
        result, queries = evaluate(m, table)
        mid = process_time()
        bins = fold_bins(square_row(m), p, h)
        expected = packed(explicit(bins, h, weights, degree))
        end = process_time()
        assert result == expected
        assert prime == (result == 0)
        print(
            "p, pass, prefix queries, cumulative and row ms",
            p,
            prime,
            queries,
            round(1000 * (mid - start), 3),
            round(1000 * (end - mid), 3),
        )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (10, 11))
    start = process_time()
    check_prefixes()
    run()
    print("CPU seconds", process_time() - start)
