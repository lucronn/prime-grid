"""Check every noncollinear box of 12 or more prime cells by reflection.

Complementing each digit pairs terms with a common sum. A fixed point
requires all radices odd, and is the middle term. Enumerate every such
subset, then divide its generating polynomial into geometric series.
"""
from collections import Counter, defaultdict
import csv
from itertools import combinations
from math import isqrt
from pathlib import Path


def trial_primes(end):
    limit = isqrt(end)
    sieve = bytearray([1]) * (limit + 1)
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            for composite in range(p*p, limit + 1, p):
                sieve[composite] = 0
    return [p for p in range(2, limit + 1) if sieve[p]]


def prime(n, divisors):
    for p in divisors:
        if p*p > n:
            break
        if n % p == 0:
            return False
    return n >= 2


def reflected(points):
    pairs = defaultdict(list)
    for x, y in combinations(sorted(points), 2):
        pairs[x + y].append((x, y))
    for total, choices in pairs.items():
        if len(choices) < 6:
            continue
        has_middle = total % 2 == 0 and total // 2 in points
        for size in range(12, 2 * len(choices) + 1 + has_middle):
            # A prime number of cells would require just one generator.
            if all(size % d for d in range(2, isqrt(size) + 1)):
                continue
            middle = (total // 2,) if size % 2 else ()
            if middle and not has_middle:
                continue
            for selection in combinations(choices, size // 2):
                low = tuple(x for x, y in selection)
                high = tuple(y for x, y in reversed(selection))
                yield low + middle + high


def formulas(exponents):
    # Normalize the smallest exponent to zero. The smallest positive
    # exponent must be the least generator. Try all possible radices.
    if len(exponents) == 1:
        yield ()
        return
    delta = exponents[1]
    for radix in range(2, len(exponents) + 1):
        if len(exponents) % radix:
            continue
        # Divide by 1 + z^delta + ... + z^((radix-1)*delta). Each
        # lowest remaining monomial must start a full block, since
        # all coefficients are one and no cancellation is allowed.
        unused = set(exponents)
        quotient = []
        for start in exponents:
            if start not in unused:
                continue
            block = range(start, start + radix*delta, delta)
            if not all(e in unused for e in block):
                break
            unused.difference_update(block)
            quotient.append(start)
        else:
            for tail in formulas(quotient):
                yield ((delta, radix),) + tail


def boxes(first, step, points):
    for values in reflected(points):
        row, col = points[values[0]]
        row2, col2 = points[values[1]]
        if all((row2-row)*(points[v][1]-col) == (col2-col)*(points[v][0]-row)
               for v in values[2:]):
            continue
        for moves in formulas([v - values[0] for v in values]):
            yield first, step, values, moves


def check():
    lines = []
    with Path(__file__).with_name("prime_thirteen.csv").open() as stream:
        for record in csv.DictReader(stream):
            first, step, last = (int(record[k]) for k in ("first", "step", "last"))
            assert first + (int(record["length"]) - 1)*step == last
            lines.extend((a, step) for a in range(first, last - 12*step + 1, step))
    assert len(lines) == len(set(lines)) == 596
    divisors = trial_primes(max(a + 12*d + 6 for a, d in lines))
    results = []
    for first, step in lines:
        points = {}
        for row in range(13):
            for col in range(-6, 7):
                value = first + row*step + col
                if prime(value, divisors):
                    points[value] = row, col
        assert all(first + r*step in points for r in range(13))
        results.extend(boxes(first, step, points))
    assert len(results) == len(set(results))
    return sorted(results)


def control():
    first, step = 5_141_592_503, 30_030
    diagonal = 4*step - 4
    points = {first + r*step + k*diagonal: (r + 4*k, -4*k)
              for r in (0, 1, 2, 3, 5, 6, 7, 8) for k in (0, 1)}
    divisors = trial_primes(max(points))
    assert len(points) == 16 and all(prime(v, divisors) for v in points)
    results = sorted(boxes(first, step, points))
    full = {moves for _, _, values, moves in results if len(values) == 16}
    assert ((step, 2), (2*step, 2), (diagonal, 2), (5*step, 2)) in full
    assert ((step, 4), (diagonal, 2), (5*step, 2)) in full
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    for title, matches in (("Control", control()), ("Census", check())):
        print(title, "sizes and generator counts",
              Counter((len(v), len(m)) for a, d, v, m in matches))
        distinct = {(a, d, v) for a, d, v, m in matches}
        print("Distinct boxes by size", Counter(len(v) for a, d, v in distinct))
        print("Windows", len({(a, d) for a, d, v in distinct}),
              "distinct prime sets", len({v for a, d, v in distinct}))
        for a, d, v, m in matches:
            if a == 14_933_623 or len(v) == 16:
                print(a, d, len(v), v[0], m)
