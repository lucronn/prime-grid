"""Check weighted descent, including merging identical states modulo two."""

from functools import cache
from itertools import combinations
import json
from math import comb, isqrt
from pathlib import Path
import sys

from check import LANE, PRECISION, mask, next_layer


@cache
def survives(p, r):
    lucas = r & (p + r) == 0
    exact = p * comb(p + 2 * r, r) // (p + 2 * r)
    if lucas != bool(exact % 2):
        raise ArithmeticError("ballot coefficient mismatch")
    return lucas


def descend(m, u, stop):
    # Start with all shifts 4^a. Above layer m+3 only r=0 is possible
    # for the small controls u<=5.
    states = set()
    shift = 2
    while shift <= u << (m - 1):
        states.add((1, (u << (m - 1)) - shift))
        shift *= 4
    for j in range(m + 3, stop, -1):
        d = (1 << j) - 1
        remaining = set()
        for p, n in states:
            for r in range(n // d + 1):
                if survives(p, r):
                    remaining.symmetric_difference_update([(p + 2 * r, n - r * d)])
        states = remaining
    return states


def witnesses(m, u, stop):
    out = set()
    for bits in range(1 << (m - 2 - stop)):
        count = bits.bit_count()
        weight = bits << (stop + 1)
        out.add((1 + 2 * count, (u << (m - 1)) - 8 - weight + count))
    return out


def evaluate(layer, states):
    # Evaluate the merged sections independently by direct truncated powers.
    precision = 1 + max(n for p, n in states)
    if precision > PRECISION:
        raise ArithmeticError("increase control precision")
    keep = mask(precision)
    power = layer & keep
    step = power * power & keep
    current = 1
    value = 0
    for p, n in sorted(states):
        while current < p:
            power = power * step & keep
            current += 2
        value ^= power >> (LANE * n) & 1
    return value


def direct_parity(n):
    hits = 0
    for x in range(1, isqrt(n) + 1, 2):
        y = isqrt(n - x * x)
        hits += y > 0 and y % 2 == 0 and x * x + y * y == n
    return hits % 2


def study(m, layer):
    stop = m // 2
    pool = (1, 3, 5)
    rows = {u: descend(m, u, stop) for u in pool}
    required = {u: witnesses(m, u, stop) for u in pool}
    for u, states in rows.items():
        if evaluate(layer, states) != direct_parity(1 + (u << m)):
            raise ArithmeticError("two-square parity mismatch")
    results = []
    for size in range(1, len(pool) + 1):
        for subset in combinations(pool, size):
            combined = set()
            for u in subset:
                combined ^= rows[u]
            lower = size << (m - 2 - stop)
            expected = set.union(*(required[u] for u in subset))
            if len(expected) != lower or not expected <= combined:
                raise ArithmeticError("a unique path is missing")
            results.append(dict(u=list(subset), lower=lower, observed=len(combined)))
    return dict(m=m, stop=stop, cases=results)


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("use --record once or no argument to replay")
    layers = [1]
    for j in range(1, 6):
        layers.append(next_layer(layers[-1], j))
    results = [study(m, layers[m // 2]) for m in (8, 9, 10, 11)]
    output = Path(__file__).with_suffix(".json")
    if sys.argv[1:]:
        with output.open("x") as file:
            json.dump(results, file, indent=2)
            file.write("\n")
    if json.loads(output.read_bytes()) != results:
        raise ArithmeticError("recorded state counts changed")
    for result in results:
        print(result["m"], result["cases"][-1])
    print("checked ballot coefficients", survives.cache_info().currsize)
