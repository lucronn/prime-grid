"""Check interpolation degrees and bounded-weight compression at Lucas step 28."""

from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import combinations, product
from math import prod
from pathlib import Path
import re
from time import process_time

import numpy as np
from flint import ctx, fmpz


ARCHIVE = Path(__file__).with_name("grid_census_20261219")
LENGTH = 510_018_945
BOTTOM = 57_000_000
TOP = 178_000_000
# Count, unique lower node, auxiliary prime.
PAIRS = [
    (2_329_806, 510_000_317, 224_161_771),
    (2_328_349, 332_211_157, 58_894_313),
    (727_184, 332_217_841, 18_479_411),
]


def trace(n):
    value = fmpz(4)
    for _ in range(n):
        value = value * value - 2
    return value


def check_values():
    # One common integer. No candidate-size modular squaring loops are needed.
    value = trace(28)
    assert value.bit_length() == LENGTH
    for count, a, ell in PAIRS:
        b = a + 2 * ell
        assert fmpz(ell).is_prime() and LENGTH < 2 * a - 1
        quotients = [int((value >> p) % ell) for p in (a, b)]
        ma, mb = [(pow(2, p, ell) - 1) % ell for p in (a, b)]
        differences = [((quotients[0] + i)*ma - (quotients[1] + j)*mb) % ell
                       for i, j in product(range(2), repeat=2)]
        assert all(differences)
        print("Count, pair, prime, floors, possible differences", count, (a, b), ell,
              quotients, differences)


def labels():
    files = sorted(ARCHIVE.glob("rows*.csv.gz"))
    files += [ARCHIVE / (name + ".csv.gz") for name in ("short", "tf77", "deep", "pm1", "tail78")]
    chunks = []
    for path in files:
        body = decompress(path.read_bytes())
        tokens = re.findall(rb"^(\d+),", body, flags=re.MULTILINE)
        chunks.append(np.fromiter(map(int, tokens), dtype="<u4"))
    values = np.unique(np.concatenate(chunks))
    assert len(values) == 2_329_806 and np.all(values % 2 == 1)
    assert sha256(values).hexdigest() == (
        "2790562c747e6e7b0054112f1de70ab4cefaf7f29b69e273be6886fa96684f11")
    return values


def check_nodes(values):
    for count, a, ell in PAIRS:
        nodes = values[:count]
        assert int(nodes[-1]) - int(nodes[0]) < 4 * ell
        # All nodes are odd, so any collision must have gap exactly 2*ell.
        start = int(nodes.searchsorted(int(nodes[0]) + 2*ell))
        possible = nodes[start:] - 2*ell
        matched = possible[nodes[np.searchsorted(nodes, possible)] == possible]
        assert matched.tolist() == [a]
        print("Exact interpolation degree", count - 1)


def check_window(nodes, lo, hi, expected):
    window = nodes[nodes.searchsorted(lo):nodes.searchsorted(hi, side="right")]
    assert len(window) == expected
    width = (hi - lo) // 2
    assert width + 1 <= 2**24
    assert 23 * width + LENGTH - lo + 2 < lo
    assert LENGTH - 1 - hi > BOTTOM + 1
    print("Window and minimum coefficient count", (lo, hi), len(window))


def dictionary(nodes, choices):
    counts = np.bincount(np.diff(nodes).astype(np.int64))
    pmin, pmax = int(nodes[0]), int(nodes[-1])
    for cap, bits, expected in choices:
        sizes = [(min(int(gap), cap), int(counts[gap])) for gap in np.flatnonzero(counts)]
        exponent = sum(w * count for w, count in sizes)
        total = sum((2**w - 1) * count for w, count in sizes)
        length = total.bit_length()
        assert length + BOTTOM + 1 < LENGTH - 1 - pmax
        assert length + 1 + LENGTH - pmin < TOP <= pmin
        bound = -(-(exponent - length) // (length + bits + 1))
        assert bound == expected
        print("Cap, weight bits, input bits, sum bits, minimum dictionary", cap, bits,
              exponent, length, bound)


def small_controls():
    values = {}
    for p in (83, 89, 97, 101, 103):
        modulus = (1 << p) - 1
        x = 4
        for _ in range(6):
            x = (x*x - 2) % modulus
        assert x == trace(6) % modulus
        values[p] = x
    subsets = 0
    for size in range(2, len(values)+1):
        for group in combinations(values, size):
            weights = [Fraction(1, prod(p - q for q in group if p != q)) for p in group]
            leading = sum(w * values[p] for w, p in zip(weights, group))
            assert abs(leading) > 256 * sum(map(abs, weights))
            subsets += 1
    # The common offset disappears when the sum of the digits is fixed.
    keys = set()
    for digits in product(range(4), repeat=4):
        window_sum = sum(d * (x >> 8) for d, x in zip((0,) + digits, values.values()))
        keys.add((sum(digits), window_sum % (1 << 40)))
    assert len(keys) == 4**4
    print("Toy subsets and mixed-radix signatures", subsets, len(keys))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    started = process_time()
    small_controls()
    check_values()
    census = labels()
    dense = census[census < 450_000_000]
    plan = dense[dense <= 369_177_120]
    assert [len(census), len(dense), len(plan)] == [row[0] for row in PAIRS]
    check_nodes(census)
    check_window(dense, 421_112_516, 449_999_999, 572_400)
    check_window(plan, 352_263_397, 369_177_120, 335_398)
    dictionary(dense, [(43, 0, 1_088_815), (76, 64, 586_001)])
    dictionary(plan, [(38, 0, 346_754), (68, 64, 185_018)])
    print("CPU seconds", round(process_time() - started, 3))
