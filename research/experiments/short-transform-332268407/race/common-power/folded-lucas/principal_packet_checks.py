"""Check the scale parameters and loss from linear sketches of independent states."""

import json
from collections import Counter
from itertools import product
from pathlib import Path

from flint import fmpz, fmpz_poly

from principal_mersenne import individual, pooled


def check_winners():
    examples = [
        ([89, 107], [89, 107]),
        ([107, 127], [107, 127]),
        ([127, 131, 137, 139], [127]),
        ([149, 151, 157], []),
        ([607, 613, 617, 619, 631, 641, 643, 647], [607]),
        ([2203, 2207], [2203]),
        ([4421, 4423], [4423]),
    ]
    for exponents, expected in examples:
        assert all(fmpz(p).is_prime() for p in exponents)
        assert individual(exponents) == expected
        value = 1
        for p in expected:
            value *= (1 << p) - 1
        assert pooled(exponents)[0] == value
    print("Verified", len(examples), "complete Lucas batches with FLINT")


def check_offsets():
    primes = [p for p in range(332_192_809, 332_268_408, 2) if fmpz(p).is_prime()]
    print(len(primes), "prime exponents")
    z = fmpz_poly([0, 1])
    for k in (2, 4, 8):
        windows = [primes[i:i+k] for i in range(0, len(primes) - k + 1, k)]
        windows.sort(key=lambda w: w[-1] - w[0])
        for window in [windows[0], windows[len(windows) // 2]]:
            offsets = [window[-1] - p for p in reversed(window)]
            q = fmpz_poly([1])
            for d in offsets:
                q *= z - (1 << d)
            rows = [z**j % q for j in range(k, 2 * k)]
            bound = 1 + max(sum(abs(row[i]) for row in rows) for i in range(k))
            # gap / V^k <= sum_i 2^offset_i / V.
            assert (4 * bound * sum(1 << d for d in offsets)).bit_length() <= 8191
            print("top", window[-1], "offsets", offsets, "carry bits", bound.bit_length())


def check_sketches():
    """Enumerate all two-output linear maps on four ternary components."""
    states = list(product(range(3), repeat=4))
    # The same answer must hold on every fiber, even if its output is recoded.
    values = {row: [sum(a * b for a, b in zip(row, state)) % 3 for state in states]
              for row in states}
    counts = Counter()
    for first, second in product(states, repeat=2):
        words = list(zip(values[first], values[second]))
        law = Counter(words)
        rank = {1: 0, 3: 1, 9: 2}[len(law)]
        visible = 0
        for i in range(4):
            hits = Counter(word for state, word in zip(states, words) if state[i] == 0)
            if hits.keys() != law.keys():
                visible += 1
            else:
                assert all(3 * hits[w] == n for w, n in law.items())
        assert visible <= rank
        counts[rank, visible] += 1
    print("Maps by (rank, visible coordinates)", sorted(counts.items()))


def traffic():
    source = Path(__file__).resolve().parents[2] / "broad-screen/cuda/summary.json"
    report = json.loads(source.read_text())
    p = report["trials"][0]["exponent"]
    budget = report["one_year_seconds_per_input"]
    data = p * p / 4
    print("Traffic per input, decimal PB", data / 1e15)
    print("Required decimal PB/s", data / budget / 1e15)
    print("Multiple of assumed 320 GB/s", data / budget / 320e9)


if __name__ == "__main__":
    check_winners()
    check_offsets()
    check_sketches()
    traffic()
