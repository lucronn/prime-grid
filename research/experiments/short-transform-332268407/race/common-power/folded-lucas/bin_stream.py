"""Exact controls for the translated-root matrices and streaming bounds."""

from collections import Counter
from itertools import combinations, combinations_with_replacement
from math import isqrt, prod


def check_grid(p, m, bins, target, scale, offset):
    """Use integral bin scores scaled by bins, including a zero dummy at p."""
    assert (p + 1) % (1 << m) == 0
    assert all(p % d for d in range(2, isqrt(p) + 1))
    scores = []
    labels = []
    columns = [[] for _ in range(p)]
    for t in range(p):
        j = 2 * bins * min(t, p - t) // p
        scores.append(bins * (j == target) - 1)
        x = (scale * t * t + offset) % p
        labels.append(x)
        columns[x].append(t)
    signal = [sum(scores[t] for t in roots) for roots in columns] + [0]
    assert abs(sum(scores)) <= 2 * bins
    for start in range(m):
        for end in range(start + 1, m + 1):
            inverse = pow(1 << end, -1, p)
            step = (p + 1) >> (end - start)
            for x in range(p):
                word = (x >> start) % (1 << (end - start))
                assert (x * inverse % p) // step == word

    pairs = moments = 0
    for i, j in combinations(range(m), 2):
        mask = (1 << i) + (1 << j)
        shifts = [0, 1 << i, 1 << j, mask]
        rows = [x for x in range(p + 1) if x & mask == 0]
        assert len(rows) * len(shifts) == p + 1
        for u, v in combinations(shifts, 2):
            gram = sum(signal[x + u] * signal[x + v] for x in rows)
            delta = v - u
            hyperbola = 0
            for s in range(1, p):
                t = (delta * pow(scale * s, -1, p) - s) * pow(2, -1, p) % p
                if labels[t] & mask == u and labels[t] + delta < p:
                    hyperbola += scores[t] * scores[(t + s) % p]
            assert gram == hyperbola
            pairs += 1

        # Group equal shifts in the complete fourth moment. The exact
        # multiplicity at a zero root is one even for a repeated shift.
        for indices in combinations_with_replacement(shifts, 4):
            multiplicities = Counter(indices)
            if 1 not in multiplicities.values():
                continue
            correction = 0
            for x in range(p):
                direct = prod(signal[(x + h) % p] for h in indices)
                grouped = 1 << (4 - len(multiplicities))
                for h, r in multiplicities.items():
                    roots = columns[(x + h) % p]
                    grouped *= sum(scores[t] ** r for t in roots)
                if direct != grouped:
                    assert (offset - x) % p in multiplicities
                    correction += abs(direct - grouped)
            assert correction <= 64 * bins**4
            moments += 1
    return pairs, moments


def pass_limits():
    log_p_floor = 332_192_838
    high_bits = 71
    qubits = 4096
    for name, bits, intervals, gain in (
        ("any bit order", 83_048_128, None, 20_762_032),
        ("any word order", 67_708_032, 1_057_938, 33_854_016),
        ("monotone", 83_048_128, 1, 41_524_064),
    ):
        if intervals is None:
            assert 130 + 2 * bits < log_p_floor // 2
            assert 4 * gain == bits and 49 < 3**4
            assert 2 + gain < log_p_floor // 2
        else:
            assert bits % 64 == 0 and intervals in (1, bits // 64)
            assert 65 + 29 * intervals + 2 * bits < log_p_floor // 2
            assert 2 * gain == bits and 5 < 4**2
        # Squared gap with the normalization (1+1/p)^2 < 2, K <= 65536,
        # free high bits and operator norm at most 4 times 2^(-gain).
        threshold = gain - 64
        assert 1 + 16 + high_bits + 4 + 2 * (threshold - gain) <= -36
        crossings = threshold // qubits
        repeated = (crossings + 1) // 2 + 1
        reverse = crossings + 1
        assert (2 * repeated - 3) * qubits <= threshold < (2 * repeated - 1) * qubits
        assert (reverse - 1) * qubits <= threshold < reverse * qubits
        print(f"{name}: {repeated:,} same-direction or {reverse:,} alternating passes")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    pairs = moments = 0
    for p, m in ((47, 4), (127, 7), (191, 6)):
        for setting in ((4, 0, 1, 0), (8, 5, 3, 7), (8, 7, -5, p // 3)):
            a, b = check_grid(p, m, *setting)
            pairs += a
            moments += b
    print(f"{pairs:,} Gram entries and {moments:,} fourth-moment terms verified")
    pass_limits()
