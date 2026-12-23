"""Certify several consecutive proof points with two direct rows and odd-parity labels."""

from collections import Counter
from itertools import combinations, pairwise, product
from math import gcd, isqrt, log

from mersenne_direct_checks import costs
from mersenne_proof_power import proof_points


def subsets(size):
    """Each span gets a different odd-weight label, including span zero."""
    bits = size.bit_length() - 1
    if size < 2 or size != 1 << bits:
        raise ValueError("expected a power of two")
    labels = [i + ((1 - i.bit_count() % 2) << bits) for i in range(size)]
    return [[i for i, code in enumerate(labels) if (code >> j) & 1] for j in range(bits + 1)]


def accumulate(span, k, modulus):
    value = span[1]
    for sample in span[2:-1]:
        value = pow(value, 1 << k, modulus) * sample % modulus
    return value


def run_power(value, length, modulus):
    """Return value raised to 2**length - 1."""
    result = value
    bits = 1
    for bit in bin(length)[3:]:
        result = pow(result, 1 << bits, modulus) * result % modulus
        bits *= 2
        if bit == "1":
            result = result * result % modulus * value % modulus
            bits += 1
    return result


def seed_products(spans, offsets, modulus):
    """Shift every seed by its offset. The second output omits one copy of each internal boundary."""
    groups = {}
    for span, offset in zip(spans, offsets, strict=True):
        seed = span[0]
        groups[offset] = groups[offset] * seed % modulus if offset in groups else seed
    peak = max(groups)
    suffix = groups[peak]
    if peak == 0:
        return suffix, spans[0][0]
    adjusted = suffix
    for j in range(peak - 1, 0, -1):
        if j in groups:
            suffix = suffix * groups[j] % modulus
        adjusted = adjusted * adjusted % modulus * suffix % modulus
    if 0 in groups:
        suffix = suffix * groups[0] % modulus
    return suffix * adjusted % modulus, spans[0][0] * adjusted % modulus


def direct_row(spans, gaps, block, k, modulus):
    n = len(spans[0]) - 2
    h = min(gaps) + k*n
    acc = 1
    for span in spans:
        acc = acc * accumulate(span, k, modulus) % modulus
    seeds, reduced = seed_products(spans, [a - min(gaps) for a in gaps], modulus)
    factor = run_power(seeds, h, modulus) * reduced % modulus
    clean = run_power(acc, block - k, modulus)
    value = pow(clean, 1 << k, modulus) * factor % modulus
    # Independent exponent expression, including nonunits. No modular cancellation.
    reference = pow(acc, (1 << block) - (1 << k), modulus)
    for i, (span, a) in enumerate(zip(spans, gaps, strict=True)):
        reference = reference * pow(span[0], (1 << (a + k*n)) - int(i > 0), modulus) % modulus
    assert value == reference
    return value == spans[-1][-1]


def subset_row(spans, gaps, block, selected, modulus):
    a = min(gaps[i] for i in selected)
    buckets = {}
    acc = ends = 1
    for i in selected:
        span = spans[i]
        acc = acc * accumulate(span, 0, modulus) % modulus
        gap = gaps[i]
        buckets[gap] = buckets[gap] * span[0] % modulus if gap in buckets else span[0]
        ends = ends * span[-1] % modulus
    peak = max(buckets)
    seeds = buckets[peak]
    for j in range(peak - 1, a - 1, -1):
        seeds = seeds * seeds % modulus
        if j in buckets:
            seeds = seeds * buckets[j] % modulus
    left = acc * ends % modulus
    right = pow(acc, 1 << (block - a), modulus) * seeds % modulus
    return left == pow(right, 1 << a, modulus)


def rows(spans, gaps, block, modulus):
    if block < 4 or block % 2 or not all(1 <= a <= block for a in gaps):
        raise ValueError("need even spacing at least four and positive first gaps")
    if (len(spans) != len(gaps) or len(spans[0]) < 3
            or any(x[-1] != y[0] or len(x) != len(y) for x, y in pairwise(spans))):
        raise ValueError("need consecutive spans with a common block count")
    for k in (1, 2):
        yield direct_row(spans, gaps, block, k, modulus)
    for selected in subsets(len(spans)):
        yield subset_row(spans, gaps, block, selected, modulus)


def trajectory(modulus, gaps, block, n, faults):
    """Each nonzero additive error makes exactly one transition invalid."""
    value = 3
    spans = []
    for i, first in enumerate(gaps):
        span = [value]
        for j in range(n + 1):
            shift = first if j == 0 else block
            value = (pow(value, 1 << shift, modulus) + faults.get(i*(n+1) + j, 0)) % modulus
            span.append(value)
        spans.append(span)
    return spans


def trials():
    gaps, block, n = (1, 4, 2, 3), 4, 2
    for modulus in (5, 8, 14, 25):
        exact = trajectory(modulus, gaps, block, n, {})
        stats = Counter()
        for count in range(3):
            for places in combinations(range(len(gaps)*(n+1)), count):
                for deltas in product(range(1, modulus), repeat=count):
                    spans = trajectory(modulus, gaps, block, n, dict(zip(places, deltas)))
                    stats["cases"] += 1
                    if gcd(spans[-1][-1], modulus) != 1:
                        continue
                    stats["unit"] += 1
                    failed = list(rows(spans, gaps, block, modulus)).count(False)
                    if failed <= 1:
                        stats["survive"] += 1
                        assert all(s[-1] == t[-1] for s, t in zip(spans, exact))
                        assert all(gcd(x, modulus) == 1 for s in spans for x in s)
                    if any(s[-1] != t[-1] for s, t in zip(spans, exact)):
                        stats["wrong"] += 1
                        assert failed >= 2
        print("modulus", modulus, dict(stats))

    # A zero divisor can pass every equality with a wrong nonzero endpoint.
    damaged = trajectory(14, gaps, block, n, {10: 7 - 11})
    assert damaged[-1][-1] == 7 and all(rows(damaged, gaps, block, 14))

    # Two negative boundary signs are invisible to both global checks.
    # The parity bit is needed if an ordinary subset row can be corrupted.
    modulus = 31
    exact = trajectory(modulus, gaps, block, n, {})
    errors = {2: -2 * exact[0][-1], 5: -2 * exact[1][-1]}
    changed = trajectory(modulus, gaps, block, n, errors)
    assert list(rows(changed, gaps, block, modulus)) == [True, True, False, True, False]
    print("two boundary signs caught, one missed comparison hides them without parity")
    signs = {3*i + 2: -2 * span[-1] for i, span in enumerate(exact)}
    changed = trajectory(modulus, gaps, block, n, signs)
    assert all(s[-1] != t[-1] for s, t in zip(changed, exact))
    assert all(rows(changed, gaps, block, modulus))
    print("four wrong boundaries passed outside the group fault limit")


def run_products(length):
    return length.bit_length() + length.bit_count() - 2


def charges(size, n, block, first, spread):
    """Upper prices using a common maximum offset spread for all subset rows."""
    d = size.bit_length()
    count = size // 2
    # Each ordinary row groups first-gap offsets, squaring between adjacent buckets.
    squares = d * (block + spread)
    products = d * (count * (n + 2) - 1)
    for k in (1, 2):
        h = first + k*n
        squares += k * size * (n - 1) + block - 1 + h - 1 + max(0, spread - 1)
        products += size*n - 1 + size - 1 + run_products(block - k) + run_products(h) + 2
        if spread:
            products += spread + 1
    return squares, products


def full_schedule(lengths, block, n):
    """Use exact powers at every sampled position on a small prime modulus."""
    modulus = 1_000_003
    assert all(modulus % k for k in range(2, isqrt(modulus) + 1))
    gaps = [length - n*block for length in lengths]
    step = 0
    spans = []
    for gap in gaps:
        positions = [step] + [step + gap + j*block for j in range(n + 1)]
        spans.append([pow(3, pow(2, j, modulus - 1), modulus) for j in positions])
        step = positions[-1]
    assert step == sum(lengths) and all(rows(spans, gaps, block, modulus))
    for i in (0, 1):
        wrong = modulus - spans[i][-1]
        spans[i][-1] = spans[i+1][0] = wrong
    assert list(rows(spans, gaps, block, modulus)).count(False) == 2


def prices(exponent, spacing):
    lengths = [b - a for a, b in pairwise([0] + proof_points(exponent, 10))]
    low, high = min(lengths), max(lengths)
    mean = exponent / len(lengths)
    reference = sum(sq + 1.5 * mul for sq, mul in (costs(x, spacing) for x in lengths)) / len(lengths)
    print("p", exponent, "single-span overhead", f"{reference/mean:.5%}")
    for size in (2, 4, 8, 16, 32, 64, 128, 256, 512, 1024):
        choices = []
        for block in range(32, 32769, 32):
            n = (low - 1) // block
            first = low - n*block
            if (high - 1) // block != n:
                continue
            # A group may omit the shortest span. Check every possible minimum
            # and bound the spread by the largest gap minus this minimum.
            sq, mul = charges(size, n, block, first, high - low)
            for gap in range(first + 1, first + high - low + 1):
                alt_sq, alt_mul = charges(size, n, block, gap, first + high - low - gap)
                sq, mul = max(sq, alt_sq), max(mul, alt_mul)
            work = (sq + 1.5 * mul) / size
            choices.append((work, block, n, first, sq, mul))
        work, block, n, first, sq, mul = min(choices)
        if size <= 8:
            gaps = [length - n*block for length in lengths[:size]]
            samples = trajectory(2047, gaps, block, n, {})
            assert all(rows(samples, gaps, block, 2047))
        if size == len(lengths):
            full_schedule(lengths, block, n)
        retry = (size - 1) * mean / log((mean + reference) / (mean + work))
        print("H", size, "B", block, "n", n, "a_min", first, "counts", sq, mul,
              "overhead", f"{work/mean:.5%}", "saving", f"{(reference-work)/(mean+reference):.5%}",
              "check saving", f"{1-work/reference:.4%}", "retry steps", round(retry))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    trials()
    prices(389151821, 1024)
    prices(408944629, 1056)
