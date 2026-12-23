"""Check repeated-squaring proof points backward for units and forward for accuracy."""

import argparse
from collections import Counter
from functools import lru_cache
from itertools import pairwise, product
from math import gcd

from mersenne_geometric_checks import chain, comparison, counts, rows
from mersenne_proof_power import proof_points


@lru_cache(maxsize=128)
def plan(block, k, shift):
    """Choose a clean run of ones to reuse, at 1.5 square times per product."""
    if block < 2 or not 0 <= k < block or shift <= k:
        raise ValueError("invalid direct row")

    def price(width):
        copies, tail = divmod(block - k, width)
        # Binary construction, remaining copies, single bits, one seed multiply.
        products = width.bit_length() + width.bit_count() - 2 + copies + tail
        extra = max(0, shift - (block - width))
        return 2 * extra + 3 * products, extra, products, width

    _, extra, products, width = min(price(w) for w in range(1, block - k + 1))
    return width, block - 1 + extra, products


def direct(acc, seed, k, shift, block, modulus):
    """Compute acc**(2**block - 2**k) * seed**(2**shift) without division."""
    width, squares, products = plan(block, k, shift)
    copies, tail = divmod(block - k, width)
    # Build R_m = acc**(2**m - 1) without incorporating the seed.
    cached = acc
    size = 1
    used = 0
    for bit in bin(width)[3:]:
        cached = pow(cached, 1 << size, modulus) * cached % modulus
        size *= 2
        used += 1
        if bit == "1":
            cached = cached * cached * acc % modulus
            size += 1
            used += 1
    assert size == width

    value = cached
    remaining = block - width
    extra = max(0, shift - remaining)
    if shift >= remaining:
        value = value * pow(seed, 1 << extra, modulus) % modulus
        used += 1
    # Inject the seed exactly 'shift' squares before the end, even inside a run.
    for i in range(copies - 1 + tail):
        step, factor = (width, cached) if i < copies - 1 else (1, acc)
        after = remaining - step
        if after <= shift < remaining:
            value = pow(value, 1 << (remaining - shift), modulus) * seed % modulus
            remaining = shift
            used += 1
        value = pow(value, 1 << (remaining - after), modulus) * factor % modulus
        remaining = after
        used += 1
    assert remaining == k and used == products and squares == block - 1 + extra
    return pow(value, 1 << k, modulus)


def checks(samples, modulus, first, block):
    """Two direct rows and one ordinary row. Odd spacing is for adverse tests only."""
    seed, *inside, terminal = samples
    for k in range(3):
        acc = inside[0]
        for x in inside[1:]:
            acc = pow(acc, 1 << k, modulus) * x % modulus
        if k == 2:
            yield comparison(acc, seed, terminal, k, first, block, len(inside), modulus)
        else:
            shift = first + k * len(inside)
            rhs = direct(acc, seed, k, shift, block, modulus)
            expected = pow(acc, (1 << block) - (1 << k), modulus)
            assert rhs == expected * pow(seed, 1 << shift, modulus) % modulus
            yield terminal, rhs


def failures(samples, modulus, first, block):
    return [k for k, (x, y) in enumerate(checks(samples, modulus, first, block)) if x != y]


def segment(seed, modulus, length, block):
    """Reproduce one clean span. Keep all points provisional until the final unit check."""
    if block < 2 or block % 2 or length < 1:
        raise ValueError("need even spacing and positive length")
    if length <= block:
        return pow(seed, 1 << length, modulus)
    first = (length - 1) % block + 1
    samples = [seed, pow(seed, 1 << first, modulus)]
    for _ in range(first, length, block):
        samples.append(pow(samples[-1], 1 << block, modulus))
    if failures(samples, modulus, first, block):
        raise ArithmeticError("retry from a trusted point")
    return samples[-1]


def tiny_spans(seed, modulus, first):
    """All T=3 spans subject to two wrong transitions and one lost comparison."""
    for triple in product(range(modulus), repeat=3):
        samples = (seed,) + triple
        wrong = sum(y != pow(x, 1 << first if j == 0 else 16, modulus)
                    for j, (x, y) in enumerate(pairwise(samples)))
        if wrong <= 2 and len(failures(samples, modulus, first, 4)) <= 1:
            yield triple


def exhaustive():
    stats = Counter()
    for modulus in (5, 7, 8, 10, 11, 14, 25):
        for a, b in product((1, 2), repeat=2):
            target = pow(3, 1 << (a + 8), modulus)
            final = pow(target, 1 << (b + 8), modulus)
            starts = {}
            for prefix in tiny_spans(3, modulus, a):
                middle = prefix[-1]
                if middle not in starts:
                    starts[middle] = list(tiny_spans(middle, modulus, b))
                for suffix in starts[middle]:
                    stats["paired"] += 1
                    if gcd(suffix[-1], modulus) != 1:
                        continue
                    assert middle == target and suffix[-1] == final
                    assert all(gcd(x, modulus) == 1 for x in prefix + suffix)
                    stats["unit terminal"] += 1
    assert stats == {"paired": 120512, "unit terminal": 4432}
    print("two spans with up to one lost row in each", dict(stats))


def power_controls():
    """Compare short, split and surplus seed shifts using arbitrary residues."""
    tested = 0
    for block in (*range(2, 26, 2), 896, 1024, 1056):
        for k in (0, 1):
            shifts = {k + 1, block // 2 + 1, block - 1, block, block + 1, 2 * block + 3}
            for shift in sorted(shifts):
                if shift <= k:
                    continue
                for modulus in (8, 9, 35, 127):
                    values = (0, 1, 2, 3, 5, 7, modulus - 1)
                    for acc, seed in product(values, repeat=2):
                        rhs = pow(acc, (1 << block) - (1 << k), modulus)
                        want = rhs * pow(seed, 1 << shift, modulus) % modulus
                        assert direct(acc, seed, k, shift, block, modulus) == want
                        tested += 1
    print("direct powers", tested)


def adverse():
    first = [3, 81, 639]
    exact = [639, 968, 929]
    forged = [639, 623, 9]
    assert segment(3, 2047, 6, 4) == first[-1]
    assert segment(first[-1], 2047, 5, 4) == exact[-1]
    assert exact[-1] == pow(3, 1 << 11, 2047)
    assert list(rows(forged, 2047, 1, 4)) == [(x, x) for x in (1513, 979, 1869)]
    assert list(checks(forged, 2047, 1, 4))[:2] == [(9, 1780)] * 2
    forged[-1] = 1780
    assert not failures(forged, 2047, 1, 4) and gcd(forged[-1], 2047) > 1

    good = chain(35, 1, 4, 6, {})
    damaged = [3] + [x * 15 % 35 for x in good[1:-1]] + [(good[-1] + 7) % 35]
    assert list(rows(damaged, 35, 1, 4)) == [(15, 15)] * 3
    assert failures(damaged, 35, 1, 4) == [0, 1]

    for modulus, block, errors, lost in (
        (31, 3, {1: 2, 3: 16}, 1),
        (127, 4, {4: 3, 5: 80, 6: 9}, 2),
    ):
        samples = chain(modulus, 1, block, 6, errors)
        assert samples[-1] != chain(modulus, 1, block, 6, {})[-1]
        assert failures(samples, modulus, 1, block) == [lost]
    print("rejected false 9 and modulo-35 case, reproduced nonunit, odd and third-error limits")


def costs(length, block):
    n, rem = divmod(length - 1, block)
    if block % 2 or n < 1:
        raise ValueError("need an even block shorter than the span")
    first = rem + 1
    squares = 3 * (n - 1) + 2 + max(block, first + 2 * n)
    products = 3 * (n - 1) + 2
    for k in (0, 1):
        _, extra, multiplies = plan(block, k, first + k * n)
        squares += extra
        products += multiplies
    return squares, products


def schedules():
    stats = Counter()
    for exponent, block in ((408944629, 1056), (389151821, 1024), (332268407, 896)):
        points = [0] + proof_points(exponent, 10)
        lengths = Counter(y - x for x, y in pairwise(points))
        totals = Counter()
        for length, freq in lengths.items():
            n, rem = divmod(length - 1, block)
            first = rem + 1
            sq, mul = costs(length, block)
            old_sq, old_mul = counts(length, block)
            totals[sq, mul] += freq
            for modulus in (31, 35, 127, 2047, 8191):
                exact = segment(3, modulus, length, block)
                assert exact == pow(3, 1 << length, modulus)
                stats["clean"] += 1
                for i, j in ((1, n + 1), (1, 2), (n, n + 1), (n // 2, n + 1)):
                    for factor in (2, modulus - 1):
                        faults = {i: factor, j: pow(factor, -1, modulus)}
                        samples = chain(modulus, first, block, n + 1, faults)
                        bad = failures(samples, modulus, first, block)
                        if samples[-1] != exact:
                            assert bad == [1, 2]
                            stats["wrong"] += 1
                        else:
                            stats["healed"] += 1
                            stats["healed all pass"] += not bad
            assert sq == old_sq - 3 and mul > old_mul
        work = sum((sq + 1.5 * mul) * freq for (sq, mul), freq in totals.items())
        print("p", exponent, "B", block, "counts", dict(totals), "extra", f"{work/exponent:.6%}")
    print("actual proof spacings on small moduli", dict(stats))


def price():
    """Apply the incremental arithmetic to the previous T4 receipt, entirely offline."""
    from statistics import mean

    import mersenne_geometric_t4 as geometric
    import mersenne_native_t4 as native_t4

    spans = native_t4.inspect_run(native_t4.GEOMETRIC_RUN)
    _, separate, triple = geometric.projected_spans(*spans)
    _, samples, _, _, (merge, unit_test) = spans
    ms = mean(row[0] for row in samples[2]) / geometric.CHUNK
    squares, products = costs(399360, 1056)
    old_squares, old_products = counts(399360, 1056)
    # The prior GPU time excludes the CPU merge counted by counts().
    extra = ms * (squares - old_squares + 1.5 * (products - old_products + 1))
    batch = triple + (23 * merge + unit_test) / 8
    print(f"incremental arithmetic {extra:.4f} ms/span")
    early = []
    for baseline, data in zip((separate, triple), samples[1:]):
        # Six gaps of 1,056 steps become 378, keeping setup and verification fixed.
        first_third = 3 * sum(row[0] for row in data[:12])
        early.append(baseline + 63 * (first_third - sum(row[0] for row in data)))
    for label, charge in (("unit hit", 0), ("exact negative", unit_test / 1024)):
        total = triple + extra + charge
        print(label, f"{total/1000:.4f} s/span, saving vs 11M {1-total/separate:.4%}, "
              f"vs eight-span batch {1-total/batch:.4%}, "
              f"early vs 11M {1-(early[1]+extra+charge)/early[0]:.4%}")


def native():
    from mersenne_gerbicz_cadence import controls

    def replay(seed, modulus, length, spacing):
        return segment(seed, modulus, length, 6 if spacing == 7 else 4)

    controls(replay)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--proofs", action="store_true")
    parser.add_argument("--price", action="store_true", help="read the archived T4 receipt")
    args = parser.parse_args()
    power_controls()
    adverse()
    exhaustive()
    schedules()
    if args.proofs:
        native()
    if args.price:
        price()
