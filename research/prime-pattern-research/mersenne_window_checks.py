"""Test overlapping Gerbicz products for two bad blocks and one faulty check accumulator."""

import argparse
from collections import Counter
from itertools import combinations, pairwise
from math import gcd

from mersenne_proof_power import proof_points


# k information bits plus two check bits. The taps include bit k.
# Every period and every adjacent erasure are independently checked below.
TAPS = {6: 0x5B, 9: 0x2DB, 10: 0x56B, 11: 0xAAB}


def windows(k):
    """One period of overlapping (k + 3)-bit words, low bit first."""
    period = (1 << k) - 1
    state = 1
    bits = []
    for _ in range(period):
        bits.append(state & 1)
        high = (state & TAPS[k]).bit_count() & 1
        state = (state >> 1) | (high << (k-1))
    assert state == 1
    rows = k + 2
    words = [sum(bits[(j+i) % period] << i for i in range(rows+1)) for j in range(period)]
    mask = (1 << rows)-1
    assert all((u >> 1) == (v & mask) for u, v in pairwise(words + words[:1]))
    assert {w & period for w in words} == set(range(1, period+1))
    for offset in range(rows-1):
        kept = mask & ~(3 << offset)
        columns = {w & kept for w in words}
        assert 0 not in columns and len(columns) == period
    return words


def failures(samples, labels, rows, first, block, modulus):
    """Disjoint streaming accumulators. Only read a finished product during comparisons."""
    assert len(samples) == len(labels) + 1 and 1 <= first <= block
    if gcd(samples[0], modulus) != 1:
        raise ValueError("nonunit seed")
    products = [None]*(rows+1)
    for x, word in zip(samples[1:-1], labels[:-1], strict=True):
        for i in range(rows+1):
            if (word >> i) & 1:
                products[i] = x if products[i] is None else products[i]*x % modulus
    # Each internal sample occurs in multiple accumulators. One GCD suffices
    # for all of them and the terminal, with a previously trusted seed.
    combined = samples[-1]
    for i, value in enumerate(products):
        if value is None:
            products[i] = type(samples[0])(1)
        else:
            combined = combined*value % modulus
    if gcd(combined, modulus) != 1:
        raise ValueError("nonunit sample")
    failed = 0
    for i in range(rows):
        left = products[i]
        if (labels[-1] >> i) & 1:
            left = left*samples[-1] % modulus
        right = pow(products[i+1], 1 << (block-first), modulus)
        if (labels[0] >> i) & 1:
            right = right*samples[0] % modulus
        right = pow(right, 1 << first, modulus)
        if left != right:
            failed |= 1 << i
    return failed


def inject():
    """Generate actual sample chains, including inverse errors that cancel in one product."""
    words = windows(6)[:32]
    rows = 8
    mask = (1 << rows)-1
    outcomes = Counter()
    for modulus, invalid in ((127, 0), (2047, 23)):
        try:
            failures([3] + [invalid]*31 + [1], words, rows, 1, 1, modulus)
        except ValueError as error:
            assert str(error) == "nonunit sample"
            outcomes["nonunit rejected"] += 1
        else:
            raise AssertionError("accepted nonunit samples")
    for modulus in (31, 127, 2047):
        for first, block in ((1, 1), (2, 5), (7, 7)):
            # An ordinary Gerbicz comparison sees only the product of the local errors.
            def run(changes):
                samples = [3]
                for j in range(len(words)):
                    gap = first if j == 0 else block
                    next_x = pow(samples[-1], 1 << gap, modulus)
                    samples.append(next_x*changes.get(j, 1) % modulus)
                return failures(samples, words, rows, first, block, modulus), samples[-1]

            good, terminal = run({})
            assert not good
            for j in range(len(words)):
                syndrome, _ = run({j: 2})
                assert syndrome == (words[j] & mask)
                outcomes["single"] += 1
            for j, t in combinations(range(len(words)), 2):
                for scale in (-1, 2):
                    syndrome, value = run({j: scale, t: pow(scale, -1, modulus)})
                    assert syndrome == ((words[j] ^ words[t]) & mask)
                    assert all(syndrome & ~(3 << s) for s in range(rows-1))
                    outcomes["opposite pair"] += 1
                    outcomes["wrong terminal"] += value != terminal
    assert outcomes["wrong terminal"]
    print("unit fault trials", dict(outcomes))


def native_controls():
    """Compare complete small proofs with the existing independent reference digests."""
    from mersenne_gerbicz_cadence import controls
    words = windows(6)

    def check_span(seed, modulus, length, block):
        first = (length-1) % block + 1
        samples = [seed]
        x = seed
        for step in range(1, length+1):
            x = x*x % modulus
            if (length-step) % block == 0:
                samples.append(x)
        assert len(samples)-1 <= len(words)
        assert not failures(samples, words[:len(samples)-1], 8, first, block, modulus)
        return x

    controls(check_span)


def cheapest_start(words, rows, count):
    """Minimize streamed factors plus the endpoint merges for this period."""
    assert 1 < count <= len(words)
    mask = (1 << rows)-1
    extended = words + words[:count]
    factors = sum(w.bit_count() for w in words[:count-1])
    best = None
    for start, first in enumerate(words):
        last = extended[start+count-1]
        cost = factors + (first & mask).bit_count() + (last & mask).bit_count()
        if best is None or cost < best[0]:
            best = cost, start
        factors += last.bit_count() - first.bit_count()
    cost, start = best
    # Each first input is copied into an empty accumulator.
    chosen = extended[start:start+count]
    assert all(any(w & (1 << i) for w in chosen[:-1]) for i in range(rows+1))
    return cost - (rows+1), start


def prices(exponent=408_944_629):
    points = [0] + proof_points(exponent, 10)
    lengths = Counter(y-x for x, y in pairwise(points))
    print("exponent", exponent, "spans", dict(lengths))
    choices = []
    for k in (9, 10, 11):
        words = windows(k)
        rows = k+2
        for block in range(256, 1089, 32):
            counts = {(length+block-1)//block for length in lengths}
            if len(counts) != 1:
                continue
            count = counts.pop()
            if count > len(words):
                continue
            products, start = cheapest_start(words, rows, count)
            # Combine the terminal and the independent accumulators before the GCD.
            choices.append((rows*block, products+rows+1, k, block, count, start))
    for ratio in (1, 1.5, 2):
        def price(item):
            return item[0] + ratio*item[1]
        best = min(choices, key=price)
        cost = price(best)*sum(lengths.values())
        print("product/square", ratio, "squares products k B T rotation", best,
              "extra %", 100*cost/exponent, "accumulators", best[2]+3)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--proofs", action="store_true", help="replay six small reference proofs")
    args = parser.parse_args()
    inject()
    prices()
    if args.proofs:
        native_controls()
