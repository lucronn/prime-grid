"""How much can screening all repeated prime strikes tell us on this grid?"""

from collections import defaultdict
from hashlib import sha256
from itertools import combinations
from math import factorial, gcd
from time import process_time

from flint import arb, ctx, fmpz

from grid_return_control import SCREEN, DIGEST, SURVIVORS
from grid_return_rows import ADDITIONAL
from grid_return_supply import BLOCKS, H, M, make_grid, primes_through


B = 166_096_224
POWER = 166_096_584
CUTOFF = 2**18
FREE = 2**22
AUX = (*ADDITIONAL, 1_331_864_399)
SMALL_PRODUCT = factorial(47)


def ratio_totals(blocks, mixed=False):
    # Enumerate signs of each changed block. Retain one of each reciprocal pair.
    ratios = short = bits = 0

    def visit(i, a, b, changes, axes):
        nonlocal ratios, short, bits
        if i == len(blocks) or (mixed and changes == 4):
            if mixed and axes != 3:
                return
            if a <= b or (a - b) % 3:
                return
            ratios += 1
            delta = (a - b) // gcd(a - b, SMALL_PRODUCT)
            if delta <= FREE:
                short += 1
            else:
                bits += delta.bit_length()
            return
        p = blocks[i]
        visit(i + 1, a, b, changes, axes)
        mask = axes | (1 if p <= BLOCKS[12] else 2)
        visit(i + 1, a * p, b, changes + 1, mask)
        visit(i + 1, a, b * p, changes + 1, mask)
        if p == 5:
            visit(i + 1, a * 25, b, changes + 1, mask)
            visit(i + 1, a, b * 25, changes + 1, mask)

    visit(0, 1, 1, 0, 0)
    return ratios, short, bits


def wheel_bound(x, bits):
    # Dusart, Theorems 5.2 and 6.12. The charged product fits below the primorial.
    assert x >= 122_568_683
    ln = arb(x).log()
    assert x * (1 - arb("0.05") / ln**2) > bits * arb(2).log()
    return arb.const_euler().exp() * ln * (1 + arb("0.2") / ln**2)


def translated_grid():
    assert POWER % 2 == M % 2 == 0
    assert POWER + B + 2 == M and B + 4 + 353 < POWER
    assert len(AUX) == 30 and max(AUX) < 2**33
    assert all(fmpz(p).is_prime() for p in AUX)
    assert H.bit_length() == 360 and (H // 27).bit_length() == 356
    assert sorted(BLOCKS) == list(BLOCKS)
    axes = [ratio_totals(BLOCKS[:13]), ratio_totals(BLOCKS[13:]),
            ratio_totals(BLOCKS, mixed=True)]
    print("Ratio count, fully covered, extra bits", axes)
    assert axes == [(659380, 360720, 8487166), (797161, 1836, 102782937),
                    (79144, 34444, 2492295)]
    fixed = 2 * FREE + 360 + 33 * len(AUX) + sum(row[2] for row in axes)
    for extra, least in ((0, 228321), (2**14, 198016)):
        bits = fixed + extra * 356
        retained = B - bits - 1
        rate = 2 * wheel_bound(2**27, bits) / (retained * arb(2).log())
        assert (least - 1) * rate < arb("0.5") < least * rate
        print("Extra directions, charged bits, remaining bits, cap, percent in 14, tests",
              extra, bits, retained, rate, 1400 * rate, least)


def all_pairs():
    # First absolute moment of the individual block lengths, plus the sum of
    # squares needed for the second moment of their signed total.
    ln2 = arb(2).log()
    states = {1: (1, arb(0), arb(0))}
    for p in BLOCKS:
        length = arb(p).log() / ln2
        next_states = {}
        bound = 2 if p == 5 else 1
        for old, (count, linear, quadratic) in states.items():
            for e in range(-bound, bound + 1):
                residue = old * pow(p, e, 3) % 3
                n, y, v = next_states.get(residue, (0, arb(0), arb(0)))
                next_states[residue] = (n + count, y + linear + count * abs(e) * length,
                                        v + quadratic + count * e**2 * length**2)
        states = next_states
    count, linear, quadratic = states[1]
    ratios = (count - 1) // 2
    assert count == 2 * 1_051_265_496_901 + 1
    differences = (linear + (count * quadratic).sqrt()) / 4 - ratios * arb(6).log() / ln2
    budget = differences + 360 + len(AUX) * 33 + 2 * CUTOFF
    assert budget < 172_244_214_186_314
    power = wheel_bound(120_000_000_000_000, budget)
    # Use the more generous 1/(p-1) per-prime strike model for untested primes.
    adjustment = (arb(1) / (CUTOFF - 1)).exp()
    log_cut = arb(CUTOFF).log()
    baseline = arb.const_euler().exp() * log_cut * (1 - arb("0.2") / log_cut**2)
    gain = power * adjustment / baseline
    rate = power * adjustment / (M * ln2)
    assert gain < arb("2.603") and rate * 1400 < arb("0.00035114")
    assert 1_993_548 * rate < arb("0.5") < 1_993_549 * rate
    lcm_bits = SURVIVORS * M - differences
    rank = lcm_bits / ((105 << 21) * arb(3).log() / ln2 + 1)
    print("Difference product bits below, budget, lcm bits above, rank above",
          differences, budget, lcm_bits, rank)
    print("Modeled uplift, rate, percent in 14", gain, rate, 1400 * rate)


def observed_pairs():
    rows, cols = make_grid()
    baseline = SCREEN.with_name("grid_return_rows.bits").read_bytes()
    assert sha256(baseline).hexdigest() == "0f9521209c497842bdce1503bc2274722155c32dce13b0026ac8f8a24b184d6b"
    current = SCREEN.read_bytes()
    assert sha256(current).hexdigest() == DIGEST
    assert int.from_bytes(current, "little").bit_count() == SURVIVORS
    hits = shared = row_pairs = col_pairs = 0
    primes = [p for p in primes_through(68000) if p > 65536][:128]
    assert len(primes) == 128
    for p in primes:
        fixed = (pow(2, M - POWER, p) - 1) * pow(6, -1, p) - pow(2, B, p)
        multiplier = (1 + 6 * (pow(2, B, p) + fixed)) % p
        assert multiplier * pow(2, POWER, p) % p == pow(2, M, p)
        target = -pow(2, -M, p) % p
        lookup = defaultdict(list)
        for j, col in enumerate(cols):
            lookup[col % p].append(j)
        matches = defaultdict(list)
        for i, row in enumerate(rows):
            if row % p == 0:
                continue
            for j in lookup.get(target * pow(row, -1, p) % p, ()):
                k = 1024 * i + j // 8
                bit = 1 << (j % 8)
                if baseline[k] & bit:
                    assert not current[k] & bit
                    assert (1 + row * cols[j] * multiplier * pow(2, POWER, p)) % p == 0
                    matches[0, i].append(j)
                    matches[1, j].append(i)
                    hits += 1
        common = set()
        for (axis, fixed_index), moving in matches.items():
            values = (cols, rows)[axis]
            for i, j in combinations(moving, 2):
                delta = abs(values[i] - values[j]) // gcd(values[i], values[j])
                assert delta % p == 0 and delta % 6 == 0
                if axis == 0:
                    common.update(((fixed_index, i), (fixed_index, j)))
                    row_pairs += 1
                else:
                    common.update(((i, fixed_index), (j, fixed_index)))
                    col_pairs += 1
        shared += len(common)
    print("Primes, hits with multiplicity, shared sites per prime summed, row and column pairs",
          primes[0], primes[-1], hits, shared, row_pairs, col_pairs)


def small_grid():
    count = 0
    for u in range(64):
        w = 1 + 6 * (64 + u)
        e = w * (2**12 - 1) << 17
        for d in (1, 7, 13, 91):
            n = 1 + (d * w << 18)
            assert d * w < 2**18 and n % 24 == 17
            positive = pow(3, e, n) == n - 1
            assert positive == (pow(3, (n - 1) // 2, n) == n - 1) == bool(fmpz(n).is_prime())
            count += positive
    print("Primes in 256 miniature labels", count)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    begin = process_time()
    translated_grid()
    all_pairs()
    observed_pairs()
    small_grid()
    print("CPU seconds", process_time() - begin)
