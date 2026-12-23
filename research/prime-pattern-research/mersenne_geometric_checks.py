"""Three independent product checks for a proof point in a repeated-squaring test."""

import argparse
from collections import Counter
from itertools import combinations, pairwise, product
from math import gcd

from mersenne_proof_power import proof_points


def rows(samples, modulus, first, block):
    """Accumulate S_k at k=0,1,2 without division, even for damaged inputs."""
    if len(samples) < 3 or not 1 <= first <= block:
        raise ValueError("need an initial gap and at least one full block")
    seed, *interiors, terminal = samples
    for k in range(3):
        acc = interiors[0]
        for value in interiors[1:]:
            acc = pow(acc, 1 << k, modulus) * value % modulus
        yield comparison(acc, seed, terminal, k, first, block, len(interiors), modulus)


def comparison(acc, seed, terminal, k, first, block, interiors, modulus):
    """Apply the shared trailing squarings to the right-hand product just once."""
    left = pow(acc, 1 << k, modulus) * terminal % modulus
    shift = first + k * interiors
    common = min(block, shift)
    a = pow(acc, 1 << (block-common), modulus)
    b = pow(seed, 1 << (shift-common), modulus)
    right = pow(a*b % modulus, 1 << common, modulus)
    return left, right


def accepts(checks, modulus):
    """The two finished left sides include at least one intact product of all samples."""
    if len(checks) != 3:
        raise ValueError("incomplete verification")
    return gcd(checks[0][0]*checks[1][0], modulus) == 1 and all(a == b for a, b in checks)


def segment(seed, modulus, length, block):
    if block <= 0 or block % 2 or length <= 0 or gcd(seed, modulus) != 1:
        raise ValueError("expected even positive block, positive length and unit seed")
    if length <= block:
        return pow(seed, 1 << length, modulus)
    first = (length-1) % block + 1
    samples = [seed]
    for step in range(first, length+1, block):
        gap = first if step == first else block
        samples.append(pow(samples[-1], 1 << gap, modulus))
    if not accepts(list(rows(samples, modulus, first, block)), modulus):
        raise ArithmeticError("repeat from the trusted seed")
    return samples[-1]


def native_controls():
    from mersenne_gerbicz_cadence import controls

    def check(seed, modulus, length, spacing):
        # Exercise even spacings with both short and full first gaps.
        return segment(seed, modulus, length, 4 if spacing == 7 else 2)

    controls(check)


def chain(modulus, first, block, count, errors):
    samples = [3]
    for j in range(1, count+1):
        value = pow(samples[-1], 1 << (first if j == 1 else block), modulus)
        samples.append(value * errors.get(j, 1) % modulus)
    return samples


def trials():
    """Exercise independent errors in all locations, including errors that heal."""
    stats = Counter()
    for modulus, first, block in ((31, 1, 2), (35, 1, 4), (49, 3, 8), (2047, 8, 8), (127, 1, 14)):
        count = 6
        good = chain(modulus, first, block, count, {})
        assert accepts(list(rows(good, modulus, first, block)), modulus)
        units = [x for x in range(2, min(modulus, 51)) if gcd(x, modulus) == 1]
        for nbad in (1, 2):
            for positions in combinations(range(1, count+1), nbad):
                for factors in product(units, repeat=nbad):
                    samples = chain(modulus, first, block, count, dict(zip(positions, factors)))
                    checks = list(rows(samples, modulus, first, block))
                    failures = sum(a != b for a, b in checks)
                    stats[nbad] += 1
                    if samples[-1] != good[-1]:
                        # Let the adversary turn any one comparison into a pass.
                        assert failures >= 2
                        stats["wrong"] += 1
                    else:
                        stats["healed"] += 1
                        stats["healed accepted"] += failures == 0

    # A nonunit can hide a wrong terminal even when all three rows are nonzero.
    modulus = 35
    good = chain(modulus, 1, 4, 6, {})
    samples = good[:]
    # 15 is idempotent, zero mod 5 and one mod 7. Only the first and last
    # transitions differ, since each interior power preserves this multiplier.
    samples[1:-1] = [x*15 % modulus for x in good[1:-1]]
    samples[-1] = (samples[-1]+7) % modulus
    assert [j for j in range(1, 7) if samples[j] != pow(samples[j-1], 2 if j == 1 else 16, modulus)] == [1, 6]
    checks = list(rows(samples, modulus, 1, 4))
    assert all(a == b and a != 0 for a, b in checks)
    assert comparison(8, 3, samples[-1], 0, 1, 4, 5, modulus) == (9, 9)
    assert checks == [(15, 15)]*3
    for i in range(3):
        damaged = checks[:]
        damaged[i] = (1, 1)
        assert not accepts(damaged, modulus)
    print("unit trials", dict(stats), "nonunit caught with each single row replaced")

    # Replacing a single actual accumulator hides the last failed comparison.
    # Odd block size, then three wrong transitions and a damaged row.
    for modulus, block, errors, k, bad_acc in (
        (31, 3, {1: 2, 3: 16}, 1, 13),
        (127, 4, {4: 3, 5: 80, 6: 9}, 2, 93),
    ):
        samples = chain(modulus, 1, block, 6, errors)
        assert samples[-1] != chain(modulus, 1, block, 6, {})[-1]
        checks = list(rows(samples, modulus, 1, block))
        assert [i for i, (a, b) in enumerate(checks) if a != b] == [k]
        checks[k] = comparison(bad_acc, 3, samples[-1], k, 1, block, 5, modulus)
        assert accepts(checks, modulus)
        print("limit reproduced", modulus, block, errors, "damaged row", k)


def batch_trials():
    """One damaged comparison per span and one lost product lane in a batch."""
    modulus, first, block, count = 35, 1, 4, 6
    cases = escapes = 0
    for size in (1, 2, 3, 4, 8, 16, 32):
        for damaged_at in range(-1, size):
            for damaged_row in range(3):
                lane = [1, 1, 1]
                seed = 3
                for position in range(size):
                    samples = [seed]
                    for j in range(count):
                        gap = first if j == 0 else block
                        samples.append(pow(samples[-1], 1 << gap, modulus))
                    if position == damaged_at:
                        samples[1:-1] = [x*15 % modulus for x in samples[1:-1]]
                        samples[-1] = (samples[-1]+7) % modulus
                    checks = list(rows(samples, modulus, first, block))
                    assert all(left == right and left != 0 for left, right in checks)
                    checks[damaged_row] = (1, 1)
                    for k, (left, _) in enumerate(checks):
                        lane[k] = lane[k]*left % modulus
                    seed = samples[-1]
                for lost in range(3):
                    trial = lane[:]
                    trial[lost] = 1
                    if damaged_at == -1:
                        assert gcd(trial[0]*trial[1]*trial[2], modulus) == 1
                        continue
                    assert gcd(trial[0]*trial[1]*trial[2], modulus) != 1
                    cases += 1
                    escaped = gcd(trial[0]*trial[1], modulus) == 1
                    assert escaped == ({damaged_row, lost} == {0, 1})
                    escapes += escaped
    print("rejected nonunit batches", cases, "two-lane escapes", escapes)


def schedule_controls():
    """Compare all identity ratios with exact inverse-error powers on long schedules."""
    stats = Counter()
    for block, first_length, last_length in (
        (1056, 399357, 399360), (998, 399357, 399360), (896, 324478, 324481), (1056, 6528, 6528)
    ):
        for length in range(first_length, last_length+1):
            count = (length-1)//block + 1
            first = length-(count-1)*block
            for modulus in (31, 35, 127, 2047, 8191):
                target = pow(3, 1 << length, modulus)
                assert segment(3, modulus, length, block) == target
                stats["controls"] += 1
                for factor in (2, 11, modulus-1):
                    if gcd(factor, modulus) != 1:
                        continue
                    for i, j in ((1, count), (1, 2), (count-1, count), ((count-1)//2, count)):
                        errors = {i: factor, j: pow(factor, -1, modulus)}
                        data = chain(modulus, first, block, count, errors)
                        checks = list(rows(data, modulus, first, block))
                        for k, (left, right) in enumerate(checks):
                            power = (1 << (k*(count-i))) - (1 << (k*(count-j)))
                            assert left == pow(factor, power, modulus)*right % modulus
                            stats["identities"] += 1
                        if data[-1] != target:
                            assert all(x != y for x, y in checks[1:])
                            stats["wrong"] += 1
                        else:
                            stats["healed"] += 1
    print("full-length schedules", dict(stats))


def counts(length, block):
    """Extra squarings and multiplications including the two-row unit product."""
    if block % 2 or not 0 < block < length:
        raise ValueError("need even spacing shorter than the span")
    n, rem = divmod(length-1, block)
    squares = 3*n + sum(max(block, rem+1+k*n) for k in range(3))
    return squares, 3*(n+1)+1


def price(exponent):
    points = [0] + proof_points(exponent, 10)
    lengths = Counter(b-a for a, b in pairwise(points))
    print("exponent", exponent, "span counts", dict(lengths))
    choices = []
    for block in range(2, min(4097, min(lengths)), 2):
        terms = [(counts(length, block), freq) for length, freq in lengths.items()]
        squares = sum(v[0]*freq for v, freq in terms)
        products = sum(v[1]*freq for v, freq in terms)
        choices.append((block, squares, products))
    for ratio in (1, 1.5, 1.75, 2):
        def work(row):
            return row[1]+ratio*row[2]
        best = min(choices, key=work)
        grid = min((row for row in choices if row[0] % 32 == 0), key=work)
        print("ratio", ratio, "best B", best[0], "extra %", round(100*work(best)/exponent, 6),
              "aligned B", grid[0], "extra %", round(100*work(grid)/exponent, 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--proofs", action="store_true")
    parser.add_argument("--schedules", action="store_true")
    args = parser.parse_args()
    trials()
    batch_trials()
    for p in (332_268_407, 408_944_629):
        price(p)
    if args.proofs:
        native_controls()
    if args.schedules:
        schedule_controls()
